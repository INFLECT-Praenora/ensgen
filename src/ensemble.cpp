#include "ensemble.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace ensgen {

bool threads_supported() {
#if defined(__EMSCRIPTEN__) && !defined(__EMSCRIPTEN_PTHREADS__)
    return false;
#else
    return true;
#endif
}

namespace {

int64_t get_int(const Config& c, const char* key) {
    Value v;
    c.get(key, KeyType::Int, v);
    return std::get<int64_t>(v);
}

double get_double(const Config& c, const char* key) {
    Value v;
    c.get(key, KeyType::Double, v);
    return std::get<double>(v);
}

std::string get_string(const Config& c, const char* key) {
    Value v;
    c.get(key, KeyType::String, v);
    return std::get<std::string>(v);
}

}  // namespace

Ensemble::Ensemble(EnsembleInputs in) : in_(std::move(in)) {
    const Config& c = in_.config;
    Status st = c.check_consistency();
    if (!st.ok()) throw std::invalid_argument(st.message);
    if (!in_.library || in_.library->entries().empty()) throw std::invalid_argument("no process library is loaded");
    if (!in_.compartments || in_.compartments->empty()) throw std::invalid_argument("no compartment was added");
    if (in_.observed.empty()) throw std::invalid_argument("no observed species were set");
    if (!in_.data) throw std::invalid_argument("no data");

    fd_ = prepare_fitness(in_.data, get_double(c, "fitness.rel_sigma"));
    settings_ = ensgen::run_settings(c);
    settings_.stop = &stop_flag_;

    // Evolvable initial values range over the data's scale: 1e-3 to 1e3 times the largest |value| observed.
    double scale = 0;
    const DataSet& d = *in_.data;
    for (size_t a = 0; a < d.values.size(); ++a)
        if (!d.missing[a] && std::isfinite(d.values[a])) scale = std::max(scale, std::fabs(d.values[a]));
    if (!(scale > 0)) scale = 1;
    ctx_ = std::make_unique<MutationContext>(*in_.library, in_.compartments, in_.observed, scale * 1e-3, scale * 1e3,
                                             mutation_settings(c));

    if (get_string(c, "init.mode") == "seed") {
        if (in_.seeds.empty()) throw std::invalid_argument("init.mode is 'seed' but no seed model was added");
        for (const auto& s : in_.seeds) seeds_.push_back(prepare_seed(s, *ctx_));
    }

    master_seed_ = get_int(c, "rng.seed");
    max_failed_ = static_cast<int>(get_int(c, "ensemble.max_failed_runs"));
    const int size = static_cast<int>(get_int(c, "ensemble.size"));
    int threads = static_cast<int>(get_int(c, "threads"));
    if (threads == 0) threads = static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));
    n_workers_ = threads_supported() ? threads : 1;

    slots_.assign(static_cast<size_t>(size), SlotState::Evolving);
    attempts_.assign(static_cast<size_t>(size), 0);
    members_.resize(static_cast<size_t>(size));
    for (int s = 0; s < size; ++s) pending_.push_back(s);
}

Ensemble::~Ensemble() { stop(); }

void Ensemble::start() {
    std::lock_guard<std::mutex> lock(mutex_);
    if (started_) return;
    started_ = true;
    for (int i = 0; i < n_workers_; ++i) worker_state_.push_back(std::make_unique<Worker>());
    if (threads_supported())
        for (int i = 0; i < n_workers_; ++i) threads_.emplace_back([this, i] { worker_loop(*worker_state_[static_cast<size_t>(i)]); });
}

void Ensemble::stop() {
    {
        std::lock_guard<std::mutex> lock(mutex_);
        stop_flag_ = true;
        pending_.clear();
        state_ = EnsembleState::Stopped;
        cv_.notify_all();
    }
    // Runs stop at their next generation boundary; their pending evaluations still finish.
    std::lock_guard<std::mutex> join(join_mutex_);
    for (auto& t : threads_)
        if (t.joinable()) t.join();
    threads_.clear();
}

bool Ensemble::wait(int timeout_ms) {
    if (!threads_supported()) {
        bool run_here = false;
        {
            std::lock_guard<std::mutex> lock(mutex_);
            run_here = started_ && state_ == EnsembleState::Running;
        }
        if (run_here) worker_loop(*worker_state_[0]);
    }
    std::unique_lock<std::mutex> lock(mutex_);
    auto done = [&] { return state_ != EnsembleState::Running; };
    if (timeout_ms < 0) {
        cv_.wait(lock, done);
        return true;
    }
    return cv_.wait_for(lock, std::chrono::milliseconds(timeout_ms), done);
}

bool Ensemble::finished() const { return active_runs_ == 0 && (pending_.empty() || stop_flag_); }

void Ensemble::worker_loop(Worker& w) {
    std::unique_lock<std::mutex> lock(mutex_);
    for (;;) {
        if (!batches_.empty()) {
            help(lock, w);
        } else if (!pending_.empty() && !stop_flag_) {
            const int slot = pending_.front();
            pending_.pop_front();
            ++active_runs_;
            lock.unlock();
            run_slot(slot, w);
            lock.lock();
        } else if (finished()) {
            cv_.notify_all();
            return;
        } else {
            cv_.wait(lock);
        }
    }
}

void Ensemble::help(std::unique_lock<std::mutex>& lock, Worker& w) {
    Batch* b = batches_.front();
    const size_t n = b->tasks->size();
    if (b->next.load() >= n) {  // every task claimed: nothing left to share
        batches_.pop_front();
        return;
    }
    ++b->helpers;
    lock.unlock();
    for (;;) {
        const size_t i = b->next.fetch_add(1);
        if (i >= n) break;
        EvalTask& t = (*b->tasks)[i];
        try {
            run_eval_task(t, w.integ, w.scratch);
        } catch (...) {  // out of memory: the model counts as failed; the batch must still complete
            t.f = std::numeric_limits<double>::infinity();
        }
        b->done.fetch_add(1);
    }
    lock.lock();
    if (!batches_.empty() && batches_.front() == b) batches_.pop_front();
    if (--b->helpers == 0 && b->done.load() == n) cv_.notify_all();
}

void Ensemble::evaluate(std::vector<EvalTask>& tasks, Worker& w) {
    if (tasks.empty()) return;
    Batch b;
    b.tasks = &tasks;
    const size_t n = tasks.size();
    std::unique_lock<std::mutex> lock(mutex_);
    batches_.push_back(&b);
    if (n > 1) cv_.notify_all();
    // Help: work on queued batches (this one first, being the oldest this worker can see, or another run's) until
    // this batch is done and no other worker holds it.
    while (b.done.load() < n || b.helpers > 0) {
        if (!batches_.empty())
            help(lock, w);
        else
            cv_.wait(lock);
    }
    auto it = std::find(batches_.begin(), batches_.end(), &b);
    if (it != batches_.end()) batches_.erase(it);
}

void Ensemble::run_slot(int slot, Worker& w) {
    int attempt = 0;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        attempt = attempts_[static_cast<size_t>(slot)];
    }
    RunResult r;
    std::string err;
    try {
        Rng rng(Rng::run_seed(master_seed_, slot, attempt));
        const Evaluator ev = [&](std::vector<EvalTask>& tasks) { evaluate(tasks, w); };
        r = run_single(*ctx_, fd_, settings_, rng, w.integ, ev, seeds_);
    } catch (const std::exception& e) {
        err = e.what();
    }

    std::lock_guard<std::mutex> lock(mutex_);
    --active_runs_;
    SlotState& s = slots_[static_cast<size_t>(slot)];
    if (!err.empty()) {
        if (error_.empty()) error_ = err;
        stop_flag_ = true;
        pending_.clear();
        state_ = EnsembleState::Stopped;
        s = SlotState::Empty;
    } else if (r.converged) {
        auto m = std::make_unique<Member>();
        m->slot = slot;
        m->attempt = attempt;
        m->model = std::move(r.best);
        m->fitness = r.fitness;
        m->generations = r.generations;
        members_[static_cast<size_t>(slot)] = std::move(m);
        s = SlotState::Converged;
        if (std::all_of(slots_.begin(), slots_.end(), [](SlotState x) { return x == SlotState::Converged; }) &&
            state_ == EnsembleState::Running)
            state_ = EnsembleState::Complete;
    } else if (stop_flag_) {
        s = SlotState::Empty;
    } else {
        // Abandoned at run.max_generations (or run.max_rhs_evals): restart with the next attempt number.
        ++failed_runs_;
        ++attempts_[static_cast<size_t>(slot)];
        if (max_failed_ > 0 && failed_runs_ >= max_failed_) {
            error_ = "ensemble.max_failed_runs (" + std::to_string(max_failed_) +
                     ") reached: runs ended without converging (run.max_generations or run.max_rhs_evals)";
            stop_flag_ = true;
            pending_.clear();
            state_ = EnsembleState::Stopped;
            s = SlotState::Empty;
        } else {
            pending_.push_back(slot);
            s = SlotState::Evolving;
        }
    }
    cv_.notify_all();
}

EnsembleStatus Ensemble::status() const {
    std::lock_guard<std::mutex> lock(mutex_);
    EnsembleStatus st;
    st.state = state_;
    st.n_target = static_cast<int>(slots_.size());
    for (SlotState s : slots_) {
        st.n_converged += s == SlotState::Converged;
        st.n_evolving += s == SlotState::Evolving;
        st.n_resuming += s == SlotState::Resuming;
    }
    st.n_failed_runs = failed_runs_;
    st.data_version = in_.data_version;
    const double inf = std::numeric_limits<double>::infinity();
    st.best_fitness = inf;
    st.worst_member_fitness = inf;
    bool any = false;
    for (const auto& m : members_)
        if (m) {
            st.best_fitness = any ? std::min(st.best_fitness, m->fitness) : m->fitness;
            st.worst_member_fitness = any ? std::max(st.worst_member_fitness, m->fitness) : m->fitness;
            any = true;
        }
    st.error = error_;
    return st;
}

std::vector<Member> Ensemble::members() const {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<Member> out;
    for (const auto& m : members_)
        if (m) out.push_back(*m);
    return out;
}

}  // namespace ensgen
