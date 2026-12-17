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

    rel_sigma_ = get_double(c, "fitness.rel_sigma");
    versions_.push_back(std::make_shared<const FitnessData>(prepare_fitness(in_.data, rel_sigma_)));
    settings_ = ensgen::run_settings(c);
    settings_.stop = &stop_flag_;
    resume_generations_ = static_cast<long>(get_int(c, "run.resume_max_generations"));
    kill_threshold_ = get_double(c, "fitness.kill_threshold");
    {
        Value v;
        c.get("debug.push_at_generation", KeyType::IntList, v);
        for (int64_t g : std::get<std::vector<int64_t>>(v)) push_at_.push_back(static_cast<long>(g));
    }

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

    slots_.resize(static_cast<size_t>(size));
    for (int s = 0; s < size; ++s) enqueue(s);
}

Ensemble::~Ensemble() { stop(); }

void Ensemble::start() {
    std::lock_guard<std::mutex> lock(mutex_);
    if (started_) return;
    started_ = true;
    for (int i = 0; i < n_workers_; ++i) worker_state_.push_back(std::make_unique<Worker>());
    if (threads_supported())
        for (int i = 0; i < n_workers_; ++i)
            threads_.emplace_back([this, i] { worker_loop(*worker_state_[static_cast<size_t>(i)], false); });
}

void Ensemble::push(std::shared_ptr<const DataSet> data) {
    auto fd = std::make_shared<const FitnessData>(prepare_fitness(std::move(data), rel_sigma_));  // outside the lock
    std::lock_guard<std::mutex> lock(mutex_);
    versions_.push_back(std::move(fd));
    if (state_ == EnsembleState::Stopped) return;
    state_ = EnsembleState::Running;
    // Converged members are re-scored; running runs switch at their next generation boundary.
    for (size_t s = 0; s < slots_.size(); ++s)
        if (slots_[s].state == SlotState::Converged) enqueue(static_cast<int>(s));
    cv_.notify_all();
}

size_t Ensemble::versions() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return versions_.size();
}

void Ensemble::enqueue(int slot) {
    Slot& s = slots_[static_cast<size_t>(slot)];
    if (s.queued) return;
    if (s.busy) {  // never two workers on one slot: queue it once the current one is done
        s.again = true;
        return;
    }
    s.queued = true;
    pending_.push_back(slot);
}

void Ensemble::stop_with(const std::string& why) {
    if (error_.empty()) error_ = why;
    stop_flag_ = true;
    pending_.clear();
    for (auto& s : slots_) s.queued = s.again = false;
    state_ = EnsembleState::Stopped;
}

void Ensemble::stop() {
    {
        std::lock_guard<std::mutex> lock(mutex_);
        stop_flag_ = true;
        pending_.clear();
        for (auto& s : slots_) s.queued = s.again = false;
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
        if (run_here) worker_loop(*worker_state_[0], true);
    }
    std::unique_lock<std::mutex> lock(mutex_);
    auto done = [&] { return state_ != EnsembleState::Running; };
    if (timeout_ms < 0) {
        cv_.wait(lock, done);
        return true;
    }
    return cv_.wait_for(lock, std::chrono::milliseconds(timeout_ms), done);
}

size_t Ensemble::version_at(long clock) const {
    const size_t last = versions_.size() - 1;
    if (push_at_.empty()) return last;
    size_t i = 0;  // push i + 1 takes effect at clock push_at_[i] (at once beyond the list)
    while (i < last && clock >= (i < push_at_.size() ? push_at_[i] : 0)) ++i;
    return i;
}

void Ensemble::update_completion() {
    if (state_ == EnsembleState::Stopped) return;
    const size_t last = versions_.size() - 1;
    const bool complete = std::all_of(slots_.begin(), slots_.end(), [&](const Slot& s) {
        return s.state == SlotState::Converged && s.version == last && !s.queued && !s.again;
    });
    state_ = complete ? EnsembleState::Complete : EnsembleState::Running;
    if (complete) cv_.notify_all();
}

void Ensemble::worker_loop(Worker& w, bool until_idle) {
    std::unique_lock<std::mutex> lock(mutex_);
    for (;;) {
        if (!batches_.empty()) {
            help(lock, w);
        } else if (!pending_.empty() && !stop_flag_) {
            const int slot = pending_.front();
            pending_.pop_front();
            Slot& s = slots_[static_cast<size_t>(slot)];
            s.queued = false;
            s.busy = true;
            ++active_;
            lock.unlock();
            try {
                work_on(slot, w);
            } catch (const std::exception& e) {  // out of memory or an internal error: stop rather than lose the slot
                lock.lock();
                stop_with(std::string("internal error: ") + e.what());
                lock.unlock();
            }
            lock.lock();
            --active_;
            s.busy = false;
            if (s.again && !stop_flag_) {
                s.again = false;
                enqueue(slot);
                update_completion();
            }
            cv_.notify_all();
        } else if (stop_flag_ || (until_idle && active_ == 0)) {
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
    // Help: work on queued batches (this one or another run's) until this batch is done and no other worker holds it.
    while (b.done.load() < n || b.helpers > 0) {
        if (!batches_.empty())
            help(lock, w);
        else
            cv_.wait(lock);
    }
    auto it = std::find(batches_.begin(), batches_.end(), &b);
    if (it != batches_.end()) batches_.erase(it);
}

void Ensemble::work_on(int slot_index, Worker& w) {
    const size_t si = static_cast<size_t>(slot_index);
    std::unique_lock<std::mutex> lock(mutex_);
    Slot& slot = slots_[si];
    const double threshold = settings_.threshold;
    Model resume_from;
    bool resume = false;

    if (slot.state == SlotState::Converged) {
        // Re-score the member on newer data (spec section 8). With debug.push_at_generation one version at a time,
        // the slot's clock jumping to that push's generation count.
        const size_t last = versions_.size() - 1;
        if (slot.version >= last) {
            update_completion();
            return;
        }
        size_t target = last;
        if (!push_at_.empty()) {
            const size_t k = slot.version;
            slot.clock = std::max(slot.clock, k < push_at_.size() ? push_at_[k] : 0L);
            target = k + 1;
        }
        std::shared_ptr<const FitnessData> fd = versions_[target];
        Model m = slot.member->model;
        lock.unlock();
        const double f = fitness(m, *fd, w.integ, settings_.fitness, w.scratch);
        lock.lock();
        if (stop_flag_) return;
        if (f < threshold) {
            slot.member->fitness = f;
            slot.member->data = fd;
            apply_data_initials(slot.member->model, *fd, settings_.fitness);
            slot.version = target;
            ++kept_;
            if (target < versions_.size() - 1) enqueue(slot_index);
            update_completion();
            cv_.notify_all();
            return;
        }
        slot.member.reset();
        if (f < kill_threshold_) {
            resume = true;
            resume_from = std::move(m);
            slot.state = SlotState::Resuming;
            ++resumed_;
        } else {
            slot.state = SlotState::Evolving;
            ++replaced_;
        }
        update_completion();
    }

    // A run: fresh, or resumed from the member.
    const int attempt = slot.runs++;
    const long clock0 = slot.clock;
    size_t current = version_at(clock0);
    std::shared_ptr<const FitnessData> start_fd = versions_[current];
    lock.unlock();

    RunSettings st = settings_;
    if (resume) st.max_generations = resume_generations_;
    st.data_at = [&](long gen) -> const FitnessData* {
        std::lock_guard<std::mutex> g(mutex_);
        current = version_at(clock0 + gen);
        return versions_[current].get();  // kept alive by versions_
    };
    std::vector<Model> resume_seeds;
    if (resume) resume_seeds.push_back(std::move(resume_from));
    Rng rng(Rng::run_seed(master_seed_, slot_index, attempt));
    const Evaluator ev = [&](std::vector<EvalTask>& tasks) { evaluate(tasks, w); };
    RunResult r;
    std::string err;
    try {
        r = run_single(*ctx_, *start_fd, st, rng, w.integ, ev, resume ? resume_seeds : seeds_);
    } catch (const std::exception& e) {
        err = e.what();
    }

    lock.lock();
    slot.clock = clock0 + r.generations;
    if (!err.empty()) {
        stop_with(err);
        slot.state = SlotState::Empty;
    } else if (r.converged) {
        auto m = std::make_unique<Member>();
        m->slot = slot_index;
        m->attempt = attempt;
        m->model = std::move(r.best);
        m->fitness = r.fitness;
        m->generations = r.generations;
        m->data = versions_[current];
        slot.member = std::move(m);
        slot.version = current;
        slot.state = SlotState::Converged;
        if (current < versions_.size() - 1) enqueue(slot_index);  // newer data arrived after its last generation
        update_completion();
    } else if (stop_flag_) {
        slot.state = SlotState::Empty;
    } else if (resume) {
        // A resumed run that hits run.resume_max_generations is replaced by a fresh run (not a failed run).
        slot.state = SlotState::Evolving;
        ++resume_failures_;
        enqueue(slot_index);
    } else {
        // Abandoned at run.max_generations (or run.max_rhs_evals): restart with the next attempt number.
        ++failed_runs_;
        if (max_failed_ > 0 && failed_runs_ >= max_failed_) {
            stop_with("ensemble.max_failed_runs (" + std::to_string(max_failed_) +
                      ") reached: runs ended without converging (run.max_generations or run.max_rhs_evals)");
            slot.state = SlotState::Empty;
        } else {
            slot.state = SlotState::Evolving;
            enqueue(slot_index);
        }
    }
    cv_.notify_all();
}

EnsembleStatus Ensemble::status() const {
    std::lock_guard<std::mutex> lock(mutex_);
    EnsembleStatus st;
    st.state = state_;
    st.n_target = static_cast<int>(slots_.size());
    const double inf = std::numeric_limits<double>::infinity();
    st.best_fitness = inf;
    st.worst_member_fitness = inf;
    bool any = false;
    for (const Slot& s : slots_) {
        st.n_converged += s.state == SlotState::Converged;
        st.n_evolving += s.state == SlotState::Evolving;
        st.n_resuming += s.state == SlotState::Resuming;
        if (s.state == SlotState::Converged && s.member) {
            const double f = s.member->fitness;
            st.best_fitness = any ? std::min(st.best_fitness, f) : f;
            st.worst_member_fitness = any ? std::max(st.worst_member_fitness, f) : f;
            any = true;
        }
    }
    st.n_failed_runs = failed_runs_;
    st.kept = kept_;
    st.resumed = resumed_;
    st.replaced = replaced_;
    st.resume_failures = resume_failures_;
    st.data_version = versions_.back()->data->version;
    st.error = error_;
    return st;
}

std::vector<Member> Ensemble::members() const {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<Member> out;
    for (const Slot& s : slots_)
        if (s.state == SlotState::Converged && s.member) out.push_back(*s.member);
    return out;
}

}  // namespace ensgen
