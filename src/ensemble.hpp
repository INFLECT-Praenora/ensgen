// Ensemble manager (spec sections 8 and 11, milestones M7 and M8): member slots, the worker pool, run scheduling and
// streaming data.
//
// One pool of `threads` workers does all the work. A worker takes evaluation tasks first; when there are none it
// takes the next slot that needs work: a fresh run, a resumed run, or re-scoring a member against new data. A run's
// serial steps (speciation, selection, mutation) execute on the worker that runs it; each generation's evaluations
// go to the pool as a batch, and the run's worker evaluates tasks (its own or other runs') until its batch is done.
// So the pool never has more than `threads` busy threads, at most `threads` runs are active, and once fewer runs
// remain than workers the idle workers evaluate for the runs still going. Workers live until stop(), so a push after
// COMPLETE finds them waiting. Without thread support (WebAssembly without pthreads) the same loop runs on the
// caller's thread inside wait().
//
// Streaming (spec section 8). Every push adds a data version. A running run switches to the newest version at its
// next generation boundary and re-evaluates its population; each CONVERGED member is re-scored on it: below
// fitness.threshold it is kept, below fitness.kill_threshold it is RESUMING (a run from the member and mutants of it,
// limited to run.resume_max_generations; replaced by a fresh run if it hits that), otherwise it is replaced.
//
// Reproducibility. Every run in a slot is seeded from (rng.seed, slot, n), n counting the runs the slot has started,
// and evaluation tasks use no random numbers, so batch mode doesn't depend on threads or scheduling. In streaming
// mode it does, unless debug.push_at_generation is set: then each slot has its own clock (generations run in that
// slot), push k + 1 takes effect for a slot when its clock reaches the k-th count, and a converged slot's clock
// jumps to the next count. All pushes must then be in before the runs start (see the C API).
#pragma once

#include "config.hpp"
#include "data.hpp"
#include "engine.hpp"
#include "library.hpp"
#include "model.hpp"
#include "mutate.hpp"
#include "run.hpp"

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace ensgen {

enum class EnsembleState { Running, Complete, Stopped };
enum class SlotState { Empty, Evolving, Resuming, Converged };

struct EnsembleInputs {
    Config config;
    std::shared_ptr<const std::vector<Compartment>> compartments;
    std::shared_ptr<const ProcessLibrary> library;
    std::vector<std::string> observed;
    std::vector<Model> seeds;             // as read (ens_add_seed_model); prepared here
    std::shared_ptr<const DataSet> data;  // the first data version
};

struct Member {
    int slot = 0;
    int attempt = 0;  // which run of the slot produced it (0, 1, ...)
    Model model;      // initial values of observed species from its data's first values (init.observed_from_data)
    double fitness = 0;  // on `data`
    long generations = 0;
    std::shared_ptr<const FitnessData> data;  // the data version it was last scored on
};

struct EnsembleStatus {
    EnsembleState state = EnsembleState::Running;
    int n_target = 0, n_converged = 0, n_evolving = 0, n_resuming = 0, n_failed_runs = 0;
    int64_t data_version = 0;  // the newest version
    double best_fitness = 0, worst_member_fitness = 0;  // +inf when there is no member yet
    std::string error;  // why the ensemble stopped on its own (ensemble.max_failed_runs, a setup error)
    // Re-scoring outcomes after new data (not in the C API's ens_status): members kept, resumed, replaced, and
    // resumed runs that hit run.resume_max_generations.
    int kept = 0, resumed = 0, replaced = 0, resume_failures = 0;
};

class Ensemble {
public:
    // Checks the inputs and prepares the runs; throws std::invalid_argument with a message for the host if they
    // can't run (no library entries, a seed model that doesn't fit, init.mode = seed without seeds, ...).
    explicit Ensemble(EnsembleInputs in);
    ~Ensemble();  // stops and joins the workers
    Ensemble(const Ensemble&) = delete;
    Ensemble& operator=(const Ensemble&) = delete;

    void start();  // starts the workers (no-op without thread support)
    // Adds a data version (a push). Before start() it only queues it. A COMPLETE ensemble returns to RUNNING.
    void push(std::shared_ptr<const DataSet> data);
    // Asks every run to stop at its next generation boundary and waits for the workers. Idempotent.
    void stop();
    // Waits until the ensemble is COMPLETE or STOPPED; false on timeout. timeout_ms < 0 waits without limit.
    bool wait(int timeout_ms);

    EnsembleStatus status() const;
    std::vector<Member> members() const;  // CONVERGED members, in slot order
    int workers() const { return n_workers_; }
    size_t versions() const;               // data versions pushed so far
    const std::vector<long>& debug_pushes() const { return push_at_; }
    const RunSettings& run_settings() const { return settings_; }

private:
    struct Worker {
        Integrator integ;
        FitnessScratch scratch;
    };
    // One generation's evaluations of one run. Workers claim tasks with `next` (no lock per task); the run waits
    // until every task is done and no worker still holds the batch.
    struct Batch {
        std::vector<EvalTask>* tasks = nullptr;
        std::atomic<size_t> next{0};
        std::atomic<size_t> done{0};
        int helpers = 0;  // workers working on the batch (guarded by mutex_)
    };
    struct Slot {
        SlotState state = SlotState::Evolving;
        int runs = 0;           // runs started in this slot (the next run's attempt number)
        long clock = 0;         // generations run in this slot (debug.push_at_generation)
        size_t version = 0;     // index of the data version the member was last scored on
        bool queued = false;    // in pending_
        bool busy = false;      // a worker is on it; a second request waits in `again`
        bool again = false;
        std::unique_ptr<Member> member;  // when CONVERGED
    };

    void worker_loop(Worker& w, bool until_idle);
    void work_on(int slot, Worker& w);
    void evaluate(std::vector<EvalTask>& tasks, Worker& w);  // submit a batch and help until it is done
    // Works on the first queued batch until it has no unclaimed task. Lock held on entry and on return.
    void help(std::unique_lock<std::mutex>& lock, Worker& w);
    // Index of the newest data version a run sees at slot clock `clock` (lock held).
    size_t version_at(long clock) const;
    void enqueue(int slot);       // lock held
    void update_completion();     // lock held
    void stop_with(const std::string& why);  // lock held

    EnsembleInputs in_;
    RunSettings settings_;
    long resume_generations_ = 0;
    double kill_threshold_ = 0;
    double rel_sigma_ = 0.1;
    std::unique_ptr<MutationContext> ctx_;
    std::vector<Model> seeds_;  // prepared; empty for init.mode = random
    int64_t master_seed_ = 1;
    int max_failed_ = 0;
    int n_workers_ = 1;
    std::vector<long> push_at_;  // debug.push_at_generation; empty: pushes take effect at once

    mutable std::mutex mutex_;
    std::condition_variable cv_;
    std::atomic<bool> stop_flag_{false};
    EnsembleState state_ = EnsembleState::Running;
    std::string error_;
    std::vector<std::shared_ptr<const FitnessData>> versions_;  // every data version, oldest first
    std::vector<Slot> slots_;
    std::deque<int> pending_;      // slots waiting for a worker
    std::deque<Batch*> batches_;   // batches with unclaimed tasks
    int active_ = 0;               // slots a worker is busy with
    int failed_runs_ = 0;
    int kept_ = 0, resumed_ = 0, replaced_ = 0, resume_failures_ = 0;
    bool started_ = false;
    std::mutex join_mutex_;  // stop() may be called from two threads (ens_stop, ens_destroy)
    std::vector<std::thread> threads_;
    std::vector<std::unique_ptr<Worker>> worker_state_;
};

// Whether this build can start threads (false for WebAssembly without pthreads).
bool threads_supported();

}  // namespace ensgen
