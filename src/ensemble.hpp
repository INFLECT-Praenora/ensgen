// Ensemble manager (spec sections 8 and 11, milestone M7): member slots, the worker pool and run scheduling.
//
// One pool of `threads` workers does all the work. A worker takes evaluation tasks first; when there are none it
// starts the run of a slot that needs one. A run's serial steps (speciation, selection, mutation) execute on the
// worker that runs it; each generation's evaluations go to the pool as a batch, and the run's worker evaluates
// tasks from the queue (its own or other runs') until its batch is done. So the pool never has more than
// `threads` busy threads, at most `threads` runs are active, and once fewer runs remain than workers the idle
// workers evaluate for the runs still going. Without thread support (WebAssembly without pthreads) the same loop
// runs on the caller's thread inside wait().
//
// Every run's stream is seeded from (rng.seed, slot, attempt) and evaluation tasks use no random numbers, so a
// batch-mode ensemble doesn't depend on the number of threads or on scheduling.
//
// Not yet (M8): new data during a run. A run evaluates against the data version current when the ensemble started.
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
    std::shared_ptr<const DataSet> data;  // the data version the runs fit
    int64_t data_version = 0;
};

struct Member {
    int slot = 0;
    int attempt = 0;
    Model model;
    double fitness = 0;
    long generations = 0;
};

struct EnsembleStatus {
    EnsembleState state = EnsembleState::Running;
    int n_target = 0, n_converged = 0, n_evolving = 0, n_resuming = 0, n_failed_runs = 0;
    int64_t data_version = 0;
    double best_fitness = 0, worst_member_fitness = 0;  // +inf when there is no member yet
    std::string error;  // why the ensemble stopped on its own (ensemble.max_failed_runs, a setup error)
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
    // Asks every run to stop at its next generation boundary and waits for the workers. Idempotent.
    void stop();
    // Waits until the ensemble is COMPLETE or STOPPED; false on timeout. timeout_ms < 0 waits without limit.
    bool wait(int timeout_ms);

    EnsembleStatus status() const;
    std::vector<Member> members() const;  // CONVERGED members, in slot order
    int workers() const { return n_workers_; }
    const FitnessData& fitness_data() const { return fd_; }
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

    void worker_loop(Worker& w);
    void run_slot(int slot, Worker& w);
    void evaluate(std::vector<EvalTask>& tasks, Worker& w);  // submit a batch and help until it is done
    // Works on the first queued batch until it has no unclaimed task. Lock held on entry and on return.
    void help(std::unique_lock<std::mutex>& lock, Worker& w);
    bool finished() const;  // no run active and none will start

    EnsembleInputs in_;
    FitnessData fd_;
    RunSettings settings_;
    std::unique_ptr<MutationContext> ctx_;
    std::vector<Model> seeds_;  // prepared; empty for init.mode = random
    int64_t master_seed_ = 1;
    int max_failed_ = 0;
    int n_workers_ = 1;

    mutable std::mutex mutex_;
    std::condition_variable cv_;
    std::atomic<bool> stop_flag_{false};
    EnsembleState state_ = EnsembleState::Running;
    std::string error_;
    std::vector<SlotState> slots_;
    std::vector<int> attempts_;
    std::vector<std::unique_ptr<Member>> members_;  // per slot; null until converged
    std::deque<int> pending_;                       // slots waiting for a run
    std::deque<Batch*> batches_;                    // batches with unclaimed tasks
    int active_runs_ = 0;
    int failed_runs_ = 0;
    bool started_ = false;
    std::mutex join_mutex_;  // stop() may be called from two threads (ens_stop, ens_destroy)
    std::vector<std::thread> threads_;
    std::vector<std::unique_ptr<Worker>> worker_state_;
};

// Whether this build can start threads (false for WebAssembly without pthreads).
bool threads_supported();

}  // namespace ensgen
