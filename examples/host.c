/* Example host program for EnsGen (milestone M10): the whole lifecycle through the public C API.
 *
 *   1. Create a handle and configure it: compartment, observed species, process library, a few settings.
 *   2. Push a first batch of data. The first push starts generation in the background.
 *   3. Poll the status while waiting, then wait for COMPLETE.
 *   4. Push more data (streaming): members are re-scored against all the data, and runs continue where needed.
 *   5. Read the members: fitness, an Antimony export, and a forecast past the last data time.
 *
 * The data come from a known two-step model, A -> B -> (degraded), with A(0) = 10, B(0) = 0, k1 = 0.5 and
 * k2 = 0.2, so B(t) = 10 k1 / (k2 - k1) (exp(-k1 t) - exp(-k2 t)). EnsGen is not told the model: it searches the
 * reactions it can build from the two processes in the library below.
 *
 * Exit status 0 when the ensemble completed with every member below the fitness threshold; the build runs this
 * program as a test (example_host). Usage: ensgen_host [threads]   (default 0 = all hardware threads)
 */
#include "ensgen.h"

#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* A process library in EnsGen's library format (see README, "Process library"). Normally the host loads the
 * curated.ant that plbuild writes, with ens_load_process_library(h, path). */
static const char* const kLibrary =
    "// @process A_CONV\n"
    "// @kind anonymous\n"
    "J: X => Y; k*X\n"
    "k = 1\n"
    "// @bounds k 1e-06 1e+07\n"
    "\n"
    "// @process A_DEG\n"
    "// @kind anonymous\n"
    "J: X => ; kd*X\n"
    "kd = 1\n"
    "// @bounds kd 1e-06 1e+07\n";

#define N_SPECIES 2
static const char* const kSpecies[N_SPECIES] = {"A_cell", "B_cell"};

static int failures = 0;

/* Prints the failing call and EnsGen's message for this thread. */
static int ok(ens_handle* h, int rc, const char* what) {
    if (rc == ENS_OK) return 1;
    fprintf(stderr, "%s failed (status %d): %s\n", what, rc, ens_last_error(h));
    ++failures;
    return 0;
}

static void truth(double t, double* a, double* b) {
    const double k1 = 0.5, k2 = 0.2, a0 = 10.0;
    *a = a0 * exp(-k1 * t);
    *b = a0 * k1 / (k2 - k1) * (exp(-k1 * t) - exp(-k2 * t));
}

/* Pushes the data at t = first, first + 1, ..., last. */
static int push_times(ens_handle* h, int first, int last) {
    double times[32], values[32 * N_SPECIES];
    ens_timeseries ts;
    int n = 0, t;
    for (t = first; t <= last && n < 32; ++t, ++n) {
        times[n] = t;
        truth(t, &values[n * N_SPECIES], &values[n * N_SPECIES + 1]);
    }
    memset(&ts, 0, sizeof ts);
    ts.n_species = N_SPECIES;
    ts.species = (const char**)kSpecies;
    ts.n_points = n;
    ts.times = times;
    ts.values = values;  /* row-major: one row per time, one column per species */
    /* ts.sigma = NULL: sigma = fitness.rel_sigma x each species' largest value; ts.missing = NULL: none missing */
    return ens_push_data(h, &ts);
}

static void print_status(ens_handle* h, const char* when) {
    static const char* const names[] = {"CONFIGURING", "RUNNING", "COMPLETE", "STOPPED"};
    ens_status st;
    if (!ok(h, ens_get_status(h, &st), "ens_get_status")) return;
    printf("%-22s state %-11s data version %" PRId64 ", members %d/%d converged, %d evolving, %d resuming, "
           "%d failed runs, best F %.3g\n",
           when, names[st.state], st.data_version, st.n_converged, st.n_target, st.n_evolving, st.n_resuming,
           st.n_failed_runs, st.best_fitness);
}

/* Waits for COMPLETE, polling the status every second meanwhile; gives up after `limit_s` seconds. */
static int wait_complete(ens_handle* h, int limit_s) {
    int waited = 0;
    for (;;) {
        const int rc = ens_wait(h, 1000);
        if (rc == ENS_OK) return 1;
        if (rc != ENS_TIMEOUT) return ok(h, rc, "ens_wait");
        if (++waited >= limit_s) {
            fprintf(stderr, "no result after %d s; stopping\n", limit_s);
            ens_stop(h);
            ++failures;
            return 0;
        }
        print_status(h, "  waiting:");
    }
}

int main(int argc, char** argv) {
    const int threads = argc > 1 ? atoi(argv[1]) : 0;
    double threshold = 0;
    int i, n = 0;
    ens_handle* h;

    printf("EnsGen %s (header %s)\n", ens_version(), ENSGEN_VERSION_STRING);
    if (strcmp(ens_version(), ENSGEN_VERSION_STRING) != 0) {
        fprintf(stderr, "header and library versions differ\n");
        return 1;
    }

    /* 1. Configure. Every key has a default; these make the example small and fast. */
    h = ens_create();
    if (!h) {
        fprintf(stderr, "ens_create: %s\n", ens_last_error(NULL));
        return 1;
    }
    ok(h, ens_add_compartment(h, "cell", 1.0), "ens_add_compartment");
    /* Observed species are named <entity>_<compartment>. */
    ok(h, ens_set_observed_species(h, N_SPECIES, (const char**)kSpecies), "ens_set_observed_species");
    ok(h, ens_load_process_library_string(h, kLibrary), "ens_load_process_library_string");
    ok(h, ens_set_int(h, "ensemble.size", 4), "ensemble.size");
    ok(h, ens_set_int(h, "init.reactions", 2), "init.reactions");
    ok(h, ens_set_int(h, "threads", threads), "threads");
    ok(h, ens_set_int(h, "rng.seed", 1), "rng.seed");
    ok(h, ens_get_double(h, "fitness.threshold", &threshold), "fitness.threshold");
    if (failures) goto done;

    /* What EnsGen asks the host to fetch. In this version it echoes the observed species and the data.* keys. */
    {
        ens_data_request req;
        if (ok(h, ens_get_data_request(h, &req), "ens_get_data_request"))
            printf("data request: %d species (%s, ...), t = %g to %g\n", req.n_species, req.species[0], req.t_start,
                   req.t_end);
    }

    /* 2. First data: t = 0..6. ens_push_data copies the arrays and returns at once. */
    if (!ok(h, push_times(h, 0, 6), "ens_push_data (t = 0..6)")) goto done;
    print_status(h, "after first push:");

    /* 3. Wait. */
    if (!wait_complete(h, 120)) goto done;
    print_status(h, "complete:");

    /* 4. More data: t = 7..10. The handle returns to RUNNING; members are re-scored on all 11 points. */
    if (!ok(h, push_times(h, 7, 10), "ens_push_data (t = 7..10)")) goto done;
    print_status(h, "after second push:");
    if (!wait_complete(h, 120)) goto done;
    print_status(h, "complete:");

    /* 5. Results: a snapshot of the converged members. */
    ok(h, ens_get_member_count(h, &n), "ens_get_member_count");
    printf("\n%d members (threshold F < %g)\n", n, threshold);
    for (i = 0; i < n; ++i) {
        double f = 0;
        if (ok(h, ens_get_member_fitness(h, i, &f), "ens_get_member_fitness")) {
            printf("  member %d: F = %.4f\n", i, f);
            if (!(f < threshold)) {
                fprintf(stderr, "member %d is not below the threshold\n", i);
                ++failures;
            }
        }
    }

    if (n > 0) {
        char* text = NULL;
        if (ok(h, ens_export_member_antimony(h, 0, &text), "ens_export_member_antimony")) {
            printf("\nmember 0 as Antimony:\n%s\n", text);
            ens_free(text);  /* memory returned by EnsGen is freed with ens_free */
        }
    }

    /* Forecast: simulate every member past the last data time (t = 10) and read the spread across members. */
    {
        static const double times[] = {10, 12, 14, 16};
        const char* b[] = {"B_cell"};
        const int nt = (int)(sizeof times / sizeof times[0]);
        int k;
        printf("forecast of B_cell: t, truth, members' min .. max\n");
        for (k = 0; k < nt; ++k) {
            double lo = HUGE_VAL, hi = -HUGE_VAL, ta, tb;
            for (i = 0; i < n; ++i) {
                double out[4];
                if (!ok(h, ens_simulate_member(h, i, nt, times, 1, b, out), "ens_simulate_member")) break;
                if (out[k] < lo) lo = out[k];
                if (out[k] > hi) hi = out[k];
            }
            truth(times[k], &ta, &tb);
            printf("  t = %4.1f  truth %.3f  members %.3f .. %.3f\n", times[k], tb, lo, hi);
        }
    }

    if (n != 4) {
        fprintf(stderr, "expected 4 members, got %d\n", n);
        ++failures;
    }

done:
    ens_destroy(h);  /* stops any workers and frees everything */
    if (failures) {
        fprintf(stderr, "example host: %d failure(s)\n", failures);
        return 1;
    }
    printf("\nexample host passed\n");
    return 0;
}
