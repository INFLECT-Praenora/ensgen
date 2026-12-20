/*
 * ensgen.h - public C interface of EnsGen, the evolutionary ensemble generator (spec section 10).
 *
 * C linkage, opaque handles, integer status codes. No C++ exception crosses this interface.
 * Every function may be called from any host thread; the handle serializes access internally.
 *
 * Rules:
 *  - Input arrays and strings are copied before the call returns; the caller may free them at once.
 *  - Strings are UTF-8.
 *  - Memory returned by EnsGen (ens_get_string, ens_export_member_antimony, ens_get_member_parameters) is freed
 *    with ens_free.
 *  - On failure, ens_last_error gives a message for the calling thread. It stays valid until the
 *    next EnsGen call on the same thread.
 */
#ifndef ENSGEN_H
#define ENSGEN_H

#include <stdint.h>

/* Version of this header. ens_version() returns the library's version as "MAJOR.MINOR.PATCH"; a host can compare
 * it with ENSGEN_VERSION_STRING to detect a header/library mismatch. CMake reads the version from these lines. */
#define ENSGEN_VERSION_MAJOR 1
#define ENSGEN_VERSION_MINOR 1
#define ENSGEN_VERSION_PATCH 0
#define ENSGEN_VERSION_STRING "1.1.0"

/* Symbol visibility. Define ENSGEN_STATIC when linking the static library. */
#if defined(ENSGEN_STATIC)
#  define ENSGEN_API
#elif defined(_WIN32)
#  if defined(ENSGEN_BUILDING)
#    define ENSGEN_API __declspec(dllexport)
#  else
#    define ENSGEN_API __declspec(dllimport)
#  endif
#elif defined(__GNUC__)
#  define ENSGEN_API __attribute__((visibility("default")))
#else
#  define ENSGEN_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

typedef struct ens_handle ens_handle;

/* Status codes. */
enum {
    ENS_OK = 0, ENS_TIMEOUT = 1,
    ENS_ERR_ARG = -1, ENS_ERR_STATE = -2, ENS_ERR_PARSE = -3,
    ENS_ERR_IO = -4, ENS_ERR_NOMEM = -5, ENS_ERR_INTERNAL = -6
};

/* Handle states (spec section 8). */
enum { ENS_CONFIGURING, ENS_RUNNING, ENS_COMPLETE, ENS_STOPPED };

/* lifecycle */
ENSGEN_API const char* ens_version(void);
ENSGEN_API ens_handle* ens_create(void);                 /* NULL if out of memory */
ENSGEN_API void        ens_destroy(ens_handle* h);       /* stops workers, frees all; NULL is ignored */
ENSGEN_API const char* ens_last_error(ens_handle* h);    /* message for the calling thread; never NULL */
ENSGEN_API void        ens_free(void* p);                /* frees memory returned by EnsGen */

/* configuration (CONFIGURING only); keys and defaults in spec section 9 */
ENSGEN_API int ens_set_int   (ens_handle* h, const char* key, int64_t v);
ENSGEN_API int ens_set_double(ens_handle* h, const char* key, double v);
ENSGEN_API int ens_set_bool  (ens_handle* h, const char* key, int v);
ENSGEN_API int ens_set_string(ens_handle* h, const char* key, const char* v);
ENSGEN_API int ens_get_int   (ens_handle* h, const char* key, int64_t* out);
ENSGEN_API int ens_get_double(ens_handle* h, const char* key, double* out);
ENSGEN_API int ens_get_bool  (ens_handle* h, const char* key, int* out);
ENSGEN_API int ens_get_string(ens_handle* h, const char* key, char** out);   /* ens_free */
ENSGEN_API int ens_load_config(ens_handle* h, const char* path);

ENSGEN_API int ens_add_compartment(ens_handle* h, const char* name, double volume);
ENSGEN_API int ens_set_observed_species(ens_handle* h, int n, const char** ids); /* model species ids */
ENSGEN_API int ens_load_process_library(ens_handle* h, const char* path);
ENSGEN_API int ens_load_process_library_string(ens_handle* h, const char* text);
ENSGEN_API int ens_add_seed_model(ens_handle* h, const char* antimony_subset_text);

/* data */
typedef struct {
    int          n_species;
    const char** species;
    double       t_start, t_end;
    int          n_points;
} ens_data_request;   /* pointers owned by the handle */

typedef struct {
    int            n_species;
    const char**   species;
    int            n_points;
    const double*  times;    /* n_points */
    const double*  values;   /* n_points x n_species, row-major */
    const double*  sigma;    /* optional, same shape; NULL = default */
    const uint8_t* missing;  /* optional, same shape; 1 = missing */
} ens_timeseries;

ENSGEN_API int ens_get_data_request(ens_handle* h, ens_data_request* out);
ENSGEN_API int ens_push_data(ens_handle* h, const ens_timeseries* ts); /* copies; returns at once */

/* run control */
typedef struct {
    int     state;
    int     n_target, n_converged, n_evolving, n_resuming;
    int     n_failed_runs;
    int64_t data_version;
    double  best_fitness, worst_member_fitness;
} ens_status;

ENSGEN_API int ens_get_status(ens_handle* h, ens_status* out);
ENSGEN_API int ens_wait(ens_handle* h, int timeout_ms);  /* ENS_OK when COMPLETE, else ENS_TIMEOUT */
ENSGEN_API int ens_stop(ens_handle* h);

/* results: a snapshot of CONVERGED members, valid at any time */
ENSGEN_API int ens_get_member_count(ens_handle* h, int* n);
ENSGEN_API int ens_get_member_fitness(ens_handle* h, int i, double* f);
ENSGEN_API int ens_export_member_antimony(ens_handle* h, int i, char** text);   /* ens_free */
/* since 1.1.0: the member's parameters, in the order of its export; ens_free *names (one block) and *values */
ENSGEN_API int ens_get_member_parameters(ens_handle* h, int i, int* n, char*** names, double** values);
ENSGEN_API int ens_simulate_member(ens_handle* h, int i,
                                   int n_times, const double* times,
                                   int n_species, const char** species,
                                   double* out);   /* n_times x n_species, caller-allocated */

#ifdef __cplusplus
}
#endif

#endif /* ENSGEN_H */
