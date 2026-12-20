/* C ABI check (spec section 14, M0): this file is compiled as C and links the library, so the public header
 * must be valid C and every function must be exported with C linkage. */
#include "ensgen.h"

#include <stdio.h>
#include <string.h>

typedef void (*any_fn)(void);

static int failures = 0;

static void check(int ok, const char* what) {
    if (!ok) {
        fprintf(stderr, "FAILED: %s\n", what);
        ++failures;
    }
}

int main(void) {
    /* Taking every function's address makes the link fail if any symbol is missing. */
    any_fn all[] = {
        (any_fn)ens_version, (any_fn)ens_create, (any_fn)ens_destroy, (any_fn)ens_last_error,
        (any_fn)ens_free, (any_fn)ens_set_int, (any_fn)ens_set_double, (any_fn)ens_set_bool,
        (any_fn)ens_set_string, (any_fn)ens_get_int, (any_fn)ens_get_double, (any_fn)ens_get_bool,
        (any_fn)ens_get_string, (any_fn)ens_load_config, (any_fn)ens_add_compartment,
        (any_fn)ens_set_observed_species, (any_fn)ens_load_process_library,
        (any_fn)ens_load_process_library_string, (any_fn)ens_add_seed_model, (any_fn)ens_get_data_request,
        (any_fn)ens_push_data, (any_fn)ens_get_status, (any_fn)ens_wait, (any_fn)ens_stop,
        (any_fn)ens_get_member_count, (any_fn)ens_get_member_fitness, (any_fn)ens_export_member_antimony,
        (any_fn)ens_simulate_member, (any_fn)ens_get_member_parameters,
    };
    ens_handle* h;
    int64_t n = 0;
    double d = 0;
    int b = 0;
    char* s = NULL;
    ens_status st;
    ens_data_request req;
    ens_timeseries ts;

    (void)all;
    (void)req;
    (void)ts;

    check(ens_version() != NULL && strcmp(ens_version(), ENSGEN_VERSION_STRING) == 0,
          "ens_version matches the header's ENSGEN_VERSION_STRING");
    h = ens_create();
    check(h != NULL, "ens_create");
    if (!h) return 1;

    check(ens_set_int(h, "ensemble.size", 12) == ENS_OK, "ens_set_int");
    check(ens_get_int(h, "ensemble.size", &n) == ENS_OK && n == 12, "ens_get_int");
    check(ens_set_double(h, "fitness.threshold", 0.75) == ENS_OK, "ens_set_double");
    check(ens_get_double(h, "fitness.threshold", &d) == ENS_OK && d == 0.75, "ens_get_double");
    check(ens_set_bool(h, "init.observed_from_data", 0) == ENS_OK, "ens_set_bool");
    check(ens_get_bool(h, "init.observed_from_data", &b) == ENS_OK && b == 0, "ens_get_bool");
    check(ens_set_string(h, "log.level", "info") == ENS_OK, "ens_set_string");
    check(ens_get_string(h, "log.level", &s) == ENS_OK && s && strcmp(s, "info") == 0, "ens_get_string");
    ens_free(s);

    check(ens_set_int(h, "not.a.key", 1) == ENS_ERR_ARG, "unknown key");
    check(strstr(ens_last_error(h), "not.a.key") != NULL, "ens_last_error");

    check(ens_get_status(h, &st) == ENS_OK && st.state == ENS_CONFIGURING, "ens_get_status");
    ens_destroy(h);

    if (failures == 0) printf("C ABI check passed (%s)\n", ens_version());
    return failures == 0 ? 0 : 1;
}
