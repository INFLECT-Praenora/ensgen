// M0 tests for the lifecycle, status codes and per-thread error messages.
#include "doctest.h"
#include "ensgen.h"
#include "version.hpp"

#include <cstring>
#include <string>
#include <thread>

TEST_CASE("version and create/destroy") {
    CHECK(std::string(ens_version()) == ensgen::kVersion);
    CHECK(std::string(ens_version()) == ENSGEN_VERSION_STRING);
    CHECK(std::string(ENSGEN_VERSION_STRING) == std::to_string(ENSGEN_VERSION_MAJOR) + "." +
                                                  std::to_string(ENSGEN_VERSION_MINOR) + "." +
                                                  std::to_string(ENSGEN_VERSION_PATCH));
    ens_handle* h = ens_create();
    REQUIRE(h != nullptr);
    CHECK(std::string(ens_last_error(h)).empty());
    ens_status s{};
    REQUIRE(ens_get_status(h, &s) == ENS_OK);
    CHECK(s.state == ENS_CONFIGURING);
    CHECK(s.n_target == 20);
    ens_destroy(h);
}

TEST_CASE("status code values match the spec") {
    CHECK(ENS_OK == 0);
    CHECK(ENS_TIMEOUT == 1);
    CHECK(ENS_ERR_ARG == -1);
    CHECK(ENS_ERR_STATE == -2);
    CHECK(ENS_ERR_PARSE == -3);
    CHECK(ENS_ERR_IO == -4);
    CHECK(ENS_ERR_NOMEM == -5);
    CHECK(ENS_ERR_INTERNAL == -6);
}

TEST_CASE("configuration is refused once the handle has stopped") {
    ens_handle* h = ens_create();
    REQUIRE(ens_stop(h) == ENS_OK);
    ens_status s{};
    REQUIRE(ens_get_status(h, &s) == ENS_OK);
    CHECK(s.state == ENS_STOPPED);
    CHECK(ens_set_int(h, "ensemble.size", 3) == ENS_ERR_STATE);
    int64_t v = 0;
    CHECK(ens_get_int(h, "ensemble.size", &v) == ENS_OK);  // reading is still allowed
    ens_destroy(h);
}

TEST_CASE("run control before the first push") {
    ens_handle* h = ens_create();
    int n = -1;
    CHECK(ens_get_member_count(h, &n) == ENS_OK);
    CHECK(n == 0);
    CHECK(ens_wait(h, 0) == ENS_ERR_STATE);
    CHECK(std::strstr(ens_last_error(h), "no data has been pushed") != nullptr);
    double f = 0;
    CHECK(ens_get_member_fitness(h, 0, &f) == ENS_ERR_STATE);
    char** names = nullptr;
    double* values = nullptr;
    CHECK(ens_get_member_parameters(h, 0, &n, &names, &values) == ENS_ERR_STATE);
    CHECK(names == nullptr);
    CHECK(values == nullptr);
    ens_destroy(h);
}

// Emscripten without pthreads has no threads (spec section 11: one worker by default there).
#if !defined(__EMSCRIPTEN__) || defined(__EMSCRIPTEN_PTHREADS__)

TEST_CASE("ens_last_error is per calling thread") {
    ens_handle* h = ens_create();
    REQUIRE(ens_set_int(h, "main.thread.key", 1) == ENS_ERR_ARG);
    std::string other;
    std::thread t([&] {
        ens_set_int(h, "other.thread.key", 1);
        other = ens_last_error(h);
    });
    t.join();
    CHECK(other.find("other.thread.key") != std::string::npos);
    CHECK(std::strstr(ens_last_error(h), "main.thread.key") != nullptr);
    ens_destroy(h);
}

TEST_CASE("concurrent calls on one handle are serialized") {
    ens_handle* h = ens_create();
    auto work = [h](int64_t base) {
        for (int i = 0; i < 2000; ++i) {
            ens_set_int(h, "ensemble.size", base + (i % 7));
            int64_t v = 0;
            ens_get_int(h, "ensemble.size", &v);
            char* s = nullptr;
            if (ens_get_string(h, "log.level", &s) == ENS_OK) ens_free(s);
        }
    };
    std::thread a(work, 10), b(work, 100);
    a.join();
    b.join();
    int64_t v = 0;
    REQUIRE(ens_get_int(h, "ensemble.size", &v) == ENS_OK);
    CHECK(((v >= 10 && v < 17) || (v >= 100 && v < 107)));
    ens_destroy(h);
}

#endif
