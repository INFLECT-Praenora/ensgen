// M0 acceptance tests for configuration (spec sections 9 and 14), through the C API.
#include "doctest.h"
#include "ensgen.h"

#include "config.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

namespace {

// Every key of spec section 9 with its type and default, written out here from the spec independently of
// src/config.cpp, so the test checks the implementation against the spec rather than against itself.
enum class T { Int, Double, Bool, String };
struct Expected {
    const char* key;
    T type;
    double num;       // Int, Double, Bool (0/1)
    const char* str;  // String
};

const std::vector<Expected> kSpecKeys = {
    {"ensemble.size", T::Int, 20, nullptr},
    {"ensemble.max_failed_runs", T::Int, 100, nullptr},
    {"run.max_generations", T::Int, 10000, nullptr},
    {"run.resume_max_generations", T::Int, 10000, nullptr},  // = run.max_generations
    {"run.max_rhs_evals", T::Int, 0, nullptr},  // not in the spec (README)
    {"run.reduce", T::Bool, 0, nullptr},  // not in the spec (README)
    {"run.extra_generations", T::Int, 0, nullptr},  // not in the spec (README)
    {"population.size", T::Int, 50, nullptr},  // spec 100, lowered for R2 (README)
    {"init.mode", T::String, 0, "random"},
    {"init.reactions", T::Int, 6, nullptr},
    {"init.observed_from_data", T::Bool, 1, nullptr},
    {"fitness.threshold", T::Double, 1.0, nullptr},
    {"fitness.kill_threshold", T::Double, 5.0, nullptr},
    {"fitness.rel_sigma", T::Double, 0.1, nullptr},
    {"fitness.complexity_weight", T::Double, 0.01, nullptr},  // spec 0 (README)
    {"fitness.early_stop", T::Bool, 0, nullptr},  // not in the spec (README)
    {"fitness.horizon", T::Double, 0.0, nullptr},  // not in the spec (README)
    {"selection.survival_fraction", T::Double, 0.3, nullptr},
    {"selection.elites_per_niche", T::Int, 1, nullptr},
    {"speciation.distance_threshold", T::Double, 1.0, nullptr},  // spec 0.3, raised in M6 (README)
    {"speciation.stagnation_generations", T::Int, 50, nullptr},
    {"speciation.target_niches", T::Int, 10, nullptr},
    {"speciation.threshold_step", T::Double, 0.05, nullptr},
    {"mutate.structural.prob", T::Double, 0.3, nullptr},  // spec 0.1 (README)
    {"mutate.param.per_param_prob", T::Double, 0.1, nullptr},  // spec 0.3 (README)
    {"mutate.param.scale", T::Double, 0.1, nullptr},  // spec 0.2, lowered for R2 (README)
    {"mutate.curated_fraction", T::Double, 0.5, nullptr},
    {"mutate.new_hidden_species.prob", T::Double, 0.2, nullptr},
    {"mutate.require_connected", T::Bool, 1, nullptr},  // not in the spec (README)
    {"mutate.add_reaction.weight", T::Double, 1, nullptr},
    {"mutate.remove_reaction.weight", T::Double, 2, nullptr},  // spec 1 (README)
    {"mutate.change_ratelaw.weight", T::Double, 1, nullptr},
    {"mutate.add_regulator.weight", T::Double, 1, nullptr},
    {"mutate.remove_regulator.weight", T::Double, 1, nullptr},
    {"mutate.add_transport.weight", T::Double, 0.5, nullptr},
    {"mutate.rebind.weight", T::Double, 1, nullptr},  // not in the spec (README)
    {"mutate.new_param.span", T::Double, 1, nullptr},  // not in the spec (README)
    {"network.max_reactions", T::Int, 30, nullptr},
    {"network.max_hidden_species", T::Int, 5, nullptr},
    {"data.t_start", T::Double, 0, nullptr},
    {"data.t_end", T::Double, 0, nullptr},
    {"data.n_points", T::Int, 0, nullptr},
    {"integrator.rtol", T::Double, 1e-4, nullptr},
    {"integrator.atol", T::Double, 1e-7, nullptr},
    {"integrator.max_steps", T::Int, 5000, nullptr},
    {"integrator.max_rhs_evals", T::Int, 50000, nullptr},  // not in the spec (README)
    {"rng.seed", T::Int, 1, nullptr},
    {"threads", T::Int, 0, nullptr},
    {"log.level", T::String, 0, "warn"},
    {"log.file", T::String, 0, ""},
};

// A valid non-default value for each key, used to check set-then-get.
double other_num(const Expected& e) {
    switch (e.type) {
        case T::Int: return e.num + 3;
        case T::Double: return e.num == 0 ? 0.25 : e.num * 0.5;
        case T::Bool: return e.num ? 0 : 1;
        default: return 0;
    }
}
const char* other_str(const Expected& e) {
    std::string k = e.key;
    if (k == "init.mode") return "seed";
    if (k == "log.level") return "debug";
    return "ensgen.log";
}

struct Handle {
    ens_handle* h = ens_create();
    ~Handle() { ens_destroy(h); }
    operator ens_handle*() const { return h; }
};

std::string get_str(ens_handle* h, const char* key) {
    char* s = nullptr;
    REQUIRE(ens_get_string(h, key, &s) == ENS_OK);
    std::string r = s;
    ens_free(s);
    return r;
}

std::string write_file(const char* name, const std::string& text) {
    std::string path = std::string(ENSGEN_TEST_TMPDIR) + "/" + name;
    std::ofstream f(path, std::ios::binary);
    f << text;
    return path;
}

bool error_mentions(ens_handle* h, const char* what) { return std::strstr(ens_last_error(h), what) != nullptr; }

}  // namespace

TEST_CASE("every key of section 9 has its type and default") {
    Handle h;
    for (const auto& e : kSpecKeys) {
        CAPTURE(e.key);
        switch (e.type) {
            case T::Int: {
                int64_t v = -999;
                REQUIRE(ens_get_int(h, e.key, &v) == ENS_OK);
                CHECK(v == static_cast<int64_t>(e.num));
                break;
            }
            case T::Double: {
                double v = -999;
                REQUIRE(ens_get_double(h, e.key, &v) == ENS_OK);
                CHECK(v == e.num);
                break;
            }
            case T::Bool: {
                int v = -999;
                REQUIRE(ens_get_bool(h, e.key, &v) == ENS_OK);
                CHECK(v == static_cast<int>(e.num));
                break;
            }
            case T::String: CHECK(get_str(h, e.key) == e.str); break;
        }
    }
}

TEST_CASE("every key can be set and read back with its type") {
    Handle h;
    for (const auto& e : kSpecKeys) {
        CAPTURE(e.key);
        double n = other_num(e);
        switch (e.type) {
            case T::Int: {
                REQUIRE(ens_set_int(h, e.key, static_cast<int64_t>(n)) == ENS_OK);
                int64_t v = 0;
                REQUIRE(ens_get_int(h, e.key, &v) == ENS_OK);
                CHECK(v == static_cast<int64_t>(n));
                break;
            }
            case T::Double: {
                REQUIRE(ens_set_double(h, e.key, n) == ENS_OK);
                double v = 0;
                REQUIRE(ens_get_double(h, e.key, &v) == ENS_OK);
                CHECK(v == n);
                break;
            }
            case T::Bool: {
                REQUIRE(ens_set_bool(h, e.key, static_cast<int>(n)) == ENS_OK);
                int v = -1;
                REQUIRE(ens_get_bool(h, e.key, &v) == ENS_OK);
                CHECK(v == static_cast<int>(n));
                break;
            }
            case T::String: {
                REQUIRE(ens_set_string(h, e.key, other_str(e)) == ENS_OK);
                CHECK(get_str(h, e.key) == other_str(e));
                break;
            }
        }
    }
}

TEST_CASE("run.resume_max_generations follows run.max_generations until set") {
    Handle h;
    int64_t v = 0;
    REQUIRE(ens_set_int(h, "run.max_generations", 500) == ENS_OK);
    REQUIRE(ens_get_int(h, "run.resume_max_generations", &v) == ENS_OK);
    CHECK(v == 500);
    REQUIRE(ens_set_int(h, "run.resume_max_generations", 50) == ENS_OK);
    REQUIRE(ens_set_int(h, "run.max_generations", 700) == ENS_OK);
    REQUIRE(ens_get_int(h, "run.resume_max_generations", &v) == ENS_OK);
    CHECK(v == 50);
}

TEST_CASE("unknown key returns ENS_ERR_ARG naming the key") {
    Handle h;
    int64_t i;
    double d;
    int b;
    char* s = nullptr;
    CHECK(ens_set_int(h, "ensemble.sise", 3) == ENS_ERR_ARG);
    CHECK(error_mentions(h, "ensemble.sise"));
    CHECK(ens_set_double(h, "no.such.key", 1.0) == ENS_ERR_ARG);
    CHECK(error_mentions(h, "no.such.key"));
    CHECK(ens_set_bool(h, "lm.enabled", 1) == ENS_ERR_ARG);  // removed 2026-12-03 (no Levenberg-Marquardt)
    CHECK(error_mentions(h, "lm.enabled"));
    CHECK(ens_set_string(h, "log.lvl", "info") == ENS_ERR_ARG);
    CHECK(error_mentions(h, "log.lvl"));
    CHECK(ens_get_int(h, "nope.i", &i) == ENS_ERR_ARG);
    CHECK(error_mentions(h, "nope.i"));
    CHECK(ens_get_double(h, "nope.d", &d) == ENS_ERR_ARG);
    CHECK(ens_get_bool(h, "nope.b", &b) == ENS_ERR_ARG);
    CHECK(ens_get_string(h, "nope.s", &s) == ENS_ERR_ARG);
    CHECK(s == nullptr);
}

TEST_CASE("wrong type returns ENS_ERR_ARG naming the key") {
    Handle h;
    for (const auto& e : kSpecKeys) {
        CAPTURE(e.key);
        int64_t i;
        double d;
        int b;
        char* s = nullptr;
        if (e.type != T::Int) {
            CHECK(ens_set_int(h, e.key, 1) == ENS_ERR_ARG);
            CHECK(error_mentions(h, e.key));
            CHECK(ens_get_int(h, e.key, &i) == ENS_ERR_ARG);
        }
        if (e.type != T::Double) {
            CHECK(ens_set_double(h, e.key, 1.0) == ENS_ERR_ARG);
            CHECK(error_mentions(h, e.key));
            CHECK(ens_get_double(h, e.key, &d) == ENS_ERR_ARG);
        }
        if (e.type != T::Bool) {
            CHECK(ens_set_bool(h, e.key, 1) == ENS_ERR_ARG);
            CHECK(error_mentions(h, e.key));
            CHECK(ens_get_bool(h, e.key, &b) == ENS_ERR_ARG);
        }
        if (e.type != T::String) {
            CHECK(ens_set_string(h, e.key, "1") == ENS_ERR_ARG);
            CHECK(error_mentions(h, e.key));
            CHECK(ens_get_string(h, e.key, &s) == ENS_ERR_ARG);
        }
    }
}

TEST_CASE("out-of-range value returns ENS_ERR_ARG naming the key, and keeps the old value") {
    Handle h;
    struct BadInt { const char* key; int64_t v; };
    for (auto c : {BadInt{"ensemble.size", 0}, BadInt{"ensemble.max_failed_runs", -1},
                   BadInt{"population.size", 1}, BadInt{"init.reactions", 0}, BadInt{"threads", -1},
                   BadInt{"network.max_reactions", 0}, BadInt{"integrator.max_steps", 0},
                   BadInt{"data.n_points", -5}, BadInt{"run.max_generations", 0}}) {
        CAPTURE(c.key);
        int64_t before = 0, after = 0;
        REQUIRE(ens_get_int(h, c.key, &before) == ENS_OK);
        CHECK(ens_set_int(h, c.key, c.v) == ENS_ERR_ARG);
        CHECK(error_mentions(h, c.key));
        CHECK(error_mentions(h, "out of range"));
        REQUIRE(ens_get_int(h, c.key, &after) == ENS_OK);
        CHECK(after == before);
    }
    struct BadDouble { const char* key; double v; };
    const double inf = std::numeric_limits<double>::infinity();
    for (auto c : {BadDouble{"mutate.structural.prob", 1.5}, BadDouble{"mutate.curated_fraction", -0.1},
                   BadDouble{"fitness.threshold", 0.0}, BadDouble{"integrator.rtol", -1e-6},
                   BadDouble{"selection.survival_fraction", 0.0}, BadDouble{"mutate.add_reaction.weight", -1},
                   BadDouble{"fitness.rel_sigma", inf},
                   BadDouble{"data.t_start", std::numeric_limits<double>::quiet_NaN()}}) {
        CAPTURE(c.key);
        CHECK(ens_set_double(h, c.key, c.v) == ENS_ERR_ARG);
        CHECK(error_mentions(h, c.key));
    }
    CHECK(ens_set_string(h, "init.mode", "randomly") == ENS_ERR_ARG);
    CHECK(error_mentions(h, "init.mode"));
    CHECK(ens_set_string(h, "log.level", "verbose") == ENS_ERR_ARG);
    CHECK(error_mentions(h, "log.level"));
    CHECK(get_str(h, "log.level") == "warn");
}

TEST_CASE("NULL arguments are rejected") {
    Handle h;
    int64_t v;
    CHECK(ens_set_int(nullptr, "ensemble.size", 3) == ENS_ERR_ARG);
    CHECK(std::strstr(ens_last_error(nullptr), "NULL") != nullptr);
    CHECK(ens_set_int(h, nullptr, 3) == ENS_ERR_ARG);
    CHECK(ens_get_int(h, "ensemble.size", nullptr) == ENS_ERR_ARG);
    CHECK(ens_get_int(nullptr, "ensemble.size", &v) == ENS_ERR_ARG);
    CHECK(ens_set_string(h, "log.file", nullptr) == ENS_ERR_ARG);
    CHECK(ens_load_config(h, nullptr) == ENS_ERR_ARG);
    ens_destroy(nullptr);  // allowed
}

TEST_CASE("debug.push_at_generation is an int list set as text") {
    Handle h;
    CHECK(get_str(h, "debug.push_at_generation").empty());
    REQUIRE(ens_set_string(h, "debug.push_at_generation", "10, 20,30") == ENS_OK);
    CHECK(get_str(h, "debug.push_at_generation") == "10,20,30");
    CHECK(ens_set_string(h, "debug.push_at_generation", "10,x") == ENS_ERR_ARG);
    CHECK(ens_set_string(h, "debug.push_at_generation", "10,-1") == ENS_ERR_ARG);
    CHECK(get_str(h, "debug.push_at_generation") == "10,20,30");
}

TEST_CASE("config file: comments, blank lines, all value types") {
    Handle h;
    std::string path = write_file("good.cfg",
                                  "# EnsGen test configuration\n"
                                  "\n"
                                  "ensemble.size = 8\n"
                                  "   \t\n"
                                  "fitness.threshold=0.5   # trailing comment\n"
                                  "  init.observed_from_data = false\n"
                                  "init.mode = seed\n"
                                  "log.file = \"run#1.log\"   # quoted, so '#' is kept\n"
                                  "integrator.atol = 1e-12\r\n"
                                  "debug.push_at_generation = 5,15\n");
    REQUIRE(ens_load_config(h, path.c_str()) == ENS_OK);
    int64_t n = 0;
    double d = 0;
    int b = 0;
    CHECK((ens_get_int(h, "ensemble.size", &n) == ENS_OK && n == 8));
    CHECK((ens_get_double(h, "fitness.threshold", &d) == ENS_OK && d == 0.5));
    CHECK((ens_get_bool(h, "init.observed_from_data", &b) == ENS_OK && b == 0));
    CHECK(get_str(h, "init.mode") == "seed");
    CHECK(get_str(h, "log.file") == "run#1.log");
    CHECK((ens_get_double(h, "integrator.atol", &d) == ENS_OK && d == 1e-12));
    CHECK(get_str(h, "debug.push_at_generation") == "5,15");
}

TEST_CASE("config file: a malformed line gives an error naming the line, and changes nothing") {
    struct Case { const char* text; int line; int code; const char* mentions; };
    const Case cases[] = {
        {"ensemble.size = 8\n# ok\nthis line has no equals sign\n", 3, ENS_ERR_PARSE, "key = value"},
        {"\n\n\n = 4\n", 4, ENS_ERR_PARSE, "missing key"},
        {"ensemble.size =\n", 1, ENS_ERR_PARSE, "missing value"},
        {"ensemble.size = 8\nensemble.sise = 9\n", 2, ENS_ERR_ARG, "ensemble.sise"},
        {"ensemble.size = 8\n\nensemble.size = 2.5\n", 3, ENS_ERR_ARG, "ensemble.size"},
        {"init.observed_from_data = yes\n", 1, ENS_ERR_ARG, "init.observed_from_data"},
        {"mutate.structural.prob = 2\n", 1, ENS_ERR_ARG, "out of range"},
        {"log.file = \"unterminated\n", 1, ENS_ERR_PARSE, "closing quote"},
        {"fitness.rel_sigma = inf\n", 1, ENS_ERR_ARG, "fitness.rel_sigma"},
    };
    int i = 0;
    for (const auto& c : cases) {
        CAPTURE(c.text);
        Handle h;
        std::string name = "bad" + std::to_string(i++) + ".cfg";
        std::string path = write_file(name.c_str(), c.text);
        CHECK(ens_load_config(h, path.c_str()) == c.code);
        std::string where = name + ":" + std::to_string(c.line) + ":";
        CHECK(error_mentions(h, where.c_str()));
        CHECK(error_mentions(h, c.mentions));
        int64_t n = 0;
        REQUIRE(ens_get_int(h, "ensemble.size", &n) == ENS_OK);
        CHECK(n == 20);  // all or nothing: the valid line before the error was not applied
    }
}

TEST_CASE("config file: keys that conflict are rejected after loading") {
    Handle h;
    std::string path = write_file("conflict.cfg", "fitness.kill_threshold = 0.5\n");
    CHECK(ens_load_config(h, path.c_str()) == ENS_ERR_ARG);
    CHECK(error_mentions(h, "fitness.kill_threshold"));
    // The same key set one at a time is allowed: the check runs when a run starts.
    CHECK(ens_set_double(h, "fitness.kill_threshold", 0.5) == ENS_OK);
}

TEST_CASE("config file: missing file returns ENS_ERR_IO") {
    Handle h;
    CHECK(ens_load_config(h, "this/file/does/not/exist.cfg") == ENS_ERR_IO);
    CHECK(error_mentions(h, "exist.cfg"));
}

// M10: docs/api.md's key table lists exactly the library's keys, each once (the test-only debug.push_at_generation is described
// below the table instead).
TEST_CASE("every configuration key is documented in docs/api.md") {
    std::ifstream f(std::string(ENSGEN_DOCS_DIR) + "/api.md", std::ios::binary);
    REQUIRE(f.good());
    std::vector<std::string> documented;
    std::string line;
    while (std::getline(f, line)) {
        // Rows of the key table: "| `key` | int|double|bool|string | ...".
        if (line.rfind("| `", 0) != 0) continue;
        const size_t end = line.find('`', 3);
        if (end == std::string::npos) continue;
        const std::string rest = line.substr(end + 1);
        bool typed = false;
        for (const char* t : {" | int |", " | double |", " | bool |", " | string |"})
            typed = typed || rest.rfind(t, 0) == 0;
        if (typed) documented.push_back(line.substr(3, end - 3));
    }
    for (const auto& k : ensgen::key_table()) {
        const std::string name = k.name;
        if (name == "debug.push_at_generation") continue;
        INFO("key: " << name);
        CHECK(std::count(documented.begin(), documented.end(), name) == 1);
    }
    for (const auto& name : documented) {
        INFO("documented key: " << name);
        CHECK(ensgen::find_key(name) != nullptr);
    }
}
