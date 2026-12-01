// M2 acceptance tests for the process-library parser (spec sections 5 and 14). EnsGen has no built-in
// library (PI decision, 2026-11-23), so the "built-in library" test runs on the templates plbuild writes,
// and the "test_curated.ant" test on plbuild's real library from BIOMD0000000427.
#include "doctest.h"
#include "ensgen.h"
#include "library.hpp"

#include <cmath>
#include <cstring>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

std::string data(const char* name) { return std::string(ENSGEN_TEST_DATADIR) + "/" + name; }

ProcessLibrary load(const char* name) {
    ProcessLibrary lib;
    Status s = lib.load_file(data(name));
    INFO(s.message);
    REQUIRE(s.ok());
    return lib;
}

const ProcessEntry& get(const ProcessLibrary& lib, const char* id) {
    const ProcessEntry* e = lib.find(id);
    INFO(id);
    REQUIRE(e != nullptr);
    return *e;
}

std::vector<std::string> species_names(const ProcessEntry& e) {
    std::vector<std::string> out;
    for (const auto& s : e.species) out.push_back(s.name);
    return out;
}

std::vector<std::string> param_names(const ProcessEntry& e) {
    std::vector<std::string> out;
    for (const auto& p : e.params) out.push_back(p.name);
    return out;
}

double eval(const ProcessEntry& e, const std::vector<double>& conc) {
    std::vector<double> par, stack(e.rate.program().max_stack + 1);
    for (const auto& p : e.params) par.push_back(p.value);
    return e.rate.program().eval(conc.data(), par.data(), stack.data());
}

void check_template_bounds(const ProcessEntry& e) {
    for (const auto& p : e.params) {
        CAPTURE(e.id);
        CAPTURE(p.name);
        CHECK(p.value == 1.0);
        CHECK(p.value_given);
        if (p.name == "h") {
            CHECK(p.lower == 1.0);
            CHECK(p.upper == 4.0);
        } else {
            CHECK(p.lower == 1e-6);
            CHECK(p.upper == 1e7);
        }
    }
}

}  // namespace

TEST_CASE("plbuild's full pool: 16 templates and 22 curated processes from BIOMD0000000427") {
    ProcessLibrary lib = load("bianconi2012_pool.ant");
    CHECK(lib.entries().size() == 38);
    CHECK(lib.count(ProcessKind::Anonymous) == 13);
    CHECK(lib.count(ProcessKind::Modifier) == 3);
    CHECK(lib.count(ProcessKind::Curated) == 22);
}

TEST_CASE("templates: every entry, role and bound") {
    ProcessLibrary lib = load("bianconi2012_pool.ant");
    struct Want {
        const char* id;
        std::vector<std::string> species;
        std::vector<std::pair<int, double>> consumed, produced;
        std::vector<int> influencing;
        std::vector<std::string> params;
    };
    const std::vector<Want> want = {
        {"A_SYN", {"X"}, {}, {{0, 1}}, {}, {"k0"}},
        {"A_DEG", {"X"}, {{0, 1}}, {}, {}, {"kd"}},
        {"A_CONV", {"X", "Y"}, {{0, 1}}, {{1, 1}}, {}, {"k"}},
        {"A_REVCONV", {"X", "Y"}, {{0, 1}}, {{1, 1}}, {}, {"k1", "k2"}},
        {"A_MM", {"S", "P"}, {{0, 1}}, {{1, 1}}, {}, {"Vm", "Km"}},
        {"A_MMREV", {"S", "P"}, {{0, 1}}, {{1, 1}}, {}, {"Vm", "Keq", "Km", "Kmp"}},
        {"A_PROLIF", {"X"}, {{0, 1}}, {{0, 2}}, {}, {"k"}},
        {"A_LOGIST", {"X"}, {{0, 1}}, {{0, 2}}, {}, {"k", "Xmax"}},
        {"A_KILL", {"X", "Y"}, {{0, 1}}, {}, {1}, {"k"}},
        {"A_TRANS", {"X_a", "X_b"}, {{0, 1}}, {{1, 1}}, {}, {"k"}},
        {"A_EXCH", {"X_a", "X_b"}, {{0, 1}}, {{1, 1}}, {}, {"k"}},
        {"A_DIM", {"X", "Y"}, {{0, 2}}, {{1, 1}}, {}, {"k"}},
        {"A_BIND", {"X", "Y", "Z"}, {{0, 1}, {1, 1}}, {{2, 1}}, {}, {"k"}},
        {"M_LIN", {"A"}, {}, {}, {0}, {}},
        {"M_ACT", {"A"}, {}, {}, {0}, {"h", "K"}},
        {"M_INH", {"I"}, {}, {}, {0}, {"K", "h"}},
    };
    auto pairs = [](const std::vector<SlotStoich>& v) {
        std::vector<std::pair<int, double>> out;
        for (const auto& x : v) out.push_back({x.slot, x.coeff});
        return out;
    };
    for (const auto& w : want) {
        CAPTURE(w.id);
        const ProcessEntry& e = get(lib, w.id);
        CHECK(e.kind == (w.id[0] == 'M' ? ProcessKind::Modifier : ProcessKind::Anonymous));
        CHECK(species_names(e) == w.species);
        CHECK(pairs(e.consumed) == w.consumed);
        CHECK(pairs(e.produced) == w.produced);
        CHECK(e.influencing == w.influencing);
        CHECK(param_names(e) == w.params);
        check_template_bounds(e);
        for (const auto& s : e.species) CHECK(s.compartment.empty());
    }
    CHECK(get(lib, "M_LIN").multiplier == MultiplierType::Linear);
    CHECK(get(lib, "M_ACT").multiplier == MultiplierType::Activation);
    CHECK(get(lib, "M_INH").multiplier == MultiplierType::Inhibition);
    CHECK(get(lib, "A_MMREV").rate.to_string() == "Vm*(S - P/Keq)/(Km*(1 + S/Km + P/Kmp))");
}

TEST_CASE("curated processes keep provenance, compartments, influencing species and values") {
    ProcessLibrary lib = load("bianconi2012_pool.ant");
    const ProcessEntry& e = get(lib, "P_06813dc8d2");  // SOS activation by IGF1R
    CHECK(e.kind == ProcessKind::Curated);
    CHECK(e.source == "BIOMD0000000427:SOS_activationBy_IGF");
    CHECK(species_names(e) == std::vector<std::string>{"D_SOS_cell", "A_SOS_cell", "IGFR_active_cell"});
    for (const auto& s : e.species) CHECK(s.compartment == "cell");
    CHECK(e.influencing == std::vector<int>{2});
    CHECK(param_names(e) == std::vector<std::string>{"k_A_SOS_I", "n_A_SOS_I", "KM_A_SOS_I"});
    CHECK(e.params[0].value == 500);
    CHECK(e.params[0].lower == 5);
    CHECK(e.params[0].upper == 50000);
    CHECK(e.params[1].lower == 1);
    CHECK(e.params[1].upper == 4);
    // rate = IGFR*k*D_SOS^n/(KM^n + D_SOS^n), evaluated with the file's values
    double dsos = 12000, asos = 7, igfr = 800;
    CHECK(eval(e, {dsos, asos, igfr}) == doctest::Approx(igfr * 500 * dsos / (100000 + dsos)));

    for (const auto& p : lib.entries()) {
        if (p.kind != ProcessKind::Curated) continue;
        CAPTURE(p.id);
        CHECK(p.source.rfind("BIOMD0000000427:", 0) == 0);
        for (const auto& s : p.species) CHECK(s.compartment == "cell");
        for (const auto& q : p.params) {
            CHECK(q.value_given);
            CHECK(q.lower <= q.value);
            CHECK(q.value <= q.upper);
        }
    }
}

TEST_CASE("plbuild's drawn library for EnsGen: 12 templates and 13 curated processes") {
    ProcessLibrary lib = load("bianconi2012_curated.ant");
    CHECK(lib.entries().size() == 25);
    CHECK(lib.count(ProcessKind::Curated) == 13);
    CHECK(lib.count(ProcessKind::Anonymous) + lib.count(ProcessKind::Modifier) == 12);
}

TEST_CASE("spec syntax: identities, '->', several statements per line, comments, default bounds") {
    ProcessLibrary lib = load("spec_examples.ant");
    CHECK(lib.entries().size() == 7);

    const ProcessEntry& p42 = get(lib, "P0042");
    CHECK(p42.source == "BIOMD0000000xxx:R5");
    CHECK(p42.species[0].compartment == "blood");
    CHECK(p42.species[1].compartment == "tissue");
    CHECK(p42.species[0].identity == "http://identifiers.org/uniprot/P05231");
    CHECK(p42.species[1].identity.empty());
    CHECK_FALSE(p42.reversible);

    const ProcessEntry& p43 = get(lib, "P0043");
    CHECK(p43.reversible);
    CHECK(p43.produced.empty());
    CHECK(param_names(p43) == std::vector<std::string>{"kf", "kr"});
    // Curated without @bounds: value / 100 to value * 100.
    CHECK(p43.params[0].lower == doctest::Approx(0.05 / 100));
    CHECK(p43.params[0].upper == doctest::Approx(0.05 * 100));
    CHECK(p43.params[1].lower == doctest::Approx(2e-3 / 100));

    const ProcessEntry& exch = get(lib, "A_EXCH");
    CHECK(exch.reversible);
    CHECK_FALSE(exch.params[0].value_given);  // starts log-uniform within its bounds
    CHECK(exch.params[0].value == doctest::Approx(1.0));

    CHECK(get(lib, "M_ACT").multiplier == MultiplierType::Activation);
    CHECK(get(lib, "M_INH").multiplier == MultiplierType::Inhibition);
}

TEST_CASE("malformed entries and unsupported statements are rejected with file and line") {
    const std::string ok_head = "// @process P1\n// @kind curated\nX in c\nY in c\n";  // lines 1-4
    struct Bad {
        std::string text;
        int line;
        const char* message;
    };
    const std::vector<Bad> bad = {
        // unsupported statements
        {ok_head + "J: X => Y; k*X\nk = 1\nat (X > 1): k = 2\n", 7, "unsupported statement"},
        {ok_head + "J: X => Y; k*X\nk = 1\nfunction f(x)\n", 7, "unsupported statement"},
        {ok_head + "J: X => Y; k*X\nk = 1\nX' = 1\n", 7, "unsupported statement"},
        {ok_head + "J: X => Y; k*X\nk = 1\nunit time = second\n", 7, "unsupported statement"},
        {ok_head + "J: X => Y; k*X\nk = 1\nspecies Z in c\n", 7, "unsupported statement"},
        {ok_head + "J: X => Y; k*X\nk := 1\n", 6, "unsupported statement"},
        {ok_head + "J: X => Y; k*X\nk = 8000/c\n", 6, "must be a number"},
        {ok_head + "J: X => Y; k*X\nk = 1\n// @weight 3\n", 7, "unknown directive '@weight'"},
        {"X in c\n// @process P1\n", 1, "before the first"},
        {"// @bounds k 1 2\n", 1, "before the first"},
        {"// just a comment\n", 1, "no '// @process' entries"},
        // malformed entries
        {"// @process P1\nX in c\nJ: X => ; k*X\nk = 1\n", 1, "no '// @kind' line"},
        {"// @process P1\n// @kind curated\n", 1, "has no reaction"},
        {ok_head + "J: X => Y; k*X\nJ2: Y => X; k*Y\nk = 1\n", 6, "second reaction"},
        {"// @process P1\n// @kind enzyme\n", 2, "unknown kind 'enzyme'"},
        {"// @process P1\n// @kind curated\n// @kind curated\n", 3, "two @kind lines"},
        {"// @process P 1\n", 1, "expected '// @process <id>'"},
        {ok_head + "J: X => Y; k*X\nk = 1\n// @process P1\n// @kind curated\n", 7, "duplicate process id 'P1'"},
        {ok_head + "J: X Y; k*X\nk = 1\n", 5, "no '=>' or '->'"},
        {ok_head + "J: X => Y\nk = 1\n", 5, "no rate law"},
        {ok_head + "J: X => Y; \nk = 1\n", 5, "empty rate law"},
        {ok_head + "J: X => Y; k*X +\nk = 1\n", 5, "column 17: unexpected end"},
        {ok_head + "J: X => Y; k*(X\nk = 1\n", 5, "missing ')'"},
        {ok_head + "J: X => 0.0 Y; k*X\nk = 1\n", 5, "bad stoichiometry"},
        {ok_head + "J: => ; k\nk = 1\n", 5, "consumes and produces nothing"},
        {ok_head + "J: X => Y; k*X\nk = 1\nk = 2\n", 7, "assigned twice"},
        {ok_head + "J: X => Y; k*X\nk = 1\nq = 2\n", 7, "not used in the rate law"},
        {ok_head + "J: X => Y; k*X\nk = 1\n// @bounds q 1 2\n", 7, "not a parameter"},
        {ok_head + "J: X => Y; k*X\nk = 1\n// @bounds k 2 1\n", 7, "0 < lower <= upper"},
        {ok_head + "J: X => Y; k*X\nk = 1\n// @bounds k 0 1\n", 7, "0 < lower <= upper"},
        {ok_head + "J: X => Y; k*X\nk = 5\n// @bounds k 0.1 1\n", 6, "outside its bounds"},
        {ok_head + "J: X => Y; k*X\nk = 0\n", 6, "needs a '// @bounds' line"},
        {ok_head + "J: X => Y; k*X\n// @bounds k 0.1 1\n", 1, "has no value"},
        {ok_head + "J: X => Y; k*X*E\nk = 1\n", 5, "'E' in the rate law has no value"},
        {"// @process P1\n// @kind curated\nX in c\nJ: X => Y; k*X\nk = 1\n", 4, "'Y' is not placed"},
        {ok_head + "Z in c\nJ: X => Y; k*X\nk = 1\n", 5, "placed in a compartment but not used"},
        {ok_head + "X in d\nJ: X => Y; k*X\nk = 1\n", 5, "placed twice"},
        {ok_head + "Q identity \"http://x\"\nJ: X => Y; k*X\nk = 1\n", 5, "not a species of the reaction"},
        {ok_head + "J: X => Y; k*X\nk = 1\nX = 5\n", 7, "species initial values"},
        // anonymous and modifier entries
        {"// @process A1\n// @kind anonymous\nJ: X => Y; k*X\nk = 1\n", 1, "no '// @bounds' line (required in anonymous"},
        {"// @process A1\n// @kind anonymous\nX in c\nJ: X => Y; k*X\n// @bounds k 1 2\n", 3, "only allowed in curated"},
        {"// @process M1\n// @kind modifier\nJ: X => ; A\n", 3, "no reactants or products"},
        {"// @process M1\n// @kind modifier\nJ: => ; A*B\n", 3, "exactly one species, not 2"},
        {"// @process M1\n// @kind modifier\nJ: => ; K\n// @bounds K 1 2\n", 3, "exactly one species, not 0"},
        {"// @process M1\n// @kind modifier\nJ: => ; A*0 + K\nK = 1\n// @bounds K 1 2\n", 1, "neither an activation"},
    };
    for (const auto& b : bad) {
        CAPTURE(b.text);
        ProcessLibrary lib;
        Status s = lib.load_text(b.text, "lib.ant");
        CHECK(s.code == ENS_ERR_PARSE);
        std::string where = "lib.ant:" + std::to_string(b.line) + ": ";
        CAPTURE(s.message);
        CHECK(s.message.rfind(where, 0) == 0);
        CHECK(s.message.find(b.message) != std::string::npos);
        CHECK(lib.entries().empty());
    }
}

TEST_CASE("a file with an error adds nothing, and ids must be unique across loads") {
    ProcessLibrary lib = load("spec_examples.ant");
    Status s = lib.load_text("// @process Z1\n// @kind anonymous\nJ: X => ; k*X\n// @bounds k 1 2\n"
                             "// @process Z2\n// @kind anonymous\nJ: X => ; k*X\n// @bounds k 2 1\n",
                             "<string>");
    CHECK(s.code == ENS_ERR_PARSE);
    CHECK(s.message.rfind("<string>:8: ", 0) == 0);
    CHECK(lib.entries().size() == 7);
    CHECK(lib.find("Z1") == nullptr);

    s = lib.load_text("// @process P0042\n// @kind anonymous\nJ: X => ; k*X\n// @bounds k 1 2\n", "<string>");
    CHECK(s.code == ENS_ERR_PARSE);
    CHECK(s.message.find("duplicate process id 'P0042'") != std::string::npos);
    CHECK(lib.load_file(data("no_such_library.ant")).code == ENS_ERR_IO);
}

TEST_CASE("C API: compartments and process libraries") {
    ens_handle* h = ens_create();
    CHECK(ens_add_compartment(h, "cell", 1.0) == ENS_OK);
    CHECK(ens_add_compartment(h, "cell", 2.0) == ENS_ERR_ARG);
    CHECK(ens_add_compartment(h, "blood", 0.0) == ENS_ERR_ARG);
    CHECK(ens_add_compartment(h, "blood", -1.0) == ENS_ERR_ARG);
    CHECK(ens_add_compartment(h, "2blood", 1.0) == ENS_ERR_ARG);
    CHECK(ens_add_compartment(h, nullptr, 1.0) == ENS_ERR_ARG);

    CHECK(ens_load_process_library(h, data("bianconi2012_curated.ant").c_str()) == ENS_OK);
    CHECK(ens_load_process_library(h, data("missing.ant").c_str()) == ENS_ERR_IO);
    CHECK(ens_load_process_library_string(h, "// @process Q\n// @kind curated\nJ: X => ; k*X\nk = 1\n") ==
          ENS_ERR_PARSE);
    CHECK(std::strstr(ens_last_error(h), "<string>:3: species 'X' is not placed") != nullptr);
    CHECK(ens_load_process_library_string(h, "// @process Q\n// @kind anonymous\nJ: X => ; k*X\n// @bounds k 1 2\n") ==
          ENS_OK);
    CHECK(ens_load_process_library_string(h, nullptr) == ENS_ERR_ARG);
    ens_stop(h);
    CHECK(ens_load_process_library_string(h, "// @process R\n// @kind anonymous\nJ: X => ; k*X\n// @bounds k 1 2\n") ==
          ENS_ERR_STATE);
    ens_destroy(h);
}
