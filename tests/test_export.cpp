// M3 acceptance tests for Antimony export and reading an export back (spec sections 12 and 14).
#include "doctest.h"
#include "ensgen.h"
#include "engine.hpp"
#include "export.hpp"

#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

std::string read(const std::string& name) {
    std::ifstream f(std::string(ENSGEN_TEST_DATADIR) + "/models/" + name, std::ios::binary);
    REQUIRE(f.good());
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

Model load(const std::string& text, const std::string& src = "<test>") {
    Model m;
    Status s = import_antimony(text, src, m);
    INFO(s.message);
    REQUIRE(s.ok());
    return m;
}

std::vector<double> simulate(const Model& m, double t_end) {
    std::vector<double> t, y0, out;
    for (int k = 0; k <= 20; ++k) t.push_back(t_end * k / 20);
    for (const auto& s : m.species) y0.push_back(s.initial);
    SimOptions o;
    o.rtol = 1e-8;
    o.atol = 1e-12;
    o.max_steps = 100000;
    Integrator integ;
    REQUIRE(integ.simulate(m, y0, 0, t, out, o).ok());
    return out;
}

const char* kModels[] = {"r1_chain.ant", "r3_two_compartments.ant", "r5_regulated.ant", "mixed_templates.ant",
                         "bianconi2012.ant"};

}  // namespace

TEST_CASE("export -> parse -> export gives identical text, and the same model") {
    for (const char* name : kModels) {
        CAPTURE(name);
        Model m1 = load(read(name), name);
        std::string text1 = export_antimony(m1);
        Model m2 = load(text1, "export of " + std::string(name));
        std::string text2 = export_antimony(m2);
        CHECK(text1 == text2);
        CHECK(signature(m1) == signature(m2));
        CHECK(m1.param_values == m2.param_values);
        CHECK(simulate(m1, 50) == simulate(m2, 50));
    }
}

TEST_CASE("the export contains the parts of section 12") {
    Model m = load(read("r3_two_compartments.ant"));
    m.species[0].identity = "http://identifiers.org/chebi/CHEBI:1234";
    m.reactions[0].source = "BIOMD0000000999:R1";
    ExportInfo info;
    info.library_hash = "abc123";
    info.seed = "7";
    info.slot = "3";
    info.attempt = "1";
    info.data_version = "2";
    info.fitness = "0.42";
    info.start_time = "5";
    std::string t = export_antimony(m, info);
    CHECK(t.find("// process library abc123; rng.seed 7; slot 3; attempt 1; data version 2; fitness 0.42; "
                 "simulate from t = 5\n") != std::string::npos);
    CHECK(t.find("compartment blood = 5\n") != std::string::npos);
    CHECK(t.find("species Drug_blood in blood = 20") != std::string::npos);
    CHECK(t.find("Drug_blood identity \"http://identifiers.org/chebi/CHEBI:1234\"\n") != std::string::npos);
    CHECK(t.find("// @source BIOMD0000000999:R1\n") != std::string::npos);
    // Volume factor where the volume isn't 1; multipliers written inline.
    CHECK(t.find("J1: Drug_blood => Drug_tissue; blood*(J1_k*Drug_blood)\n") != std::string::npos);
    CHECK(t.find("J4: => Cyt_tissue; tissue*(J4_k0)*(Drug_tissue^J4_m1_h/(J4_m1_K^J4_m1_h + Drug_tissue^J4_m1_h))") !=
          std::string::npos);
    CHECK(t.find("J4_m1_h = 2  // @bounds 1 4\n") != std::string::npos);
    // Identity and provenance survive a round trip.
    Model back = load(t);
    CHECK(back.species[0].identity == "http://identifiers.org/chebi/CHEBI:1234");
    CHECK(back.reactions[0].source == "BIOMD0000000999:R1");
}

TEST_CASE("no volume factor in a compartment of volume 1") {
    Model m = load(read("r1_chain.ant"));
    std::string t = export_antimony(m);
    CHECK(t.find("J1: A_cell => B_cell; J1_k*A_cell\n") != std::string::npos);
}

TEST_CASE("reading a malformed export fails with the line") {
    const std::string head = "model m\n  compartment c = 1\n  species X_c in c = 1  // @species X observed 0 0\n";
    struct Bad {
        std::string text;
        int line;
        const char* message;
    };
    const std::vector<Bad> bad = {
        {"compartment c = 1\n", 1, "expected 'model <name>'"},
        {head + "  // @reaction A_DEG\n  J1: X_c => ; J1_kd*X_c\n  J1_kd = 1  // @bounds 1 2\n", 6, "missing 'end'"},
        {head + "  J1: X_c => ; J1_kd*X_c\n  J1_kd = 1  // @bounds 1 2\nend\n", 4, "without a '// @reaction"},
        {head + "  // @reaction A_DEG\n  J1: X_c => ; J1_kd*X_c\n  J1_kd = 1\nend\n", 6, "needs '// @bounds"},
        {head + "  // @reaction A_DEG\n  J1: X_c => ; kd*X_c\n  kd = 1  // @bounds 1 2\nend\n", 5, "should be named J1_<name>"},
        {head + "  // @reaction A_DEG\n  J1: X_c => ; J1_kd*X_c\nend\n", 5, "has no value"},
        {head + "  // @reaction A_DEG\n  J1: X_c => ; J1_kd*X_c\n  J1_kd = 1  // @bounds 1 2\n  J1_q = 1  // @bounds 1 2\nend\n", 7, "not used"},
        {head + "  // @reaction A_DEG\n  J1: Y_c => ; J1_kd*Y_c\n  J1_kd = 1  // @bounds 1 2\nend\n", 5, "unknown species 'Y_c'"},
        {head + "  // @reaction A_DEG\n  // @multiplier act M_ACT X_c\n  J1: X_c => ; J1_kd*X_c + 1\n  J1_kd = 1  // @bounds 1 2\nend\n", 6, "form of an EnsGen export"},
        {"model m\n  compartment c = 2\n  species X_c in c = 1  // @species X observed 0 0\n  // @reaction A_DEG\n  J1: X_c => ; J1_kd*X_c\n  J1_kd = 1  // @bounds 1 2\nend\n", 5, "volume factor 'c*'"},
        {head + "  species Y_c in d = 1  // @species Y observed 0 0\nend\n", 4, "unknown compartment 'd'"},
        {head + "  species Y_c in c = 1\nend\n", 4, "needs '// @species"},
        {head + "  const k = 1\nend\n", 4, "unsupported statement"},
    };
    for (const auto& b : bad) {
        CAPTURE(b.text);
        Model m;
        Status s = import_antimony(b.text, "m.ant", m);
        CHECK(s.code == ENS_ERR_PARSE);
        CAPTURE(s.message);
        CHECK(s.message.rfind("m.ant:" + std::to_string(b.line) + ": ", 0) == 0);
        CHECK(s.message.find(b.message) != std::string::npos);
    }
}
