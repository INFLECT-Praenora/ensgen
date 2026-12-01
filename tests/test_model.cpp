// M1 acceptance tests for the model structure and structural signature (spec sections 4 and 14).
#include "doctest.h"
#include "model.hpp"

#include <cmath>
#include <memory>
#include <string>
#include <vector>

using namespace ensgen;

namespace {

Expression expr(const std::string& text, const std::vector<std::string>& species) {
    Expression e;
    ParseError err;
    bool ok = Expression::parse_collecting_params(text, species, e, err);
    INFO(text, ": ", err.message);
    REQUIRE(ok);
    return e;
}

std::vector<ParamValue> values(const Expression& e, double v = 0.5) {
    return std::vector<ParamValue>(e.param_names().size(), ParamValue{v, v / 100, v * 100});
}

std::shared_ptr<const std::vector<Compartment>> compartments() {
    return std::make_shared<const std::vector<Compartment>>(
        std::vector<Compartment>{{"blood", 5.0}, {"tissue", 0.5}});
}

Species sp(const std::string& entity, int comp, SpeciesKind kind = SpeciesKind::Observed, double init = 1.0) {
    const char* cname[] = {"blood", "tissue"};
    return Species{entity + "_" + cname[comp], entity, comp, kind, init, 1e-3, 1e3, ""};
}

// Templates used to build test models (the same forms as the built-in library of spec section 5).
struct Templates {
    Expression conv = expr("k*X", {"X", "Y"});                   // A_CONV  X => Y
    Expression mm = expr("Vm*S/(Km + S)", {"S", "P"});          // A_MM    S => P
    Expression deg = expr("kd*X", {"X"});                       // A_DEG   X =>
    Expression syn = expr("k0", {"X"});                         // A_SYN   => X
    Expression prolif = expr("k*X", {"X"});                     // A_PROLIF X => 2X
    Expression trans = expr("k*X_a", {"X_a", "X_b"});           // A_TRANS X_a => X_b
    Expression cat = expr("k*E*S", {"S", "E", "P"});            // curated: S + E => P + E
    Expression act = expr("A^h/(K^h + A^h)", {"A"});            // M_ACT
    Expression inh = expr("1/(1 + (I/K)^h)", {"I"});            // M_INH
    Expression lin = expr("A", {"A"});                          // M_LIN
};

const Templates& T() {
    static const Templates t;
    return t;
}

// A model with species A, B, C (observed, blood), H (hidden, blood) and A in tissue.
Model base_model() {
    Model m(compartments());
    m.add_species(sp("A", 0));
    m.add_species(sp("B", 0));
    m.add_species(sp("C", 0));
    m.add_species(sp("H", 0, SpeciesKind::Hidden));
    m.add_species(sp("A", 1, SpeciesKind::Hidden));
    return m;
}

int S(const Model& m, const std::string& id) {
    int i = m.find_species(id);
    REQUIRE(i >= 0);
    return i;
}

int add_conv(Model& m, const std::string& id, const std::string& x, const std::string& y) {
    return m.add_reaction(id, "A_CONV", T().conv, {S(m, x), S(m, y)}, {{S(m, x), 1}}, {{S(m, y), 1}},
                          values(T().conv));
}

int add_mm(Model& m, const std::string& id, const std::string& s, const std::string& p) {
    return m.add_reaction(id, "A_MM", T().mm, {S(m, s), S(m, p)}, {{S(m, s), 1}}, {{S(m, p), 1}}, values(T().mm));
}

void add_act(Model& m, int r, const std::string& a) {
    m.add_multiplier(r, MultiplierType::Activation, "M_ACT", T().act, S(m, a), values(T().act, 2.0));
}

// Three reactions: A -> B (conversion), B -> C (Michaelis-Menten, activated by C), C degraded.
Model three_reactions(const std::vector<std::string>& ids, bool reversed_order) {
    Model m = base_model();
    auto r1 = [&] { add_conv(m, ids[0], "A_blood", "B_blood"); };
    auto r2 = [&] { add_act(m, add_mm(m, ids[1], "B_blood", "C_blood"), "C_blood"); };
    auto r3 = [&] {
        m.add_reaction(ids[2], "A_DEG", T().deg, {S(m, "C_blood")}, {{S(m, "C_blood"), 1}}, {}, values(T().deg));
    };
    if (reversed_order) { r3(); r2(); r1(); } else { r1(); r2(); r3(); }
    m.rebuild();
    return m;
}

std::vector<double> rates(const Model& m, const std::vector<double>& conc) {
    std::vector<double> out(m.reactions.size()), stack(m.stack_size());
    m.eval_rates(conc.data(), out.data(), stack.data());
    return out;
}

}  // namespace

TEST_CASE("parameters are copied and renamed per reaction") {
    Model m = three_reactions({"J1", "J2", "J3"}, false);
    std::vector<std::string> names;
    for (const auto& p : m.params) names.push_back(p.name);
    CHECK(names == std::vector<std::string>{"J1_k", "J2_Vm", "J2_Km", "J2_m1_h", "J2_m1_K", "J3_kd"});
    CHECK(m.param_values.size() == m.params.size());
    CHECK(m.reactions[1].rate.to_string(
              {"B_blood", "C_blood"}, {m.params[1].name, m.params[2].name}) == "J2_Vm*B_blood/(J2_Km + B_blood)");
}

TEST_CASE("rates: base rate times multipliers") {
    Model m = three_reactions({"J1", "J2", "J3"}, false);
    m.param_values = {0.3, 2.0, 0.7, 2.5, 1.5, 0.1};
    std::vector<double> c = {1.2, 3.4, 0.8, 0.0, 0.0};
    auto r = rates(m, c);
    REQUIRE(r.size() == 3);
    CHECK(r[0] == doctest::Approx(0.3 * 1.2));
    double act = std::pow(0.8, 2.5) / (std::pow(1.5, 2.5) + std::pow(0.8, 2.5));
    CHECK(r[1] == doctest::Approx(2.0 * 3.4 / (0.7 + 3.4) * act));
    CHECK(r[2] == doctest::Approx(0.1 * 0.8));
}

TEST_CASE("stoichiometry: catalysts net out, X => 2X nets +1, volumes follow the rate convention") {
    Model m = base_model();
    int a = S(m, "A_blood"), b = S(m, "B_blood"), c = S(m, "C_blood"), at = S(m, "A_tissue");
    m.add_reaction("Jcat", "P_CAT", T().cat, {a, b, c}, {{a, 1}, {b, 1}}, {{c, 1}, {b, 1}}, values(T().cat));
    m.add_reaction("Jpro", "A_PROLIF", T().prolif, {a}, {{a, 1}}, {{a, 2}}, values(T().prolif));
    m.add_reaction("Jsyn", "A_SYN", T().syn, {b}, {}, {{b, 1}}, values(T().syn));
    m.add_reaction("Jtr", "A_TRANS", T().trans, {at, a}, {{at, 1}}, {{a, 1}}, values(T().trans));
    m.rebuild();

    auto entries = [&](int j) {
        std::vector<std::pair<int, double>> v;
        for (int k = m.stoich_start[j]; k < m.stoich_start[j + 1]; ++k) v.push_back({m.stoich[k].species, m.stoich[k].coeff});
        return v;
    };
    CHECK(entries(0) == std::vector<std::pair<int, double>>{{a, -1.0}, {c, 1.0}});  // B is a catalyst
    CHECK(entries(1) == std::vector<std::pair<int, double>>{{a, 1.0}});
    CHECK(entries(2) == std::vector<std::pair<int, double>>{{b, 1.0}});
    CHECK(entries(3) == std::vector<std::pair<int, double>>{{a, 1.0}, {at, -1.0}});
    CHECK(m.reactions[0].influencing.empty());  // B is consumed and produced, so not influencing

    CHECK(m.reaction_volume == std::vector<double>{5.0, 5.0, 5.0, 0.5});  // Jtr: first consumed is in tissue
    CHECK(m.species_volume[at] == 0.5);
    CHECK(m.species_volume[a] == 5.0);
}

TEST_CASE("influencing species: in the rate law but neither consumed nor produced") {
    Model m = base_model();
    int a = S(m, "A_blood"), b = S(m, "B_blood"), c = S(m, "C_blood");
    // A => C at rate k*E*S with E bound to B: B only influences the rate.
    m.add_reaction("J", "P_X", T().cat, {a, b, c}, {{a, 1}}, {{c, 1}}, values(T().cat));
    CHECK(m.reactions[0].influencing == std::vector<int>{b});
}

TEST_CASE("copying a model and mutating the copy leaves the original unchanged") {
    Model original = three_reactions({"J1", "J2", "J3"}, false);
    const auto sig = signature(original);
    const auto params = original.param_values;
    const auto conc = std::vector<double>{1.0, 2.0, 3.0, 0.5, 0.25};
    const auto r0 = rates(original, conc);
    const auto nspecies = original.species.size();

    Model copy = original;
    copy.param_values[0] *= 10;                                   // parameter mutation
    copy.species[0].initial = 42;                                 // initial value
    add_conv(copy, "J4", "C_blood", "H_blood");                   // add reaction
    copy.add_multiplier(0, MultiplierType::Inhibition, "M_INH", T().inh, S(copy, "C_blood"), values(T().inh));
    copy.remove_reaction(copy.find_reaction("J3"));               // remove reaction
    copy.rebuild();
    CHECK(signature(copy) != sig);

    CHECK(signature(original) == sig);
    CHECK(original.param_values == params);
    CHECK(original.species.size() == nspecies);
    CHECK(original.species[0].initial == 1.0);
    CHECK(original.reactions.size() == 3);
    CHECK(original.reactions[0].multipliers.empty());
    CHECK(rates(original, conc) == r0);
}

TEST_CASE("removing reactions drops unused parameters and hidden species, keeps observed ones") {
    Model m = three_reactions({"J1", "J2", "J3"}, false);
    add_conv(m, "J4", "C_blood", "H_blood");
    const size_t before = m.species.size();
    m.remove_reaction(m.find_reaction("J4"));
    CHECK(m.find_species("H_blood") < 0);        // hidden, now unused
    CHECK(m.find_species("A_tissue") < 0);       // hidden, never used
    CHECK(m.species.size() == before - 2);
    CHECK(m.find_param("J4_k") < 0);
    m.remove_reaction(m.find_reaction("J2"));
    CHECK(m.find_species("B_blood") >= 0);       // observed: kept although J2 used it
    CHECK(m.find_param("J2_m1_h") < 0);
    CHECK(m.params.size() == 2);
    m.rebuild();
    // Indices were remapped: the remaining reactions still evaluate correctly.
    std::vector<double> c(m.species.size(), 0.0);
    c[S(m, "A_blood")] = 2.0;
    c[S(m, "C_blood")] = 3.0;
    auto r = rates(m, c);
    CHECK(r[0] == doctest::Approx(m.param_values[m.find_param("J1_k")] * 2.0));
    CHECK(r[1] == doctest::Approx(m.param_values[m.find_param("J3_kd")] * 3.0));
}

TEST_CASE("signatures are equal under reaction reordering and parameter renaming") {
    Model a = three_reactions({"J1", "J2", "J3"}, false);
    Model b = three_reactions({"R9", "R7", "R8"}, true);
    b.param_values.assign(b.param_values.size(), 0.123);  // parameter values don't matter either
    CHECK(signature(a) == signature(b));
    CHECK(signature_distance(signature(a), signature(b)) == 0.0);
}

TEST_CASE("signatures differ when any binding or multiplier differs") {
    const auto base = signature(three_reactions({"J1", "J2", "J3"}, false));
    REQUIRE(base.size() == 3);

    auto variant = [](auto edit) {
        Model m = base_model();
        edit(m);
        m.rebuild();
        return signature(m);
    };
    auto standard_r3 = [](Model& m) {
        m.add_reaction("J3", "A_DEG", T().deg, {S(m, "C_blood")}, {{S(m, "C_blood"), 1}}, {}, values(T().deg));
    };

    SUBCASE("a different species bound to a role") {
        auto s = variant([&](Model& m) {
            add_conv(m, "J1", "A_blood", "C_blood");  // Y bound to C instead of B
            add_act(m, add_mm(m, "J2", "B_blood", "C_blood"), "C_blood");
            standard_r3(m);
        });
        CHECK(s != base);
        CHECK(signature_distance(base, s) == doctest::Approx(2.0 / 3.0));
    }
    SUBCASE("roles swapped") {
        auto s = variant([&](Model& m) {
            add_conv(m, "J1", "B_blood", "A_blood");
            add_act(m, add_mm(m, "J2", "B_blood", "C_blood"), "C_blood");
            standard_r3(m);
        });
        CHECK(s != base);
    }
    SUBCASE("a different origin with the same bindings") {
        auto s = variant([&](Model& m) {
            add_mm(m, "J1", "A_blood", "B_blood");  // A_MM instead of A_CONV
            add_act(m, add_mm(m, "J2", "B_blood", "C_blood"), "C_blood");
            standard_r3(m);
        });
        CHECK(s != base);
    }
    SUBCASE("multiplier species differs") {
        auto s = variant([&](Model& m) {
            add_conv(m, "J1", "A_blood", "B_blood");
            add_act(m, add_mm(m, "J2", "B_blood", "C_blood"), "A_blood");
            standard_r3(m);
        });
        CHECK(s != base);
    }
    SUBCASE("multiplier type differs") {
        auto s = variant([&](Model& m) {
            add_conv(m, "J1", "A_blood", "B_blood");
            int r = add_mm(m, "J2", "B_blood", "C_blood");
            m.add_multiplier(r, MultiplierType::Inhibition, "M_INH", T().inh, S(m, "C_blood"), values(T().inh));
            standard_r3(m);
        });
        CHECK(s != base);
    }
    SUBCASE("multiplier missing or extra") {
        auto missing = variant([&](Model& m) {
            add_conv(m, "J1", "A_blood", "B_blood");
            add_mm(m, "J2", "B_blood", "C_blood");
            standard_r3(m);
        });
        CHECK(missing != base);
        auto extra = variant([&](Model& m) {
            add_conv(m, "J1", "A_blood", "B_blood");
            int r = add_mm(m, "J2", "B_blood", "C_blood");
            add_act(m, r, "C_blood");
            m.add_multiplier(r, MultiplierType::Linear, "M_LIN", T().lin, S(m, "A_blood"), {});
            standard_r3(m);
        });
        CHECK(extra != base);
    }
    SUBCASE("a stoichiometry differs") {
        auto s = variant([&](Model& m) {
            m.add_reaction("J1", "A_CONV", T().conv, {S(m, "A_blood"), S(m, "B_blood")}, {{S(m, "A_blood"), 1}},
                           {{S(m, "B_blood"), 2}}, values(T().conv));
            add_act(m, add_mm(m, "J2", "B_blood", "C_blood"), "C_blood");
            standard_r3(m);
        });
        CHECK(s != base);
    }
}

TEST_CASE("signature distance") {
    std::vector<std::string> a = {"r1", "r2", "r3", "r4"}, b = {"r1", "r2", "r5"};
    CHECK(signature_distance(a, b) == doctest::Approx(3.0 / 4.0));  // {r3, r4, r5} / max(4, 3)
    CHECK(signature_distance(a, a) == 0.0);
    CHECK(signature_distance({}, {}) == 0.0);
    CHECK(signature_distance(a, {}) == 1.0);
}

TEST_CASE("invalid structure is rejected") {
    Model m = base_model();
    CHECK_THROWS_AS(m.add_species(sp("A", 0)), std::invalid_argument);       // duplicate id
    Species bad = sp("Z", 0);
    bad.compartment = 7;
    CHECK_THROWS_AS(m.add_species(bad), std::invalid_argument);
    int a = S(m, "A_blood");
    CHECK_THROWS_AS(m.add_reaction("J", "A_CONV", T().conv, {a}, {{a, 1}}, {}, values(T().conv)),
                    std::invalid_argument);                                      // 2 slots, 1 bound
    CHECK_THROWS_AS(m.add_reaction("J", "A_CONV", T().conv, {a, 99}, {{a, 1}}, {}, values(T().conv)),
                    std::invalid_argument);                                      // no species 99
    CHECK_THROWS_AS(m.add_reaction("J", "A_CONV", T().conv, {a, a}, {}, {}, values(T().conv)),
                    std::invalid_argument);                                      // consumes and produces nothing
    CHECK_THROWS_AS(m.add_reaction("J", "A_CONV", T().conv, {a, a}, {{a, 1}}, {}, {}), std::invalid_argument);
    add_conv(m, "J", "A_blood", "B_blood");
    CHECK_THROWS_AS(add_conv(m, "J", "A_blood", "C_blood"), std::invalid_argument);  // duplicate reaction id
}
