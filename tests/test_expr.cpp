// M1 acceptance tests for rate expressions (spec section 14): parse, compile, evaluate, errors, printing.
#include "doctest.h"
#include "expr.hpp"

#include <cmath>
#include <functional>
#include <string>
#include <vector>

using ensgen::Expression;
using ensgen::ParseError;

namespace ref {

// Reference evaluation: the same expressions written as C++. The names match the expression names, and the
// functions below have the spec's meaning (log is the natural logarithm, and so is ln, as in Antimony).
const double S = 2.5, P = 0.75, X = 1.3, Y = 4.2, A = 0.6, I = 3.3;
const double k = 0.3, k1 = 1.25, k2 = 0.04, Km = 1.7, Vm = 3.1, Keq = 2.4, Kmp = 0.35, h = 2.2, K = 0.9,
             Xmax = 10.0, k0 = 7.5e-3, kd = 0.12;

double exp(double x) { return std::exp(x); }
double log(double x) { return std::log(x); }
double ln(double x) { return std::log(x); }
double sqrt(double x) { return std::sqrt(x); }
double abs(double x) { return std::fabs(x); }
double pow(double a, double b) { return std::pow(a, b); }
double min(double a, double b) { return a < b ? a : b; }
double max(double a, double b) { return a > b ? a : b; }
double min(double a, double b, double c) { return min(min(a, b), c); }
double max(double a, double b, double c) { return max(max(a, b), c); }

struct Case {
    std::string text;
    std::function<double()> expected;
};

// CASE: expression text and C++ are the same characters (no '^').
#define CASE(...) Case{#__VA_ARGS__, [] { return static_cast<double>(__VA_ARGS__); }}
// CASE2: text with '^', and the equivalent C++.
#define CASE2(text, ...) Case{text, [] { return static_cast<double>(__VA_ARGS__); }}

const std::vector<Case>& cases() {
    static const std::vector<Case> c = {
        // literals and single operands
        CASE(3), CASE(0.5), CASE(.25), CASE(1e-3), CASE(2.5E+2), CASE(S), CASE(k),
        // precedence and associativity of + - * /
        CASE(S + P * X), CASE((S + P) * X), CASE(S - P - X), CASE(S - (P - X)), CASE(S / P / X),
        CASE(S / (P / X)), CASE(S * P / X * Y), CASE(S + P - X + Y), CASE(S - P * X + Y / k),
        CASE(1 / S + 1 / P), CASE(k * S - k2 * P),
        // unary minus
        CASE(-S), CASE(-S * P), CASE(-(S + P)), CASE(S * -P), CASE(-S - -P), CASE(- -S), CASE(+S),
        CASE(S - -P), CASE(-S / -P),
        // powers: right-associative, binding tighter than unary minus
        CASE2("S^2", pow(S, 2)), CASE2("S^P^X", pow(S, pow(P, X))), CASE2("(S^P)^X", pow(pow(S, P), X)),
        CASE2("-S^2", -pow(S, 2)), CASE2("(-S)^2", pow(-S, 2)), CASE2("S^-2", pow(S, -2)),
        CASE2("S^-P^X", pow(S, -pow(P, X))), CASE2("2*S^3", 2 * pow(S, 3)), CASE2("S^0.5*P", pow(S, 0.5) * P),
        CASE2("S/P^2", S / pow(P, 2)), CASE2("S^(P+X)", pow(S, P + X)), CASE2("S^h", pow(S, h)),
        // functions
        CASE(exp(S)), CASE(exp(-k * X)), CASE(log(S)), CASE(log(S * P)), CASE(sqrt(Y)), CASE(abs(P - S)),
        CASE(abs(S)), CASE(pow(S, P)), CASE(pow(S, -1)), CASE(min(S, P)), CASE(max(S, P)), CASE(min(S, P, X)),
        CASE(max(S, P, Y)), CASE(min(S, max(P, X))), CASE(exp(log(S))), CASE(sqrt(abs(-Y))),
        CASE(2 * exp(S) + log(P) / sqrt(X)), CASE(ln(S)), CASE(ln(2) / k),
        // rate laws of the built-in library (spec section 5) and multipliers (section 4)
        CASE(k0), CASE(kd * X), CASE(k * X), CASE(k1 * X - k2 * Y), CASE(Vm * S / (Km + S)),
        CASE(Vm * (S - P / Keq) / (Km * (1 + S / Km + P / Kmp))), CASE(k * X * (1 - X / Xmax)), CASE(k * X * Y),
        CASE(k * (X - Y)), CASE(A),
        CASE2("A^h/(K^h + A^h)", pow(A, h) / (pow(K, h) + pow(A, h))),
        CASE2("1/(1 + (I/K)^h)", 1 / (1 + pow(I / K, h))),
        // whitespace is ignored
        CASE2("  Vm*S\t/ ( Km+S )  ", Vm * S / (Km + S)),
    };
    return c;
}

const std::vector<std::string> kSpecies = {"S", "P", "X", "Y", "A", "I"};
const std::vector<double> kSpeciesValues = {S, P, X, Y, A, I};
const std::vector<std::string> kParams = {"k", "k1", "k2", "Km", "Vm", "Keq", "Kmp", "h", "K", "Xmax", "k0", "kd"};
const std::vector<double> kParamValues = {k, k1, k2, Km, Vm, Keq, Kmp, h, K, Xmax, k0, kd};

}  // namespace ref

namespace {

double eval(const Expression& e) {
    std::vector<double> stack(e.program().max_stack + 1);
    return e.program().eval(ref::kSpeciesValues.data(), ref::kParamValues.data(), stack.data());
}

bool close(double a, double b) { return a == b || std::fabs(a - b) <= 1e-14 * std::max(std::fabs(a), std::fabs(b)); }

Expression parse_ok(const std::string& text) {
    Expression e;
    ParseError err;
    bool ok = Expression::parse(text, ref::kSpecies, ref::kParams, e, err);
    INFO(text, " -> column ", err.column, ": ", err.message);
    REQUIRE(ok);
    return e;
}

}  // namespace

TEST_CASE("at least 50 expressions match the reference evaluation within 1e-14 relative") {
    const auto& cases = ref::cases();
    CHECK(cases.size() >= 50);
    for (const auto& c : cases) {
        CAPTURE(c.text);
        Expression e = parse_ok(c.text);
        double got = eval(e);
        double want = c.expected();
        CAPTURE(got);
        CAPTURE(want);
        CHECK(close(got, want));
    }
}

TEST_CASE("printing gives text that parses to the same value and prints the same again") {
    for (const auto& c : ref::cases()) {
        CAPTURE(c.text);
        Expression e = parse_ok(c.text);
        std::string printed = e.to_string();
        CAPTURE(printed);
        Expression again = parse_ok(printed);
        CHECK(eval(again) == eval(e));
        CHECK(again.to_string() == printed);
    }
    CHECK(parse_ok("Vm*(S - P/Keq)/(Km*(1 + S/Km + P/Kmp))").to_string() == "Vm*(S - P/Keq)/(Km*(1 + S/Km + P/Kmp))");
    CHECK(parse_ok("S-(P-X)").to_string() == "S - (P - X)");
    CHECK(parse_ok("-S^2").to_string() == "-S^2");
    CHECK(parse_ok("(-S)^2").to_string() == "(-S)^2");
    CHECK(parse_ok("(S^P)^X").to_string() == "(S^P)^X");
    CHECK(parse_ok("S^(P^X)").to_string() == "S^P^X");
    CHECK(parse_ok("1e-3*S").to_string() == "0.001*S");
}

TEST_CASE("printing with other names renames parameters") {
    Expression e = parse_ok("k*X - kd*Y");
    std::vector<std::string> params = ref::kParams;
    params[0] = "J7_k";
    params[11] = "J7_kd";
    CHECK(e.to_string({"S", "P", "X", "Y", "A", "I"}, params) == "J7_k*X - J7_kd*Y");
}

TEST_CASE("operands: species, parameters and constants are separate") {
    Expression e = parse_ok("k*X + 2");
    const auto& code = e.program().code;
    REQUIRE(code.size() == 5);
    CHECK(code[0].op == ensgen::Op::Param);
    CHECK(code[0].arg == 0);
    CHECK(code[1].op == ensgen::Op::Species);
    CHECK(code[1].arg == 2);
    CHECK(code[3].op == ensgen::Op::Const);
    CHECK(e.program().max_stack == 2);
}

TEST_CASE("remap moves operands into another index space") {
    Expression e = parse_ok("k*X/(Km + X)");
    // local species X is slot 2, parameters k and Km are 0 and 3
    std::vector<int> smap = {0, 0, 5, 0, 0, 0};
    std::vector<int> pmap = {7, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0};
    ensgen::Program p = e.program().remap(smap, pmap);
    std::vector<double> conc(6, 0.0), par(8, 0.0), stack(p.max_stack);
    conc[5] = 2.0;
    par[7] = 3.0;
    par[1] = 4.0;
    CHECK(p.eval(conc.data(), par.data(), stack.data()) == doctest::Approx(3.0 * 2.0 / 6.0));
}

TEST_CASE("collecting parameters numbers unknown names in order of first use") {
    Expression e;
    ParseError err;
    REQUIRE(Expression::parse_collecting_params("Vm*S/(Km + S) + Vm*k", {"S"}, e, err));
    CHECK(e.param_names() == std::vector<std::string>{"Vm", "Km", "k"});
    CHECK(e.species_names() == std::vector<std::string>{"S"});
}

TEST_CASE("malformed expressions give an error with the column") {
    struct Bad {
        const char* text;
        int column;
        const char* message;
    };
    const Bad bad[] = {
        {"", 1, "empty expression"},
        {"   ", 4, "empty expression"},
        {"S +", 4, "unexpected end"},
        {"S + * P", 5, "unexpected '*'"},
        {"(S + P", 7, "missing ')'"},
        {"S + P)", 6, "unmatched ')'"},
        {"S P", 3, "unexpected 'P'"},
        {"k*Z", 3, "unknown name 'Z'"},
        {"foo(S)", 1, "unknown function 'foo'"},
        {"exp(S, P)", 1, "takes 1 argument, not 2"},
        {"pow(S)", 1, "takes 2 arguments, not 1"},
        {"min(S)", 1, "takes at least 2 arguments, not 1"},
        {"exp()", 1, "not 0"},
        {"exp", 1, "needs arguments"},
        {"S $ P", 3, "unexpected character '$'"},
        {"1e", 2, "malformed exponent"},
        {"2S", 2, "after number"},
        {"S^", 3, "unexpected end"},
        {"min(S P)", 7, "expected ',' or ')'"},
        {"(S))", 4, "unmatched ')'"},
        {"S,P", 2, "unexpected ','"},
        {"1e999", 1, "out of range"},
    };
    for (const auto& b : bad) {
        CAPTURE(b.text);
        Expression e;
        ParseError err;
        CHECK_FALSE(Expression::parse(b.text, ref::kSpecies, ref::kParams, e, err));
        CHECK(err.column == b.column);
        CAPTURE(err.message);
        CHECK(err.message.find(b.message) != std::string::npos);
    }
}

TEST_CASE("an expression is unchanged by a failed parse into it") {
    Expression e = parse_ok("k*X");
    ParseError err;
    CHECK_FALSE(Expression::parse("k*", ref::kSpecies, ref::kParams, e, err));
    CHECK(e.to_string() == "k*X");
}
