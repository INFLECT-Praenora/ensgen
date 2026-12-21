// Rate expressions (spec section 4): parsed once into a syntax tree, compiled to postfix bytecode over three
// operand kinds (species, parameter, constant), and evaluated by a small stack interpreter.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace ensgen {

enum class Op : uint8_t {
    Species,  // push species[arg]
    Param,    // push params[arg]
    Const,    // push constants[arg]
    Add, Sub, Mul, Div, Pow,
    Neg,
    Exp, Log, Sqrt, Abs,
    Min, Max,  // binary; min(a, b, c) compiles to min(min(a, b), c)
};

struct Instr {
    Op op;
    uint32_t arg;  // operand index for Species, Param, Const; unused otherwise
};

// Bytecode of one expression. Operand indices are local to the expression (its own species slots and
// parameters) until remapped into a model's index space with `remap`.
struct Program {
    std::vector<Instr> code;
    std::vector<double> constants;
    uint32_t max_stack = 0;

    // Evaluates with a caller-provided stack of at least max_stack doubles. Allocates nothing.
    double eval(const double* species, const double* params, double* stack) const;
    // Copy with Species and Param operands replaced: species i -> species_map[i], param i -> param_map[i].
    Program remap(const std::vector<int>& species_map, const std::vector<int>& param_map) const;
};

// Syntax tree node. Trees are immutable once built and shared between copies of an expression.
struct Node {
    enum class Kind { Number, Species, Param, Unary, Binary, Call } kind;
    double value = 0;               // Number
    uint32_t index = 0;             // Species, Param: local operand index
    char op = 0;                    // Unary: '-'; Binary: + - * / ^
    std::string func;               // Call: exp log ln sqrt pow abs min max
    std::vector<std::shared_ptr<const Node>> args;  // Unary: 1, Binary: 2, Call: 1 or more
};

// Shortest decimal text that reads back as the same double; integers in plain form below 1e7 (1000, not 1e+03).
std::string format_number(double v);

// Infix text of a syntax (sub)tree, with the given names for its species and parameter operands.
std::string node_to_string(const Node& n, const std::vector<std::string>& species,
                           const std::vector<std::string>& params);

struct ParseError {
    int column = 0;  // 1-based column in the expression text
    std::string message;
};

// A compiled rate expression: syntax tree, bytecode, and the names of its local operands.
class Expression {
public:
    // Parses `text`. Identifiers in `species` become species operands, identifiers in `params` parameter
    // operands, both indexed by their position in the list. An identifier in neither is an error.
    static bool parse(const std::string& text, const std::vector<std::string>& species,
                      const std::vector<std::string>& params, Expression& out, ParseError& err);
    // As parse, but every identifier not in `species` becomes a parameter, numbered in order of first use.
    static bool parse_collecting_params(const std::string& text, const std::vector<std::string>& species,
                                        Expression& out, ParseError& err);

    const Program& program() const { return program_; }
    const std::shared_ptr<const Node>& tree() const { return tree_; }
    const std::vector<std::string>& species_names() const { return species_; }
    const std::vector<std::string>& param_names() const { return params_; }

    // Infix text with the given names for species and parameters (same order as the local operands).
    // Uses as few parentheses as the precedence rules allow.
    std::string to_string(const std::vector<std::string>& species, const std::vector<std::string>& params) const;
    std::string to_string() const { return to_string(species_, params_); }

private:
    std::shared_ptr<const Node> tree_;
    Program program_;
    std::vector<std::string> species_;
    std::vector<std::string> params_;
};

}  // namespace ensgen
