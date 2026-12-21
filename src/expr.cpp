#include "expr.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

namespace ensgen {

namespace {

using NodePtr = std::shared_ptr<const Node>;

struct Token {
    enum class Kind { Number, Ident, Op, End } kind;
    std::string text;
    double number = 0;
    int column = 0;  // 1-based
};

struct Failure {
    int column;
    std::string message;
};

bool is_ident_start(char c) { return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_'; }
bool is_digit(char c) { return c >= '0' && c <= '9'; }

std::vector<Token> lex(const std::string& s) {
    std::vector<Token> out;
    size_t i = 0;
    while (i < s.size()) {
        char c = s[i];
        int col = static_cast<int>(i) + 1;
        if (c == ' ' || c == '\t' || c == '\r' || c == '\n') {
            ++i;
        } else if (is_digit(c) || (c == '.' && i + 1 < s.size() && is_digit(s[i + 1]))) {
            size_t j = i;
            while (j < s.size() && is_digit(s[j])) ++j;
            if (j < s.size() && s[j] == '.') {
                ++j;
                while (j < s.size() && is_digit(s[j])) ++j;
            }
            if (j < s.size() && (s[j] == 'e' || s[j] == 'E')) {
                size_t k = j + 1;
                if (k < s.size() && (s[k] == '+' || s[k] == '-')) ++k;
                if (k >= s.size() || !is_digit(s[k]))
                    throw Failure{static_cast<int>(j) + 1, "malformed exponent in number"};
                while (k < s.size() && is_digit(s[k])) ++k;
                j = k;
            }
            std::string text = s.substr(i, j - i);
            double v = std::strtod(text.c_str(), nullptr);
            if (!std::isfinite(v)) throw Failure{col, "number '" + text + "' is out of range"};
            if (j < s.size() && is_ident_start(s[j]))
                throw Failure{static_cast<int>(j) + 1, "unexpected '" + std::string(1, s[j]) + "' after number"};
            out.push_back({Token::Kind::Number, text, v, col});
            i = j;
        } else if (is_ident_start(c)) {
            size_t j = i;
            while (j < s.size() && (is_ident_start(s[j]) || is_digit(s[j]))) ++j;
            out.push_back({Token::Kind::Ident, s.substr(i, j - i), 0, col});
            i = j;
        } else if (std::string("+-*/^(),").find(c) != std::string::npos) {
            out.push_back({Token::Kind::Op, std::string(1, c), 0, col});
            ++i;
        } else {
            throw Failure{col, "unexpected character '" + std::string(1, c) + "'"};
        }
    }
    out.push_back({Token::Kind::End, "", 0, static_cast<int>(s.size()) + 1});
    return out;
}

struct FuncInfo {
    const char* name;
    int min_args, max_args;  // max_args < 0: no limit
};
const FuncInfo kFuncs[] = {
    {"exp", 1, 1}, {"log", 1, 1}, {"ln", 1, 1}, {"sqrt", 1, 1}, {"abs", 1, 1},
    {"pow", 2, 2}, {"min", 2, -1}, {"max", 2, -1},
};

const FuncInfo* find_func(const std::string& name) {
    for (const auto& f : kFuncs)
        if (name == f.name) return &f;
    return nullptr;
}

class Parser {
public:
    Parser(std::vector<Token> toks, const std::vector<std::string>& species, std::vector<std::string>& params,
           bool collect)
        : t_(std::move(toks)), species_(species), params_(params), collect_(collect) {}

    NodePtr parse_all() {
        if (peek().kind == Token::Kind::End) throw Failure{peek().column, "empty expression"};
        NodePtr e = expr();
        if (peek().kind != Token::Kind::End) {
            const Token& tk = peek();
            throw Failure{tk.column, tk.text == ")" ? "unmatched ')'" : "unexpected '" + tk.text + "'"};
        }
        return e;
    }

private:
    const Token& peek() const { return t_[pos_]; }
    bool is_op(const char* op) const { return peek().kind == Token::Kind::Op && peek().text == op; }
    const Token& next() { return t_[pos_++]; }

    static NodePtr make_binary(char op, NodePtr a, NodePtr b) {
        auto n = std::make_shared<Node>();
        n->kind = Node::Kind::Binary;
        n->op = op;
        n->args = {std::move(a), std::move(b)};
        return n;
    }

    NodePtr expr() {
        NodePtr a = term();
        while (is_op("+") || is_op("-")) {
            char op = next().text[0];
            a = make_binary(op, a, term());
        }
        return a;
    }

    NodePtr term() {
        NodePtr a = unary();
        while (is_op("*") || is_op("/")) {
            char op = next().text[0];
            a = make_binary(op, a, unary());
        }
        return a;
    }

    // Unary minus binds looser than '^': -x^2 = -(x^2), and 2^-1 is allowed.
    NodePtr unary() {
        if (is_op("-")) {
            next();
            auto n = std::make_shared<Node>();
            n->kind = Node::Kind::Unary;
            n->op = '-';
            n->args = {unary()};
            return n;
        }
        if (is_op("+")) {
            next();
            return unary();
        }
        return power();
    }

    // '^' is right-associative: a^b^c = a^(b^c).
    NodePtr power() {
        NodePtr base = primary();
        if (is_op("^")) {
            next();
            return make_binary('^', base, unary());
        }
        return base;
    }

    NodePtr primary() {
        const Token& tk = peek();
        switch (tk.kind) {
            case Token::Kind::Number: {
                next();
                auto n = std::make_shared<Node>();
                n->kind = Node::Kind::Number;
                n->value = tk.number;
                return n;
            }
            case Token::Kind::Ident: {
                next();
                if (is_op("(")) return call(tk);
                return symbol(tk);
            }
            case Token::Kind::Op:
                if (tk.text == "(") {
                    next();
                    NodePtr e = expr();
                    if (!is_op(")"))
                        throw Failure{peek().column, peek().kind == Token::Kind::End
                                                         ? "missing ')' for '(' at column " + std::to_string(tk.column)
                                                         : "expected ')' but found '" + peek().text + "'"};
                    next();
                    return e;
                }
                throw Failure{tk.column, "unexpected '" + tk.text + "'"};
            case Token::Kind::End: break;
        }
        throw Failure{tk.column, "unexpected end of expression"};
    }

    NodePtr call(const Token& name) {
        const FuncInfo* f = find_func(name.text);
        if (!f) throw Failure{name.column, "unknown function '" + name.text + "'"};
        next();  // '('
        auto n = std::make_shared<Node>();
        n->kind = Node::Kind::Call;
        n->func = f->name;
        if (!is_op(")")) {
            n->args.push_back(expr());
            while (is_op(",")) {
                next();
                n->args.push_back(expr());
            }
        }
        if (!is_op(")"))
            throw Failure{peek().column, peek().kind == Token::Kind::End
                                             ? "missing ')' after arguments of '" + name.text + "'"
                                             : "expected ',' or ')' but found '" + peek().text + "'"};
        next();
        int argc = static_cast<int>(n->args.size());
        if (argc < f->min_args || (f->max_args >= 0 && argc > f->max_args)) {
            std::string want = f->max_args < 0 ? "at least " + std::to_string(f->min_args)
                                               : std::to_string(f->min_args);
            throw Failure{name.column, "function '" + name.text + "' takes " + want + " argument" +
                                           (f->min_args == 1 && f->max_args == 1 ? "" : "s") + ", not " +
                                           std::to_string(argc)};
        }
        return n;
    }

    NodePtr symbol(const Token& tk) {
        auto n = std::make_shared<Node>();
        auto sp = std::find(species_.begin(), species_.end(), tk.text);
        if (sp != species_.end()) {
            n->kind = Node::Kind::Species;
            n->index = static_cast<uint32_t>(sp - species_.begin());
            return n;
        }
        auto pp = std::find(params_.begin(), params_.end(), tk.text);
        if (pp == params_.end()) {
            if (find_func(tk.text)) throw Failure{tk.column, "function '" + tk.text + "' needs arguments"};
            if (!collect_) throw Failure{tk.column, "unknown name '" + tk.text + "'"};
            params_.push_back(tk.text);
            pp = params_.end() - 1;
        }
        n->kind = Node::Kind::Param;
        n->index = static_cast<uint32_t>(pp - params_.begin());
        return n;
    }

    std::vector<Token> t_;
    size_t pos_ = 0;
    const std::vector<std::string>& species_;
    std::vector<std::string>& params_;
    bool collect_;
};

void emit(const Node& n, Program& p) {
    switch (n.kind) {
        case Node::Kind::Number:
            p.code.push_back({Op::Const, static_cast<uint32_t>(p.constants.size())});
            p.constants.push_back(n.value);
            return;
        case Node::Kind::Species: p.code.push_back({Op::Species, n.index}); return;
        case Node::Kind::Param: p.code.push_back({Op::Param, n.index}); return;
        case Node::Kind::Unary:
            emit(*n.args[0], p);
            p.code.push_back({Op::Neg, 0});
            return;
        case Node::Kind::Binary: {
            emit(*n.args[0], p);
            emit(*n.args[1], p);
            Op op = n.op == '+' ? Op::Add : n.op == '-' ? Op::Sub : n.op == '*' ? Op::Mul : n.op == '/' ? Op::Div : Op::Pow;
            p.code.push_back({op, 0});
            return;
        }
        case Node::Kind::Call: {
            const std::string& f = n.func;
            if (f == "pow") {
                emit(*n.args[0], p);
                emit(*n.args[1], p);
                p.code.push_back({Op::Pow, 0});
                return;
            }
            if (f == "min" || f == "max") {
                emit(*n.args[0], p);
                for (size_t i = 1; i < n.args.size(); ++i) {
                    emit(*n.args[i], p);
                    p.code.push_back({f == "min" ? Op::Min : Op::Max, 0});
                }
                return;
            }
            emit(*n.args[0], p);
            Op op = f == "exp" ? Op::Exp : f == "log" || f == "ln" ? Op::Log : f == "sqrt" ? Op::Sqrt : Op::Abs;
            p.code.push_back({op, 0});
            return;
        }
    }
}

uint32_t stack_depth(const std::vector<Instr>& code) {
    int depth = 0, best = 0;
    for (const auto& in : code) {
        switch (in.op) {
            case Op::Species: case Op::Param: case Op::Const: ++depth; break;
            case Op::Add: case Op::Sub: case Op::Mul: case Op::Div: case Op::Pow: case Op::Min: case Op::Max:
                --depth;
                break;
            default: break;
        }
        best = std::max(best, depth);
    }
    return static_cast<uint32_t>(best);
}


// Precedence levels for printing: 1 + -, 2 * /, 3 unary minus, 4 ^, 5 atom.
int prec(const Node& n) {
    switch (n.kind) {
        case Node::Kind::Unary: return 3;
        case Node::Kind::Binary: return n.op == '+' || n.op == '-' ? 1 : n.op == '^' ? 4 : 2;
        default: return 5;
    }
}

void print(const Node& n, const std::vector<std::string>& sp, const std::vector<std::string>& pa, std::string& out) {
    auto sub = [&](const Node& child, bool parens) {
        if (parens) out += '(';
        print(child, sp, pa, out);
        if (parens) out += ')';
    };
    switch (n.kind) {
        case Node::Kind::Number: out += format_number(n.value); return;
        case Node::Kind::Species: out += sp.at(n.index); return;
        case Node::Kind::Param: out += pa.at(n.index); return;
        case Node::Kind::Unary:
            out += '-';
            sub(*n.args[0], prec(*n.args[0]) < 3);
            return;
        case Node::Kind::Binary: {
            int p = prec(n);
            const Node& a = *n.args[0];
            const Node& b = *n.args[1];
            if (n.op == '^') {
                sub(a, prec(a) <= 4);  // (a^b)^c and (-a)^b keep their parentheses
                out += '^';
                sub(b, prec(b) < 3);   // a^-b needs none, a^(b*c) does
            } else {
                // Spaces around + and - only: "k1*X - k2*Y".
                bool spaced = n.op == '+' || n.op == '-';
                sub(a, prec(a) < p);
                if (spaced) out += ' ';
                out += n.op;
                if (spaced) out += ' ';
                sub(b, prec(b) <= p);  // a - (b - c), a/(b*c)
            }
            return;
        }
        case Node::Kind::Call:
            out += n.func;
            out += '(';
            for (size_t i = 0; i < n.args.size(); ++i) {
                if (i) out += ", ";
                print(*n.args[i], sp, pa, out);
            }
            out += ')';
            return;
    }
}

}  // namespace

std::string format_number(double v) {
    char buf[40];
    for (int prec = 1; prec <= 17; ++prec) {
        std::snprintf(buf, sizeof buf, "%.*g", prec, v);
        if (std::strtod(buf, nullptr) == v) break;
    }
    std::string shortest = buf;
    if (v == std::floor(v) && std::fabs(v) < 1e15) {
        // Integers in plain form (1000, not 1e+03) below 1e7, or whenever that is no longer.
        std::snprintf(buf, sizeof buf, "%.0f", v);
        if (std::fabs(v) < 1e7 || std::string(buf).size() <= shortest.size()) return buf;
    }
    return shortest;
}

double Program::eval(const double* species, const double* params, double* stack) const {
    double* sp = stack;  // points one past the top
    for (const Instr& in : code) {
        switch (in.op) {
            case Op::Species: *sp++ = species[in.arg]; break;
            case Op::Param: *sp++ = params[in.arg]; break;
            case Op::Const: *sp++ = constants[in.arg]; break;
            case Op::Add: --sp; sp[-1] += sp[0]; break;
            case Op::Sub: --sp; sp[-1] -= sp[0]; break;
            case Op::Mul: --sp; sp[-1] *= sp[0]; break;
            case Op::Div: --sp; sp[-1] /= sp[0]; break;
            case Op::Pow: --sp; sp[-1] = std::pow(sp[-1], sp[0]); break;
            case Op::Min: --sp; sp[-1] = std::min(sp[-1], sp[0]); break;
            case Op::Max: --sp; sp[-1] = std::max(sp[-1], sp[0]); break;
            case Op::Neg: sp[-1] = -sp[-1]; break;
            case Op::Exp: sp[-1] = std::exp(sp[-1]); break;
            case Op::Log: sp[-1] = std::log(sp[-1]); break;
            case Op::Sqrt: sp[-1] = std::sqrt(sp[-1]); break;
            case Op::Abs: sp[-1] = std::fabs(sp[-1]); break;
        }
    }
    return sp[-1];
}

Program Program::remap(const std::vector<int>& species_map, const std::vector<int>& param_map) const {
    Program p = *this;
    for (Instr& in : p.code) {
        if (in.op == Op::Species) in.arg = static_cast<uint32_t>(species_map.at(in.arg));
        if (in.op == Op::Param) in.arg = static_cast<uint32_t>(param_map.at(in.arg));
    }
    return p;
}

namespace {

bool parse_impl(const std::string& text, const std::vector<std::string>& species, std::vector<std::string> params,
                bool collect, std::shared_ptr<const Node>& tree, Program& program, std::vector<std::string>& params_out,
                ParseError& err) {
    try {
        Parser parser(lex(text), species, params, collect);
        tree = parser.parse_all();
    } catch (const Failure& f) {
        err.column = f.column;
        err.message = f.message;
        return false;
    }
    program = Program{};
    emit(*tree, program);
    program.max_stack = stack_depth(program.code);
    params_out = std::move(params);
    return true;
}

}  // namespace

bool Expression::parse(const std::string& text, const std::vector<std::string>& species,
                       const std::vector<std::string>& params, Expression& out, ParseError& err) {
    Expression e;
    if (!parse_impl(text, species, params, false, e.tree_, e.program_, e.params_, err)) return false;
    e.species_ = species;
    out = std::move(e);
    return true;
}

bool Expression::parse_collecting_params(const std::string& text, const std::vector<std::string>& species,
                                         Expression& out, ParseError& err) {
    Expression e;
    if (!parse_impl(text, species, {}, true, e.tree_, e.program_, e.params_, err)) return false;
    e.species_ = species;
    out = std::move(e);
    return true;
}

std::string node_to_string(const Node& n, const std::vector<std::string>& species,
                           const std::vector<std::string>& params) {
    std::string out;
    print(n, species, params, out);
    return out;
}

std::string Expression::to_string(const std::vector<std::string>& species,
                                  const std::vector<std::string>& params) const {
    if (!tree_) return "";
    std::string out;
    print(*tree_, species, params, out);
    return out;
}

}  // namespace ensgen
