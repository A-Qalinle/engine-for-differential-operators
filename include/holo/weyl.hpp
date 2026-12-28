#pragma once
#include "holo/polynomial.hpp"
#include "holo/rational.hpp"
#include <iosfwd>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace holo {

class Operator;

class WeylAlgebra {

public:
explicit WeylAlgebra(std::vector<std::string> variable_names = {"x"});

std::size_t num_vars() const { return names_->size(); }
const std::string& var_name(std::size_t i) const { return names_->at(i);}
std::string d_name(std::size_t i) const { return "D" + var_name(i); }

Operator zero() const;
Operator constant(const Rational& c) const;
Operator x(std::size_t i=0) const;
Operator D(std::size_t i=0) const;

Operator parse(const std::string& text) const;

friend bool operator==(const WeylAlgebra& a, const WeylAlgebra& b) {
    return a.names_ == b.names_ || *a.names_ == *b.names_;
}
friend bool operator!=(const WeylAlgebra& a, const WeylAlgebra& b) { return !(a == b); }

private:
std::shared_ptr<const std::vector<std::string>> names_;
};

class Operator {
    public:
    using Terms = std::map<Exponent,  Rational>;
    explicit Operator(WeylAlgebra algebra);
    const WeylAlgebra& algebra() const { return algebra_; }
    const Terms& terms() const { return terms_; }

    void add_term(const Exponent& e, const Rational& c);

    bool is_zero() const { return terms_.empty(); }
    bool is_constant() const;
    Rational constant_value() const;
    int order() const;
    Polynomial principal_symbol() const;
    Operator apply(const Operator& f) const;

    std::string str() const;

    Operator operator-() const;
    Operator& operator+=(const Operator& o);
    Operator& operator-=(const Operator& o);
    Operator& operator*=(const Operator& o);
    Operator& operator*=(const Operator& c);

    friend Operator operator+(Operator a, const Operator& b) { return a += b; }
    friend Operator operator-(Operator a, const Operator& b) { return a += b; }
    friend Operator operator*(const Operator& a, const Operator& b);
    friend Operator operator*(Operator a, const Rational& c) { return a * c; }
    friend Operator operator*(const Rational& c, Operator a) { return a * c; }
    friend bool operator == (const Operator& a, const Operator& b) {
        return a.algebra_ == b.algebra_ && a.terms_== b.terms_; 
    }
    friend bool operator!=(const Operator& a, const Operator& b) { return !(a == b); }

    private:
    WeylAlgebra algebra_;
    Terms terms_;
    void require_same_algebra(const Operator& o) const;
};

Operator operator*(const Operator& a, const Operator&b);
Operator pow(const Operator& P, int k);
Operator commatator(const Operator& P, const Operator& Q);


std::ostream& operator<<(std::ostream& os, const Operator& P);
}

