#include "holo/polynomial.hpp"
#include "format.hpp"

#include <algorithm>
#include <numeric>
#include <ostream>
#include <stdexcept>

namespace holo {
    namespace {

        int degree_of(const Exponent& e) { return std::accumulate(e.begin(), e.end(), 0);}
    }

    Polynomial::Polynomial(std::vector<std::string> names) : names_(std::move(names)) {}

    void Polynomial::require_same_ring(const Polynomial& o) const {
        if (names_ != o.names_) {
            throw std::invalid_argument("polynomials have diff variables");
        }
    }

    void Polynomial::add_term(const Exponent& e, const Rational& c) {
        if (e.size() != names_.size()) {
            throw std::invalid_argument("exponent vector got the wrong length");
        }
        if (c.is_zero()) return;
        auto it = terms_.find(e);
        if (it == terms_.end()) {
            terms_.emplace(e, c);
        } else {
            it->second += c;
            if (it->second.is_zero()) terms_.erase(it);
        }
    }

    int Polynomial::total_degree() const {
        int best = -1;
        for (const auto& [e, c] : terms_) best = std::max(best, degree_of(e));
        return best;
    }

    Polynomial Polynomial::derivative(std::size_t i) const {
        if (i >= names_.size()) throw std::out_of_range("variable doesnt exist");
        Polynomial out(names_);
        for (const auto& [e, c] : terms_) {
            if (e[i] == 0) continue;
            Exponent f = e;
            f[i] -= 1;
            out.add_term(f, c*Rational(e[i]));
        }
        return out;
    }

    std::string Polynomial::str() const {

        std::vector<const Terms::value_type*> sorted;
        for (const auto& t : terms_) sorted.push_back(&t);
        std::sort(sorted.begin(), sorted.end(), [](auto* a, auto* b) {
            const int da = degree_of(a->first), db =degree_of(b->first);
            if (da != db) return da > db;
            return a->first > b->first;
        });

        std::vector<std::pair<Rational, std::string>> pieces;
        for (const auto* t :sorted){
            std::vector<std::string> factors;
            for (std::size_t i = 0; i < names_.size(); ++i) {
                factors.push_back(detail::format_power(names_[i], t->first[i]));
            }
            pieces.emplace_back(t->second, detail::join_function(factors));
        }
        return detail::format_sums(pieces);
    }

    Polynomial Polynomial::operator-() const {
        Polynomial out(names_);
        for (const auto& [e, c] : terms_) out.terms_.emplace(e, -c);
        return out;
    }

    Polynomial& Polynomial::operator+=(const Polynomial& o) {
        require_same_ring(o);
        for (const auto& [e, c] : o.terms_) add_term(e, c);
        return *this;
    }

    Polynomial & Polynomial::operator-=(const Polynomial& o) {
        require_same_ring(o);
        for (const auto& [e, c] : o.terms_) add_term(e, c);
        return *this;
    }

    Polynomial& Polynomial::operator*=(const Polynomial& o){
    require_same_ring(o);
    Polynomial out(names_);
    for (const auto& [e1, c1] : terms_){
        for (const auto&[e2, c2] : o.terms_){
            Exponent e = e1;
            for (std::size_t i = 0; i < e.size(); ++i ) e[i] += e2[i];
            out.add_term(e, c1 * c2);
        }
    }
    *this = std::move(out);
    return *this;
}
std::ostream& operator<<(std::ostream& os, const Polynomial& p) { return os << p.str(); }

}
