#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>

using U = uint64_t;
constexpr U q = 1000000007, p = 2305843009213693951;

static void require(bool ok, const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

static unsigned a(U index) {
    constexpr unsigned transition[4][2] = {{0, 1}, {1, 2}, {0, 3}, {2, 1}};
    unsigned state = 0;
    for (int bit = 63 - __builtin_clzll(index | 1); bit >= 0; --bit)
        state = transition[state][(index >> bit) & 1];
    return state + 1;
}

template<U P> static U multiply(U x, U y) {
    if constexpr (P == q) return x * y % P;
    else return (__uint128_t(x) * y) % P;
}

template<U P> static U inverse(U x) {
    U power = P - 2, result = 1;
    for (; power; power >>= 1, x = multiply<P>(x, x))
        if (power & 1) result = multiply<P>(result, x);
    return result;
}

template<U P> static U subtract(U x, U y) {
    U diff = x + P - y;
    return diff >= P ? diff - P : diff;
}

// Moment Gram-Schmidt in a monic orthogonal polynomial basis.
// A zero norm immediately disproves nonvanishing of at least one tested order.
template<U P> static std::vector<U> determinants(U k, int order) {
    std::vector<U> moment(2 * order - 1), poly(order + 1), prev(order + 1), next(order + 1);
    std::vector<U> det(order + 1);
    for (int j = 0; j < int(moment.size()); ++j) moment[j] = a(k + j);
    poly[0] = det[0] = 1;
    U inv_prev_norm = 0;
    for (int j = 0; j < order; ++j) {
        // (P-1)*4*(j+1) fits uint64 for q, uint128 for p.
        using Sum = std::conditional_t<P == q, U, __uint128_t>;
        Sum dot = 0, shifted_dot = 0;
        for (int i = 0; i <= j; ++i) dot += Sum(poly[i]) * moment[i + j];
        U norm = dot % P;
        if (norm == 0) throw std::runtime_error("zero norm n=" + std::to_string(j + 1));
        det[j + 1] = multiply<P>(det[j], norm);
        if (j + 1 == order) break;
        for (int i = 0; i <= j; ++i) shifted_dot += Sum(poly[i]) * moment[i + j + 1];
        U inv_norm = inverse<P>(norm);
        U alpha = (multiply<P>(shifted_dot % P, inv_norm) + (j ? poly[j - 1] : 0)) % P;
        U beta = multiply<P>(norm, inv_prev_norm);
        next[0] = subtract<P>(subtract<P>(0, multiply<P>(alpha, poly[0])), multiply<P>(beta, prev[0]));
        for (int i = 1; i < j; ++i)
            next[i] = subtract<P>(subtract<P>(poly[i - 1], multiply<P>(alpha, poly[i])),
                                  multiply<P>(beta, prev[i]));
        if (j) next[j] = subtract<P>(poly[j - 1], alpha);
        next[j + 1] = 1;
        prev.swap(poly);
        poly.swap(next);
        inv_prev_norm = inv_norm;
    }
    return det;
}

struct Strip {
    std::string pair;
    int anchor, begin, end;
    std::vector<U> first{1};
};
struct Sample {
    U k;
    int order, primary_matches;
    const std::vector<U>* expected;
    U q_residue = 0, p_residue = 0;
    std::string error;
};

int main(int argc, char** argv) try {
    require(argc == 5, "usage: recheck N threads wall.tsv samples.tsv");
    const int order = std::stoi(argv[1]), threads = std::stoi(argv[2]);
    require(order >= 1024 && order <= 131072 && threads > 0, "invalid arguments");
    for (U d = 2; d*d <= q; ++d) require(q % d != 0, "q is composite");
    int block = 1;
    while (block < 2 * order - 1) block *= 2;
    std::ifstream ledger(argv[3]);
    std::string line;
    require(bool(std::getline(ledger, line)) && line == "pair\tanchor\tbegin\tend\tn\tfirst_residue\trow_digest_hex\tzero_p\tzero_both\tzero_exact\tzero_denom", "bad wall header");
    std::vector<Strip> strips;
    while (std::getline(ledger, line)) {
        std::istringstream fields(line);
        std::string pair, digest;
        int anchor, begin, end, n, z1, z2, z3, zd;
        U first;
        require(bool(fields >> pair >> anchor >> begin >> end >> n >> first >> digest >> z1 >> z2 >> z3 >> zd), "bad wall row");
        require(begin >= 0 && begin < end && end <= block && anchor >= 0 && anchor < 31 && z3 == 0 && first < p, "invalid wall row");
        if (n == 1) {
            if (!strips.empty()) {
                require(int(strips.back().first.size()) == order + 1, "truncated strip");
                if (strips.back().pair == pair) require(strips.back().end == begin, "strip gap");
                else require(strips.back().pair < pair && strips.back().end == block && begin == 0, "pair gap");
            } else require(begin == 0, "initial gap");
            U k = U(anchor) * block + begin;
            require(pair.size() == 2 && pair[0] == '0' + a(anchor) && pair[1] == '0' + a(anchor + 1)
                    && first == a(k), "automaton validation mismatch");
            strips.push_back({pair, anchor, begin, end, {1}});
        }
        require(!strips.empty(), "missing n=1 row");
        auto& s = strips.back();
        require(s.pair == pair && s.anchor == anchor && s.begin == begin && s.end == end && int(s.first.size()) == n,
                "bad row sequence");
        s.first.push_back(first);
    }
    require(strips.size() >= 9 && strips.back().end == block && int(strips.back().first.size()) == order + 1,
            "truncated wall ledger");
    std::vector<std::string> names;
    std::vector<Sample> samples;
    for (size_t i = 0; i < strips.size(); ++i) {
        const auto& s = strips[i];
        if (s.begin == 0) names.push_back(s.pair);
        const bool top = (s.pair == "21" && s.begin == block / 2) || (s.pair == "41" && s.begin == 0);
        const int sample_order = top ? order : (s.begin == 0 ? std::min(order, 8192) : 1024);
        const U k = U(s.anchor) * block + s.begin;
        samples.push_back({k, sample_order, 1024, &s.first, 0, 0, {}});
        if (s.end - s.begin > 1) samples.push_back({U(s.anchor) * block + s.end - 1, 1024, 0, nullptr, 0, 0, {}});
    }
    require(names == std::vector<std::string>{"12", "14", "21", "22", "23", "31", "32", "41", "42"},
            "missing pair names");
    #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
    for (int i = 0; i < int(samples.size()); ++i) {
        auto& s = samples[i];
        try {
            s.q_residue = determinants<q>(s.k, s.order).back();
            if (s.primary_matches) {
                auto values = determinants<p>(s.k, s.primary_matches);
                for (int n = 1; n <= s.primary_matches; ++n)
                    require(values[n] == (*s.expected)[n], "primary residue mismatch");
                s.p_residue = values.back();
            }
        } catch (const std::exception& e) { s.error = e.what(); }
    }
    U orders = 0, primary = 0, top = 0;
    std::ofstream out(argv[4]);
    out << "k\tq_max_order\tH_mod_q_at_max_order\tp_matching_orders\tH_mod_p_at_last_match\n";
    for (const auto& s : samples) {
        if (!s.error.empty()) throw std::runtime_error("k=" + std::to_string(s.k) + ": " + s.error);
        out << s.k << '\t' << s.order << '\t' << s.q_residue << '\t' << s.primary_matches << '\t';
        if (s.primary_matches) out << s.p_residue;
        else out << '-';
        out << '\n';
        orders += s.order;
        primary += s.primary_matches;
        top += s.order == order;
    }
    out.close();
    require(bool(out) && (order <= 8192 || top == 2), "failed samples output or no top-order recheck");
    std::cout << "prime=" << q << " starts=" << samples.size() << " nonzero_order_start_cells=" << orders
              << " max_order=" << order << " max_order_starts=" << top << " primary_residue_matches=" << primary << '\n';
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
