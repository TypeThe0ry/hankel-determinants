#include <algorithm>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <omp.h>

using U = uint64_t;
using Wide = __uint128_t;
constexpr U prime = (U{1} << 61) - 1;
constexpr U alternate = (U{1} << 31) - 1;
const std::string image[] = {"", "12", "23", "14", "32"};

static void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

static std::string expand(const std::string& word) {
    std::string result;
    result.reserve(2 * word.size());
    for (char letter : word) result += image[letter - '0'];
    return result;
}

static std::set<std::string> pair_language() {
    std::set<std::string> pairs;
    for (int letter = 1; letter <= 4; ++letter) pairs.insert(image[letter]);
    for (;;) {
        auto next = pairs;
        for (const auto& pair : pairs) next.insert(expand(pair).substr(1, 2));
        if (next == pairs) return pairs;
        pairs.swap(next);
    }
}

template<U P> struct Field {
    static U mul(U a, U b) {
        if constexpr (P == prime) {
            Wide product = Wide(a) * b;
            U reduced = (U(product) & P) + U(product >> 61);
            return reduced >= P ? reduced - P : reduced;
        } else {
            return (a * b) % P;
        }
    }
    static U sub(U a, U b) {
        U result = a + P - b;
        return result >= P ? result - P : result;
    }
    static U inv(U a) {
        require(a != 0, "inverse of zero");
        U result = 1;
        for (U exponent = P - 2; exponent; exponent >>= 1, a = mul(a, a))
            if (exponent & 1) result = mul(result, a);
        return result;
    }
};

template<U P> static U gaussian(const std::string& word, int k, int n) {
    using F = Field<P>;
    std::vector<U> matrix(size_t(n) * n);
    auto at = [&](int i, int j) -> U& { return matrix[size_t(i) * n + j]; };
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) at(i, j) = (word[k + i + j] - '0') % P;
    U det = 1;
    for (int c = 0; c < n; ++c) {
        int r = c;
        while (r < n && at(r, c) == 0) ++r;
        if (r == n) return 0;
        if (r != c) {
            for (int j = c; j < n; ++j) std::swap(at(r, j), at(c, j));
            det = F::sub(0, det);
        }
        const U pivot = at(c, c), inv = F::inv(pivot);
        det = F::mul(det, pivot);
        for (int i = c + 1; i < n; ++i) {
            const U factor = F::mul(at(i, c), inv);
            if (factor)
                for (int j = c + 1; j < n; ++j)
                    at(i, j) = F::sub(at(i, j), F::mul(factor, at(c, j)));
        }
    }
    return det;
}

static mpz_class bareiss(const std::string& word, int k, int n) {
    std::vector<mpz_class> matrix(size_t(n) * n);
    auto at = [&](int i, int j) -> mpz_class& { return matrix[size_t(i) * n + j]; };
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) at(i, j) = word[k + i + j] - '0';
    mpz_class previous = 1, value;
    int sign = 1;
    for (int c = 0; c + 1 < n; ++c) {
        int r = c;
        while (r < n && at(r, c) == 0) ++r;
        if (r == n) return 0;
        if (r != c) {
            for (int j = c; j < n; ++j) std::swap(at(r, j), at(c, j));
            sign = -sign;
        }
        const auto& pivot = at(c, c);
        for (int i = c + 1; i < n; ++i) {
            for (int j = c + 1; j < n; ++j) {
                mpz_mul(value.get_mpz_t(), pivot.get_mpz_t(), at(i, j).get_mpz_t());
                mpz_submul(value.get_mpz_t(), at(i, c).get_mpz_t(), at(c, j).get_mpz_t());
                require(mpz_divisible_p(value.get_mpz_t(), previous.get_mpz_t()),
                        "non-exact Bareiss division");
                mpz_divexact(at(i, j).get_mpz_t(), value.get_mpz_t(), previous.get_mpz_t());
            }
            at(i, c) = 0;
        }
        previous = pivot;
    }
    return sign * at(n - 1, n - 1);
}

struct Row {
    U digest = 0xcbf29ce484222325ULL;
    U first = 0;
    int zero_p = 0, zero_both = 0, zero_exact = 0, zero_denom = 0;
};
struct Strip {
    std::string pair;
    int anchor, begin, end;
    std::vector<Row> rows;
    std::string exceptions;
};

template<U P, U Q> static void wall(const std::string& word, int max_order, Strip& strip) {
    using F = Field<P>;
    const int count = strip.end - strip.begin;
    const int size = count + 2 * (max_order - 1);
    std::vector<U> previous(size), older(size + 2, 1), current(size), products(size + 1);
    for (int j = 0; j < size; ++j) previous[j] = (word[strip.begin + j] - '0') % P;
    strip.rows.resize(max_order + 1);
    for (int n = 1; n <= max_order; ++n) {
        auto& row = strip.rows[n];
        if (n > 1) {
            const int width = size - 2 * (n - 1);
            const U* denominator = older.data() + 2;
            products[0] = 1;
            bool has_zero = false;
            for (int j = 0; j < width; ++j) {
                has_zero |= denominator[j] == 0;
                products[j + 1] = F::mul(products[j], denominator[j] ? denominator[j] : 1);
            }
            U reciprocal = F::inv(products[width]);
            for (int j = width - 1; j >= 0; --j) {
                if (has_zero && denominator[j] == 0) {
                    ++row.zero_denom;
                    current[j] = gaussian<P>(word, strip.begin + j, n);
                    continue;
                }
                const U inverse = F::mul(products[j], reciprocal);
                reciprocal = F::mul(reciprocal, denominator[j]);
                const U numerator = F::sub(F::mul(previous[j], previous[j + 2]),
                                           F::mul(previous[j + 1], previous[j + 1]));
                current[j] = F::mul(numerator, inverse);
            }
            older.swap(previous);
            previous.swap(current);
        }
        row.first = previous[0];
        for (int j = 0; j < count; ++j) {
            const U residue = previous[j];
            row.digest = (row.digest ^ residue) * 0x100000001b3ULL;
            if (residue != 0) continue;
            ++row.zero_p;
            const int k = strip.begin + j;
            const U next = gaussian<Q>(word, k, n);
            strip.exceptions += strip.pair + '\t' + std::to_string(k) + '\t' +
                std::to_string(n) + '\t' + std::to_string(next) + '\t';
            if (next != 0) {
                strip.exceptions += "-\n";
            } else {
                ++row.zero_both;
                const auto exact = bareiss(word, k, n);
                row.zero_exact += exact == 0;
                require(mpz_divisible_ui_p(exact.get_mpz_t(), P) &&
                        mpz_divisible_ui_p(exact.get_mpz_t(), Q), "fallback residues disagree");
                strip.exceptions += exact.get_str() + '\n';
            }
        }
    }
}

int main(int argc, char** argv) try {
    require(argc == 5 || argc == 6, "usage: certify N threads strips_per_pair output_dir [stress]");
    const int max_order = std::stoi(argv[1]), threads = std::stoi(argv[2]);
    const int parts = std::stoi(argv[3]);
    const std::string output = argv[4];
    const bool stress = argc == 6;
    require(!stress || std::string(argv[5]) == "stress", "invalid mode");
    require(max_order >= 1 && max_order <= 131072 && threads >= 1 &&
            parts >= 1 && parts <= 32 && (!stress || max_order <= 16), "invalid size");
    U lucas = 4;
    for (int j = 0; j < 59; ++j) lucas = Field<prime>::sub(Field<prime>::mul(lucas, lucas), 2);
    require(lucas == 0, "Lucas-Lehmer check failed");
    for (U j = 2; j * j <= alternate; ++j) require(alternate % j != 0, "alternate is composite");
    int block = 1, depth = 0;
    while (block < 2 * max_order - 1) { block *= 2; ++depth; }
    require(parts <= block, "more strips than offsets");
    std::string seed = "1";
    for (int j = 0; j < 5; ++j) seed = expand(seed);
    require(seed.find_first_of('1') != std::string::npos && seed.find_first_of('2') != std::string::npos &&
            seed.find_first_of('3') != std::string::npos && seed.find_first_of('4') != std::string::npos,
            "missing letter in seed");
    const auto pairs = pair_language();
    std::vector<std::string> words;
    std::vector<Strip> strips;
    std::ofstream contexts(output + "/contexts.tsv");
    contexts << "pair\tanchor\tdepth\tblock\n";
    for (const auto& pair : pairs) {
        size_t position = seed.find(pair);
        require(position != std::string::npos, "missing pair in seed");
        contexts << pair << '\t' << position << '\t' << depth << '\t' << block << '\n';
        std::string word = pair;
        for (int j = 0; j < depth; ++j) word = expand(word);
        words.push_back(std::move(word));
        for (int part = 0; part < parts; ++part)
            strips.push_back({pair, int(position), block * part / parts, block * (part + 1) / parts, {}, {}});
    }
    contexts.close();
    require(bool(contexts), "contexts write failed");
    std::vector<std::string> errors(strips.size());
    #pragma omp parallel for schedule(static, 1) num_threads(threads)
    for (int j = 0; j < int(strips.size()); ++j) {
        try {
            if (stress) wall<2, 3>(words[j / parts], max_order, strips[j]);
            else wall<prime, alternate>(words[j / parts], max_order, strips[j]);
        } catch (const std::exception& error) { errors[j] = error.what(); }
    }
    for (const auto& error : errors) require(error.empty(), error.c_str());
    std::ofstream ledger(output + "/wall.tsv"), exceptions(output + "/exceptions.tsv");
    ledger << "pair\tanchor\tbegin\tend\tn\tfirst_residue\trow_digest_hex\tzero_p\tzero_both\tzero_exact\tzero_denom\n";
    exceptions << "pair\toffset\tn\tresidue_q\texact_H\n";
    U z1 = 0, z2 = 0, z3 = 0, zd = 0, updates = 0;
    int first_zero_order = max_order + 1;
    for (const auto& strip : strips) {
        exceptions << strip.exceptions;
        for (int n = 1; n <= max_order; ++n) {
            const auto& r = strip.rows[n];
            ledger << strip.pair << '\t' << strip.anchor << '\t' << strip.begin << '\t' << strip.end
                   << '\t' << n << '\t' << r.first << '\t' << std::hex << r.digest << std::dec
                   << '\t' << r.zero_p << '\t' << r.zero_both << '\t' << r.zero_exact << '\t' << r.zero_denom << '\n';
            z1 += r.zero_p; z2 += r.zero_both; z3 += r.zero_exact; zd += r.zero_denom;
            if (n > 1) updates += strip.end - strip.begin + 2 * (max_order - n);
            if (r.zero_exact) first_zero_order = std::min(first_zero_order, n);
        }
    }
    ledger.close(); exceptions.close();
    require(bool(ledger) && bool(exceptions), "ledger write failed");
    std::cout << "n=" << max_order << " B=" << block << " depth=" << depth << " pairs=" << pairs.size()
              << " strips=" << strips.size() << " primary=" << (stress ? 2 : prime)
              << " alternate=" << (stress ? 3 : alternate) << '\n'
              << "candidate_cells=" << U(block) * pairs.size() * max_order << " recurrence_cells=" << updates
              << " zero_p=" << z1 << " zero_both=" << z2 << " zero_exact=" << z3
              << " zero_denom=" << zd << " certified_N=" << first_zero_order - 1 << '\n';
    if (stress) require(z1 > 0 && z2 > 0 && zd > 0, "stress did not exercise all fallbacks");
    return z3 != 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 2;
}
