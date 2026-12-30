#include <algorithm>
#include <bit>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include <gmpxx.h>

using u32 = std::uint32_t;
using u64 = std::uint64_t;
using Row = std::vector<mpz_class>;
using Wall = std::vector<Row>;

static constexpr int morph[5][2] = {{0,0}, {1,2}, {2,3}, {1,4}, {3,2}};

static std::vector<u32> prefix_by_substitution(int length) {
    std::vector<u32> a{1};
    while (int(a.size()) < length) {
        std::vector<u32> next;
        next.reserve(2*a.size());
        for (u32 value : a) {
            next.push_back(morph[value][0]);
            next.push_back(morph[value][1]);
        }
        a.swap(next);
    }
    a.resize(length);
    return a;
}

static std::vector<u32> prefix_by_index(int length) {
    std::vector<u32> a(length);
    for (unsigned i = 0; i < a.size(); ++i) {
        u32 state = 1;
        for (int bit = int(std::bit_width(i)) - 1; bit >= 0; --bit) {
            const u32 transitions[2][5] = {{0,1,2,1,3}, {0,2,3,4,2}};
            state = transitions[(i >> bit) & 1][state];
        }
        a[i] = state;
    }
    return a;
}

static mpz_class bareiss(const u32* a, int n) {
    Wall matrix(n, Row(n));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) matrix[i][j] = a[i+j];
    int sign = 1;
    mpz_class previous = 1;
    for (int i = 0; i < n-1; ++i) {
        int pivot = i;
        while (pivot < n && matrix[pivot][i] == 0) ++pivot;
        if (pivot == n) return 0;
        if (i != pivot) {
            matrix[i].swap(matrix[pivot]);
            sign = -sign;
        }
        for (int r = i+1; r < n; ++r) {
            for (int c = i+1; c < n; ++c) {
                mpz_class numerator = matrix[i][i]*matrix[r][c] - matrix[r][i]*matrix[i][c];
                if (!mpz_divisible_p(numerator.get_mpz_t(), previous.get_mpz_t()))
                    throw std::runtime_error("non-exact Bareiss division");
                mpz_divexact(matrix[r][c].get_mpz_t(), numerator.get_mpz_t(), previous.get_mpz_t());
            }
        }
        previous = matrix[i][i];
    }
    return sign*matrix.back().back();
}

static Wall exact_wall(const std::vector<u32>& a, int nmax, int kmax) {
    Wall wall(nmax+1);
    Row prev2(a.size()+2, 1), prev(a.begin(), a.end());
    wall[1].assign(prev.begin(), prev.begin()+kmax+1);
    unsigned long long fallbacks = 0;
    for (int n = 2; n <= nmax; ++n) {
        Row row(kmax+1+2*(nmax-n));
        int bad = 0;
        #pragma omp parallel for schedule(static) reduction(+:fallbacks) reduction(|:bad)
        for (int k = 0; k < int(row.size()); ++k) {
            const mpz_class& denominator = prev2[k+2];
            if (denominator == 0) {
                row[k] = bareiss(a.data()+k, n);
                ++fallbacks;
                continue;
            }
            mpz_class numerator = prev[k]*prev[k+2] - prev[k+1]*prev[k+1];
            if (!mpz_divisible_p(numerator.get_mpz_t(), denominator.get_mpz_t())) {
                bad = 1;
                continue;
            }
            mpz_divexact(row[k].get_mpz_t(), numerator.get_mpz_t(), denominator.get_mpz_t());
        }
        if (bad) throw std::runtime_error("non-exact Desnanot-Jacobi division");
        wall[n].assign(row.begin(), row.begin()+kmax+1);
        prev2.swap(prev);
        prev.swap(row);
    }
    std::cerr << "Exact integer wall finished; Bareiss fallbacks=" << fallbacks << '\n';
    return wall;
}

struct Field {
    const u64 p, reciprocal, twice_square;
    explicit Field(u64 p) : p(p), reciprocal(UINT64_MAX/p), twice_square(2*p*p) {}

    u32 reduce(u64 x) const {
        const u64 quotient = (static_cast<__uint128_t>(x)*reciprocal) >> 64;
        x -= quotient*p;
        return x >= p ? x-p : x;
    }

    u32 inverse(u32 a) const {
        // Extended Euclid. Here 0 < a < p and p is prime.
        std::int64_t r = p, next_r = a, t = 0, next_t = 1;
        while (next_r != 0) {
            const auto q = r/next_r;
            r -= q*next_r;
            t -= q*next_t;
            std::swap(r, next_r);
            std::swap(t, next_t);
        }
        return t < 0 ? t+p : t;
    }
};

static u32 gaussian(const u32* a, int n, const Field& f) {
    std::vector<std::vector<u32>> matrix(n, std::vector<u32>(n));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) matrix[i][j] = a[i+j] % f.p;
    u32 det = 1;
    for (int i = 0; i < n; ++i) {
        int pivot = i;
        while (pivot < n && !matrix[pivot][i]) ++pivot;
        if (pivot == n) return 0;
        if (pivot != i) {
            matrix[i].swap(matrix[pivot]);
            det = f.p-det;
        }
        det = f.reduce(u64(det)*matrix[i][i]);
        const u32 inv = f.inverse(matrix[i][i]);
        for (int r = i+1; r < n; ++r) {
            const u32 scale = f.reduce(u64(matrix[r][i])*inv);
            if (scale == 0) continue;
            for (int c = i+1; c < n; ++c)
                matrix[r][c] = f.reduce(f.twice_square + matrix[r][c] - u64(scale)*matrix[i][c]);
        }
    }
    return det;
}

static int modular_column(const u32* moments, int nmax, const Field& f,
                          std::vector<u32>& determinants) {
    std::vector<u32> previous(nmax+1), current(nmax+1), next(nmax+1);
    current[0] = 1;
    u32 inverse_prev_norm = 0;
    u32 det = 1;
    for (int j = 0; j < nmax; ++j) {
        u64 norm_sum = 0, shift_sum = 0;
        for (int i = 0; i <= j; ++i) {
            norm_sum += u64(current[i])*moments[i+j];
            if (j+1 < nmax) shift_sum += u64(current[i])*moments[i+j+1];
        }
        const u32 norm = f.reduce(norm_sum);
        if (!norm) {
            determinants[j+1] = 0;
            for (int n = j+2; n <= nmax; ++n) determinants[n] = gaussian(moments, n, f);
            return nmax-j;
        }
        det = f.reduce(u64(det)*norm);
        determinants[j+1] = det;
        if (j+1 == nmax) break;
        const u32 inverse_norm = f.inverse(norm);
        const u32 alpha = f.reduce(u64(f.reduce(shift_sum))*inverse_norm + (j ? current[j-1] : 0));
        const u32 beta = f.reduce(u64(norm)*inverse_prev_norm);
        next[0] = f.reduce(f.twice_square - u64(alpha)*current[0] - u64(beta)*previous[0]);
        for (int i = 1; i < j; ++i)
            next[i] = f.reduce(f.twice_square + current[i-1] - u64(alpha)*current[i] - u64(beta)*previous[i]);
        if (j) next[j] = f.reduce(f.p + current[j-1] - alpha);
        next[j+1] = 1;
        previous.swap(current);
        current.swap(next);
        inverse_prev_norm = inverse_norm;
    }
    return 0;
}

static bool prime_by_trial(u32 n) {
    if (n < 2 || n % 2 == 0) return n == 2;
    for (u32 d = 3; u64(d)*d <= n; d += 2)
        if (n % d == 0) return false;
    return true;
}

static void verify(const Wall& wall, const std::vector<u32>& a, int nmax, int kmax, int first_k) {
    // B_n=(4 sqrt(n))^n. Comparing (P/2)^2>B_n^2 uses integers only.
    std::vector<mpz_class> four_bound_squared(nmax+1);
    for (int n = 1; n <= nmax; ++n) {
        mpz_ui_pow_ui(four_bound_squared[n].get_mpz_t(), 16UL*n, n);
        four_bound_squared[n] *= 4;
        for (int k = 0; k <= kmax; ++k)
            if (4*wall[n][k]*wall[n][k] > four_bound_squared[n])
                throw std::runtime_error("integer value exceeds Hadamard bound");
    }
    mpz_class product = 1;
    u64 comparisons = 0, fallback_cells = 0;
    int primes = 0, ceiling = nmax;
    for (u32 p = 2147483647; ceiling > 0; p -= 2) {
        if (!prime_by_trial(p)) continue;
        Field field(p);
        unsigned long long bad_cells = 0, fallbacks = 0;
        #pragma omp parallel for schedule(static) reduction(+:bad_cells,fallbacks)
        for (int k = 0; k <= kmax; ++k) {
            std::vector<u32> residues(ceiling+1);
            fallbacks += modular_column(a.data()+k, ceiling, field, residues);
            for (int n = 1; n <= ceiling; ++n) {
                if (residues[n] != mpz_fdiv_ui(wall[n][k].get_mpz_t(), p)) {
                    #pragma omp critical
                    std::cerr << "MISMATCH n=" << n << " k=" << k+first_k << " p=" << p << '\n';
                    ++bad_cells;
                }
            }
        }
        if (bad_cells) throw std::runtime_error("modular comparison failed");
        product *= p;
        mpz_class product_squared = product*product;
        ++primes;
        comparisons += u64(ceiling)*(kmax+1);
        fallback_cells += fallbacks;
        const int last_ceiling = ceiling;
        while (ceiling && product_squared > four_bound_squared[ceiling]) --ceiling;
        std::cerr << "p=" << p << " compared n<= " << last_ceiling << " certified highest rows="
                  << (nmax - ceiling) << " remaining max n=" << ceiling
                  << " pivot-zero tail cells=" << fallbacks << '\n';
    }
    std::cerr << "Certified " << u64(nmax)*(kmax+1) << " signed integers by " << comparisons
              << " modular comparisons across " << primes << " primes; pivot-zero tail cells="
              << fallback_cells << '\n';
}

int main(int argc, char** argv) {
    try {
        if (argc != 3 && argc != 4) throw std::runtime_error("usage: valuation_wall NMAX KMAX [KMIN]");
        const int nmax = std::stoi(argv[1]), last_k = std::stoi(argv[2]);
        const int first_k = argc == 4 ? std::stoi(argv[3]) : 0;
        if (nmax < 1 || nmax > 4096 || first_k < 0 || last_k < first_k || last_k > 1000000)
            throw std::runtime_error("require 1<=NMAX<=4096 and 0<=KMIN<=KMAX<=1000000");
        const int kmax = last_k-first_k;
        const int length = last_k+2*nmax-1;
        auto a = prefix_by_substitution(length);
        auto reference = prefix_by_index(length);
        if (a != reference) throw std::runtime_error("sequence mismatch");
        a.erase(a.begin(), a.begin()+first_k);
        reference.erase(reference.begin(), reference.begin()+first_k);
        std::cerr << "N=" << nmax << " K=" << first_k << ".." << last_k
                  << " independently matched prefix length=" << length << '\n';
        const Wall wall = exact_wall(a, nmax, kmax);
        verify(wall, reference, nmax, kmax, first_k);
        std::ios::sync_with_stdio(false);
        std::cout << "n\tk\tH\tv2\tv3\tv5\tv7\n";
        unsigned zeros = 0;
        const Row primes = {2,3,5,7};
        for (int n = 1; n <= nmax; ++n) {
            for (int k = 0; k <= kmax; ++k) {
                const auto& h = wall[n][k];
                std::cout << n << '\t' << k+first_k << '\t' << h.get_str();
                if (h == 0) {
                    ++zeros;
                    std::cout << "\tinf\tinf\tinf\tinf\n";
                    continue;
                }
                mpz_class discarded;
                for (const auto& p : primes)
                    std::cout << '\t' << mpz_remove(discarded.get_mpz_t(), h.get_mpz_t(), p.get_mpz_t());
                std::cout << '\n';
            }
        }
        std::cout.flush();
        if (!std::cout) throw std::runtime_error("output error");
        std::cerr << "Output finished; integer zero cells=" << zeros << '\n';
    } catch (const std::exception& ex) {
        std::cerr << ex.what() << '\n';
        return 1;
    }
}
