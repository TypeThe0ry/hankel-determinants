#include <gmpxx.h>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = mpz_class;
using Row = std::vector<Integer>;
using Wall = std::vector<Row>;
constexpr int N = 96;

Integer bareiss(const std::vector<int>& sequence, int n, int k) {
    Wall work(n, Row(n));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) work[i][j] = sequence[k + i + j];
    Integer previous = 1, value;
    int sign = 1;
    for (int j = 0; j + 1 < n; ++j) {
        int r = j;
        while (r < n && work[r][j] == 0) ++r;
        if (r == n) return 0;
        if (r != j) {
            std::swap(work[r], work[j]);
            sign = -sign;
        }
        const Integer& pivot = work[j][j];
        for (int i = j + 1; i < n; ++i) {
            for (int c = j + 1; c < n; ++c) {
                value = pivot * work[i][c] - work[i][j] * work[j][c];
                if (!mpz_divisible_p(value.get_mpz_t(), previous.get_mpz_t()))
                    throw std::runtime_error("nonintegral Bareiss division");
                mpz_divexact(work[i][c].get_mpz_t(), value.get_mpz_t(), previous.get_mpz_t());
            }
        }
        previous = pivot;
    }
    return sign * work[n - 1][n - 1];
}

Wall condense(const std::vector<int>& sequence, int top, const char* label) {
    Wall wall(top + 1);
    wall[0] = Row(sequence.size() + 2, 1);
    wall[1] = Row(sequence.begin(), sequence.end());
    int fallbacks = 0;
    Integer numerator;
    for (int n = 2; n <= top; ++n) {
        wall[n].resize(wall[n - 1].size() - 2);
        for (size_t k = 0; k < wall[n].size(); ++k) {
            const auto& previous = wall[n - 1];
            const auto& denominator = wall[n - 2][k + 2];
            if (denominator == 0) {
                wall[n][k] = bareiss(sequence, n, k);
                ++fallbacks;
                continue;
            }
            numerator = previous[k] * previous[k + 2] - previous[k + 1] * previous[k + 1];
            if (!mpz_divisible_p(numerator.get_mpz_t(), denominator.get_mpz_t()))
                throw std::runtime_error("nonintegral condensation division");
            mpz_divexact(wall[n][k].get_mpz_t(), numerator.get_mpz_t(), denominator.get_mpz_t());
        }
    }
    std::cerr << label << " fallbacks=" << fallbacks << '\n';
    return wall;
}

int main(int argc, char** argv) {
    if (argc != 3) throw std::runtime_error("expected prefix file and maximum k");
    const int K = std::stoi(argv[2]);
    if (K < 0) throw std::runtime_error("expected nonnegative maximum k");
    const int L = K + 2 * N - 1;
    std::ifstream input(argv[1]);
    std::vector<int> a(L), d(L), delta(L - 2);
    for (int& x : a)
        if (!(input >> x) || x < 1 || x > 4) throw std::runtime_error("invalid prefix");
    int extra;
    if (input >> extra) throw std::runtime_error("extra prefix terms");
    for (int i = 0; i < L; ++i) d[i] = 2 * a[i] - 5;
    for (int i = 0; i + 2 < L; ++i) delta[i] = a[i + 2] - 2 * a[i + 1] + a[i];
    const auto A = condense(d, N, "A");
    const auto beta = condense(delta, N - 1, "beta");
    const auto H = condense(a, N, "H");
    std::cout << "n,k,A,B,H\n";
    size_t checked = 0;
    for (int k = 0; k <= K; ++k) {
        for (int n = 1; n <= N; ++n) {
            const Integer B = beta[n - 1][k] << (n - 1);
            const Integer scaled_H = H[n][k] << n;
            if (A[n][k] + 5 * B != scaled_H) throw std::runtime_error("rank-one mismatch");
            std::cout << n << ',' << k << ',' << A[n][k] << ',' << B << ',' << H[n][k] << '\n';
            ++checked;
        }
    }
    std::cerr << "GMP " << gmp_version << " rank-one identities=" << checked << '\n';
}
