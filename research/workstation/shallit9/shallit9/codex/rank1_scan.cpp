// Exact Hankel determinants for 1 <= n <= 48 and 0 <= k <= 300.
#include <gmpxx.h>

#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Integer = mpz_class;
using Matrix = std::vector<std::vector<Integer>>;

Integer determinant(Matrix matrix) {
    const int n = static_cast<int>(matrix.size());
    if (n == 0) return 1;
    Integer previous = 1, numerator;
    int sign = 1;
    for (int col = 0; col < n - 1; ++col) {
        int pivot_row = col;
        while (pivot_row < n && matrix[pivot_row][col] == 0) ++pivot_row;
        if (pivot_row == n) return 0;
        if (pivot_row != col) {
            std::swap(matrix[pivot_row], matrix[col]);
            sign = -sign;
        }
        const Integer& pivot = matrix[col][col];
        for (int row = col + 1; row < n; ++row) {
            for (int j = col + 1; j < n; ++j) {
                mpz_mul(numerator.get_mpz_t(), pivot.get_mpz_t(), matrix[row][j].get_mpz_t());
                mpz_submul(numerator.get_mpz_t(), matrix[row][col].get_mpz_t(),
                           matrix[col][j].get_mpz_t());
                if (!mpz_divisible_p(numerator.get_mpz_t(), previous.get_mpz_t())) {
                    throw std::runtime_error("inexact Bareiss division");
                }
                mpz_divexact(matrix[row][j].get_mpz_t(), numerator.get_mpz_t(), previous.get_mpz_t());
            }
            matrix[row][col] = 0;
        }
        previous = pivot;
    }
    return sign * matrix.back().back();
}

Matrix hankel(const std::vector<int>& sequence, int n, int k) {
    Matrix result(n, std::vector<Integer>(n));
    for (int row = 0; row < n; ++row) {
        for (int col = 0; col < n; ++col) {
            result[row][col] = sequence.at(k + row + col);
        }
    }
    return result;
}

int main() {
    constexpr int nmax = 48, kmax = 300, length = kmax + 2 * nmax - 1;
    std::vector<int> a;
    int letter;
    while (std::cin >> letter) {
        if (letter < 1 || letter > 4) throw std::runtime_error("invalid letter");
        a.push_back(letter);
    }
    if (!std::cin.eof() || a.size() != length) throw std::runtime_error("invalid prefix length");
    std::vector<int> d, second_difference;
    for (int x : a) d.push_back(2 * x - 5);
    for (int i = 0; i + 2 < length; ++i) {
        second_difference.push_back(a[i + 2] - 2 * a[i + 1] + a[i]);
    }

    std::cout << "n,k,A,B,H,gcd\n";
    std::size_t checked = 0;
    for (int n = 1; n <= nmax; ++n) {
        const Integer scale = Integer(1) << (n - 1);
        for (int k = 0; k <= kmax; ++k) {
            const Integer A = determinant(hankel(d, n, k));
            const Integer B = scale * determinant(hankel(second_difference, n - 1, k));
            const Integer H = determinant(hankel(a, n, k));
            if (A + 5 * B != 2 * scale * H) {
                throw std::runtime_error("rank-one mismatch at (n,k)=(" +
                                         std::to_string(n) + "," + std::to_string(k) + ")");
            }
            Integer common;
            mpz_gcd(common.get_mpz_t(), A.get_mpz_t(), B.get_mpz_t());
            std::cout << n << ',' << k << ',' << A << ',' << B << ',' << H << ',' << common << '\n';
            ++checked;
        }
    }
    if (!std::cout) throw std::runtime_error("writing table failed");
    std::cerr << "exact identities checked: " << checked << '\n';
}
