#include <gmpxx.h>
#include <algorithm>
#include <atomic>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using Integer = mpz_class;
constexpr int N = 96;
constexpr int K = 1024;

int term(int index) {
    constexpr int next[5][2] = {{0, 0}, {1, 2}, {2, 3}, {1, 4}, {3, 2}};
    int state = 1;
    for (int bit = 1 << 10; bit != 0; bit >>= 1) state = next[state][(index & bit) != 0];
    return state;
}

// With first-nonzero row pivoting, a leading order m is singular if a pivot
// needed in its first m columns lies below row m. See REPORT5 for the argument.
std::vector<Integer> leading(const std::vector<int>& sequence, int start) {
    std::vector<Integer> work(N * N), determinants(N + 1);
    std::vector<Integer*> row;
    for (int i = 0; i < N; ++i) {
        row.push_back(work.data() + i * N);
        for (int j = 0; j < N; ++j) row[i][j] = sequence[start + i + j];
    }
    int sign = 1, minimum_order = 0;
    Integer previous = 1, value;
    for (int j = 0; j < N; ++j) {
        int r = j;
        while (r < N && row[r][j] == 0) ++r;
        if (r == N) break;
        minimum_order = std::max(minimum_order, r + 1);
        if (r != j) {
            std::swap(row[r], row[j]);
            sign = -sign;
        }
        const Integer& pivot = row[j][j];
        if (j + 1 >= minimum_order) determinants[j + 1] = sign * pivot;
        for (int i = j + 1; i < N; ++i) {
            for (int c = j + 1; c < N; ++c) {
                mpz_mul(value.get_mpz_t(), pivot.get_mpz_t(), row[i][c].get_mpz_t());
                mpz_submul(value.get_mpz_t(), row[i][j].get_mpz_t(), row[j][c].get_mpz_t());
                mpz_divexact(row[i][c].get_mpz_t(), value.get_mpz_t(), previous.get_mpz_t());
            }
        }
        previous = pivot;
    }
    return determinants;
}

struct Cell { Integer A, B, H; };

int main(int argc, char** argv) {
    if (argc != 4) throw std::runtime_error("expected prefix, table, threads");
    std::vector<int> a(K + 2 * N - 1), d(a.size()), shifted(a.size());
    std::ifstream prefix(argv[1]);
    for (size_t i = 0; i < d.size(); ++i) {
        const int letter = term(i);
        int actual;
        if (!(prefix >> actual) || letter != actual) throw std::runtime_error("prefix mismatch");
        a[i] = letter;
        d[i] = 2 * letter - 5;
        shifted[i] = letter - 2;
    }
    int extra;
    if (prefix >> extra) throw std::runtime_error("extra prefix terms");
    std::ifstream table(argv[2]);
    std::string line;
    if (!std::getline(table, line) || line != "n,k,A,B,H") throw std::runtime_error("invalid header");
    std::vector<std::vector<Cell>> cells(K + 1, std::vector<Cell>(N + 1));
    for (int k = 0; k <= K; ++k) {
        for (int n = 1; n <= N; ++n) {
            if (!std::getline(table, line)) throw std::runtime_error("missing cell");
            std::replace(line.begin(), line.end(), ',', ' ');
            std::istringstream fields(line);
            int actual_n, actual_k;
            auto& [A, B, H] = cells[k][n];
            if (!(fields >> actual_n >> actual_k >> A >> B >> H) || actual_n != n || actual_k != k ||
                (fields >> extra)) throw std::runtime_error("invalid cell");
        }
    }
    if (std::getline(table, line)) throw std::runtime_error("extra cells");
    const int worker_count = std::stoi(argv[3]);
    if (worker_count < 1) throw std::runtime_error("expected positive thread count");
    std::atomic<int> next{0}, checked{0};
    std::atomic<bool> mismatch{false};
    auto worker = [&]() {
        for (int k = next++; k <= K && !mismatch; k = next++) {
            const auto A = leading(d, k);
            const auto shifted_det = leading(shifted, k);
            const auto H = leading(a, k);
            for (int n = 1; n <= N; ++n) {
                // D+J = 2 Hankel(a-2), and det(D+J) = A+B.
                const Integer B = (shifted_det[n] << n) - A[n];
                const Integer scaled_H = H[n] << n;
                if (A[n] != cells[k][n].A || B != cells[k][n].B || H[n] != cells[k][n].H ||
                    A[n] + 5 * B != scaled_H) {
                    mismatch = true;
                    std::cerr << "mismatch n=" << n << " k=" << k << '\n';
                    return;
                }
                ++checked;
            }
        }
    };
    std::vector<std::thread> workers;
    for (int i = 0; i < worker_count; ++i) workers.emplace_back(worker);
    for (auto& thread : workers) thread.join();
    if (mismatch || checked != N * (K + 1)) return 1;
    std::cout << "GMP " << gmp_version << " automaton prefix=" << d.size()
              << " independent A,B,H matches=" << checked << " H identity matches=" << checked << '\n';
}
