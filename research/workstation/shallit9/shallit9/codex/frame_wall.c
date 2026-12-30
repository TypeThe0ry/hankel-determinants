/* Shallit OP9 number wall. Compile with cc -O3 -std=c11 frame_wall.c.
 * Usage: frame_wall p nmax kmax [period_multiplier]
 * stdout: uint8 Hankel residues in row-major order, both bounds inclusive.
 * stderr: diagnostic counts for the internal periodic Toeplitz wall.
 * Lunnon (2001), §§3–5; Adiceam–Nesharim–Lunnon, Corollary 3.6.
 */
#include <assert.h>
#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int left, right;  /* distances to the first nonzero on either side */
    int top;          /* first zero row, indexed by determinant order */
} ZeroRun;

static void die(const char *message)
{
    fprintf(stderr, "%s\n", message);
    exit(EXIT_FAILURE);
}

static int argument(const char *text)
{
    char *end;
    errno = 0;
    long value = strtol(text, &end, 10);
    if (errno || end == text || *end || value < 0 || value > INT_MAX / 4)
        die("argument must be a nonnegative integer at most INT_MAX/4");
    return (int)value;
}

static int residue(int value, int p)
{
    value %= p;
    return value < 0 ? value + p : value;
}

static int divide(int num, int den, int p, const int *inv)
{
    if (den == 0)
        die("zero frame denominator");
    return residue(num * inv[den], p);
}

/* The traversal starts at a nonzero entry, including for runs that cross
 * column zero. Last two rows of metadata suffice for the recurrence. */
static void index_zeros(const uint8_t *row, const uint8_t *above,
                        ZeroRun *index, const ZeroRun *previous,
                        int order, size_t width, size_t anchor)
{
    size_t mask = width - 1;
    int distance = 0;
    for (size_t i = 0; i < width; ++i) {
        size_t c = (anchor + i) & mask;
        if (row[c]) {
            distance = 0;
        } else {
            index[c].left = ++distance;
            index[c].top = above[c] ? order : previous[c].top;
        }
    }
    distance = 0;
    for (size_t i = 0; i < width; ++i) {
        size_t c = (anchor + width - i) & mask;
        if (row[c])
            distance = 0;
        else
            index[c].right = ++distance;
    }
}

int main(int argc, char **argv)
{
    if (argc != 4 && argc != 5)
        die("usage: frame_wall p nmax kmax [period_multiplier]");
    int p = argument(argv[1]);
    int nmax = argument(argv[2]);
    int kmax = argument(argv[3]);
    int multiplier = argc == 5 ? argument(argv[4]) : 1;
    if (p != 2 && p != 3 && p != 5 && p != 7)
        die("p must be 2, 3, 5 or 7");
    if (multiplier == 0 || (multiplier & (multiplier - 1)))
        die("period_multiplier must be a positive power of two");

    /* All requested Hankel entries depend only on this prefix. Periodic
     * extension supplies both ends of each finite zero window on the wall. */
    size_t needed = nmax ? (size_t)kmax + 2 * (size_t)nmax - 1 : 1;
    size_t width = 1;
    while (width < needed)
        width *= 2;
    if (width > (size_t)INT_MAX / (size_t)multiplier)
        die("period exceeds supported index range");
    width *= (size_t)multiplier;
    size_t mask = width - 1;
    size_t rows = (size_t)nmax + 2;
    if (rows > SIZE_MAX / width || width > SIZE_MAX / sizeof(ZeroRun))
        die("wall allocation size overflow");

    uint8_t *wall = calloc(rows, width);
    ZeroRun *meta[3] = {calloc(width, sizeof(ZeroRun)),
                        calloc(width, sizeof(ZeroRun)),
                        calloc(width, sizeof(ZeroRun))};
    uint8_t *output = malloc((size_t)kmax + 1);
    if (!wall || !meta[0] || !meta[1] || !meta[2] || !output)
        die("allocation failed");

    /* W is Toeplitz. Order -1 is the virtual all-zero row. */
#define W(order, col) wall[((size_t)((order) + 1) * width) + ((size_t)(col) & mask)]
    memset(&W(0, 0), 1, width);
    if (nmax >= 1) {
        static const uint8_t morphism[5][2] = {{0, 0}, {1, 2}, {2, 3}, {1, 4}, {3, 2}};
        W(1, 0) = 1;
        for (size_t length = 1; length < width; length *= 2) {
            for (size_t i = length; i-- > 0;) {
                uint8_t letter = W(1, i);
                W(1, 2 * i) = morphism[letter][0];
                W(1, 2 * i + 1) = morphism[letter][1];
            }
        }
        for (size_t i = 0; i < width; ++i)
            W(1, i) %= p;
        index_zeros(&W(1, 0), &W(0, 0), meta[1], meta[0], 1, width, 0);
    }

    int inv[7] = {0};
    for (int a = 1; a < p; ++a)
        for (int b = 1; b < p; ++b)
            if (a * b % p == 1)
                inv[a] = b;

    size_t cross = 0, inside = 0, inner = 0, outer = 0;
    int max_window = 0, zero_tail = 0;
    for (int n = 2; n <= nmax; ++n) {
        size_t anchor = width;
        const ZeroRun *two_up = meta[(n - 2) % 3];
        for (size_t col = 0; col < width; ++col) {
            /* Signed column arithmetic keeps west-of-zero accesses readable.
             * The masked W lookup handles all wraparound. */
            int64_t c = (int64_t)col;
            int value, den = W(n - 2, c);
            if (den) {
                ++cross;
                int a = W(n - 1, c);
                value = divide(a * a - W(n - 1, c - 1) * W(n - 1, c + 1), den, p, inv);
            } else {
                const ZeroRun z = two_up[col];
                int g = z.left + z.right - 1;
                int bottom = z.top + g;  /* first row below the zero square */
                if (g > max_window)
                    max_window = g;
                assert(g > 0 && n <= bottom + 1);
                if (n < bottom) {
                    ++inside;
                    value = 0;
                } else {
                    int j = z.right;
                    int64_t west = c - z.left, east = c + z.right;
                    int north = z.top - 1, b_row = north + j, c_row = bottom - j;
                    int a = W(north, west + j);
                    int b = W(b_row, west);
                    int d_east = W(c_row, east);
                    if (n == bottom) {
                        ++inner;
                        int sign = ((g & 1) && (j & 1)) ? -1 : 1;
                        value = divide(sign * b * d_east, a, p, inv);
                    } else {
                        ++outer;
                        int pr = divide(a, W(north, west + j - 1), p, inv);
                        int qr = divide(b, W(b_row - 1, west), p, inv);
                        int rr = divide(d_east, W(c_row + 1, east), p, inv);
                        int sr = divide(W(bottom, c), W(bottom, c + 1), p, inv);
                        int e = divide(qr * W(north - 1, west + j), a, p, inv);
                        int f = divide(pr * W(b_row, west - 1), b, p, inv);
                        int h = divide(sr * W(c_row, east + 1), d_east, p, inv);
                        int sign = (j & 1) ? -1 : 1;
                        value = divide(W(bottom, c) * (e + sign * (f - h)), rr, p, inv);
                    }
                }
            }
            W(n, c) = (uint8_t)value;
            if (value)
                anchor = col;
        }
        if (anchor == width) {
            /* At the first all-zero row, the cross identity makes the
             * preceding row nonzero everywhere. Consecutive nonsingular
             * Hankel systems then yield one recurrence of order n-1.
             * All greater orders vanish; calloc has already filled them. */
            zero_tail = n;
            break;
        }
        index_zeros(&W(n, 0), &W(n - 1, 0), meta[n % 3], meta[(n - 1) % 3],
                    n, width, anchor);
    }

    for (int n = 0; n <= nmax; ++n) {
        /* Reversing the n rows of the Hankel matrix gives W. */
        int negative = n % 4 == 2 || n % 4 == 3;
        for (int k = 0; k <= kmax; ++k) {
            int value = n ? W(n, (size_t)k + (size_t)n - 1) : 1;
            output[k] = (uint8_t)((negative && value) ? p - value : value);
        }
        if (fwrite(output, 1, (size_t)kmax + 1, stdout) != (size_t)kmax + 1)
            die("writing wall failed");
    }
    if (fflush(stdout) == EOF)
        die("flushing wall failed");
    fprintf(stderr, "p=%d nmax=%d kmax=%d period=%zu cross=%zu inside=%zu inner=%zu "
            "outer=%zu max_window_used=%d zero_tail=%d\n",
            p, nmax, kmax, width, cross, inside, inner, outer, max_window, zero_tail);
    free(output);
    for (int i = 0; i < 3; ++i)
        free(meta[i]);
    free(wall);
    return 0;
#undef W
}
