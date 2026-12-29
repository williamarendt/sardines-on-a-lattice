// Exact prefix test for a conjecture. This is separate from the stripe proof.
// g++ -O3 -std=c++17 wedge.cpp -o wedge && ./wedge 1536
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

using Byte = std::uint8_t;
using Grid = std::vector<Byte>;

// Coordinates (r,j), j = 2t - c. A zero byte is an occupied site.
// All inputs to (r,j) have old column index at most j. Store a prefix only.
struct Run {
    int tmax, h, w, org;
    Grid x, y, a;

    explicit Run(int T)
        : tmax(T), h(2*T+9), w(T+12), org((T+4)*w+6),
          x(h*w, 0), y(x), a(x) {
        x[org] = 1;
    }

    void step(int t, int ne) {
        const int J = std::min(tmax, 2*t);
        for (int r = -t-1; r <= t+1; ++r) {
            for (int j = -3; j < J; ++j) {
                int p = org + r*w + j;
                int holes = x[p-w-1] + x[p-w] + x[p-w+1] + x[p-1]
                          + x[p+1] + x[p+w-1] + x[p+w] + x[p+w+1];
                // A zero marks a birth or stay. Nine marks a silent hole.
                a[p] = (x[p] && holes != 8) ? 9 : 8-holes;
            }
        }
        for (int r = -t; r <= t; ++r) {
            for (int j = 0; j <= J; ++j) {
                int p = org + r*w + j-2;
                // The old site at the same absolute position is p.
                // Its southwest neighbour is p+w+1 in the reversed j axis.
                y[p+2] = !((a[p] == 0) | (a[p+w+1] == ne) |
                    (a[p+w] == 3-ne) | (a[p+w-1] == 3) |
                    (a[p-1] == 4) | (a[p-w-1] == 5) | (a[p-w] == 6) |
                    (a[p-w+1] == 7) | (a[p+1] == 8));
            }
        }
        x.swap(y);
    }

    void rows(int t) const {
        for (int r = -t; r <= t; ++r) {
            for (int j = 0; j <= std::min(tmax, 2*t); ++j)
                std::cout << int(x[org + r*w + j]);
            std::cout << '\n';
        }
    }
};

int main(int argc, char **argv) {
    const int T = argc > 1 ? std::atoi(argv[1]) : 1536;
    const bool rows = argc == 3 && std::string(argv[2]) == "--rows";
    if (T < 1 || T > 8192 || (rows && T > 384)) return 2;
    Run b(T), c(T);
    long long tested = 0;
    for (int t = 1; t <= T; ++t) {
        b.step(t, 1);
        c.step(t, 2);
        if (rows) {
            b.rows(t);
            c.rows(t);
            continue;
        }
        // t <= c < 2r   iff   2k < j <= t with k=t-r
        for (int k = 0; 2*k < t; ++k) {
            for (int j = 2*k+1; j <= t; ++j) {
                int p = b.org + (t-k)*b.w + j;
                ++tested;
                if (b.x[p] != c.x[p]) {
                    std::cout << "First failure at tick " << t << " row "
                              << t-k << " column " << 2*t-j << '\n';
                    return 1;
                }
            }
        }
        if (t%128 == 0 || t == T)
            std::cout << "Through " << t << " checked " << tested
                      << " sites\n" << std::flush;
    }
}
