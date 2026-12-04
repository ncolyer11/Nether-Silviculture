// Reproduces Appendix B of Paper 02: compares Light vs Pairs+Kirkwood vs Exact 2^M
// on 4x3 (M=3, K=1 and K=4 counterexample) and 4x4 (M=4, K=4).

#include "kirkwood_ibp.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace std;
using namespace silviculture;

void cmp_grid(int L, int W, int M, int K) {
    auto sets = gen_canonical_grid(L, W, M);
    double bl = -1, bk = -1, be = -1;
    vector<int> blp, bkp, bep;
    for (const auto& S : sets) {
        vector<int> p = S;
        do {
            double vl = eval_light_grid(L, W, p.data(), M, K).fungi;
            double vk = eval_kirkwood_grid(L, W, p.data(), M, K).fungi;
            double ve = eval_exact_grid(L, W, p.data(), M, K).fungi;
            if (vl > bl) { bl = vl; blp = p; }
            if (vk > bk) { bk = vk; bkp = p; }
            if (ve > be) { be = ve; bep = p; }
        } while (next_permutation(p.begin(), p.end()));
    }
    double bl_exact = eval_exact_grid(L, W, blp.data(), M, K).fungi;
    double bk_exact = eval_exact_grid(L, W, bkp.data(), M, K).fungi;
    cout << fixed << setprecision(6);
    cout << L << "x" << W << " M=" << M << " K=" << K << " (" << sets.size() << " sets):\n"
         << "  Light best:    Fl=" << bl << " (true Exact=" << bl_exact << ") order:";
    for (int x : blp) cout << "(" << x / W << "," << x % W << ")";
    cout << "\n  Kirkwood best: Fk=" << bk << " (true Exact=" << bk_exact << ") order:";
    for (int x : bkp) cout << "(" << x / W << "," << x % W << ")";
    cout << "\n  Exact best:    Fe=" << be << " order:";
    for (int x : bep) cout << "(" << x / W << "," << x % W << ")";
    cout << "\n";
}

int main() {
    cmp_grid(4, 3, 3, 1);
    cmp_grid(4, 3, 3, 4);
    cmp_grid(4, 4, 4, 4);
    return 0;
}
