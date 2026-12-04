// Exhaustive permutation enumeration reproducing Table 1 and Section 2 gap statistics
// of Paper 02 (firing_order_pruning.pdf) across M = 2..6, K = 5 on 5x5 crimson.
// Usage: ./recalc_kirkwood_all [--quick]   (--quick checks M = 2..4 only)

#include "kirkwood_ibp.hpp"

#include <atomic>
#include <chrono>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <thread>
#include <vector>

using namespace std;
using namespace silviculture;

struct SetRes {
    double fmin, fmax, flex;
    vector<int> best_perm;
};

int main(int argc, char** argv) {
    bool quick = (argc > 1 && strcmp(argv[1], "--quick") == 0);
    Grid5x5Engine eng;
    int n_threads = max(1u, thread::hardware_concurrency());
    vector<int> ms = quick ? vector<int>{2, 3, 4} : vector<int>{2, 3, 4, 5, 6};

    cout << fixed << setprecision(6);
    for (int M : ms) {
        const int K = 5;
        auto t0 = chrono::high_resolution_clock::now();
        auto sets = gen_canonical_grid(5, 5, M);
        int nsets = (int)sets.size();
        vector<SetRes> res(nsets);
        atomic<int> next_i{0};
        vector<thread> threads;
        for (int th = 0; th < n_threads; ++th) {
            threads.emplace_back([&]() {
                while (true) {
                    int idx = next_i.fetch_add(1);
                    if (idx >= nsets) break;
                    vector<int> p = sets[idx];
                    double mn = 1e9, mx = -1e9, flx = 0;
                    vector<int> bp;
                    bool first = true;
                    do {
                        double v = eng.eval_kirkwood(p.data(), M, K);
                        if (first) {
                            flx = v;
                            first = false;
                        }
                        if (v < mn) mn = v;
                        if (v > mx) {
                            mx = v;
                            bp = p;
                        }
                    } while (next_permutation(p.begin(), p.end()));
                    res[idx] = {mn, mx, flx, bp};
                }
            });
        }
        for (auto& th : threads) th.join();

        double best_f = -1, d_glob = -1, wg_fmin = 0, wg_fmax = 0;
        int best_idx = -1, wg_idx = -1;
        for (int i = 0; i < nsets; ++i) {
            if (res[i].fmax > best_f) {
                best_f = res[i].fmax;
                best_idx = i;
            }
            double g = res[i].fmax - res[i].fmin;
            if (g > d_glob) {
                d_glob = g;
                wg_idx = i;
                wg_fmin = res[i].fmin;
                wg_fmax = res[i].fmax;
            }
        }
        int pass_glob = 0, pass_oracle = 0, within_10pct = 0;
        for (int i = 0; i < nsets; ++i) {
            double g = res[i].fmax - res[i].fmin;
            if (res[i].flex + d_glob >= best_f - 1e-12) pass_glob++;
            if (res[i].flex + g >= best_f - 1e-12) pass_oracle++;
            if (res[i].flex >= best_f * 0.9 - 1e-12) within_10pct++;
        }
        auto t1 = chrono::high_resolution_clock::now();
        double s = chrono::duration<double>(t1 - t0).count();
        cout << "M=" << M << " K=5 (" << setprecision(2) << s << "s on " << n_threads
             << "t): sets=" << nsets << setprecision(6) << " best_F*=" << best_f
             << " (opt_Fmin=" << res[best_idx].fmin << ", opt_Flex=" << res[best_idx].flex
             << ", opt_gap=" << (res[best_idx].fmax - res[best_idx].fmin) << ")"
             << "\n  Delta_global=" << d_glob << " (" << 100.0 * d_glob / best_f << "%)"
             << " pass_glob=" << pass_glob << "/" << nsets << " (" << 100.0 * pass_glob / nsets
             << "%)" << " pass_oracle=" << pass_oracle << "/" << nsets
             << " within10%=" << within_10pct << "\n  opt_order:";
        for (int x : res[best_idx].best_perm) cout << "(" << x / 5 << "," << x % 5 << ")";
        cout << "\n  worst_gap_set:";
        for (int x : sets[wg_idx]) cout << "(" << x / 5 << "," << x % 5 << ")";
        cout << " Fmin=" << wg_fmin << " Fmax=" << wg_fmax << "\n" << flush;
    }
    return 0;
}
