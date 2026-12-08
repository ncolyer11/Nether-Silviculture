// Reproduces Paper 02:
//   1. Figure 1(a) clump 1-Box bound (U = 2.080038)
//   2. Table 3 & Figure 5 worked-example bounds (opt6 across h = 0..5)
//   3. Exhaustive soundness verification (Theorem A.1 / Proposition A.3) across all
//      canonical sets and permutations for M = 2..5 (K = 5) at every prefix depth.
// Usage: ./verify_bounds_soundness [--quick]   (--quick checks M = 2..4)

#include "kirkwood_ibp.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <thread>
#include <vector>

using namespace std;
using namespace silviculture;

int main(int argc, char** argv) {
    bool quick = (argc > 1 && strcmp(argv[1], "--quick") == 0);
    Grid5x5Engine eng;
    int n_threads = max(1u, thread::hardware_concurrency());

    cout << fixed << setprecision(6);

    // 1. Clump 1-Box check for Figure 1(a)
    int clump6[6] = {0, 1, 2, 5, 10, 12};  // (0,0),(0,1),(0,2),(1,0),(2,0),(2,2)
    auto fresh6 = Grid5x5Engine::fresh_box(6);
    double clump_1box = eng.run_1box_ub(fresh6, clump6, 6, 0, 5);
    cout << "=== FIGURE 1(a) CLUMP 1-BOX BOUND ===\n"
         << "  Clump A--F 1-Box IBP U = " << clump_1box << "\n\n";

    // 2. Worked Example (Table 2 & Figure 5): M=6 opt6 across h=0..5
    int opt6[6] = {0, 18, 15, 22, 3, 14};  // (0,0)(3,3)(3,0)(4,2)(0,3)(2,4)
    cout << "=== TABLE 2 / FIGURE 5 WORKED BOUNDS (M=6 opt, F*=2.243726) ===\n";
    auto st_pref = Grid5x5Engine::fresh_box(6);
    for (int h = 0; h <= 5; ++h) {
        if (h == 5) {
            double ex = eng.eval_kirkwood(opt6, 6, 5);
            cout << "  h=5 exact=" << ex << "\n";
            break;
        }
        double u1 = eng.run_1box_ub(st_pref, opt6, 6, h, 5);
        double u2 = eng.run_subset_dp(st_pref, opt6, 6, h, 5);
        double u3 = eng.run_pair_split_ub(st_pref, opt6, 6, h, 5, false);
        cout << "  h=" << h << " 1box=" << u1 << " subset_dp=" << u2
             << " 1pair_split=" << u3 << "\n";
        eng.exact_step_box(opt6, 6, h, st_pref);
    }

    // 3. Exhaustive soundness check across M = 2..5, K = 5
    cout << "\n=== EXHAUSTIVE BOUND SOUNDNESS CHECK (K=5) ===\n";
    vector<int> ms = quick ? vector<int>{2, 3, 4} : vector<int>{2, 3, 4, 5};
    long long total_sets = 0;
    long long total_perms = 0;
    int total_violations = 0;

    for (int M : ms) {
        auto t0 = chrono::high_resolution_clock::now();
        auto sets = gen_canonical_grid(5, 5, M);
        int nsets = (int)sets.size();
        long long m_perms = 0;
        long long fact = 1;
        for (int k = 2; k <= M; ++k) fact *= k;
        m_perms = (long long)nsets * fact;

        atomic<int> next_i{0};
        atomic<int> viol{0};
        vector<double> min_slack_t(n_threads, 1e9);

        vector<thread> ths;
        for (int th = 0; th < n_threads; ++th) {
            ths.emplace_back([&, th]() {
                double local_min_slack = 1e9;
                while (true) {
                    int idx = next_i.fetch_add(1);
                    if (idx >= nsets) break;
                    vector<int> p = sets[idx];
                    double f_max = -1e9;
                    vector<int> best_p;
                    do {
                        double v = eng.eval_kirkwood(p.data(), M, 5);
                        if (v > f_max) {
                            f_max = v;
                            best_p = p;
                        }
                    } while (next_permutation(p.begin(), p.end()));

                    auto st = Grid5x5Engine::fresh_box(M);
                    for (int h = 0; h < M; ++h) {
                        double u1 = eng.run_1box_ub(st, best_p.data(), M, h, 5);
                        double u2 = eng.run_subset_dp(st, best_p.data(), M, h, 5);
                        double u3 = eng.run_pair_split_ub(st, best_p.data(), M, h, 5, h == 0);
                        for (double ub : {u1, u2, u3}) {
                            double slack = ub - f_max;
                            local_min_slack = min(local_min_slack, slack);
                            if (slack < -1e-12) viol.fetch_add(1);
                        }
                        if (h < M - 1) eng.exact_step_box(best_p.data(), M, h, st);
                    }
                }
                min_slack_t[th] = local_min_slack;
            });
        }
        for (auto& th : ths) th.join();
        double min_slack = *min_element(min_slack_t.begin(), min_slack_t.end());
        auto t1 = chrono::high_resolution_clock::now();
        double s = chrono::duration<double>(t1 - t0).count();

        total_sets += nsets;
        total_perms += m_perms;
        total_violations += viol.load();

        cout << "  M=" << M << " sets=" << nsets << " perms=" << m_perms
             << " violations=" << viol.load()
             << " min(UB-Fmax)=" << min_slack
             << " (" << setprecision(2) << s << "s)\n" << setprecision(6);
    }

    cout << "TOTAL: sets=" << total_sets << " perms=" << total_perms
         << " violations=" << total_violations << "\n";
    return (total_violations == 0) ? 0 : 1;
}
