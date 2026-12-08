// Reproduces Table 3 and Figure 6 of Paper 02 (firing_order_pruning.pdf).
// Usage:
//   ./bench_m6_complete              (runs all 5 Table 3 benchmarks)
//   ./bench_m6_complete M K threads  (runs a single configuration, e.g. 5 5 1)

#include "kirkwood_ibp.hpp"

#include <atomic>
#include <chrono>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <thread>
#include <vector>

using namespace std;
using namespace silviculture;

void run_bnb(const Grid5x5Engine& eng, int M, int K, int n_threads) {
    auto t0 = chrono::high_resolution_clock::now();
    auto sets = gen_canonical_grid(5, 5, M);
    long long lex_evals = (long long)sets.size();
    long long two_opt_evals = 0;

    vector<pair<double, int>> init_scores(sets.size());
    for (int i = 0; i < (int)sets.size(); ++i) {
        init_scores[i] = {eng.eval_kirkwood(sets[i].data(), M, K), i};
    }
    sort(init_scores.rbegin(), init_scores.rend());
    double init_best = init_scores[0].first;
    vector<int> best_ord = sets[init_scores[0].second];

    for (int ti = 0; ti < min(100, (int)sets.size()); ++ti) {
        vector<int> cur = sets[init_scores[ti].second];
        double cur_v = init_scores[ti].first;
        bool imp = true;
        while (imp) {
            imp = false;
            for (int i = 0; i < M; ++i) {
                for (int j = i + 1; j < M; ++j) {
                    swap(cur[i], cur[j]);
                    two_opt_evals++;
                    double v = eng.eval_kirkwood(cur.data(), M, K);
                    if (v > cur_v + 1e-12) {
                        cur_v = v;
                        imp = true;
                    } else {
                        swap(cur[i], cur[j]);
                    }
                }
            }
        }
        if (cur_v > init_best) {
            init_best = cur_v;
            best_ord = cur;
        }
    }

    atomic<double> best_atomic{init_best};
    mutex mtx;
    atomic<long long> entered{0}, visited_nodes{0}, leaf_evals{0}, surviving_leaves{0};
    atomic<int> next_i{0};
    int nsets = (int)sets.size();
    auto init_st = Grid5x5Engine::fresh_box(M);

    vector<thread> ths;
    for (int th = 0; th < n_threads; ++th) {
        ths.emplace_back([&]() {
            while (true) {
                int idx = next_i.fetch_add(1);
                if (idx >= nsets) break;
                visited_nodes.fetch_add(1);
                int arr[8];
                for (int i = 0; i < M; ++i) arr[i] = sets[idx][i];
                double cur_b = best_atomic.load(memory_order_relaxed);
                double ub0 = eng.kirkwood_ub_fast(init_st, arr, M, 0, K, cur_b, true);
                if (ub0 < cur_b - 1e-12) continue;
                entered.fetch_add(1);

                function<void(int, const Grid5x5Engine::BoxState&)> dfs =
                    [&](int k, const Grid5x5Engine::BoxState& st_k) {
                        if (k >= M - 1) {
                            leaf_evals.fetch_add(1);
                            surviving_leaves.fetch_add(1);
                            double v = eng.eval_kirkwood(arr, M, K);
                            if (v > best_atomic.load()) {
                                lock_guard<mutex> lk(mtx);
                                if (v > best_atomic.load()) {
                                    best_atomic.store(v);
                                    best_ord.assign(arr, arr + M);
                                }
                            }
                            return;
                        }
                        struct Ch {
                            int j;
                            double ub;
                            Grid5x5Engine::BoxState nxt;
                        };
                        vector<Ch> ch;
                        double b_now = best_atomic.load(memory_order_relaxed);
                        for (int j = k; j < M; ++j) {
                            visited_nodes.fetch_add(1);
                            swap(arr[k], arr[j]);
                            auto nxt = st_k;
                            if (j != k) {
                                for (int x = 0; x < Grid5x5Engine::N; ++x) {
                                    swap(nxt.P_lb[k][x], nxt.P_lb[j][x]);
                                    swap(nxt.P_ub[k][x], nxt.P_ub[j][x]);
                                }
                            }
                            eng.exact_step_box(arr, M, k, nxt);
                            double ub;
                            if (k + 1 >= M - 1) {
                                leaf_evals.fetch_add(1);
                                ub = eng.eval_kirkwood(arr, M, K);
                            } else {
                                ub = eng.kirkwood_ub_fast(nxt, arr, M, k + 1, K, b_now, true);
                            }
                            ch.push_back({j, ub, nxt});
                            swap(arr[k], arr[j]);
                        }
                        sort(ch.begin(), ch.end(), [](const Ch& a, const Ch& b) { return a.ub > b.ub; });
                        for (auto& c : ch) {
                            if (c.ub < best_atomic.load(memory_order_relaxed) - 1e-12) continue;
                            swap(arr[k], arr[c.j]);
                            if (k + 1 >= M - 1) {
                                surviving_leaves.fetch_add(1);
                                if (c.ub > best_atomic.load()) {
                                    lock_guard<mutex> lk(mtx);
                                    if (c.ub > best_atomic.load()) {
                                        best_atomic.store(c.ub);
                                        best_ord.assign(arr, arr + M);
                                    }
                                }
                            } else {
                                dfs(k + 1, c.nxt);
                            }
                            swap(arr[k], arr[c.j]);
                        }
                    };
                dfs(0, init_st);
            }
        });
    }
    for (auto& th : ths) th.join();

    auto t1 = chrono::high_resolution_clock::now();
    double s = chrono::duration<double>(t1 - t0).count();
    cout << fixed << setprecision(6) << "BnB M=" << M << " K=" << K << " (" << n_threads << "c):"
         << " sets=" << nsets << " init_best=" << init_best << " lex_evals=" << lex_evals
         << " two_opt_evals=" << two_opt_evals << " entered=" << entered.load()
         << " (" << setprecision(2) << 100.0 * entered.load() / nsets << "%)"
         << " visited_nodes=" << visited_nodes.load()
         << " bnb_leaf_evals=" << leaf_evals.load()
         << " surviving_leaves=" << surviving_leaves.load()
         << " total_full_evals=" << (lex_evals + two_opt_evals + leaf_evals.load())
         << setprecision(6) << " best=" << best_atomic.load() << " time=" << setprecision(3) << s
         << "s  opt:";
    for (int x : best_ord) cout << "(" << x / 5 << "," << x % 5 << ")";
    cout << "\n" << flush;
}

int main(int argc, char** argv) {
    Grid5x5Engine eng;
    if (argc == 4) {
        run_bnb(eng, atoi(argv[1]), atoi(argv[2]), atoi(argv[3]));
        return 0;
    }
    run_bnb(eng, 3, 5, 1);
    run_bnb(eng, 4, 5, 1);
    run_bnb(eng, 5, 5, 6);
    run_bnb(eng, 6, 4, 6);
    run_bnb(eng, 6, 5, 6);
    return 0;
}
