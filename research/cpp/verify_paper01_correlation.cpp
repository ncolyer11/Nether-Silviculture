// Reproduces all tables, worked examples, exact state-space checks, and Monte Carlo
// simulations in Paper 01 (dispenser_correlation_error.pdf).
// Usage: ./verify_paper01_correlation [--quick]
//   default : 4,000,000 single/ExA/ExB trials & 2,000,000 Sec. 5 trials (matching paper)
//   --quick : 200,000 Monte Carlo trials per layout

#include "kirkwood_ibp.hpp"

#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <thread>
#include <vector>

using namespace std;
using namespace silviculture;

// Single-dispenser exact closed form: Eq. (5) of Paper 01
EvalResult exact_single_dispenser(int L, int W, int target, int K) {
    int N = L * W, tr = target / W, tc = target % W;
    double p_td = cell_hit_prob(tr, tc, tr, tc);
    double F = 0.0;
    for (int x = 0; x < N; ++x) {
        double px = cell_hit_prob(tr, tc, x / W, x % W);
        if (px <= 0.0) continue;
        double sc = 1.0 - p9(1.0 - px);
        double uc = (x == target) ? p9(1.0 - p_td) : p9(1.0 - px - p_td);
        double fc = sc * (1.0 - pow(uc, K)) / (1.0 - uc);
        F += fc;
    }
    double ut = p9(1.0 - p_td);
    double B = (1.0 - pow(ut, K)) / (1.0 - ut);
    return {F / 9.0, B};
}

// Monte Carlo simulator of exact Minecraft Java bone-meal rules (9 independent draws,
// permanence, empty-target firing check).
double monte_carlo_crimson(int L, int W, const vector<int>& order, int K, uint64_t trials) {
    int N = L * W;
    int M = (int)order.size();
    int n_threads = max(1u, thread::hardware_concurrency());
    atomic<uint64_t> total_fills{0};
    vector<thread> ths;

    for (int th = 0; th < n_threads; ++th) {
        uint64_t t_beg = (trials * th) / n_threads;
        uint64_t t_end = (trials * (th + 1)) / n_threads;
        ths.emplace_back([&, t_beg, t_end, th]() {
            mt19937_64 rng(0x9E3779B97F4A7C15ULL + th * 1337ULL);
            uint64_t local_fills = 0;
            for (uint64_t tr = t_beg; tr < t_end; ++tr) {
                uint64_t occ_lo = 0, occ_hi = 0;  // supports up to 128 cells (9x9 = 81)
                auto is_occ = [&](int idx) -> bool {
                    return (idx < 64) ? ((occ_lo >> idx) & 1ULL) : ((occ_hi >> (idx - 64)) & 1ULL);
                };
                auto set_occ = [&](int idx) {
                    if (idx < 64) occ_lo |= (1ULL << idx);
                    else occ_hi |= (1ULL << (idx - 64));
                };
                for (int cyc = 0; cyc < K; ++cyc) {
                    for (int d = 0; d < M; ++d) {
                        int td = order[d];
                        if (is_occ(td)) continue;
                        int tr_c = td / W, tc_c = td % W;
                        for (int draw = 0; draw < 9; ++draw) {
                            uint64_t r64 = rng();
                            int r1 = (int)(r64 % 3); r64 /= 3;
                            int r2 = (int)(r64 % 3); r64 /= 3;
                            int r3 = (int)(r64 % 3); r64 /= 3;
                            int r4 = (int)(r64 % 3);
                            int nr = tr_c + (r1 - r2);
                            int nc = tc_c + (r3 - r4);
                            if (nr >= 0 && nr < L && nc >= 0 && nc < W) set_occ(nr * W + nc);
                        }
                    }
                }
                local_fills += __builtin_popcountll(occ_lo) + __builtin_popcountll(occ_hi);
            }
            total_fills.fetch_add(local_fills);
        });
    }
    for (auto& th : ths) th.join();
    return (double)total_fills.load() / (9.0 * trials);
}

// Exhaustive 2^16 state-space DP check on 4x4 grid (Section 4 of Paper 01).
double enumerate_4x4_states(const vector<int>& order, int K) {
    constexpr int L = 4, W = 4, N = 16, NS = 1 << 16;
    vector<double> dist(NS, 0.0), nxt(NS, 0.0);
    dist[0] = 1.0;

    for (int cyc = 0; cyc < K; ++cyc) {
        for (int td : order) {
            int dr = td / W, dc = td % W;
            vector<pair<int, double>> in_win;
            double p_in = 0.0;
            for (int x = 0; x < N; ++x) {
                double p = cell_hit_prob(dr, dc, x / W, x % W);
                if (p > 0.0) {
                    in_win.push_back({1 << x, p});
                    p_in += p;
                }
            }
            double p_miss = 1.0 - p_in;
            int td_bit = 1 << td;

            // Condition: states where target td is already filled do not fire
            vector<double> active(NS, 0.0);
            for (int m = 0; m < NS; ++m) {
                if (m & td_bit) nxt[m] = dist[m];
                else {
                    nxt[m] = 0.0;
                    active[m] = dist[m];
                }
            }
            // Apply 9 independent draws to the active states
            vector<double> tmp(NS);
            for (int draw = 0; draw < 9; ++draw) {
                fill(tmp.begin(), tmp.end(), 0.0);
                for (int m = 0; m < NS; ++m) {
                    double v = active[m];
                    if (v == 0.0) continue;
                    tmp[m] += p_miss * v;
                    for (auto [xbit, px] : in_win) tmp[m | xbit] += px * v;
                }
                active.swap(tmp);
            }
            for (int m = 0; m < NS; ++m) dist[m] = nxt[m] + active[m];
        }
    }
    double filled = 0.0;
    for (int m = 0; m < NS; ++m) filled += dist[m] * __builtin_popcount(m);
    return filled / 9.0;
}

int main(int argc, char** argv) {
    bool quick = (argc > 1 && strcmp(argv[1], "--quick") == 0);
    uint64_t mc_4m = quick ? 200000ULL : 4000000ULL;
    uint64_t mc_2m = quick ? 200000ULL : 2000000ULL;

    cout << fixed << setprecision(4);

    // 1. Table 1: Single central dispenser on 5x5
    cout << "=== TABLE 1: ONE CENTRAL DISPENSER ON 5x5 (MC trials=" << mc_4m << ") ===\n";
    vector<int> one_center = {12};
    for (int K = 1; K <= 5; ++K) {
        double ex = exact_single_dispenser(5, 5, 12, K).fungi;
        double lt = eval_light_grid(5, 5, one_center.data(), 1, K).fungi;
        double mc = monte_carlo_crimson(5, 5, one_center, K, mc_4m);
        double err_pct = 100.0 * (lt - ex) / ex;
        cout << "  K=" << K << " exact=" << ex << " light=" << lt << " (" << showpos << setprecision(2)
             << err_pct << "%" << noshowpos << setprecision(4) << ") mc=" << mc << "\n";
    }

    // 2. Section 5: 4x4 2^16 enumeration vs exact 2^M set recursion
    cout << "\n=== SECTION 5: 4x4 2^16 ENUMERATION VS EXACT SET RECURSION ===\n" << setprecision(12);
    struct EnumCase { string name; vector<int> disp; int K; };
    vector<EnumCase> e_cases = {
        {"2 adjacent (2c)", {5, 6}, 2},
        {"3 in a row (2c)", {4, 5, 6}, 2},
        {"triangle (2c)", {5, 6, 9}, 2},
        {"2 adjacent (3c)", {5, 6}, 3},
    };
    for (const auto& tc : e_cases) {
        double d_enum = enumerate_4x4_states(tc.disp, tc.K);
        double d_rec = eval_exact_grid(4, 4, tc.disp.data(), (int)tc.disp.size(), tc.K).fungi;
        cout << "  " << setw(18) << left << tc.name << right
             << " enum=" << d_enum << " set_rec=" << d_rec
             << " |diff|=" << scientific << setprecision(2) << fabs(d_enum - d_rec) << fixed << setprecision(12) << "\n";
    }

    // 3. Section 6 Results Table
    cout << "\n=== SECTION 6: MULTI-DISPENSER RESULTS TABLE (MC trials=" << mc_2m << ") ===\n" << setprecision(4);
    struct BenchCase { string name; int L, W; vector<int> disp; vector<int> ks; bool use_mc; };
    auto coord = [](int r, int c, int W) { return r * W + c; };
    vector<BenchCase> s5 = {
        {"2 adjacent", 6, 6, {coord(2,2,6), coord(2,3,6)}, {1,2,3}, false},
        {"3 in a row", 6, 7, {coord(2,2,7), coord(2,3,7), coord(2,4,7)}, {1,2,3}, false},
        {"triangle", 6, 6, {coord(2,2,6), coord(3,3,6), coord(2,3,6)}, {1,2,3}, false},
        {"2x2 block", 7, 7, {coord(3,3,7), coord(3,4,7), coord(4,3,7), coord(4,4,7)}, {3}, false},
        {"2 targets >=3 apart", 6, 9, {coord(2,2,9), coord(2,5,9)}, {3}, false},
        {"3 targets >=3 apart", 8, 9, {coord(2,2,9), coord(2,5,9), coord(5,3,9)}, {3}, false},
        {"10 dispensers 9x9", 9, 9, {coord(2,2,9),coord(2,4,9),coord(2,6,9),coord(4,1,9),coord(4,3,9),coord(4,5,9),coord(4,7,9),coord(6,2,9),coord(6,4,9),coord(6,6,9)}, {1,2,3}, true},
        {"8 tight 9x9", 9, 9, {coord(3,3,9),coord(3,4,9),coord(4,3,9),coord(4,5,9),coord(5,4,9),coord(5,5,9),coord(2,5,9),coord(6,3,9)}, {3}, true},
    };
    for (const auto& b : s5) {
        for (int K : b.ks) {
            auto lt = eval_light_grid(b.L, b.W, b.disp.data(), (int)b.disp.size(), K);
            auto kw = eval_kirkwood_grid(b.L, b.W, b.disp.data(), (int)b.disp.size(), K);
            double ref = b.use_mc
                             ? monte_carlo_crimson(b.L, b.W, b.disp, K, mc_2m)
                             : eval_exact_grid(b.L, b.W, b.disp.data(), (int)b.disp.size(), K).fungi;
            cout << "  " << setw(20) << left << b.name << right << " K=" << K
                 << " ref=" << ref << " light=" << showpos << setprecision(2) << 100.0 * (lt.fungi - ref) / ref << "%"
                 << " kirk=" << 100.0 * (kw.fungi - ref) / ref << "%" << noshowpos << setprecision(4) << "\n";
            if (b.name == "2x2 block" && K == 3) {
                auto ex = eval_exact_grid(b.L, b.W, b.disp.data(), (int)b.disp.size(), K);
                cout << "    (2x2 bone meal: exact=" << ex.bone_meal
                     << " light=" << lt.bone_meal << " (" << showpos << setprecision(2)
                     << 100.0 * (lt.bone_meal - ex.bone_meal) / ex.bone_meal << "%)"
                     << noshowpos << setprecision(4)
                     << " kirk=" << kw.bone_meal << " (" << showpos << setprecision(2)
                     << 100.0 * (kw.bone_meal - ex.bone_meal) / ex.bone_meal << "%))"
                     << noshowpos << setprecision(4) << "\n";
            }
        }
    }

    // 4. Section 8 Worked Example A: 5x5, d1=(2,2), d2=(1,3), K=3
    cout << "\n=== WORKED EXAMPLE A (5x5, 2 dispensers, K=3, MC=" << mc_4m << ") ===\n";
    vector<int> exA_d = {coord(2,2,5), coord(1,3,5)};
    auto exA_e = eval_exact_grid(5, 5, exA_d.data(), 2, 3);
    auto exA_k = eval_kirkwood_grid(5, 5, exA_d.data(), 2, 3);
    auto exA_l = eval_light_grid(5, 5, exA_d.data(), 2, 3);
    double exA_mc = monte_carlo_crimson(5, 5, exA_d, 3, mc_4m);
    cout << "  exact=" << exA_e.fungi << " (bm=" << exA_e.bone_meal << ")\n"
         << "  mc   =" << exA_mc << "\n"
         << "  kirk =" << exA_k.fungi << " (bm=" << exA_k.bone_meal << ")\n"
         << "  light=" << exA_l.fungi << " (bm=" << exA_l.bone_meal << ")\n";

    // 5. Section 9 Worked Example B: 6x5, d1=(1,1), d2=(2,3), d3=(4,2), K=4
    cout << "\n=== WORKED EXAMPLE B (6x5, 3 dispensers, K=4, MC=" << mc_4m << ") ===\n";
    vector<int> exB_d = {coord(1,1,5), coord(2,3,5), coord(4,2,5)};
    auto exB_e = eval_exact_grid(6, 5, exB_d.data(), 3, 4);
    auto exB_k = eval_kirkwood_grid(6, 5, exB_d.data(), 3, 4);
    auto exB_l = eval_light_grid(6, 5, exB_d.data(), 3, 4);
    double exB_mc = monte_carlo_crimson(6, 5, exB_d, 4, mc_4m);
    cout << "  exact=" << exB_e.fungi << " (bm=" << exB_e.bone_meal << ")\n"
         << "  mc   =" << exB_mc << "\n"
         << "  kirk =" << exB_k.fungi << " (bm=" << exB_k.bone_meal << ")\n"
         << "  light=" << exB_l.fungi << " (bm=" << exB_l.bone_meal << ")\n";
    int cB = coord(3, 2, 5);
    for (int cyc = 1; cyc <= 4; ++cyc) {
        vector<double> qe, qk, ql;
        eval_exact_grid(6, 5, exB_d.data(), 3, cyc, &qe);
        eval_kirkwood_grid(6, 5, exB_d.data(), 3, cyc, &qk);
        eval_light_grid(6, 5, exB_d.data(), 3, cyc, &ql);
        cout << "  cycle " << cyc << " Q(3,2): exact=" << qe[cB]
             << " kirk=" << qk[cB] << " light=" << ql[cB] << "\n";
    }
    return 0;
}
