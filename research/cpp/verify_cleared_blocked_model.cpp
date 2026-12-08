// Harness 1: Exactness, Kirkwood Accuracy, Large-K Drift, Benchmark, and Optimum-Ranking
// Verification for Cleared Dispensers and Blocked Blocks (Crimson Nylium, Java Edition).
//
// Usage: ./verify_cleared_blocked_model [--quick]
//   default : 2,000,000 MC trials and all 5 exhaustive 4x3 optimum-ranking cases
//   --quick : reduced MC trials and representative 4x3 cases (< 5s, make verify default)

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <tuple>
#include <utility>
#include <vector>

using namespace std;

static inline double p9(double x) {
    double x3 = x * x * x;
    return x3 * x3 * x3;
}

static inline double cell_hit_prob(int r1, int c1, int r2, int c2) {
    int dr = abs(r1 - r2), dc = abs(c1 - c2);
    return (dr <= 2 && dc <= 2) ? ((3 - dr) * (3 - dc)) / 81.0 : 0.0;
}

static inline bool is_edge_cell(int r, int c, int L, int W) {
    return (r == 0 || r == L - 1 || c == 0 || c == W - 1);
}

enum class ClearMode {
    NONE,
    BETWEEN_CYCLE,    // Clear C after all M dispensers fire on cycles 0..K-2 (Stemlight convention)
    PRE_FIRE,         // Clear {t_d} immediately before dispenser d fires (if d in C), all cycles 0..K-1
    POST_FIRE_NONFIN, // Clear {t_d} immediately after dispenser d fires (if d in C), cycles 0..K-2
    POST_FIRE_EVERY   // Clear {t_d} immediately after dispenser d fires (if d in C), all cycles 0..K-1
};

static string clear_mode_name(ClearMode m) {
    switch (m) {
        case ClearMode::NONE: return "NONE";
        case ClearMode::BETWEEN_CYCLE: return "BETWEEN_CYCLE";
        case ClearMode::PRE_FIRE: return "PRE_FIRE";
        case ClearMode::POST_FIRE_NONFIN: return "POST_FIRE_NONFIN";
        case ClearMode::POST_FIRE_EVERY: return "POST_FIRE_EVERY";
    }
    return "?";
}

struct ModelResult {
    double f_stand = 0.0;       // Standing final fungi = (1/9) * sum_{x in A} (1 - Q_N(x))
    double f_gen = 0.0;         // Total generated fungi = f_stand + cleared_fol / 9
    double f_gen_direct = 0.0;  // Independently summed (1/9) * sum_{firings} sum_x s_d(x) P_d(x)
    double cleared_fol = 0.0;   // Sum of (1 - Q_pre(x)) across all clear events
    double f_real = 0.0;        // Level 2a edge-growth fungi (edge cleared = 0.4, interior cleared = 0.0, uncleared = 1.0)
    double bone_meal = 0.0;     // Raw bone meal spent
    vector<double> final_Q;     // Over raw grid 0..L*W-1 (1.0 on blocked)
    vector<double> cleared_by_cell; // Over raw grid 0..L*W-1
};

struct ProblemSpec {
    int L, W;
    vector<int> blocked;     // Raw cell indices r*W+c
    vector<int> order;       // Raw cell indices of targets (distinct, not in blocked)
    vector<int> cleared_idx; // Indices d in 0..M-1 that are cleared
    int K;
    ClearMode mode;

    vector<bool> blocked_mask() const {
        vector<bool> b(L * W, false);
        for (int x : blocked) b[x] = true;
        return b;
    }

    vector<bool> cleared_disp_mask() const {
        vector<bool> c(order.size(), false);
        for (int d : cleared_idx) c[d] = true;
        return c;
    }

    vector<bool> cleared_cell_mask() const {
        vector<bool> c(L * W, false);
        for (int d : cleared_idx) c[order[d]] = true;
        return c;
    }
};

static double compute_f_real(int L, int W, const vector<bool>& blocked,
                             const vector<bool>& cleared_cell,
                             const vector<double>& final_Q,
                             const vector<double>& cleared_by_cell) {
    double total = 0.0;
    for (int x = 0; x < L * W; ++x) {
        if (blocked[x]) continue;
        double stand_fol = 1.0 - final_Q[x];
        if (cleared_cell[x]) {
            double g = is_edge_cell(x / W, x % W, L, W) ? 0.4 : 0.0;
            total += g * (stand_fol + cleared_by_cell[x]);
        } else {
            total += stand_fol;
        }
    }
    return total / 9.0;
}

// ============================================================================
// 1. Exact 2^|A| State-Space Markov Chain DP (for |A| <= 16)
// ============================================================================
ModelResult eval_full_dp(const ProblemSpec& sp) {
    int N = sp.L * sp.W;
    auto bmask = sp.blocked_mask();
    vector<int> act_cells;
    vector<int> raw_to_act(N, -1);
    for (int x = 0; x < N; ++x) {
        if (!bmask[x]) {
            raw_to_act[x] = (int)act_cells.size();
            act_cells.push_back(x);
        }
    }
    int Na = (int)act_cells.size();
    assert(Na <= 16);
    int NS = 1 << Na;
    int M = (int)sp.order.size();
    auto is_clr_d = sp.cleared_disp_mask();
    auto is_clr_cell = sp.cleared_cell_mask();

    vector<double> dist(NS, 0.0), nxt(NS, 0.0), active(NS, 0.0), tmp(NS, 0.0);
    dist[0] = 1.0;

    double bm = 0.0;
    double gen_fol_direct = 0.0;
    vector<double> cleared_by_cell(N, 0.0);

    auto do_clear_cells = [&](const vector<int>& raw_cells) {
        int cmask = 0;
        for (int rc : raw_cells) {
            int a = raw_to_act[rc];
            if (a < 0) continue;
            cmask |= (1 << a);
            double occ_prob = 0.0;
            int abit = 1 << a;
            for (int m = 0; m < NS; ++m) {
                if (m & abit) occ_prob += dist[m];
            }
            cleared_by_cell[rc] += occ_prob;
        }
        if (cmask == 0) return;
        fill(nxt.begin(), nxt.end(), 0.0);
        int keep = ~cmask;
        for (int m = 0; m < NS; ++m) {
            double v = dist[m];
            if (v != 0.0) nxt[m & keep] += v;
        }
        dist.swap(nxt);
    };

    // Precompute per-dispenser active window
    vector<vector<pair<int, double>>> wins(M);
    vector<double> p_miss(M, 1.0);
    vector<int> td_act(M);
    for (int d = 0; d < M; ++d) {
        int td = sp.order[d];
        td_act[d] = raw_to_act[td];
        assert(td_act[d] >= 0);
        int dr = td / sp.W, dc = td % sp.W;
        double pin = 0.0;
        for (int a = 0; a < Na; ++a) {
            int rx = act_cells[a];
            double p = cell_hit_prob(dr, dc, rx / sp.W, rx % sp.W);
            if (p > 0.0) {
                wins[d].push_back({1 << a, p});
                pin += p;
            }
        }
        p_miss[d] = 1.0 - pin;
    }

    vector<int> all_clr_cells;
    for (int d : sp.cleared_idx) all_clr_cells.push_back(sp.order[d]);

    for (int cyc = 0; cyc < sp.K; ++cyc) {
        for (int d = 0; d < M; ++d) {
            if (sp.mode == ClearMode::PRE_FIRE && is_clr_d[d]) {
                do_clear_cells({sp.order[d]});
            }

            // Compute pre-firing expected occupancy for direct F_gen check
            double exp_occ_before = 0.0;
            int tbit = 1 << td_act[d];
            double fire_prob = 0.0;
            for (int m = 0; m < NS; ++m) {
                double v = dist[m];
                if (v == 0.0) {
                    nxt[m] = 0.0;
                    active[m] = 0.0;
                    continue;
                }
                exp_occ_before += v * __builtin_popcount(m);
                if (m & tbit) {
                    nxt[m] = v;
                    active[m] = 0.0;
                } else {
                    nxt[m] = 0.0;
                    active[m] = v;
                    fire_prob += v;
                }
            }
            bm += fire_prob;

            // 9 independent draws
            for (int draw = 0; draw < 9; ++draw) {
                fill(tmp.begin(), tmp.end(), 0.0);
                double pm = p_miss[d];
                for (int m = 0; m < NS; ++m) {
                    double v = active[m];
                    if (v == 0.0) continue;
                    tmp[m] += pm * v;
                    for (auto [xbit, px] : wins[d]) {
                        tmp[m | xbit] += px * v;
                    }
                }
                active.swap(tmp);
            }
            double exp_occ_after = 0.0;
            for (int m = 0; m < NS; ++m) {
                dist[m] = nxt[m] + active[m];
                if (dist[m] != 0.0) exp_occ_after += dist[m] * __builtin_popcount(m);
            }
            gen_fol_direct += (exp_occ_after - exp_occ_before);

            if ((sp.mode == ClearMode::POST_FIRE_EVERY && is_clr_d[d]) ||
                (sp.mode == ClearMode::POST_FIRE_NONFIN && cyc < sp.K - 1 && is_clr_d[d])) {
                do_clear_cells({sp.order[d]});
            }
        }
        if (sp.mode == ClearMode::BETWEEN_CYCLE && cyc < sp.K - 1 && !all_clr_cells.empty()) {
            do_clear_cells(all_clr_cells);
        }
    }

    ModelResult res;
    res.final_Q.assign(N, 1.0);
    double stand_fol = 0.0;
    for (int a = 0; a < Na; ++a) {
        double occ = 0.0;
        int abit = 1 << a;
        for (int m = 0; m < NS; ++m) {
            if (m & abit) occ += dist[m];
        }
        res.final_Q[act_cells[a]] = 1.0 - occ;
        stand_fol += occ;
    }
    double tot_clr = accumulate(cleared_by_cell.begin(), cleared_by_cell.end(), 0.0);
    res.f_stand = stand_fol / 9.0;
    res.cleared_fol = tot_clr;
    res.f_gen = (stand_fol + tot_clr) / 9.0;
    res.f_gen_direct = gen_fol_direct / 9.0;
    res.cleared_by_cell = cleared_by_cell;
    res.f_real = compute_f_real(sp.L, sp.W, bmask, is_clr_cell, res.final_Q, cleared_by_cell);
    res.bone_meal = bm;
    return res;
}

// ============================================================================
// 2. Extended Exact 2^M Set-Emptiness Recursion
// ============================================================================
ModelResult eval_exact_2m(const ProblemSpec& sp) {
    int N = sp.L * sp.W;
    int M = (int)sp.order.size();
    int Nmask = 1 << M;
    auto bmask = sp.blocked_mask();
    auto is_clr_d = sp.cleared_disp_mask();
    auto is_clr_cell = sp.cleared_cell_mask();

    vector<int> is_t(N, -1);
    for (int d = 0; d < M; ++d) {
        assert(!bmask[sp.order[d]]);
        is_t[sp.order[d]] = d;
    }

    vector<double> Q_T(Nmask, 1.0), Q_T_old(Nmask);
    vector<vector<double>> Q_C(N);
    for (int x = 0; x < N; ++x) {
        if (!bmask[x] && is_t[x] == -1) Q_C[x].assign(Nmask, 1.0);
    }

    // Precompute p_mask[d][m] = sum_{e in m} p_d(t_e) in O(M * 2^M)
    vector<vector<double>> pt(M, vector<double>(M, 0.0));
    vector<vector<double>> p_mask(M, vector<double>(Nmask, 0.0));
    for (int d = 0; d < M; ++d) {
        int dr = sp.order[d] / sp.W, dc = sp.order[d] % sp.W;
        for (int e = 0; e < M; ++e) {
            pt[d][e] = cell_hit_prob(dr, dc, sp.order[e] / sp.W, sp.order[e] % sp.W);
        }
        p_mask[d][0] = 0.0;
        for (int m = 1; m < Nmask; ++m) {
            int lsb = __builtin_ctz(m);
            p_mask[d][m] = p_mask[d][m ^ (1 << lsb)] + pt[d][lsb];
        }
    }

    double bm = 0.0;
    double gen_fol_direct = 0.0;
    vector<double> cleared_by_cell(N, 0.0);

    auto do_clear_targets = [&](int cmask) {
        if (cmask == 0) return;
        for (int d = 0; d < M; ++d) {
            if (cmask & (1 << d)) {
                cleared_by_cell[sp.order[d]] += (1.0 - Q_T[1 << d]);
            }
        }
        int keep = ~cmask;
        Q_T_old = Q_T;
        for (int m = 0; m < Nmask; ++m) Q_T[m] = Q_T_old[m & keep];
        for (int x = 0; x < N; ++x) {
            if (bmask[x] || is_t[x] != -1) continue;
            vector<double> old_row = Q_C[x];
            for (int m = 0; m < Nmask; ++m) Q_C[x][m] = old_row[m & keep];
        }
    };

    int all_cmask = 0;
    for (int d : sp.cleared_idx) all_cmask |= (1 << d);

    for (int cyc = 0; cyc < sp.K; ++cyc) {
        for (int d = 0; d < M; ++d) {
            int dbit = 1 << d;
            if (sp.mode == ClearMode::PRE_FIRE && is_clr_d[d]) {
                do_clear_targets(dbit);
            }

            int td = sp.order[d];
            int dr = td / sp.W, dc = td % sp.W;
            bm += Q_T[dbit];

            // Direct generated foliage accumulation before state update
            for (int e = 0; e < M; ++e) {
                double p = pt[d][e];
                if (p > 0.0) {
                    double s = 1.0 - p9(1.0 - p);
                    gen_fol_direct += s * Q_T[(1 << e) | dbit];
                }
            }
            for (int x = 0; x < N; ++x) {
                if (bmask[x] || is_t[x] != -1) continue;
                double px = cell_hit_prob(dr, dc, x / sp.W, x % sp.W);
                if (px > 0.0) {
                    double s = 1.0 - p9(1.0 - px);
                    gen_fol_direct += s * Q_C[x][dbit];
                }
            }

            Q_T_old = Q_T;
            for (int m = 1; m < Nmask; ++m) {
                double pS = p_mask[d][m];
                if (pS > 0.0) Q_T[m] = Q_T_old[m] - (1.0 - p9(1.0 - pS)) * Q_T_old[m | dbit];
            }
            for (int x = 0; x < N; ++x) {
                if (bmask[x] || is_t[x] != -1) continue;
                double px = cell_hit_prob(dr, dc, x / sp.W, x % sp.W);
                vector<double> old_row = Q_C[x];
                for (int m = 0; m < Nmask; ++m) {
                    double pS = px + p_mask[d][m];
                    if (pS > 0.0) Q_C[x][m] = old_row[m] - (1.0 - p9(1.0 - pS)) * old_row[m | dbit];
                }
            }

            if ((sp.mode == ClearMode::POST_FIRE_EVERY && is_clr_d[d]) ||
                (sp.mode == ClearMode::POST_FIRE_NONFIN && cyc < sp.K - 1 && is_clr_d[d])) {
                do_clear_targets(dbit);
            }
        }
        if (sp.mode == ClearMode::BETWEEN_CYCLE && cyc < sp.K - 1 && all_cmask != 0) {
            do_clear_targets(all_cmask);
        }
    }

    ModelResult res;
    res.final_Q.assign(N, 1.0);
    double stand_fol = 0.0;
    for (int x = 0; x < N; ++x) {
        if (bmask[x]) continue;
        double qx = (is_t[x] != -1) ? Q_T[1 << is_t[x]] : Q_C[x][0];
        res.final_Q[x] = qx;
        stand_fol += (1.0 - qx);
    }
    double tot_clr = accumulate(cleared_by_cell.begin(), cleared_by_cell.end(), 0.0);
    res.f_stand = stand_fol / 9.0;
    res.cleared_fol = tot_clr;
    res.f_gen = (stand_fol + tot_clr) / 9.0;
    res.f_gen_direct = gen_fol_direct / 9.0;
    res.cleared_by_cell = cleared_by_cell;
    res.f_real = compute_f_real(sp.L, sp.W, bmask, is_clr_cell, res.final_Q, cleared_by_cell);
    res.bone_meal = bm;
    return res;
}

// ============================================================================
// 3. Extended Pairs + Kirkwood Evaluator
// ============================================================================
ModelResult eval_kirkwood_ext(const ProblemSpec& sp) {
    int N = sp.L * sp.W;
    int M = (int)sp.order.size();
    auto bmask = sp.blocked_mask();
    auto is_clr_d = sp.cleared_disp_mask();
    auto is_clr_cell = sp.cleared_cell_mask();

    vector<double> Q(N, 1.0), Q_old(N);
    vector<vector<double>> P(M, vector<double>(N, 1.0)), P_old(M, vector<double>(N));

    double bm = 0.0;
    double gen_fol_direct = 0.0;
    vector<double> cleared_by_cell(N, 0.0);

    auto do_clear_set = [&](const vector<int>& d_list) {
        if (d_list.empty()) return;
        vector<bool> in_c(N, false);
        for (int d : d_list) {
            int td = sp.order[d];
            if (!in_c[td]) {
                in_c[td] = true;
                cleared_by_cell[td] += (1.0 - Q[td]);
            }
        }
        Q_old = Q;
        P_old = P;
        for (int x = 0; x < N; ++x) {
            if (in_c[x]) Q[x] = 1.0;
        }
        for (int e = 0; e < M; ++e) {
            int te = sp.order[e];
            bool te_c = in_c[te];
            for (int x = 0; x < N; ++x) {
                if (bmask[x]) continue;
                bool x_c = in_c[x];
                if (x_c && te_c) P[e][x] = 1.0;
                else if (x_c && !te_c) P[e][x] = Q_old[te];
                else if (!x_c && te_c) P[e][x] = Q_old[x];
                else P[e][x] = P_old[e][x];
            }
        }
    };

    for (int cyc = 0; cyc < sp.K; ++cyc) {
        for (int d = 0; d < M; ++d) {
            if (sp.mode == ClearMode::PRE_FIRE && is_clr_d[d]) {
                do_clear_set({d});
            }

            int td = sp.order[d];
            int dr = td / sp.W, dc = td % sp.W;
            bm += Q[td];
            Q_old = Q;
            P_old = P;

            for (int x = 0; x < N; ++x) {
                if (bmask[x]) continue;
                double p = cell_hit_prob(dr, dc, x / sp.W, x % sp.W);
                if (p > 0.0) {
                    double s = 1.0 - p9(1.0 - p);
                    gen_fol_direct += s * P_old[d][x];
                    Q[x] = Q_old[x] - s * P_old[d][x];
                }
            }
            const double p_td = cell_hit_prob(dr, dc, dr, dc);
            for (int x = 0; x < N; ++x) {
                if (bmask[x]) continue;
                if (x == td) {
                    P[d][x] = Q[td];
                } else {
                    P[d][x] = p9(1.0 - cell_hit_prob(dr, dc, x / sp.W, x % sp.W) - p_td) * P_old[d][x];
                }
            }
            for (int e = 0; e < M; ++e) {
                if (e == d) continue;
                int te = sp.order[e];
                int er = te / sp.W, ec = te % sp.W;
                double pte = cell_hit_prob(dr, dc, er, ec);
                for (int x = 0; x < N; ++x) {
                    if (bmask[x]) continue;
                    if (x == te) {
                        P[e][x] = Q[te];
                    } else if (x == td) {
                        P[e][x] = p9(1.0 - p_td - pte) * P_old[e][td];
                    } else {
                        double px = cell_hit_prob(dr, dc, x / sp.W, x % sp.W);
                        double pS = px + pte;
                        if (pS > 0.0) {
                            double qx = Q_old[x], qte = Q_old[te], qtd = Q_old[td];
                            double qxe = P_old[e][x], qxd = P_old[d][x], qed = P_old[e][td];
                            double kap = (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15)
                                             ? (qxe * qxd * qed) / (qx * qte * qtd)
                                             : 0.0;
                            double lo = max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
                            double hi = min({qxe, qxd, qed});
                            kap = max(lo, min(hi, kap));
                            P[e][x] = P_old[e][x] - (1.0 - p9(1.0 - pS)) * kap;
                        }
                    }
                }
            }

            if ((sp.mode == ClearMode::POST_FIRE_EVERY && is_clr_d[d]) ||
                (sp.mode == ClearMode::POST_FIRE_NONFIN && cyc < sp.K - 1 && is_clr_d[d])) {
                do_clear_set({d});
            }
        }
        if (sp.mode == ClearMode::BETWEEN_CYCLE && cyc < sp.K - 1 && !sp.cleared_idx.empty()) {
            do_clear_set(sp.cleared_idx);
        }
    }

    ModelResult res;
    res.final_Q = Q;
    double stand_fol = 0.0;
    for (int x = 0; x < N; ++x) {
        if (!bmask[x]) stand_fol += (1.0 - Q[x]);
    }
    double tot_clr = accumulate(cleared_by_cell.begin(), cleared_by_cell.end(), 0.0);
    res.f_stand = stand_fol / 9.0;
    res.cleared_fol = tot_clr;
    res.f_gen = (stand_fol + tot_clr) / 9.0;
    res.f_gen_direct = gen_fol_direct / 9.0;
    res.cleared_by_cell = cleared_by_cell;
    res.f_real = compute_f_real(sp.L, sp.W, bmask, is_clr_cell, res.final_Q, cleared_by_cell);
    res.bone_meal = bm;
    return res;
}

// ============================================================================
// 4. Extended Light (Uncorrelated) Evaluator
// ============================================================================
ModelResult eval_light_ext(const ProblemSpec& sp) {
    int N = sp.L * sp.W;
    int M = (int)sp.order.size();
    auto bmask = sp.blocked_mask();
    auto is_clr_d = sp.cleared_disp_mask();
    auto is_clr_cell = sp.cleared_cell_mask();
    const double s0 = 1.0 - p9(1.0 - 9.0 / 81.0);

    vector<double> Q(N, 1.0);
    double bm = 0.0;
    double gen_fol_direct = 0.0;
    vector<double> cleared_by_cell(N, 0.0);

    auto do_clear_set = [&](const vector<int>& d_list) {
        for (int d : d_list) {
            int td = sp.order[d];
            cleared_by_cell[td] += (1.0 - Q[td]);
            Q[td] = 1.0;
        }
    };

    for (int cyc = 0; cyc < sp.K; ++cyc) {
        for (int d = 0; d < M; ++d) {
            if (sp.mode == ClearMode::PRE_FIRE && is_clr_d[d]) {
                do_clear_set({d});
            }
            int td = sp.order[d];
            int dr = td / sp.W, dc = td % sp.W;
            double dt = Q[td];
            bm += dt;
            for (int x = 0; x < N; ++x) {
                if (bmask[x]) continue;
                if (x == td) {
                    double delta = dt * s0;
                    gen_fol_direct += delta;
                    Q[x] = dt * (1.0 - s0);
                } else {
                    double p = cell_hit_prob(dr, dc, x / sp.W, x % sp.W);
                    if (p > 0.0) {
                        double s = 1.0 - p9(1.0 - p);
                        double delta = Q[x] * dt * s;
                        gen_fol_direct += delta;
                        Q[x] *= (1.0 - dt * s);
                    }
                }
            }
            if ((sp.mode == ClearMode::POST_FIRE_EVERY && is_clr_d[d]) ||
                (sp.mode == ClearMode::POST_FIRE_NONFIN && cyc < sp.K - 1 && is_clr_d[d])) {
                do_clear_set({d});
            }
        }
        if (sp.mode == ClearMode::BETWEEN_CYCLE && cyc < sp.K - 1 && !sp.cleared_idx.empty()) {
            do_clear_set(sp.cleared_idx);
        }
    }

    ModelResult res;
    res.final_Q = Q;
    double stand_fol = 0.0;
    for (int x = 0; x < N; ++x) {
        if (!bmask[x]) stand_fol += (1.0 - Q[x]);
    }
    double tot_clr = accumulate(cleared_by_cell.begin(), cleared_by_cell.end(), 0.0);
    res.f_stand = stand_fol / 9.0;
    res.cleared_fol = tot_clr;
    res.f_gen = (stand_fol + tot_clr) / 9.0;
    res.f_gen_direct = gen_fol_direct / 9.0;
    res.cleared_by_cell = cleared_by_cell;
    res.f_real = compute_f_real(sp.L, sp.W, bmask, is_clr_cell, res.final_Q, cleared_by_cell);
    res.bone_meal = bm;
    return res;
}

// ============================================================================
// 5. Multithreaded Game-Faithful Monte Carlo Simulator (xoshiro256**)
// ============================================================================
struct SplitMix64 {
    uint64_t x;
    explicit SplitMix64(uint64_t seed) : x(seed) {}
    uint64_t next() {
        uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
};

struct Xoshiro256ss {
    uint64_t s[4];
    explicit Xoshiro256ss(uint64_t seed) {
        SplitMix64 sm(seed);
        for (int i = 0; i < 4; ++i) s[i] = sm.next();
    }
    static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    inline uint64_t next() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = rotl(s[3], 45);
        return result;
    }
};

ModelResult eval_monte_carlo(const ProblemSpec& sp, uint64_t trials) {
    int L = sp.L, W = sp.W, N = L * W;
    assert(N <= 128);
    int M = (int)sp.order.size();
    auto bmask = sp.blocked_mask();
    auto is_clr_d = sp.cleared_disp_mask();
    auto is_clr_cell = sp.cleared_cell_mask();

    uint64_t blk_lo = 0, blk_hi = 0;
    for (int x : sp.blocked) {
        if (x < 64) blk_lo |= (1ULL << x);
        else blk_hi |= (1ULL << (x - 64));
    }

    // Precompute 81 offset outcomes
    int8_t off_dr[81], off_dc[81];
    {
        int idx = 0;
        for (int r1 = 0; r1 < 3; ++r1)
            for (int r2 = 0; r2 < 3; ++r2)
                for (int c1 = 0; c1 < 3; ++c1)
                    for (int c2 = 0; c2 < 3; ++c2) {
                        off_dr[idx] = (int8_t)(r1 - r2);
                        off_dc[idx] = (int8_t)(c1 - c2);
                        ++idx;
                    }
    }

    // Precompute per-dispenser 81-entry target cell (-1 if OOB or blocked)
    vector<array<int8_t, 81>> disp_lut(M);
    for (int d = 0; d < M; ++d) {
        int tr = sp.order[d] / W, tc = sp.order[d] % W;
        for (int u = 0; u < 81; ++u) {
            int nr = tr + off_dr[u], nc = tc + off_dc[u];
            if (nr >= 0 && nr < L && nc >= 0 && nc < W) {
                int cell = nr * W + nc;
                disp_lut[d][u] = bmask[cell] ? -1 : (int8_t)cell;
            } else {
                disp_lut[d][u] = -1;
            }
        }
    }

    uint64_t all_clr_lo = 0, all_clr_hi = 0;
    for (int d : sp.cleared_idx) {
        int td = sp.order[d];
        if (td < 64) all_clr_lo |= (1ULL << td);
        else all_clr_hi |= (1ULL << (td - 64));
    }

    int n_threads = max(1u, thread::hardware_concurrency());
    vector<vector<uint64_t>> th_stand(n_threads, vector<uint64_t>(N, 0));
    vector<vector<uint64_t>> th_clr(n_threads, vector<uint64_t>(N, 0));
    vector<uint64_t> th_bm(n_threads, 0);

    vector<thread> ths;
    for (int th = 0; th < n_threads; ++th) {
        uint64_t t_beg = (trials * th) / n_threads;
        uint64_t t_end = (trials * (th + 1)) / n_threads;
        ths.emplace_back([&, th, t_beg, t_end]() {
            Xoshiro256ss rng(0xD1B54A32D192ED03ULL + (uint64_t)th * 0x9E3779B97F4A7C15ULL);
            uint64_t local_bm = 0;
            auto& l_stand = th_stand[th];
            auto& l_clr = th_clr[th];

            for (uint64_t tr = t_beg; tr < t_end; ++tr) {
                uint64_t occ_lo = 0, occ_hi = 0;
                auto is_occ = [&](int idx) -> bool {
                    return (idx < 64) ? ((occ_lo >> idx) & 1ULL) : ((occ_hi >> (idx - 64)) & 1ULL);
                };
                auto clear_cell = [&](int idx) {
                    if (idx < 64) {
                        if ((occ_lo >> idx) & 1ULL) {
                            occ_lo &= ~(1ULL << idx);
                            l_clr[idx]++;
                        }
                    } else {
                        int b = idx - 64;
                        if ((occ_hi >> b) & 1ULL) {
                            occ_hi &= ~(1ULL << b);
                            l_clr[idx]++;
                        }
                    }
                };

                for (int cyc = 0; cyc < sp.K; ++cyc) {
                    for (int d = 0; d < M; ++d) {
                        int td = sp.order[d];
                        if (sp.mode == ClearMode::PRE_FIRE && is_clr_d[d]) {
                            clear_cell(td);
                        }
                        if (!is_occ(td)) {
                            local_bm++;
                            const auto& lut = disp_lut[d];
                            uint64_t r1 = rng.next();
                            for (int k = 0; k < 5; ++k) {
                                int8_t c = lut[r1 % 81];
                                r1 /= 81;
                                if (c >= 0) {
                                    if (c < 64) occ_lo |= (1ULL << c);
                                    else occ_hi |= (1ULL << (c - 64));
                                }
                            }
                            uint64_t r2 = rng.next();
                            for (int k = 0; k < 4; ++k) {
                                int8_t c = lut[r2 % 81];
                                r2 /= 81;
                                if (c >= 0) {
                                    if (c < 64) occ_lo |= (1ULL << c);
                                    else occ_hi |= (1ULL << (c - 64));
                                }
                            }
                        }
                        if ((sp.mode == ClearMode::POST_FIRE_EVERY && is_clr_d[d]) ||
                            (sp.mode == ClearMode::POST_FIRE_NONFIN && cyc < sp.K - 1 && is_clr_d[d])) {
                            clear_cell(td);
                        }
                    }
                    if (sp.mode == ClearMode::BETWEEN_CYCLE && cyc < sp.K - 1 && !sp.cleared_idx.empty()) {
                        for (int d : sp.cleared_idx) clear_cell(sp.order[d]);
                    }
                }
                // Accumulate standing occupancy bits
                uint64_t lo = occ_lo;
                while (lo) {
                    int b = __builtin_ctzll(lo);
                    l_stand[b]++;
                    lo &= lo - 1;
                }
                uint64_t hi = occ_hi;
                while (hi) {
                    int b = __builtin_ctzll(hi);
                    l_stand[64 + b]++;
                    hi &= hi - 1;
                }
            }
            th_bm[th] = local_bm;
        });
    }
    for (auto& th : ths) th.join();

    ModelResult res;
    res.final_Q.assign(N, 1.0);
    res.cleared_by_cell.assign(N, 0.0);
    double tot_stand = 0.0, tot_clr = 0.0;
    uint64_t sum_bm = 0;
    for (int th = 0; th < n_threads; ++th) sum_bm += th_bm[th];
    for (int x = 0; x < N; ++x) {
        uint64_t s = 0, c = 0;
        for (int th = 0; th < n_threads; ++th) {
            s += th_stand[th][x];
            c += th_clr[th][x];
        }
        double fs = (double)s / (double)trials;
        double fc = (double)c / (double)trials;
        if (!bmask[x]) {
            res.final_Q[x] = 1.0 - fs;
            tot_stand += fs;
        }
        res.cleared_by_cell[x] = fc;
        tot_clr += fc;
    }
    res.f_stand = tot_stand / 9.0;
    res.cleared_fol = tot_clr;
    res.f_gen = (tot_stand + tot_clr) / 9.0;
    res.f_gen_direct = res.f_gen;
    res.f_real = compute_f_real(sp.L, sp.W, bmask, is_clr_cell, res.final_Q, res.cleared_by_cell);
    res.bone_meal = (double)sum_bm / (double)trials;
    return res;
}

static inline int cid(int r, int c, int W) { return r * W + c; }

static string fmt_coord(int idx, int W) {
    ostringstream oss;
    oss << "(" << (idx / W) << "," << (idx % W) << ")";
    return oss.str();
}

static string fmt_layout(const vector<int>& ord, int cmask, int W) {
    ostringstream oss;
    for (int i = 0; i < (int)ord.size(); ++i) {
        if (i > 0) oss << "->";
        oss << fmt_coord(ord[i], W);
        if (cmask & (1 << i)) oss << "*";
    }
    return oss.str();
}

int main(int argc, char** argv) {
    bool quick = (argc > 1 && strcmp(argv[1], "--quick") == 0);
    uint64_t mc_drift_trials = quick ? 50000ULL : 2000000ULL;
    uint64_t mc_bench_trials = quick ? 100000ULL : 2000000ULL;
    auto T0 = chrono::high_resolution_clock::now();

    // ========================================================================
    // TEST (a): Exactness Check — Exact 2^M vs Full 2^|A| Markov Chain DP
    // ========================================================================
    cout << "============================================================================\n";
    cout << "TEST (a): EXACTNESS CHECK (Exact 2^M vs Full 2^|A| Markov Chain DP)\n";
    cout << "============================================================================\n";

    struct ExactTestCase {
        string name;
        ProblemSpec sp;
    };

    vector<ExactTestCase> exact_cases = {
        {"4x4 unblk 2adj BC-single K=3",
         {4, 4, {}, {cid(1,1,4), cid(1,2,4)}, {0}, 3, ClearMode::BETWEEN_CYCLE}},
        {"4x4 unblk 3row BC-mixed K=3",
         {4, 4, {}, {cid(1,0,4), cid(1,1,4), cid(1,2,4)}, {0, 2}, 3, ClearMode::BETWEEN_CYCLE}},
        {"4x4 unblk 3tri BC-all K=3",
         {4, 4, {}, {cid(1,1,4), cid(1,2,4), cid(2,1,4)}, {0, 1, 2}, 3, ClearMode::BETWEEN_CYCLE}},
        {"4x4 sym-blk(2) 3disp BC-mixed K=3",
         {4, 4, {cid(0,0,4), cid(3,3,4)}, {cid(1,1,4), cid(1,2,4), cid(2,2,4)}, {1}, 3, ClearMode::BETWEEN_CYCLE}},
        {"4x4 asym-blk(3) 3disp BC-all K=3",
         {4, 4, {cid(0,1,4), cid(2,0,4), cid(3,2,4)}, {cid(1,1,4), cid(1,2,4), cid(2,2,4)}, {0, 1, 2}, 3, ClearMode::BETWEEN_CYCLE}},
        {"4x4 split-blk(4) 2disp BC-all K=4",
         {4, 4, {cid(0,1,4), cid(1,1,4), cid(2,1,4), cid(3,1,4)}, {cid(1,0,4), cid(2,3,4)}, {0, 1}, 4, ClearMode::BETWEEN_CYCLE}},
        {"4x3 asym-blk(2) 3disp BC-mixed K=4",
         {4, 3, {cid(0,1,3), cid(2,2,3)}, {cid(0,0,3), cid(1,1,3), cid(3,1,3)}, {0, 2}, 4, ClearMode::BETWEEN_CYCLE}},
        {"4x3 asym-blk(2) 3disp PRE_FIRE K=3",
         {4, 3, {cid(0,1,3), cid(2,2,3)}, {cid(0,0,3), cid(1,1,3), cid(2,1,3)}, {0, 1}, 3, ClearMode::PRE_FIRE}},
        {"4x3 asym-blk(2) 3disp POST_NONFIN K=3",
         {4, 3, {cid(0,1,3), cid(2,2,3)}, {cid(0,0,3), cid(1,1,3), cid(2,1,3)}, {0, 2}, 3, ClearMode::POST_FIRE_NONFIN}},
        {"4x3 asym-blk(2) 3disp POST_EVERY K=3",
         {4, 3, {cid(0,1,3), cid(2,2,3)}, {cid(0,0,3), cid(1,1,3), cid(2,1,3)}, {0, 1, 2}, 3, ClearMode::POST_FIRE_EVERY}},
        {"4x4 unblk 3tri PRE_FIRE K=3",
         {4, 4, {}, {cid(1,1,4), cid(1,2,4), cid(2,1,4)}, {1, 2}, 3, ClearMode::PRE_FIRE}},
        {"4x4 unblk 3tri POST_EVERY K=3",
         {4, 4, {}, {cid(1,1,4), cid(1,2,4), cid(2,1,4)}, {0, 2}, 3, ClearMode::POST_FIRE_EVERY}},
    };

    double max_err_a = 0.0;
    double max_cons_err = 0.0;
    cout << left << setw(38) << "Case" << right
         << setw(11) << "F_stand" << setw(11) << "F_gen" << setw(11) << "ClrFol" << setw(10) << "BM"
         << setw(12) << "|2^M-DP|" << setw(12) << "|Cons|" << "\n";
    for (const auto& tc : exact_cases) {
        auto r_dp = eval_full_dp(tc.sp);
        auto r_ex = eval_exact_2m(tc.sp);
        double err = max({
            fabs(r_ex.f_stand - r_dp.f_stand),
            fabs(r_ex.f_gen - r_dp.f_gen),
            fabs(r_ex.cleared_fol - r_dp.cleared_fol),
            fabs(r_ex.f_real - r_dp.f_real),
            fabs(r_ex.bone_meal - r_dp.bone_meal)
        });
        for (size_t i = 0; i < r_ex.final_Q.size(); ++i) {
            err = max(err, fabs(r_ex.final_Q[i] - r_dp.final_Q[i]));
            err = max(err, fabs(r_ex.cleared_by_cell[i] - r_dp.cleared_by_cell[i]));
        }
        double cons = max(fabs(r_ex.f_gen - r_ex.f_gen_direct), fabs(r_dp.f_gen - r_dp.f_gen_direct));
        max_err_a = max(max_err_a, err);
        max_cons_err = max(max_cons_err, cons);
        cout << left << setw(38) << tc.name << right
             << fixed << setprecision(6)
             << setw(11) << r_ex.f_stand
             << setw(11) << r_ex.f_gen
             << setw(11) << r_ex.cleared_fol
             << setw(10) << r_ex.bone_meal
             << scientific << setprecision(2)
             << setw(12) << err << setw(12) << cons << "\n";
        assert(err < 1e-13);
        assert(cons < 1e-13);
    }
    cout << "TEST (a) PASS: max |Exact 2^M - Full DP| = " << scientific << setprecision(3)
         << max_err_a << ", max conservation error = " << max_cons_err << "\n\n";

    // ========================================================================
    // TEST (b): Exactness Regimes of Pairs + Kirkwood (and Light comparison)
    // ========================================================================
    cout << "============================================================================\n";
    cout << "TEST (b): EXACTNESS REGIMES OF PAIRS + KIRKWOOD (AND LIGHT CHECK)\n";
    cout << "============================================================================\n";

    vector<ExactTestCase> regime_cases = {
        {"M=1 center 5x5 BC-cleared K=5",
         {5, 5, {}, {cid(2,2,5)}, {0}, 5, ClearMode::BETWEEN_CYCLE}},
        {"M=1 center 5x5 blocked(2) BC-clr K=5",
         {5, 5, {cid(2,3,5), cid(0,0,5)}, {cid(2,2,5)}, {0}, 5, ClearMode::BETWEEN_CYCLE}},
        {"M=1 center 5x5 PRE_FIRE K=5",
         {5, 5, {}, {cid(2,2,5)}, {0}, 5, ClearMode::PRE_FIRE}},
        {"M=2 dist>=3 6x9 BC-mixed K=5",
         {6, 9, {}, {cid(2,2,9), cid(2,5,9)}, {0}, 5, ClearMode::BETWEEN_CYCLE}},
        {"M=2 dist>=3 6x9 BC-all K=5",
         {6, 9, {}, {cid(2,2,9), cid(2,5,9)}, {0, 1}, 5, ClearMode::BETWEEN_CYCLE}},
        {"M=2 dist>=3 6x9 blk(3) BC-all K=5",
         {6, 9, {cid(2,3,9), cid(2,4,9), cid(1,3,9)}, {cid(2,2,9), cid(2,5,9)}, {0, 1}, 5, ClearMode::BETWEEN_CYCLE}},
        {"M=3 dist>=3 8x9 BC-mixed K=4",
         {8, 9, {}, {cid(2,2,9), cid(2,5,9), cid(5,3,9)}, {0, 2}, 4, ClearMode::BETWEEN_CYCLE}},
        {"M=3 dist>=3 8x9 BC-all K=4",
         {8, 9, {}, {cid(2,2,9), cid(2,5,9), cid(5,3,9)}, {0, 1, 2}, 4, ClearMode::BETWEEN_CYCLE}},
        {"M=3 dist>=3 8x9 PRE_FIRE all K=4",
         {8, 9, {}, {cid(2,2,9), cid(2,5,9), cid(5,3,9)}, {0, 1, 2}, 4, ClearMode::PRE_FIRE}},
        {"M=3 dist>=3 8x9 POST_EVERY all K=4",
         {8, 9, {}, {cid(2,2,9), cid(2,5,9), cid(5,3,9)}, {0, 1, 2}, 4, ClearMode::POST_FIRE_EVERY}},
        // M=2 overlapping: BM must be exact; check d0-cleared (exact F!) vs d1-cleared (approx F!)
        {"M=2 adj 6x6 BC-d0-only K=5 (EXACT!)",
         {6, 6, {}, {cid(2,2,6), cid(2,3,6)}, {0}, 5, ClearMode::BETWEEN_CYCLE}},
        {"M=2 adj 6x6 BC-d1-only K=5 (BM exact)",
         {6, 6, {}, {cid(2,2,6), cid(2,3,6)}, {1}, 5, ClearMode::BETWEEN_CYCLE}},
        {"M=2 adj 6x6 BC-all K=5 (EXACT!)",
         {6, 6, {}, {cid(2,2,6), cid(2,3,6)}, {0, 1}, 5, ClearMode::BETWEEN_CYCLE}},
        {"M=2 adj 6x6 blk(2) BC-all K=5 (EXACT!)",
         {6, 6, {cid(1,2,6), cid(3,3,6)}, {cid(2,2,6), cid(2,3,6)}, {0, 1}, 5, ClearMode::BETWEEN_CYCLE}},
        {"M=2 adj 6x6 POST_EVERY all K=5 (EXACT!)",
         {6, 6, {}, {cid(2,2,6), cid(2,3,6)}, {0, 1}, 5, ClearMode::POST_FIRE_EVERY}},
        {"M=2 adj 6x6 PRE_FIRE d0 K=5 (EXACT!)",
         {6, 6, {}, {cid(2,2,6), cid(2,3,6)}, {0}, 5, ClearMode::PRE_FIRE}},
        {"M=2 adj 6x6 PRE_FIRE d1 K=5 (BM exact)",
         {6, 6, {}, {cid(2,2,6), cid(2,3,6)}, {1}, 5, ClearMode::PRE_FIRE}},
        // M=3 overlapping with PRE_FIRE all (exact!)
        {"M=3 tri 6x6 PRE_FIRE all K=4",
         {6, 6, {}, {cid(2,2,6), cid(2,3,6), cid(3,2,6)}, {0, 1, 2}, 4, ClearMode::PRE_FIRE}},
    };

    cout << left << setw(38) << "Regime Case" << right
         << setw(12) << "|KW-Ex| F" << setw(12) << "|KW-Ex| BM"
         << setw(12) << "|KW-Ex| Clr" << setw(12) << "|Lt-Ex| F" << setw(12) << "|Lt-Ex| BM" << "\n";
    for (const auto& tc : regime_cases) {
        auto ex = eval_exact_2m(tc.sp);
        auto kw = eval_kirkwood_ext(tc.sp);
        auto lt = eval_light_ext(tc.sp);
        double ef = fabs(kw.f_stand - ex.f_stand);
        double ebm = fabs(kw.bone_meal - ex.bone_meal);
        double eclr = fabs(kw.cleared_fol - ex.cleared_fol);
        double lf = fabs(lt.f_stand - ex.f_stand);
        double lbm = fabs(lt.bone_meal - ex.bone_meal);
        cout << left << setw(38) << tc.name << right
             << scientific << setprecision(2)
             << setw(12) << ef << setw(12) << ebm << setw(12) << eclr
             << setw(12) << lf << setw(12) << lbm << "\n";
        // Assert the theoretically exact ones:
        if (tc.name.find("(BM") != string::npos) {
            assert(ebm < 1e-13);
        } else {
            assert(ef < 1e-13 && ebm < 1e-13 && eclr < 1e-13);
        }
    }
    cout << "TEST (b) PASS: All theoretical Kirkwood exactness regimes verified to < 1e-13.\n";
    cout << "  (Notice M=1 BC-cleared: Light is ALSO exact! Why? Because target resets to 1 before every cycle,\n"
            "   so firing is unconditional with prob 1 every cycle, eliminating target-cell correlation!)\n\n";

    // ========================================================================
    // TEST (c): Large-K Kirkwood Drift Stress Test (K in {1,2,3,5,10,20})
    // ========================================================================
    cout << "============================================================================\n";
    cout << "TEST (c): LARGE-K KIRKWOOD DRIFT STRESS TEST (K in {1, 2, 3, 5, 10, 20})\n";
    cout << "============================================================================\n";

    struct DriftLayout {
        string name;
        int L, W;
        vector<int> blocked;
        vector<int> order;
        vector<int> part_clr;
        vector<int> all_clr;
        bool use_mc;
    };

    vector<DriftLayout> drift_layouts = {
        {"2 adjacent (6x6)", 6, 6, {}, {cid(2,2,6), cid(2,3,6)}, {0}, {0,1}, false},
        {"3 in a row (6x7)", 6, 7, {}, {cid(2,2,7), cid(2,3,7), cid(2,4,7)}, {1}, {0,1,2}, false},
        {"2x2 block (7x7)", 7, 7, {}, {cid(3,3,7), cid(3,4,7), cid(4,3,7), cid(4,4,7)}, {0,3}, {0,1,2,3}, false},
        {"5x5 5-clump", 5, 5, {}, {cid(1,1,5), cid(1,2,5), cid(2,1,5), cid(2,2,5), cid(2,3,5)}, {0,2,4}, {0,1,2,3,4}, false},
        {"9x9 10-disp", 9, 9, {},
         {cid(2,2,9),cid(2,4,9),cid(2,6,9),cid(4,1,9),cid(4,3,9),cid(4,5,9),cid(4,7,9),cid(6,2,9),cid(6,4,9),cid(6,6,9)},
         {0,2,4,6,8}, {0,1,2,3,4,5,6,7,8,9}, true},
    };

    vector<int> drift_Ks = {1, 2, 3, 5, 10, 20};
    struct ClearVariant { string label; ClearMode mode; int which; }; // which: 0=none, 1=part, 2=all
    vector<ClearVariant> variants = {
        {"Uncleared", ClearMode::NONE, 0},
        {"BC-Part", ClearMode::BETWEEN_CYCLE, 1},
        {"BC-All", ClearMode::BETWEEN_CYCLE, 2},
        {"PostF-Part", ClearMode::POST_FIRE_NONFIN, 1},
        {"PostF-All", ClearMode::POST_FIRE_NONFIN, 2},
    };

    cout << left << setw(18) << "Layout" << setw(12) << "ClearMode" << right
         << setw(4) << "K" << setw(10) << "Ref_F"
         << setw(10) << "Lt_F%" << setw(10) << "KW_F%"
         << setw(10) << "KW_Fgen%" << setw(10) << "KW_BM%" << "\n";

    for (const auto& dl : drift_layouts) {
        for (const auto& v : variants) {
            vector<int> clr = (v.which == 0) ? vector<int>{} : (v.which == 1 ? dl.part_clr : dl.all_clr);
            for (int K : drift_Ks) {
                // On 9x9 10-disp MC, run K in {1, 3, 10, 20} (or {1, 3, 20} in --quick)
                if (dl.use_mc && (K == 2 || K == 5 || (quick && K == 10))) continue;
                ProblemSpec sp{dl.L, dl.W, dl.blocked, dl.order, clr, K, v.mode};
                auto lt = eval_light_ext(sp);
                auto kw = eval_kirkwood_ext(sp);
                ModelResult ref = dl.use_mc ? eval_monte_carlo(sp, mc_drift_trials) : eval_exact_2m(sp);
                auto pct = [](double a, double b) { return 100.0 * (a - b) / b; };
                cout << left << setw(18) << dl.name << setw(12) << v.label << right
                     << setw(4) << K
                     << fixed << setprecision(5) << setw(10) << ref.f_stand
                     << showpos << setprecision(3)
                     << setw(9) << pct(lt.f_stand, ref.f_stand) << "%"
                     << setw(9) << pct(kw.f_stand, ref.f_stand) << "%"
                     << setw(9) << pct(kw.f_gen, ref.f_gen) << "%"
                     << setw(9) << pct(kw.bone_meal, ref.bone_meal) << "%"
                     << noshowpos << "\n";
            }
        }
    }
    cout << "\n";

    // ========================================================================
    // TEST (d): Stemlight Saved Benchmark — "this benefits from a cleared dispenser.yaml"
    // ========================================================================
    cout << "============================================================================\n";
    cout << "TEST (d): STEMLIGHT BENCHMARK — this benefits from a cleared dispenser.yaml\n";
    cout << "  5x4 Crimson, M=4, K=3, order: (3,3)[CLEARED?], (0,3), (4,0), (1,1)\n";
    cout << "============================================================================\n";

    vector<int> bench_ord = {cid(3,3,4), cid(0,3,4), cid(4,0,4), cid(1,1,4)};
    for (int is_clr : {0, 1}) {
        ProblemSpec sp{5, 4, {}, bench_ord, is_clr ? vector<int>{0} : vector<int>{}, 3,
                       is_clr ? ClearMode::BETWEEN_CYCLE : ClearMode::NONE};
        auto ex = eval_exact_2m(sp);
        auto kw = eval_kirkwood_ext(sp);
        auto lt = eval_light_ext(sp);
        auto mc = eval_monte_carlo(sp, mc_bench_trials);

        cout << (is_clr ? "--- (3,3) CLEARED (between cycles) ---\n" : "--- (3,3) UNCLEARED ---\n");
        auto print_row = [&](const string& lbl, const ModelResult& r, const ModelResult& ref) {
            // Level 2a compost BM refund (FOLIAGE_PER_BM = 133/13, eta_col = 0.825)
            //   B_prod = B_raw - B_comp   (net production bone meal, excluding B_grow)
            //   B_net  = B_prod + 2.5 * F_real  (total net bone meal incl. Wald growth BM)
            //   Variant B (theta=0): non-fungi only across all generated foliage, C_comp^(0) = 8 * F_gen
            //   Variant A (theta=1, "full"): all ungrown foliage incl. inter-cycle & final-cycle failed fungi,
            //                                C_comp^(1) = G_tot - F_real = 9 * F_gen - F_real
            double fol_per_bm = 133.0 / 13.0;
            double eff = 0.825;
            double comp_stand = 8.0 * r.f_stand;
            double b_prod_stand = r.bone_meal - eff * comp_stand / fol_per_bm;
            double comp_varB = 8.0 * r.f_gen;
            double comp_varA = 9.0 * r.f_gen - r.f_real;
            double b_prod_varB = r.bone_meal - eff * comp_varB / fol_per_bm;
            double b_prod_varA = r.bone_meal - eff * comp_varA / fol_per_bm;
            double b_net_varB = b_prod_varB + 2.5 * r.f_real;
            double b_net_varA = b_prod_varA + 2.5 * r.f_real;
            double err_pct = 100.0 * (r.f_stand - ref.f_stand) / ref.f_stand;
            cout << left << setw(10) << lbl << right << fixed << setprecision(6)
                 << " F_stand=" << r.f_stand << " (" << showpos << setprecision(3) << err_pct << "%" << noshowpos << setprecision(6) << ")"
                 << " ClrFol=" << r.cleared_fol
                 << " F_gen=" << r.f_gen
                 << " F_real=" << r.f_real
                 << " B_raw=" << r.bone_meal
                 << " B_prod(std)=" << b_prod_stand
                 << " B_prod(B/A)=" << b_prod_varB << "/" << b_prod_varA
                 << " B_net(B/A)=" << b_net_varB << "/" << b_net_varA << "\n";
        };
        print_row("Exact 2^M", ex, ex);
        print_row(quick ? "MC (100k)" : "MC (2M)", mc, ex);
        print_row("Kirkwood", kw, ex);
        print_row("Light", lt, ex);
        if (is_clr) {
            cout << "  Per-cell Q_final diff (Cleared - Uncleared) on Exact 2^M:\n";
            ProblemSpec sp_u{5, 4, {}, bench_ord, {}, 3, ClearMode::NONE};
            auto ex_u = eval_exact_2m(sp_u);
            double sum_gain_other = 0.0, loss_self = 0.0;
            for (int r = 0; r < 5; ++r) {
                cout << "   row " << r << ":";
                for (int c = 0; c < 4; ++c) {
                    int x = cid(r, c, 4);
                    double df = (1.0 - ex.final_Q[x]) - (1.0 - ex_u.final_Q[x]);
                    if (x == cid(3, 3, 4)) loss_self = df;
                    else sum_gain_other += df;
                    cout << " " << showpos << setprecision(5) << df << noshowpos;
                }
                cout << "\n";
            }
            cout << fixed << setprecision(6)
                 << "  Foliage gain on other 19 cells = " << showpos << sum_gain_other
                 << ", foliage loss on (3,3) = " << loss_self
                 << ", net standing foliage = " << (sum_gain_other + loss_self)
                 << " (net F_stand = " << (sum_gain_other + loss_self) / 9.0 << ")" << noshowpos << "\n";
        }
    }
    cout << "\n";

    // ========================================================================
    // TEST (e): Exhaustive Optimum-Ranking Agreement on 4x3 (M=3, K=3 & K=4)
    // ========================================================================
    cout << "============================================================================\n";
    cout << "TEST (e): EXHAUSTIVE OPTIMUM-RANKING AGREEMENT ON 4x3 (M=3, ALL MASKS+ORDERS)\n";
    cout << "============================================================================\n";

    struct OptSearchCase {
        string name;
        int L, W, M, K;
        vector<int> blocked;
    };

    vector<OptSearchCase> opt_cases = quick
        ? vector<OptSearchCase>{
              {"4x3 unblocked M=3 K=4", 4, 3, 3, 4, {}},
              {"4x3 asym-blk{(0,1),(2,2)} M=3 K=4", 4, 3, 3, 4, {cid(0,1,3), cid(2,2,3)}},
          }
        : vector<OptSearchCase>{
              {"4x3 unblocked M=3 K=3", 4, 3, 3, 3, {}},
              {"4x3 unblocked M=3 K=4", 4, 3, 3, 4, {}},
              {"4x3 asym-blk{(0,1),(2,2)} M=3 K=3", 4, 3, 3, 3, {cid(0,1,3), cid(2,2,3)}},
              {"4x3 asym-blk{(0,1),(2,2)} M=3 K=4", 4, 3, 3, 4, {cid(0,1,3), cid(2,2,3)}},
              {"4x3 center-blk{(1,1),(2,1)} M=3 K=4", 4, 3, 3, 4, {cid(1,1,3), cid(2,1,3)}},
          };

    for (const auto& oc : opt_cases) {
        int N = oc.L * oc.W;
        vector<bool> bmask(N, false);
        for (int b : oc.blocked) bmask[b] = true;
        vector<int> act;
        for (int x = 0; x < N; ++x) if (!bmask[x]) act.push_back(x);
        int Na = (int)act.size();

        // Build symmetry group G_B (subset of D2 since 4 != 3)
        vector<vector<int>> smaps;
        for (int sr = 0; sr < 2; ++sr) {
            for (int sc = 0; sc < 2; ++sc) {
                vector<int> mp(N);
                bool ok = true;
                for (int r = 0; r < oc.L; ++r) {
                    for (int c = 0; c < oc.W; ++c) {
                        int nr = sr ? (oc.L - 1 - r) : r;
                        int nc = sc ? (oc.W - 1 - c) : c;
                        mp[r * oc.W + c] = nr * oc.W + nc;
                        if (bmask[r * oc.W + c] != bmask[nr * oc.W + nc]) ok = false;
                    }
                }
                if (ok) smaps.push_back(mp);
            }
        }

        // Canonical placements
        vector<vector<int>> cands;
        for (int i = 0; i < Na; ++i)
            for (int j = i + 1; j < Na; ++j)
                for (int k = j + 1; k < Na; ++k) {
                    vector<int> comb = {act[i], act[j], act[k]};
                    bool is_min = true;
                    for (size_t si = 1; si < smaps.size(); ++si) {
                        vector<int> tmp = {smaps[si][comb[0]], smaps[si][comb[1]], smaps[si][comb[2]]};
                        sort(tmp.begin(), tmp.end());
                        if (tmp < comb) { is_min = false; break; }
                    }
                    if (is_min) cands.push_back(comb);
                }

        // Track best for F_stand, F_gen, F_real across Exact, Kirkwood, Light
        // Also track specifically for non-empty cleared masks (cmask > 0) for F_stand!
        struct BestRec {
            double val = -1.0;
            vector<int> ord;
            int cmask = 0;
            double ex_val = -1.0;
        };
        // 0: F_stand (all masks), 1: F_stand (cmask > 0), 2: F_gen (all masks), 3: F_real (all masks)
        array<BestRec, 4> best_ex, best_kw, best_lt;
        double max_kw_err_stand = 0.0, max_lt_err_stand = 0.0;
        double max_kw_err_clr = 0.0, max_lt_err_clr = 0.0;
        long long total_configs = 0;

        for (const auto& comb : cands) {
            vector<int> perm = comb;
            do {
                for (int cm = 0; cm < (1 << oc.M); ++cm) {
                    vector<int> clr_idx;
                    for (int b = 0; b < oc.M; ++b) if (cm & (1 << b)) clr_idx.push_back(b);
                    ProblemSpec sp{oc.L, oc.W, oc.blocked, perm, clr_idx, oc.K,
                                   cm ? ClearMode::BETWEEN_CYCLE : ClearMode::NONE};
                    auto ex = eval_exact_2m(sp);
                    auto kw = eval_kirkwood_ext(sp);
                    auto lt = eval_light_ext(sp);
                    total_configs++;

                    double re_kw = 100.0 * fabs(kw.f_stand - ex.f_stand) / ex.f_stand;
                    double re_lt = 100.0 * fabs(lt.f_stand - ex.f_stand) / ex.f_stand;
                    max_kw_err_stand = max(max_kw_err_stand, re_kw);
                    max_lt_err_stand = max(max_lt_err_stand, re_lt);
                    if (cm > 0) {
                        max_kw_err_clr = max(max_kw_err_clr, re_kw);
                        max_lt_err_clr = max(max_lt_err_clr, re_lt);
                    }

                    auto upd = [&](int slot, double ve, double vk, double vl) {
                        if (ve > best_ex[slot].val + 1e-13) best_ex[slot] = {ve, perm, cm, ve};
                        if (vk > best_kw[slot].val + 1e-13) best_kw[slot] = {vk, perm, cm, ve};
                        if (vl > best_lt[slot].val + 1e-13) best_lt[slot] = {vl, perm, cm, ve};
                    };
                    upd(0, ex.f_stand, kw.f_stand, lt.f_stand);
                    if (cm > 0) upd(1, ex.f_stand, kw.f_stand, lt.f_stand);
                    upd(2, ex.f_gen, kw.f_gen, lt.f_gen);
                    upd(3, ex.f_real, kw.f_real, lt.f_real);
                }
            } while (next_permutation(perm.begin(), perm.end()));
        }

        cout << "\nCase: " << oc.name << " (|G_B|=" << smaps.size()
             << ", canon_sets=" << cands.size() << ", total_configs=" << total_configs << ")\n";
        cout << fixed << setprecision(3)
             << "  Max rel |err| on F_stand: KW=" << max_kw_err_stand << "% (cm>0: " << max_kw_err_clr
             << "%), Light=" << max_lt_err_stand << "% (cm>0: " << max_lt_err_clr << "%)\n";

        const char* slot_names[4] = {"F_stand (all masks)", "F_stand (cmask>0)", "F_gen (all masks)", "F_real (L2a all)"};
        for (int s = 0; s < 4; ++s) {
            bool kw_ok = fabs(best_kw[s].ex_val - best_ex[s].val) < 1e-12;
            bool lt_ok = fabs(best_lt[s].ex_val - best_ex[s].val) < 1e-12;
            cout << "  [" << slot_names[s] << "]\n" << fixed << setprecision(6)
                 << "    Exact: " << best_ex[s].val << "  " << fmt_layout(best_ex[s].ord, best_ex[s].cmask, oc.W) << "\n"
                 << "    Kirk : " << best_kw[s].val << " (trueEx=" << best_kw[s].ex_val << ", "
                 << (kw_ok ? "AGREE" : "DISAGREE!") << ")  " << fmt_layout(best_kw[s].ord, best_kw[s].cmask, oc.W) << "\n"
                 << "    Light: " << best_lt[s].val << " (trueEx=" << best_lt[s].ex_val << ", "
                 << (lt_ok ? "AGREE" : "DISAGREE!") << ")  " << fmt_layout(best_lt[s].ord, best_lt[s].cmask, oc.W) << "\n";
        }
    }

    auto T1 = chrono::high_resolution_clock::now();
    cout << "\nHarness 1 finished in " << fixed << setprecision(2)
         << chrono::duration<double>(T1 - T0).count() << "s.\n";
    return 0;
}
