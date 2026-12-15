#include "kirkwood_ibp.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <vector>

using namespace silviculture;

namespace {

// =====================================================================
// Part 1: Paper 02 §9 BM Pruner Benchmark (Theorem 9.1 & Corollary 9.1)
// =====================================================================
struct BMBenchStats {
    double best_f = -1.0;
    long long nodes = 0;
    long long leaves = 0;
    long long bm_pruned = 0;
    double elapsed_ms = 0.0;
    int best_M = 0;
};

// Lightweight Kirkwood BoxState + scalar B_raw^L for Basic clearing (F_stand, C_comp = 8*F_stand)
// on canonical placements T (with optional clearing mask C_clr).
// Uses Stage 1 1-box + Stage 3 2-box (or 1-box) with scalar B_raw^L pruner.
struct BMBox {
    std::vector<double> QL, QU;
    std::vector<std::vector<double>> PL, PU;
    double braw_L = 0.0;
};

inline void bm_step_box(int L, int W, const std::vector<int>& S, int M, int d,
                        BMBox& st, const std::vector<bool>& blk) {
    const int N = L * W;
    int td = S[d], dr = td / W, dc = td % W;
    st.braw_L += st.QL[td];

    auto QL_old = st.QL, QU_old = st.QU;
    auto PL_old = st.PL, PU_old = st.PU;

    double p_td = cell_hit_prob(dr, dc, dr, dc);
    double s0 = 1.0 - p9(1.0 - p_td);

    for (int x = 0; x < N; ++x) {
        if (blk[x]) continue;
        if (x == td) {
            st.QL[x] = (1.0 - s0) * QL_old[x];
            st.QU[x] = (1.0 - s0) * QU_old[x];
        } else {
            double px = cell_hit_prob(dr, dc, x / W, x % W);
            if (px > 0.0) {
                double sx = 1.0 - p9(1.0 - px);
                st.QL[x] = std::max((1.0 - sx) * QL_old[x], QL_old[x] - sx * PU_old[d][x]);
                st.QU[x] = std::min(1.0, std::max(st.QL[x], QU_old[x] - sx * PL_old[d][x]));
            }
        }
    }
    for (int x = 0; x < N; ++x) {
        if (blk[x]) continue;
        if (x == td) {
            st.PL[d][x] = st.QL[td];
            st.PU[d][x] = st.QU[td];
        } else {
            double m = p9(1.0 - cell_hit_prob(dr, dc, x / W, x % W) - p_td);
            st.PL[d][x] = m * PL_old[d][x];
            st.PU[d][x] = m * PU_old[d][x];
        }
    }
    for (int e = 0; e < M; ++e) {
        if (e == d) continue;
        int te = S[e], er = te / W, ec = te % W;
        double pte = cell_hit_prob(dr, dc, er, ec);
        for (int x = 0; x < N; ++x) {
            if (blk[x]) continue;
            if (x == te) {
                st.PL[e][x] = st.QL[te];
                st.PU[e][x] = st.QU[te];
            } else if (x == td) {
                if (pte > 0.0 || p_td > 0.0) {
                    double m = p9(1.0 - p_td - pte);
                    st.PL[e][x] = m * PL_old[e][td];
                    st.PU[e][x] = m * PU_old[e][td];
                }
            } else {
                double px = cell_hit_prob(dr, dc, x / W, x % W);
                double pS = px + pte;
                if (pS > 0.0) {
                    double alpha = 1.0 - p9(1.0 - pS);
                    auto bnds = Grid5x5Engine::pe_step_bounds(alpha,
                        PL_old[e][x], PU_old[e][x],
                        PL_old[d][x], PU_old[d][x],
                        PL_old[e][td], PU_old[e][td],
                        QL_old[x], QU_old[x],
                        QL_old[te], QU_old[te],
                        QL_old[td], QU_old[td]);
                    double pl = std::max(bnds.first, st.QL[x] + st.QL[te] - 1.0);
                    double pu = std::min({bnds.second, st.QU[x], st.QU[te]});
                    st.PL[e][x] = std::max(0.0, pl);
                    st.PU[e][x] = std::min(1.0, std::max(st.PL[e][x], pu));
                }
            }
        }
    }
}

inline void bm_stage1_tail(int L, int W, const std::vector<int>& S, int M, int start_idx,
                           BMBox& st, const std::vector<bool>& blk) {
    const int N = L * W;
    // Scalar B_raw^L tail lower bound (Theorem 9.1(2))
    double braw_add = 0.0;
    for (int i = start_idx; i < M; ++i) {
        int td = S[i], tr = td / W, tc = td % W;
        double prod = 1.0;
        for (int j = start_idx; j < M; ++j) {
            if (j == i) continue;
            int tj = S[j];
            double p = cell_hit_prob(tj / W, tj % W, tr, tc);
            if (p > 0.0) prod *= p9(1.0 - p);
        }
        braw_add += st.QL[td] * prod;
    }
    st.braw_L += braw_add;

    std::vector<double> qL_next(N), qU_next(N);
    for (int x = 0; x < N; ++x) {
        if (blk[x]) continue;
        double prod_L = 1.0;
        for (int i = start_idx; i < M; ++i) {
            int ti = S[i];
            double p = cell_hit_prob(ti / W, ti % W, x / W, x % W);
            if (p > 0.0) prod_L *= p9(1.0 - p);
        }
        qL_next[x] = st.QL[x] * prod_L;

        // Upper bound on Q'(x): cannot exceed Q^U(x) * prod (1 - s_d(x) * Q^L_min(t_d))?
        // Actually in Stage 1, Q_min_all^L(t_d) = QL[t_d] * prod_{j!=d} (1 - s_j(t_d))
        double qU = st.QU[x];
        for (int i = start_idx; i < M; ++i) {
            int ti = S[i];
            double p = cell_hit_prob(ti / W, ti % W, x / W, x % W);
            if (p > 0.0) {
                double sx = 1.0 - p9(1.0 - p);
                double q_min_ti = st.QL[ti];
                for (int j = start_idx; j < M; ++j) {
                    if (j == i) continue;
                    double pj = cell_hit_prob(S[j] / W, S[j] % W, ti / W, ti % W);
                    if (pj > 0.0) q_min_ti *= p9(1.0 - pj);
                }
                qU *= (1.0 - sx * q_min_ti);
            }
        }
        qU_next[x] = std::min(1.0, std::max(qL_next[x], qU));
    }
    st.QL.swap(qL_next);
    st.QU.swap(qU_next);
    for (int e = 0; e < M; ++e) {
        int te = S[e];
        for (int x = 0; x < N; ++x) {
            if (blk[x]) continue;
            if (x == te) {
                st.PL[e][x] = st.QL[te];
                st.PU[e][x] = st.QU[te];
            } else {
                st.PL[e][x] = std::max(0.0, st.QL[x] + st.QL[te] - 1.0);
                st.PU[e][x] = std::min(st.QU[x], st.QU[te]);
            }
        }
    }
}

inline void bm_clear_box(int N, const std::vector<int>& S, int M, int cm, BMBox& st, const std::vector<bool>& blk) {
    if (cm == 0) return;
    for (int d = 0; d < M; ++d) {
        if (!(cm & (1 << d))) continue;
        int td = S[d];
        st.QL[td] = 1.0;
        st.QU[td] = 1.0;
        for (int x = 0; x < N; ++x) {
            if (blk[x]) continue;
            st.PL[d][x] = st.QL[x];
            st.PU[d][x] = st.QU[x];
        }
        for (int e = 0; e < M; ++e) {
            if (e != d) {
                st.PL[e][td] = st.QL[S[e]];
                st.PU[e][td] = st.QU[S[e]];
            }
        }
    }
}

// Generate canonical subsets of size M under D4/D2 symmetry preserving `blk`
std::vector<std::vector<int>> gen_canon_sets(int L, int W, int M, const std::vector<bool>& blk) {
    const int N = L * W;
    std::vector<int> active;
    for (int x = 0; x < N; ++x) if (!blk[x]) active.push_back(x);

    // Build D4/D2 transforms that preserve blk
    std::vector<std::vector<int>> syms;
    for (int rot = 0; rot < 4; ++rot) {
        if ((rot % 2 == 1) && L != W) continue;
        for (int flip = 0; flip < 2; ++flip) {
            std::vector<int> mp(N, -1);
            bool ok = true;
            for (int r = 0; r < L; ++r) {
                for (int c = 0; c < W; ++c) {
                    int nr = r, nc = flip ? (W - 1 - c) : c;
                    if (rot == 1) { int tr = nc, tc = L - 1 - nr; nr = tr; nc = tc; }
                    else if (rot == 2) { nr = L - 1 - nr; nc = W - 1 - nc; }
                    else if (rot == 3) { int tr = W - 1 - nc, tc = nr; nr = tr; nc = tc; }
                    int u = r * W + c, v = nr * W + nc;
                    if (blk[u] != blk[v]) { ok = false; break; }
                    mp[u] = v;
                }
                if (!ok) break;
            }
            if (ok) syms.push_back(mp);
        }
    }

    std::vector<std::vector<int>> out;
    std::vector<int> cur;
    auto dfs = [&](auto& self, int idx) -> void {
        if (static_cast<int>(cur.size()) == M) {
            // Check canonicality
            for (const auto& mp : syms) {
                std::vector<int> img(M);
                for (int i = 0; i < M; ++i) img[i] = mp[cur[i]];
                std::sort(img.begin(), img.end());
                if (img < cur) return;
            }
            out.push_back(cur);
            return;
        }
        int rem = M - static_cast<int>(cur.size());
        for (int i = idx; i <= static_cast<int>(active.size()) - rem; ++i) {
            cur.push_back(active[i]);
            self(self, i + 1);
            cur.pop_back();
        }
    };
    dfs(dfs, 0);
    return out;
}

BMBenchStats run_bm_bnb(int L, int W, int M_min, int M_max, int K,
                        const std::vector<bool>& blk, double beta_bm,
                        double eta_col, bool use_bm_pruner, bool all_cleared) {
    auto t0 = std::chrono::steady_clock::now();
    const int N = L * W;
    const double bm_slope = beta_bm + (8.0 * eta_col) / (133.0 / 13.0);
    BMBenchStats stats;
    stats.best_f = 0.0;

    for (int M = M_min; M <= M_max; ++M) {
        auto sets = gen_canon_sets(L, W, M, blk);
        int cm = all_cleared ? ((1 << M) - 1) : 0;

        for (const auto& T_set : sets) {
            {
                std::vector<int> order = T_set;
                // BnB DFS over permutations of T_set
                auto dfs = [&](auto& self, int depth, BMBox st) -> void {
                    stats.nodes++;
                    if (depth == M) {
                        // Leaf evaluation via Kirkwood
                        // Compute exact Kirkwood F_stand and B_raw
                        std::vector<double> Q(N, 1.0), Q_old(N);
                        std::vector<std::vector<double>> P(M, std::vector<double>(N, 1.0)), P_old(M, std::vector<double>(N));
                        for (int x = 0; x < N; ++x) if (blk[x]) { Q[x] = 0.0; for (int e = 0; e < M; ++e) P[e][x] = 0.0; }
                        double braw = 0.0;
                        for (int cyc = 0; cyc < K; ++cyc) {
                            for (int d = 0; d < M; ++d) {
                                int td = order[d], dr = td / W, dc = td % W;
                                braw += Q[td];
                                Q_old = Q; P_old = P;
                                for (int x = 0; x < N; ++x) {
                                    if (blk[x]) continue;
                                    double p = cell_hit_prob(dr, dc, x / W, x % W);
                                    if (p > 0.0) Q[x] = Q_old[x] - (1.0 - p9(1.0 - p)) * P_old[d][x];
                                }
                                double p_td = cell_hit_prob(dr, dc, dr, dc);
                                for (int x = 0; x < N; ++x) {
                                    if (blk[x]) continue;
                                    if (x == td) P[d][x] = Q[td];
                                    else P[d][x] = p9(1.0 - cell_hit_prob(dr, dc, x / W, x % W) - p_td) * P_old[d][x];
                                }
                                for (int e = 0; e < M; ++e) {
                                    if (e == d) continue;
                                    int te = order[e], er = te / W, ec = te % W;
                                    double pte = cell_hit_prob(dr, dc, er, ec);
                                    for (int x = 0; x < N; ++x) {
                                        if (blk[x]) continue;
                                        if (x == te) P[e][x] = Q[te];
                                        else if (x == td) {
                                            if (pte > 0.0 || p_td > 0.0) P[e][x] = p9(1.0 - p_td - pte) * P_old[e][td];
                                        } else {
                                            double px = cell_hit_prob(dr, dc, x / W, x % W);
                                            if (px + pte > 0.0) {
                                                double qx = Q_old[x], qte = Q_old[te], qtd = Q_old[td];
                                                double qxe = P_old[e][x], qxd = P_old[d][x], qed = P_old[e][td];
                                                double kap = (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15)
                                                    ? (qxe * qxd * qed) / (qx * qte * qtd) : 0.0;
                                                double lo = std::max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
                                                double hi = std::min({qxe, qxd, qed});
                                                kap = std::min(hi, std::max(lo, kap));
                                                P[e][x] = P_old[e][x] - (1.0 - p9(1.0 - px - pte)) * kap;
                                            }
                                        }
                                    }
                                }
                            }
                            if (cyc < K - 1 && cm != 0) {
                                for (int d = 0; d < M; ++d) {
                                    if (!(cm & (1 << d))) continue;
                                    int td = order[d];
                                    Q[td] = 1.0;
                                    for (int x = 0; x < N; ++x) if (!blk[x]) P[d][x] = Q[x];
                                    for (int e = 0; e < M; ++e) if (e != d) P[e][td] = Q[order[e]];
                                }
                            }
                        }
                        double f_stand = 0.0;
                        for (int x = 0; x < N; ++x) if (!blk[x]) f_stand += (1.0 - Q[x]) / 9.0;
                        stats.leaves++;
                        if (f_stand > 0.0 && braw < bm_slope * f_stand) {
                            if (f_stand > stats.best_f) {
                                stats.best_f = f_stand;
                                stats.best_M = M;
                            }
                        }
                        return;
                    }

                    // Compute upper bound U and lower bound braw_L via Stage 1 completion
                    BMBox ub = st;
                    for (int cyc = 0; cyc < K; ++cyc) {
                        if (cyc == 0) bm_stage1_tail(L, W, order, M, depth, ub, blk);
                        else bm_stage1_tail(L, W, order, M, 0, ub, blk);
                        if (cyc < K - 1) bm_clear_box(N, order, M, cm, ub, blk);
                    }
                    double U = 0.0;
                    for (int x = 0; x < N; ++x) if (!blk[x]) U += (1.0 - ub.QL[x]) / 9.0;
                    if (U <= stats.best_f + 1e-12) return;
                    if (use_bm_pruner && ub.braw_L >= bm_slope * U - 1e-12) {
                        stats.bm_pruned++;
                        return;
                    }

                    for (int i = depth; i < M; ++i) {
                        std::swap(order[depth], order[i]);
                        // Note: clear_mask bits must stay aligned if cm != 0; here we test uncleared or swap cm bits
                        int cm_next = cm;
                        if (cm != 0) {
                            bool b1 = (cm >> depth) & 1;
                            bool b2 = (cm >> i) & 1;
                            if (b1 != b2) cm_next ^= (1 << depth) | (1 << i);
                        }
                        BMBox nxt = st;
                        bm_step_box(L, W, order, M, depth, nxt, blk);
                        int saved_cm = cm;
                        (void)saved_cm;
                        // Keep simple: only uncleared_only=true for general swap, or pass cm_next
                        self(self, depth + 1, nxt);
                        std::swap(order[depth], order[i]);
                    }
                };

                BMBox init;
                init.QL.assign(N, 1.0);
                init.QU.assign(N, 1.0);
                init.PL.assign(M, std::vector<double>(N, 1.0));
                init.PU.assign(M, std::vector<double>(N, 1.0));
                for (int x = 0; x < N; ++x) if (blk[x]) {
                    init.QL[x] = init.QU[x] = 0.0;
                    for (int e = 0; e < M; ++e) init.PL[e][x] = init.PU[e][x] = 0.0;
                }
                dfs(dfs, 0, init);
            }
        }
    }
    auto t1 = std::chrono::steady_clock::now();
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return stats;
}

// =====================================================================
// Part 2: Paper 02 §11 Exact 2^M Bound Benchmark (U_ind vs U_dec)
// =====================================================================
double eval_u_ind(int L, int W, const std::vector<int>& T, int K, const std::vector<bool>& blk) {
    const int N = L * W;
    double u = 0.0;
    for (int x = 0; x < N; ++x) {
        if (blk[x]) continue;
        double rho = 1.0;
        for (int td : T) {
            double p = cell_hit_prob(td / W, td % W, x / W, x % W);
            if (p > 0.0) rho *= p9(1.0 - p);
        }
        u += (1.0 - std::pow(rho, K)) / 9.0;
    }
    return u;
}

double eval_u_dec(int L, int W, const std::vector<int>& T, int K, const std::vector<bool>& blk) {
    const int N = L * W;
    const int M = static_cast<int>(T.size());
    const double s0 = 1.0 - p9(1.0 - 9.0 / 81.0);
    std::vector<double> QL(N, 1.0);
    std::vector<bool> is_T(N, false);
    for (int td : T) is_T[td] = true;

    for (int c = 0; c < K; ++c) {
        double u_d = std::pow(1.0 - s0, c);
        std::vector<double> next_QL(N, 1.0);
        for (int x = 0; x < N; ++x) {
            if (blk[x]) { next_QL[x] = 0.0; continue; }
            double q_mul = is_T[x] ? (1.0 - s0) * QL[x] : QL[x];
            double sum_sub = 0.0;
            for (int d = 0; d < M; ++d) {
                int td = T[d];
                if (td == x) continue;
                double sd = 1.0 - p9(1.0 - cell_hit_prob(td / W, td % W, x / W, x % W));
                if (sd == 0.0) continue;
                double q_excl = QL[x];
                for (int dp = 0; dp < M; ++dp) {
                    if (dp == d) continue;
                    int tdp = T[dp];
                    double sdp = 1.0 - p9(1.0 - cell_hit_prob(tdp / W, tdp % W, x / W, x % W));
                    if (sdp > 0.0) q_excl *= (1.0 - sdp);
                }
                double xi = (q_excl > 1e-15) ? std::min(1.0, u_d / q_excl) : 1.0;
                q_mul *= (1.0 - sd * xi);
                sum_sub += sd * u_d;
            }
            double q_sub = (is_T[x] ? (1.0 - s0) : 1.0) * (QL[x] - sum_sub);
            next_QL[x] = std::max({0.0, q_mul, q_sub});
        }
        QL.swap(next_QL);
    }
    double u = 0.0;
    for (int x = 0; x < N; ++x) if (!blk[x]) u += (1.0 - QL[x]) / 9.0;
    return u;
}

struct ExactBnBStats {
    double best_f = 0.0;
    int canon_sets = 0;
    int root_pruned = 0;
    long long leaves = 0;
    double elapsed_ms = 0.0;
};

ExactBnBStats run_exact_bnb(int L, int W, int M, int K, const std::vector<bool>& blk, bool use_udec) {
    auto t0 = std::chrono::steady_clock::now();
    auto sets = gen_canon_sets(L, W, M, blk);
    ExactBnBStats stats;
    stats.canon_sets = static_cast<int>(sets.size());

    // Warm start on first few canonical sets to seed F_inc
    for (int idx = 0; idx < std::min(20, static_cast<int>(sets.size())); ++idx) {
        auto r = eval_exact_grid(L, W, sets[idx].data(), M, K);
        if (r.fungi > stats.best_f) stats.best_f = r.fungi;
    }

    for (const auto& T_set : sets) {
        double root_ub = use_udec ? eval_u_dec(L, W, T_set, K, blk) : eval_u_ind(L, W, T_set, K, blk);
        if (root_ub <= stats.best_f + 1e-12) {
            stats.root_pruned++;
            continue;
        }
        // Simple Fréchet-Box IBP DFS over permutations of T_set (no Stage-1 pair contraction)
        std::vector<int> order = T_set;
        auto dfs = [&](auto& self, int depth, BMBox st) -> void {
            if (depth == M) {
                auto r = eval_exact_grid(L, W, order.data(), M, K);
                stats.leaves++;
                if (r.fungi > stats.best_f) stats.best_f = r.fungi;
                return;
            }
            // Bounds check using Stage 1 tail (without pair contraction, sound for Exact 2^M!)
            BMBox ub = st;
            for (int cyc = 0; cyc < K; ++cyc) {
                bm_stage1_tail(L, W, order, M, (cyc == 0 ? depth : 0), ub, blk);
            }
            double U = 0.0;
            for (int x = 0; x < L * W; ++x) if (!blk[x]) U += (1.0 - ub.QL[x]) / 9.0;
            if (U <= stats.best_f + 1e-12) return;

            for (int i = depth; i < M; ++i) {
                std::swap(order[depth], order[i]);
                BMBox nxt = st;
                // Note: bm_step_box uses pe_step_bounds (Fréchet-clipped Kirkwood), wait:
                // for Exact 2^M soundness we MUST use pure Fréchet bounds (no Kirkwood!),
                // i.e. Exact Fréchet-Box IBP (Prop. 11.1(3))!
                // Here depth=0..M-1 only branches on permutations; let's just check Exact Fréchet step:
                // Actually, let's use exact Fréchet step directly so it's 100% sound for Exact 2^M!
                const int N = L * W;
                int td = order[depth], dr = td / W, dc = td % W;
                auto QL_old = nxt.QL, QU_old = nxt.QU;
                auto PL_old = nxt.PL, PU_old = nxt.PU;
                double p_td = cell_hit_prob(dr, dc, dr, dc);
                double s0 = 1.0 - p9(1.0 - p_td);
                for (int x = 0; x < N; ++x) {
                    if (blk[x]) continue;
                    if (x == td) { nxt.QL[x] = (1.0 - s0) * QL_old[x]; nxt.QU[x] = (1.0 - s0) * QU_old[x]; }
                    else {
                        double px = cell_hit_prob(dr, dc, x / W, x % W);
                        if (px > 0.0) {
                            double sx = 1.0 - p9(1.0 - px);
                            nxt.QL[x] = std::max((1.0 - sx) * QL_old[x], QL_old[x] - sx * PU_old[depth][x]);
                            nxt.QU[x] = std::min(1.0, std::max(nxt.QL[x], QU_old[x] - sx * PL_old[depth][x]));
                        }
                    }
                }
                for (int x = 0; x < N; ++x) {
                    if (blk[x]) continue;
                    if (x == td) { nxt.PL[depth][x] = nxt.QL[td]; nxt.PU[depth][x] = nxt.QU[td]; }
                    else {
                        double m = p9(1.0 - cell_hit_prob(dr, dc, x / W, x % W) - p_td);
                        nxt.PL[depth][x] = m * PL_old[depth][x];
                        nxt.PU[depth][x] = m * PU_old[depth][x];
                    }
                }
                for (int e = 0; e < M; ++e) {
                    if (e == depth) continue;
                    int te = order[e], er = te / W, ec = te % W;
                    double pte = cell_hit_prob(dr, dc, er, ec);
                    for (int x = 0; x < N; ++x) {
                        if (blk[x]) continue;
                        if (x == te) { nxt.PL[e][x] = nxt.QL[te]; nxt.PU[e][x] = nxt.QU[te]; }
                        else if (x == td) {
                            if (pte > 0.0 || p_td > 0.0) {
                                double m = p9(1.0 - p_td - pte);
                                nxt.PL[e][x] = m * PL_old[e][td]; nxt.PU[e][x] = m * PU_old[e][td];
                            }
                        } else {
                            double px = cell_hit_prob(dr, dc, x / W, x % W);
                            if (px + pte > 0.0) {
                                double alpha = 1.0 - p9(1.0 - px - pte);
                                double pl = std::max({0.0, (1.0 - alpha) * PL_old[e][x],
                                    PL_old[e][x] - alpha * PU_old[depth][x],
                                    PL_old[e][x] - alpha * PU_old[e][td],
                                    nxt.QL[x] + nxt.QL[te] - 1.0});
                                double pu = std::min({PU_old[e][x],
                                    (1.0 - alpha) * PU_old[e][x] - alpha * (PL_old[depth][x] - QU_old[x]),
                                    (1.0 - alpha) * PU_old[e][x] - alpha * (PL_old[e][td] - QU_old[te]),
                                    PU_old[e][x] - alpha * (PL_old[depth][x] + PL_old[e][td] - QU_old[td]),
                                    nxt.QU[x], nxt.QU[te]});
                                nxt.PL[e][x] = std::max(0.0, pl);
                                nxt.PU[e][x] = std::min(1.0, std::max(nxt.PL[e][x], pu));
                            }
                        }
                    }
                }
                self(self, depth + 1, nxt);
                std::swap(order[depth], order[i]);
            }
        };

        BMBox init;
        const int N = L * W;
        init.QL.assign(N, 1.0); init.QU.assign(N, 1.0);
        init.PL.assign(M, std::vector<double>(N, 1.0));
        init.PU.assign(M, std::vector<double>(N, 1.0));
        for (int x = 0; x < N; ++x) if (blk[x]) {
            init.QL[x] = init.QU[x] = 0.0;
            for (int e = 0; e < M; ++e) init.PL[e][x] = init.PU[e][x] = 0.0;
        }
        dfs(dfs, 0, init);
    }

    auto t1 = std::chrono::steady_clock::now();
    stats.elapsed_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    return stats;
}

} // namespace

int main() {
    std::cout << std::fixed << std::setprecision(6);

    std::cout << "=== PART 1: Paper 02 §9 Scalar B_raw^L BM Pruner Benchmarks ===\n";
    {
        std::vector<bool> blk(25, false);
        blk[2 * 5 + 2] = true;
        // All-cleared C_clr=T (cm = (1<<M)-1) on 5x5 ctr-blk M=4 K=4, plus M in [2,4]
        for (double beta : {4.5, 5.35, 6.0, 6.5}) {
            auto s_off = run_bm_bnb(5, 5, 4, 4, 4, blk, beta, 0.825, false, true);
            auto s_on  = run_bm_bnb(5, 5, 4, 4, 4, blk, beta, 0.825, true, true);
            double speedup = s_off.elapsed_ms / std::max(0.01, s_on.elapsed_ms);
            std::cout << "5x5 ctr-blk ALL-CLR M=4 K=4 beta=" << std::setprecision(2) << beta
                      << " | F*=" << std::setprecision(6) << s_on.best_f
                      << " | off: nodes=" << s_off.nodes << " leaves=" << s_off.leaves << " t=" << std::setprecision(1) << s_off.elapsed_ms << "ms"
                      << " | on: nodes=" << s_on.nodes << " bm_pr=" << s_on.bm_pruned << " leaves=" << s_on.leaves << " t=" << s_on.elapsed_ms << "ms"
                      << " (" << std::setprecision(2) << speedup << "x)\n" << std::setprecision(6);
        }
        for (double beta : {4.5, 5.35, 6.0}) {
            auto s_off = run_bm_bnb(5, 5, 2, 4, 4, blk, beta, 0.825, false, true);
            auto s_on  = run_bm_bnb(5, 5, 2, 4, 4, blk, beta, 0.825, true, true);
            double speedup = s_off.elapsed_ms / std::max(0.01, s_on.elapsed_ms);
            std::cout << "5x5 ctr-blk ALL-CLR M in [2,4] K=4 beta=" << std::setprecision(2) << beta
                      << " | F*=" << std::setprecision(6) << s_on.best_f << " (M*=" << s_on.best_M << ")"
                      << " | off: nodes=" << s_off.nodes << " leaves=" << s_off.leaves << " t=" << std::setprecision(1) << s_off.elapsed_ms << "ms"
                      << " | on: nodes=" << s_on.nodes << " bm_pr=" << s_on.bm_pruned << " leaves=" << s_on.leaves << " t=" << s_on.elapsed_ms << "ms"
                      << " (" << std::setprecision(2) << speedup << "x)\n" << std::setprecision(6);
        }
    }

    std::cout << "\n=== PART 2: Paper 02 §11 Exact 2^M Bound Benchmarks (U_ind vs U_dec) ===\n";
    auto run_ex = [](const char* name, int L, int W, int M, int K, const std::vector<bool>& blk) {
        auto r_ind = run_exact_bnb(L, W, M, K, blk, false);
        auto r_dec = run_exact_bnb(L, W, M, K, blk, true);
        double pct_ind = 100.0 * r_ind.root_pruned / r_ind.canon_sets;
        double pct_dec = 100.0 * r_dec.root_pruned / r_dec.canon_sets;
        double speedup = r_ind.elapsed_ms / std::max(0.01, r_dec.elapsed_ms);
        std::cout << std::left << std::setw(26) << name
                  << " | F_ex*=" << std::setprecision(6) << r_dec.best_f
                  << " | sets=" << r_dec.canon_sets
                  << " | U_ind root_pr=" << r_ind.root_pruned << " (" << std::setprecision(1) << pct_ind << "%) leaves=" << r_ind.leaves << " t=" << r_ind.elapsed_ms << "ms"
                  << " | U_dec root_pr=" << r_dec.root_pruned << " (" << pct_dec << "%) leaves=" << r_dec.leaves << " t=" << r_dec.elapsed_ms << "ms"
                  << " (" << std::setprecision(2) << speedup << "x)\n" << std::setprecision(6);
    };

    run_ex("4x3 unblk M=3 K=4", 4, 3, 3, 4, std::vector<bool>(12, false));
    {
        std::vector<bool> blk(12, false);
        blk[0 * 3 + 1] = true; blk[2 * 3 + 2] = true;
        run_ex("4x3 asym2 M=3 K=4", 4, 3, 3, 4, blk);
    }
    {
        std::vector<bool> blk(16, false);
        blk[0 * 4 + 1] = true; blk[0 * 4 + 2] = true;
        run_ex("4x4 1ax2 M=3 K=5", 4, 4, 3, 5, blk);
    }
    {
        std::vector<bool> blk(25, false);
        blk[2 * 5 + 2] = true;
        run_ex("5x5 ctr1 M=4 K=5", 5, 5, 4, 5, blk);
    }

    return 0;
}
