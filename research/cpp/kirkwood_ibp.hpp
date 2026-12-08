#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <vector>

namespace silviculture {

inline double p9(double x) {
    double x3 = x * x * x;
    return x3 * x3 * x3;
}

inline double cell_hit_prob(int r1, int c1, int r2, int c2) {
    int dr = std::abs(r1 - r2), dc = std::abs(c1 - c2);
    return (dr <= 2 && dc <= 2) ? ((3 - dr) * (3 - dc)) / 81.0 : 0.0;
}

struct EvalResult {
    double fungi = 0.0;
    double bone_meal = 0.0;
};

// Uncorrelated "Light" closed-form baseline (single-cell marginals Q(x) only).
inline EvalResult eval_light_grid(int L, int W, const int* order, int M, int K,
                                  std::vector<double>* final_Q = nullptr) {
    const int N = L * W;
    std::vector<double> Q(N, 1.0);
    const double s0 = 1.0 - p9(1.0 - 9.0 / 81.0);
    double bm = 0.0;
    for (int cyc = 0; cyc < K; ++cyc) {
        for (int d = 0; d < M; ++d) {
            int td = order[d], tr = td / W, tc = td % W;
            double dt = Q[td];
            bm += dt;
            for (int x = 0; x < N; ++x) {
                if (x == td) {
                    Q[x] *= (1.0 - s0);
                } else {
                    double p = cell_hit_prob(tr, tc, x / W, x % W);
                    if (p > 0.0) Q[x] *= (1.0 - dt * (1.0 - p9(1.0 - p)));
                }
            }
        }
    }
    double filled = 0.0;
    for (double q : Q) filled += (1.0 - q);
    if (final_Q) *final_Q = Q;
    return {filled / 9.0, bm};
}

// Pairs + Kirkwood triple-closure evaluator (Eqs. (8)-(12) of Paper 01 / Eqs. (1)-(5) of Paper 02).
inline EvalResult eval_kirkwood_grid(int L, int W, const int* order, int M, int K,
                                     std::vector<double>* final_Q = nullptr) {
    const int N = L * W;
    std::vector<double> Q(N, 1.0), Q_old(N);
    std::vector<std::vector<double>> P(M, std::vector<double>(N, 1.0)), P_old(M, std::vector<double>(N));
    double bm = 0.0;
    for (int cyc = 0; cyc < K; ++cyc) {
        for (int d = 0; d < M; ++d) {
            int td = order[d], dr = td / W, dc = td % W;
            bm += Q[td];
            Q_old = Q;
            P_old = P;
            for (int x = 0; x < N; ++x) {
                double p = cell_hit_prob(dr, dc, x / W, x % W);
                if (p > 0.0) Q[x] = Q_old[x] - (1.0 - p9(1.0 - p)) * P_old[d][x];
            }
            const double p_td = cell_hit_prob(dr, dc, dr, dc);
            for (int x = 0; x < N; ++x) {
                if (x == td) {
                    P[d][x] = Q[td];
                } else {
                    P[d][x] = p9(1.0 - cell_hit_prob(dr, dc, x / W, x % W) - p_td) * P_old[d][x];
                }
            }
            for (int e = 0; e < M; ++e) {
                if (e == d) continue;
                int te = order[e], er = te / W, ec = te % W;
                double pte = cell_hit_prob(dr, dc, er, ec);
                for (int x = 0; x < N; ++x) {
                    if (x == te) {
                        P[e][x] = Q[te];
                    } else if (x == td) {
                        if (pte > 0.0 || p_td > 0.0) {
                            P[e][x] = p9(1.0 - p_td - pte) * P_old[e][td];
                        }
                    } else {
                        double px = cell_hit_prob(dr, dc, x / W, x % W);
                        double pS = px + pte;
                        if (pS > 0.0) {
                            double qx = Q_old[x], qte = Q_old[te], qtd = Q_old[td];
                            double qxe = P_old[e][x], qxd = P_old[d][x], qed = P_old[e][td];
                            double kap = (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15)
                                             ? (qxe * qxd * qed) / (qx * qte * qtd)
                                             : 0.0;
                            double lo = std::max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
                            double hi = std::min({qxe, qxd, qed});
                            kap = std::max(lo, std::min(hi, kap));
                            P[e][x] = P_old[e][x] - (1.0 - p9(1.0 - pS)) * kap;
                        }
                    }
                }
            }
        }
    }
    double filled = 0.0;
    for (double q : Q) filled += (1.0 - q);
    if (final_Q) *final_Q = Q;
    return {filled / 9.0, bm};
}

// Exact 2^M subset-emptiness recursion (Eq. (7) of Paper 01).
inline EvalResult eval_exact_grid(int L, int W, const int* order, int M, int K,
                                  std::vector<double>* final_Q = nullptr) {
    const int N = L * W;
    const int Nmask = 1 << M;
    std::vector<double> Q_T(Nmask, 1.0), Q_T_old(Nmask);
    std::vector<std::vector<double>> Q_C(N, std::vector<double>(Nmask, 1.0));
    std::vector<int> is_t(N, -1);
    for (int i = 0; i < M; ++i) is_t[order[i]] = i;

    double bm = 0.0;
    for (int cyc = 0; cyc < K; ++cyc) {
        for (int d = 0; d < M; ++d) {
            int td = order[d], dr = td / W, dc = td % W, dbit = 1 << d;
            bm += Q_T[dbit];
            std::vector<double> pt(M);
            for (int e = 0; e < M; ++e) {
                pt[e] = cell_hit_prob(dr, dc, order[e] / W, order[e] % W);
            }
            Q_T_old = Q_T;
            for (int m = 1; m < Nmask; ++m) {
                double pS = 0.0;
                for (int e = 0; e < M; ++e) {
                    if (m & (1 << e)) pS += pt[e];
                }
                if (pS > 0.0) Q_T[m] = Q_T_old[m] - (1.0 - p9(1.0 - pS)) * Q_T_old[m | dbit];
            }
            for (int x = 0; x < N; ++x) {
                if (is_t[x] != -1) continue;
                double px = cell_hit_prob(dr, dc, x / W, x % W);
                std::vector<double> old_row = Q_C[x];
                for (int m = 0; m < Nmask; ++m) {
                    double pS = px;
                    for (int e = 0; e < M; ++e) {
                        if (m & (1 << e)) pS += pt[e];
                    }
                    if (pS > 0.0) Q_C[x][m] = old_row[m] - (1.0 - p9(1.0 - pS)) * old_row[m | dbit];
                }
            }
        }
    }
    double filled = 0.0;
    if (final_Q) final_Q->assign(N, 0.0);
    for (int x = 0; x < N; ++x) {
        double qx = (is_t[x] != -1) ? Q_T[1 << is_t[x]] : Q_C[x][0];
        if (final_Q) (*final_Q)[x] = qx;
        filled += (1.0 - qx);
    }
    return {filled / 9.0, bm};
}

// D4 (if L == W) or D2 (if L != W) canonical symmetry deduplication.
inline std::vector<std::vector<int>> gen_canonical_grid(int L, int W, int M) {
    const int N = L * W;
    const int nsym = (L == W) ? 8 : 4;
    std::vector<std::vector<int>> smap(nsym, std::vector<int>(N));
    for (int r = 0; r < L; ++r) {
        for (int c = 0; c < W; ++c) {
            int idx = r * W + c;
            smap[0][idx] = idx;
            smap[1][idx] = (L - 1 - r) * W + c;
            smap[2][idx] = r * W + (W - 1 - c);
            smap[3][idx] = (L - 1 - r) * W + (W - 1 - c);
            if (L == W) {
                smap[4][idx] = c * W + r;
                smap[5][idx] = (W - 1 - c) * W + r;
                smap[6][idx] = c * W + (L - 1 - r);
                smap[7][idx] = (W - 1 - c) * W + (L - 1 - r);
            }
        }
    }
    std::vector<std::vector<int>> res;
    std::vector<int> comb(M), tmp(M);
    std::function<void(int, int)> gen = [&](int s, int d) {
        if (d == M) {
            for (int si = 1; si < nsym; ++si) {
                for (int i = 0; i < M; ++i) tmp[i] = smap[si][comb[i]];
                std::sort(tmp.begin(), tmp.end());
                if (tmp < comb) return;
            }
            res.push_back(comb);
            return;
        }
        for (int i = s; i <= N - (M - d); ++i) {
            comb[d] = i;
            gen(i + 1, d + 1);
        }
    };
    gen(0, 0);
    return res;
}

// =========================================================================
// Fast 5x5 Pairs + Kirkwood Engine & Soundness-Verified Interval Bounds
// =========================================================================

struct Grid5x5Engine {
    static constexpr int L = 5;
    static constexpr int W = 5;
    static constexpr int N = 25;

    double P_CELL[25][25]{};
    double S_CELL[25][25]{};
    std::vector<int> WIN_CELLS[25];

    struct BoxState {
        double Q_lb[25], Q_ub[25];
        double P_lb[8][25], P_ub[8][25];
    };

    Grid5x5Engine() {
        for (int d = 0; d < N; ++d) {
            WIN_CELLS[d].clear();
            int dr = d / W, dc = d % W;
            for (int x = 0; x < N; ++x) {
                int r = std::abs(dr - x / W), c = std::abs(dc - x % W);
                double p = (r <= 2 && c <= 2) ? ((3 - r) * (3 - c)) / 81.0 : 0.0;
                P_CELL[d][x] = p;
                S_CELL[d][x] = (p > 0.0) ? (1.0 - p9(1.0 - p)) : 0.0;
                if (p > 0.0) WIN_CELLS[d].push_back(x);
            }
        }
    }

    static BoxState fresh_box(int M) {
        BoxState st;
        for (int x = 0; x < N; ++x) {
            st.Q_lb[x] = st.Q_ub[x] = 1.0;
            for (int d = 0; d < M; ++d) st.P_lb[d][x] = st.P_ub[d][x] = 1.0;
        }
        return st;
    }

    double eval_kirkwood(const int* order, int M, int K) const {
        double Q[25], Q_old[25], P[12][25], P_old[12][25];
        for (int x = 0; x < N; ++x) {
            Q[x] = 1.0;
            for (int d = 0; d < M; ++d) P[d][x] = 1.0;
        }
        for (int cyc = 0; cyc < K; ++cyc) {
            for (int d = 0; d < M; ++d) {
                int td = order[d];
                for (int x = 0; x < N; ++x) Q_old[x] = Q[x];
                for (int e = 0; e < M; ++e) {
                    for (int x = 0; x < N; ++x) P_old[e][x] = P[e][x];
                }
                for (int x : WIN_CELLS[td]) Q[x] = Q_old[x] - S_CELL[td][x] * P_old[d][x];
                double p_td = P_CELL[td][td];
                for (int x = 0; x < N; ++x) {
                    if (x == td) P[d][x] = Q[td];
                    else P[d][x] = p9(1.0 - P_CELL[td][x] - p_td) * P_old[d][x];
                }
                for (int e = 0; e < M; ++e) {
                    if (e == d) continue;
                    int te = order[e];
                    double pte = P_CELL[td][te];
                    for (int x = 0; x < N; ++x) {
                        if (x == te) {
                            P[e][x] = Q[te];
                        } else if (x == td) {
                            if (pte > 0.0 || p_td > 0.0) {
                                P[e][x] = p9(1.0 - p_td - pte) * P_old[e][td];
                            }
                        } else {
                            double px = P_CELL[td][x], pS = px + pte;
                            if (pS > 0.0) {
                                double qx = Q_old[x], qte = Q_old[te], qtd = Q_old[td];
                                double qxe = P_old[e][x], qxd = P_old[d][x], qed = P_old[e][td];
                                double kap = (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15)
                                                 ? (qxe * qxd * qed) / (qx * qte * qtd)
                                                 : 0.0;
                                double lo = std::max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
                                double hi = std::min({qxe, qxd, qed});
                                kap = std::max(lo, std::min(hi, kap));
                                P[e][x] = P_old[e][x] - (1.0 - p9(1.0 - pS)) * kap;
                            }
                        }
                    }
                }
            }
        }
        double f = 0.0;
        for (int x = 0; x < N; ++x) f += (1.0 - Q[x]);
        return f / 9.0;
    }

    static inline double eval_g_zero(double alpha, double qxe, double qxd, double qed,
                                     double qx, double qte, double qtd) {
        double lo = std::max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
        return qxe - alpha * lo;
    }

    static inline double eval_g_ratio(double alpha, double qxe, double qxd, double qed,
                                      double qx, double qte, double qtd) {
        double kap = (qxe * qxd * qed) / (qx * qte * qtd);
        double lo = std::max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
        double hi = std::min({qxe, qxd, qed});
        return qxe - alpha * std::max(lo, std::min(hi, kap));
    }

    static inline double eval_g(double alpha, double qxe, double qxd, double qed,
                                double qx, double qte, double qtd) {
        if (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15) {
            return eval_g_ratio(alpha, qxe, qxd, qed, qx, qte, qtd);
        }
        return eval_g_zero(alpha, qxe, qxd, qed, qx, qte, qtd);
    }

    // Exact 6-D box bounds for P_e'(x) = g(alpha, qxe, qxd, qed, qx, qte, qtd).
    // By Paper 02 Prop. A.2, min(hi(qxe), rho*qxe) = min(min(1,rho)*qxe, h0) has slope in [0,1]
    // for every rho >= 0, so kappa'(qxe) in [0,1] and g'(qxe) = 1 - alpha*kappa'(qxe) in [1-alpha,1] >= 0
    // everywhere; thus exact extrema over [qxe_l, qxe_u] sit directly at the endpoints qxe_l and qxe_u.
    static inline std::pair<double, double> pe_step_bounds(
        double alpha, double qxe_l, double qxe_u, double qxd_l, double qxd_u,
        double qed_l, double qed_u, double qx_l, double qx_u,
        double qte_l, double qte_u, double qtd_l, double qtd_u) {
        const bool has_zero = (qx_l <= 1e-15 || qte_l <= 1e-15 || qtd_l <= 1e-15);
        const bool has_ratio = (qx_u > 1e-15 && qte_u > 1e-15 && qtd_u > 1e-15);

        double hi_b, lo_b;
        if (!has_zero) {
            hi_b = eval_g_ratio(alpha, qxe_u, qxd_l, qed_l, qx_u, qte_u, qtd_u);
            lo_b = eval_g_ratio(alpha, qxe_l, qxd_u, qed_u, qx_l, qte_l, qtd_l);
        } else {
            hi_b = eval_g_zero(alpha, qxe_u, qxd_l, qed_l, qx_u, qte_u, qtd_u);
            lo_b = eval_g_zero(alpha, qxe_l, qxd_u, qed_u, qx_l, qte_l, qtd_l);
            if (has_ratio) {
                double hi_r = eval_g_ratio(alpha, qxe_u, qxd_l, qed_l, qx_u, qte_u, qtd_u);
                double lo_r = eval_g_ratio(alpha, qxe_l, qxd_u, qed_u,
                                           std::max(qx_l, 1e-15),
                                           std::max(qte_l, 1e-15),
                                           std::max(qtd_l, 1e-15));
                hi_b = std::max(hi_b, hi_r);
                lo_b = std::min(lo_b, lo_r);
            }
        }
        lo_b = std::max(0.0, lo_b);
        hi_b = std::min(qxe_u, hi_b);
        return {std::min(lo_b, hi_b), hi_b};
    }

    void exact_step_box(const int* S, int M, int d, BoxState& st) const {
        int td = S[d];
        BoxState old = st;
        double p_td = P_CELL[td][td];
        for (int x : WIN_CELLS[td]) {
            double s = S_CELL[td][x];
            if (x == td) {
                st.Q_lb[x] = (1.0 - s) * old.Q_lb[x];
                st.Q_ub[x] = (1.0 - s) * old.Q_ub[x];
            } else {
                double c_ub = (old.Q_lb[x] > 1e-15) ? std::min(1.0, old.P_ub[d][x] / old.Q_lb[x]) : 1.0;
                double c_lb = (old.Q_ub[x] > 1e-15) ? std::min(1.0, old.P_lb[d][x] / old.Q_ub[x]) : 0.0;
                st.Q_lb[x] = std::max({(1.0 - s) * old.Q_lb[x], old.Q_lb[x] - s * old.P_ub[d][x],
                                       old.Q_lb[x] * (1.0 - s * c_ub)});
                st.Q_ub[x] = std::max(st.Q_lb[x],
                                      std::min(old.Q_ub[x] - s * old.P_lb[d][x],
                                               old.Q_ub[x] * (1.0 - s * c_lb)));
            }
        }
        for (int x = 0; x < N; ++x) {
            if (x == td) {
                st.P_lb[d][x] = st.Q_lb[td];
                st.P_ub[d][x] = st.Q_ub[td];
            } else {
                double m = p9(1.0 - P_CELL[td][x] - p_td);
                st.P_lb[d][x] = m * old.P_lb[d][x];
                st.P_ub[d][x] = m * old.P_ub[d][x];
            }
        }
        for (int e = 0; e < M; ++e) {
            if (e == d) continue;
            int te = S[e];
            double pte = P_CELL[td][te];
            st.P_lb[e][te] = st.Q_lb[te];
            st.P_ub[e][te] = st.Q_ub[te];
            st.P_lb[e][td] = p9(1.0 - p_td - pte) * old.P_lb[e][td];
            st.P_ub[e][td] = std::min({p9(1.0 - p_td - pte) * old.P_ub[e][td], st.Q_ub[td], st.Q_ub[te]});
            if (pte > 0.0) {
                for (int x = 0; x < N; ++x) {
                    if (x == te || x == td) continue;
                    auto [lb, ub] = pe_step_bounds(1.0 - p9(1.0 - P_CELL[td][x] - pte),
                                                   old.P_lb[e][x], old.P_ub[e][x],
                                                   old.P_lb[d][x], old.P_ub[d][x],
                                                   old.P_lb[e][td], old.P_ub[e][td],
                                                   old.Q_lb[x], old.Q_ub[x],
                                                   old.Q_lb[te], old.Q_ub[te],
                                                   old.Q_lb[td], old.Q_ub[td]);
                    st.P_lb[e][x] = lb;
                    st.P_ub[e][x] = std::min({ub, st.Q_ub[x], st.Q_ub[te]});
                    st.P_lb[e][x] = std::min(st.P_lb[e][x], st.P_ub[e][x]);
                }
            } else {
                for (int x : WIN_CELLS[td]) {
                    if (x == te || x == td) continue;
                    auto [lb, ub] = pe_step_bounds(S_CELL[td][x],
                                                   old.P_lb[e][x], old.P_ub[e][x],
                                                   old.P_lb[d][x], old.P_ub[d][x],
                                                   old.P_lb[e][td], old.P_ub[e][td],
                                                   old.Q_lb[x], old.Q_ub[x],
                                                   old.Q_lb[te], old.Q_ub[te],
                                                   old.Q_lb[td], old.Q_ub[td]);
                    st.P_lb[e][x] = lb;
                    st.P_ub[e][x] = std::min({ub, st.Q_ub[x], st.Q_ub[te]});
                    st.P_lb[e][x] = std::min(st.P_lb[e][x], st.P_ub[e][x]);
                }
            }
        }
    }

    static void join_box(BoxState& dst, const BoxState& src, int M) {
        for (int x = 0; x < N; ++x) {
            dst.Q_lb[x] = std::min(dst.Q_lb[x], src.Q_lb[x]);
            dst.Q_ub[x] = std::max(dst.Q_ub[x], src.Q_ub[x]);
        }
        for (int e = 0; e < M; ++e) {
            for (int x = 0; x < N; ++x) {
                dst.P_lb[e][x] = std::min(dst.P_lb[e][x], src.P_lb[e][x]);
                dst.P_ub[e][x] = std::max(dst.P_ub[e][x], src.P_ub[e][x]);
            }
        }
    }

    void fast_1box_tail_tight(BoxState& st, const int* S, int M, int prefix_eff, int c_start, int K) const {
        for (int c = c_start; c < K; ++c) {
            if (c > 0) {
                for (int d = 0; d < prefix_eff; ++d) exact_step_box(S, M, d, st);
            }
            if (prefix_eff >= M) continue;
            BoxState B = st;
            double P_end_all_lb[8][25];
            for (int e = 0; e < M; ++e) {
                int te = S[e];
                for (int x = 0; x < N; ++x) {
                    double p = B.P_lb[e][x];
                    for (int d = prefix_eff; d < M; ++d) {
                        p *= p9(1.0 - P_CELL[S[d]][x] - P_CELL[S[d]][te]);
                    }
                    P_end_all_lb[e][x] = p;
                }
            }
            for (int x = 0; x < N; ++x) {
                int self_d = -1;
                for (int d = prefix_eff; d < M; ++d) {
                    if (S[d] == x) {
                        self_d = d;
                        break;
                    }
                }
                int R = M - prefix_eff;
                double pref[8], suff[8];
                pref[0] = 1.0;
                for (int i = 0; i < R - 1; ++i) {
                    pref[i + 1] = pref[i] * (1.0 - S_CELL[S[prefix_eff + i]][x]);
                }
                suff[R - 1] = 1.0;
                for (int i = R - 1; i > 0; --i) {
                    suff[i - 1] = suff[i] * (1.0 - S_CELL[S[prefix_eff + i]][x]);
                }
                double q_mul = B.Q_lb[x], q_sub = B.Q_lb[x];
                if (self_d != -1) {
                    double f0 = 1.0 - S_CELL[S[self_d]][x];
                    q_mul *= f0;
                    q_sub *= f0;
                }
                for (int i = 0; i < R; ++i) {
                    int d = prefix_eff + i;
                    if (d == self_d) continue;
                    double s = S_CELL[S[d]][x];
                    if (s == 0.0) continue;
                    double q_excl_d = B.Q_lb[x] * (pref[i] * suff[i]);
                    double c_ub = (q_excl_d > 1e-15) ? std::min(1.0, B.P_ub[d][x] / q_excl_d) : 1.0;
                    q_mul *= (1.0 - s * c_ub);
                    q_sub -= s * B.P_ub[d][x];
                }
                st.Q_lb[x] = std::max(q_mul, q_sub);
                double qu = B.Q_ub[x];
                if (self_d != -1) qu *= (1.0 - S_CELL[S[self_d]][x]);
                for (int d = prefix_eff; d < M; ++d) {
                    if (d == self_d) continue;
                    double s = S_CELL[S[d]][x];
                    if (s == 0.0) continue;
                    qu -= s * P_end_all_lb[d][x];
                }
                st.Q_ub[x] = std::max(st.Q_lb[x], qu);
            }
            for (int e = 0; e < M; ++e) {
                int te = S[e];
                for (int x = 0; x < N; ++x) {
                    if (x == te) {
                        st.P_lb[e][x] = st.Q_lb[te];
                        st.P_ub[e][x] = st.Q_ub[te];
                        continue;
                    }
                    double pl = P_end_all_lb[e][x], pu = B.P_ub[e][x];
                    for (int d = prefix_eff; d < M; ++d) {
                        if (d == e) continue;
                        int td = S[d];
                        if (td == x) {
                            pu *= p9(1.0 - P_CELL[td][td] - P_CELL[td][te]);
                        } else {
                            double pS = P_CELL[td][x] + P_CELL[td][te];
                            if (pS > 0.0) {
                                double alpha = 1.0 - p9(1.0 - pS);
                                double denom_lb = st.Q_lb[x] * st.Q_lb[te] * st.Q_lb[td];
                                double denom_ub = B.Q_ub[x] * B.Q_ub[te] * B.Q_ub[td];
                                if (st.Q_lb[x] > 1e-15 && st.Q_lb[te] > 1e-15 && st.Q_lb[td] > 1e-15 &&
                                    denom_lb > 1e-15) {
                                    double R = (P_end_all_lb[d][x] * P_end_all_lb[e][td]) / denom_ub;
                                    double R_safe = std::min(R, 1.0 / std::max(alpha, 1e-15));
                                    if (R_safe * B.P_ub[e][x] <= std::min(P_end_all_lb[d][x], P_end_all_lb[e][td])) {
                                        pu *= std::max(1.0 - alpha, 1.0 - alpha * R_safe);
                                    }
                                }
                            }
                        }
                    }
                    if (e >= prefix_eff) pu *= p9(1.0 - P_CELL[te][x] - P_CELL[te][te]);
                    st.P_lb[e][x] = pl;
                    st.P_ub[e][x] = std::min({pu, st.Q_ub[x], st.Q_ub[te]});
                    st.P_lb[e][x] = std::min(st.P_lb[e][x], st.P_ub[e][x]);
                }
            }
        }
    }

    double eval_box_fungi(const BoxState& st) const {
        double f = 0.0;
        for (int x = 0; x < N; ++x) f += 1.0 - st.Q_lb[x];
        return f / 9.0;
    }

    double run_1box_ub(const BoxState& pref_st, const int* S, int M, int h, int K) const {
        if (M - h <= 1) return run_subset_dp(pref_st, S, M, h, K);
        BoxState s1 = pref_st;
        fast_1box_tail_tight(s1, S, M, h, 0, K);
        return eval_box_fungi(s1);
    }

    double run_subset_dp(const BoxState& pref_st, const int* S, int M, int h, int K,
                         int req_u1 = -1, int req_v1 = -1, int req_u2 = -1, int req_v2 = -1) const {
        int prefix_eff = h;
        int R = M - prefix_eff;
        BoxState st = pref_st;
        int Nmask = 1 << R;
        std::vector<BoxState> dp(Nmask);
        std::vector<bool> vis(Nmask, false);
        int bu1 = (req_u1 >= prefix_eff) ? (1 << (req_u1 - prefix_eff)) : -1;
        int bv1 = (req_v1 >= prefix_eff) ? (1 << (req_v1 - prefix_eff)) : -1;
        int bu2 = (req_u2 >= prefix_eff) ? (1 << (req_u2 - prefix_eff)) : -1;
        int bv2 = (req_v2 >= prefix_eff) ? (1 << (req_v2 - prefix_eff)) : -1;
        for (int c = 0; c < K; ++c) {
            if (c > 0) {
                for (int d = 0; d < prefix_eff; ++d) exact_step_box(S, M, d, st);
            }
            if (R == 0) continue;
            std::fill(vis.begin(), vis.end(), false);
            dp[0] = st;
            vis[0] = true;
            for (int mask = 0; mask < Nmask - 1; ++mask) {
                if (!vis[mask]) continue;
                for (int j = 0; j < R; ++j) {
                    if (mask & (1 << j)) continue;
                    int nj_bit = 1 << j;
                    if (bu1 > 0 && bv1 > 0 && nj_bit == bv1 && !(mask & bu1)) continue;
                    if (bu2 > 0 && bv2 > 0 && nj_bit == bv2 && !(mask & bu2)) continue;
                    BoxState nxt = dp[mask];
                    exact_step_box(S, M, prefix_eff + j, nxt);
                    int nmask = mask | nj_bit;
                    if (!vis[nmask]) {
                        dp[nmask] = nxt;
                        vis[nmask] = true;
                    } else {
                        join_box(dp[nmask], nxt, M);
                    }
                }
            }
            st = dp[Nmask - 1];
        }
        return eval_box_fungi(st);
    }

    double run_pair_split_ub(const BoxState& pref_st, const int* S, int M, int h, int K,
                             bool allow_2pair = false) const {
        int prefix_eff = h;
        int R = M - prefix_eff;
        if (R < 2) return run_subset_dp(pref_st, S, M, h, K);
        struct PairE { int u, v; double s; };
        std::vector<PairE> pe;
        for (int u = prefix_eff; u < M; ++u) {
            for (int v = u + 1; v < M; ++v) {
                double s = std::max(S_CELL[S[u]][S[v]], S_CELL[S[v]][S[u]]);
                if (s > 0.0) pe.push_back({u, v, s});
            }
        }
        if (pe.empty()) return run_subset_dp(pref_st, S, M, h, K);
        std::sort(pe.begin(), pe.end(), [](const PairE& a, const PairE& b) { return a.s > b.s; });
        double b1 = std::max(run_subset_dp(pref_st, S, M, h, K, pe[0].u, pe[0].v),
                             run_subset_dp(pref_st, S, M, h, K, pe[0].v, pe[0].u));
        if (!allow_2pair || pe.size() < 2 || R < 4 || h > 0) return b1;
        double b2 = 0.0;
        for (int s1 = 0; s1 < 2; ++s1) {
            int a1 = s1 ? pe[0].v : pe[0].u, b1p = s1 ? pe[0].u : pe[0].v;
            for (int s2 = 0; s2 < 2; ++s2) {
                int a2 = s2 ? pe[1].v : pe[1].u, b2p = s2 ? pe[1].u : pe[1].v;
                if (a1 == b2p && b1p == a2) continue;
                b2 = std::max(b2, run_subset_dp(pref_st, S, M, h, K, a1, b1p, a2, b2p));
            }
        }
        return b2;
    }

    double kirkwood_ub_fast(const BoxState& pref_st, const int* S, int M, int h, int K,
                            double best_so_far, bool allow_split) const {
        int prefix_eff = h;
        int R = M - prefix_eff;
        if (R >= 2) {
            double f1 = run_1box_ub(pref_st, S, M, h, K);
            if (f1 < best_so_far - 1e-12 || R > 6) return f1;
        }
        double ub = run_subset_dp(pref_st, S, M, h, K);
        if (!allow_split || ub < best_so_far - 1e-12 || R <= 2) return ub;
        struct PairE { int u, v; double s; };
        std::vector<PairE> pe;
        for (int u = prefix_eff; u < M; ++u) {
            for (int v = u + 1; v < M; ++v) {
                double s = std::max(S_CELL[S[u]][S[v]], S_CELL[S[v]][S[u]]);
                if (s > 0.0) pe.push_back({u, v, s});
            }
        }
        if (pe.empty()) return ub;
        std::sort(pe.begin(), pe.end(), [](const PairE& a, const PairE& b) { return a.s > b.s; });
        double u1 = run_subset_dp(pref_st, S, M, h, K, pe[0].u, pe[0].v);
        if (u1 >= best_so_far - 1e-12) return ub;
        double u2 = run_subset_dp(pref_st, S, M, h, K, pe[0].v, pe[0].u);
        double b1 = std::max(u1, u2);
        if (b1 < best_so_far - 1e-12 || pe.size() < 2 || R < 4 || h > 0) return b1;
        double b2 = 0.0;
        for (int s1 = 0; s1 < 2; ++s1) {
            int a1 = s1 ? pe[0].v : pe[0].u, b1p = s1 ? pe[0].u : pe[0].v;
            for (int s2 = 0; s2 < 2; ++s2) {
                int a2 = s2 ? pe[1].v : pe[1].u, b2p = s2 ? pe[1].u : pe[1].v;
                if (a1 == b2p && b1p == a2) continue;
                double v2 = run_subset_dp(pref_st, S, M, h, K, a1, b1p, a2, b2p);
                if (v2 >= best_so_far - 1e-12) return b1;
                b2 = std::max(b2, v2);
            }
        }
        return b2;
    }
};

}  // namespace silviculture
