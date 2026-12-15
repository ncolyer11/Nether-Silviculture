#include "kirkwood_ibp.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace silviculture;

namespace {

// Single-pass Exact Fréchet-Box IBP (Paper 02 Prop. 11.1(3)) on a fixed schedule.
// Produces a 100% sound enclosure [F_L, F_U] for F_exact and [B_L, B_U] for B_raw_exact
// in O(M^2 K N_cell) time (no branching).
struct FrechetBoundResult {
    double f_L = 0.0;
    double f_U = 0.0;
    double b_L = 0.0;
    double b_U = 0.0;
};

FrechetBoundResult eval_frechet_box_fixed(int L, int W, const std::vector<int>& order, int K) {
    const int N = L * W;
    const int M = static_cast<int>(order.size());

    std::vector<double> QL(N, 1.0), QU(N, 1.0), QL_old(N), QU_old(N);
    std::vector<std::vector<double>> PL(M, std::vector<double>(N, 1.0));
    std::vector<std::vector<double>> PU(M, std::vector<double>(N, 1.0));
    std::vector<std::vector<double>> PL_old(M, std::vector<double>(N));
    std::vector<std::vector<double>> PU_old(M, std::vector<double>(N));

    double b_L = 0.0, b_U = 0.0;

    for (int cyc = 0; cyc < K; ++cyc) {
        for (int d = 0; d < M; ++d) {
            int td = order[d], dr = td / W, dc = td % W;
            b_L += QL[td];
            b_U += QU[td];
            QL_old = QL;
            QU_old = QU;
            PL_old = PL;
            PU_old = PU;

            const double p_td = cell_hit_prob(dr, dc, dr, dc);
            const double s0 = 1.0 - p9(1.0 - p_td);

            // Q update: Q'(x) = Q(x) - s_d(x) P_d(x)
            for (int x = 0; x < N; ++x) {
                if (x == td) {
                    QL[x] = (1.0 - s0) * QL_old[x];
                    QU[x] = (1.0 - s0) * QU_old[x];
                } else {
                    double px = cell_hit_prob(dr, dc, x / W, x % W);
                    if (px > 0.0) {
                        double sx = 1.0 - p9(1.0 - px);
                        // Monotone-difference / Fréchet-clipped linear enclosure
                        double ql = QL_old[x] - sx * PU_old[d][x];
                        double qu = QU_old[x] - sx * PL_old[d][x];
                        // Also Q'(x) >= (1 - sx) Q(x) is NOT always true? Wait: P_d(x) <= Q(x) always!
                        // So Q'(x) >= (1 - sx) Q(x) IS ALWAYS TRUE!
                        ql = std::max(ql, (1.0 - sx) * QL_old[x]);
                        // Also P_d(x) >= Q(x) + Q(t_d) - 1 -> Q'(x) <= Q(x) - sx * max(0, Q(x)+Q(t_d)-1)
                        // Since we want sound upper bound:
                        qu = std::min(qu, QU_old[x]);
                        QL[x] = std::max(0.0, ql);
                        QU[x] = std::min(1.0, std::max(QL[x], qu));
                    }
                }
            }

            // P_d update (exact)
            for (int x = 0; x < N; ++x) {
                if (x == td) {
                    PL[d][x] = QL[td];
                    PU[d][x] = QU[td];
                } else {
                    double m = p9(1.0 - cell_hit_prob(dr, dc, x / W, x % W) - p_td);
                    PL[d][x] = m * PL_old[d][x];
                    PU[d][x] = m * PU_old[d][x];
                }
            }

            // P_e update for e != d
            for (int e = 0; e < M; ++e) {
                if (e == d) continue;
                int te = order[e], er = te / W, ec = te % W;
                double pte = cell_hit_prob(dr, dc, er, ec);
                for (int x = 0; x < N; ++x) {
                    if (x == te) {
                        PL[e][x] = QL[te];
                        PU[e][x] = QU[te];
                    } else if (x == td) {
                        if (pte > 0.0 || p_td > 0.0) {
                            double m = p9(1.0 - p_td - pte);
                            PL[e][x] = m * PL_old[e][td];
                            PU[e][x] = m * PU_old[e][td];
                        }
                    } else {
                        double px = cell_hit_prob(dr, dc, x / W, x % W);
                        double pS = px + pte;
                        if (pS > 0.0) {
                            double alpha = 1.0 - p9(1.0 - pS);
                            // Exact Q({x, t_e, t_d}) lies in [lo, hi] over the box!
                            // lo = max(0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd)
                            // hi = min(qxe, qxd, qed)
                            // For P_e'(x) = qxe - alpha * Q({x, t_e, t_d}):
                            // Lower bound: minimise qxe - alpha * hi(qxe, ...)
                            // Notice qxe - alpha * qxe = (1 - alpha) qxe (non-decreasing in qxe!)
                            // and qxe - alpha * qxd (non-decreasing in qxe, non-increasing in qxd)
                            // and qxe - alpha * qed (non-decreasing in qxe, non-increasing in qed).
                            double pl1 = (1.0 - alpha) * PL_old[e][x];
                            double pl2 = PL_old[e][x] - alpha * PU_old[d][x];
                            double pl3 = PL_old[e][x] - alpha * PU_old[e][td];
                            double pl = std::max({pl1, pl2, pl3, 0.0});

                            // Upper bound: maximise qxe - alpha * lo(qxe, ...)
                            // Since lo = max(0, qxe+qxd-qx, qxe+qed-qte, qxd+qed-qtd),
                            // qxe - alpha*lo = min(qxe, (1-alpha)qxe - alpha(qxd-qx), (1-alpha)qxe - alpha(qed-qte), qxe - alpha(qxd+qed-qtd))
                            // Every term is non-decreasing in qxe, non-increasing in qxd, qed, non-decreasing in qx, qte, qtd!
                            double pu1 = PU_old[e][x];
                            double pu2 = (1.0 - alpha) * PU_old[e][x] - alpha * (PL_old[d][x] - QU_old[x]);
                            double pu3 = (1.0 - alpha) * PU_old[e][x] - alpha * (PL_old[e][td] - QU_old[te]);
                            double pu4 = PU_old[e][x] - alpha * (PL_old[d][x] + PL_old[e][td] - QU_old[td]);
                            double pu = std::min({pu1, pu2, pu3, pu4});

                            // Also tighten with Fréchet against updated QL, QU:
                            pl = std::max(pl, QL[x] + QL[te] - 1.0);
                            pu = std::min({pu, QU[x], QU[te]});
                            PL[e][x] = std::max(0.0, pl);
                            PU[e][x] = std::min(1.0, std::max(PL[e][x], pu));
                        } else {
                            // alpha == 0, still can tighten with updated Q? (Wait: x, te not hit by d, so Q unchanged)
                        }
                    }
                }
            }
        }
    }

    double f_L = 0.0, f_U = 0.0;
    for (int x = 0; x < N; ++x) {
        f_L += (1.0 - QU[x]) / 9.0;
        f_U += (1.0 - QL[x]) / 9.0;
    }
    return {f_L, f_U, b_L, b_U};
}

void test_layout(const char* name, int L, int W, const std::vector<int>& order, int K, bool has_exact) {
    auto kw = eval_kirkwood_grid(L, W, order.data(), static_cast<int>(order.size()), K);
    auto fb = eval_frechet_box_fixed(L, W, order, K);
    double bound = std::max(fb.f_U - kw.fungi, kw.fungi - fb.f_L);
    std::cout << std::left << std::setw(22) << name << " K=" << K << " | ";
    if (has_exact) {
        auto ex = eval_exact_grid(L, W, order.data(), static_cast<int>(order.size()), K);
        double actual = std::abs(ex.fungi - kw.fungi);
        std::cout << "Ex=" << std::fixed << std::setprecision(6) << ex.fungi
                  << " Kw=" << kw.fungi
                  << " |Ex-Kw|=" << actual
                  << " | Frec=[" << fb.f_L << "," << fb.f_U << "]"
                  << " Bound=" << bound
                  << (actual <= bound + 1e-12 ? " [SOUND]" : " [VIOL!]") << "\n";
    } else {
        std::cout << "Kw=" << std::fixed << std::setprecision(6) << kw.fungi
                  << " | Frec=[" << fb.f_L << "," << fb.f_U << "]"
                  << " Bound=" << bound << "\n";
    }
}

} // namespace

int main() {
    auto id = [](int r, int c, int W) { return r * W + c; };
    test_layout("2 adjacent", 6, 6, {id(2,2,6), id(2,3,6)}, 3, true);
    test_layout("3 in a row", 6, 7, {id(2,2,7), id(2,3,7), id(2,4,7)}, 3, true);
    test_layout("triangle", 6, 6, {id(2,2,6), id(3,3,6), id(2,3,6)}, 3, true);
    test_layout("2x2 block", 7, 7, {id(3,3,7), id(3,4,7), id(4,3,7), id(4,4,7)}, 3, true);
    test_layout("2 >=3 apart", 6, 9, {id(2,2,9), id(2,5,9)}, 3, true);
    test_layout("3 >=3 apart", 8, 9, {id(2,2,9), id(2,5,9), id(5,3,9)}, 3, true);
    test_layout("10 dispensers", 9, 9, {
        id(2,2,9), id(2,4,9), id(2,6,9),
        id(4,1,9), id(4,3,9), id(4,5,9), id(4,7,9),
        id(6,2,9), id(6,4,9), id(6,6,9)
    }, 3, false);
    test_layout("8 tight", 9, 9, {
        id(3,3,9), id(3,4,9), id(4,3,9), id(4,5,9),
        id(5,4,9), id(5,5,9), id(2,5,9), id(6,3,9)
    }, 3, false);
    return 0;
}
