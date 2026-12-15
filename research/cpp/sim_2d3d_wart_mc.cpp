#include "kirkwood_ibp.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

using namespace silviculture;

namespace {

struct Sim2D3DResult {
    double f_real = 0.0;
    double f_real_se = 0.0;
    double b_raw = 0.0;
    double c_comp1 = 0.0;
    double wart_y1 = 0.0;      // expected wart blocks placed at y_plat+1
    double popped_roots = 0.0; // expected roots popped into compost by placeHat
    double jam_stem = 0.0;     // expected dispensers jammed by own stem
    double jam_wart = 0.0;     // expected dispensers jammed by nearby wart block
};

// Coupled 2D + 3D Monte Carlo implementing exact Java Edition HugeFungusFeature.java
// at y_plat + 1 (planted=true, isHuge=false) with crimson_forest_vegetation_bonemeal.
Sim2D3DResult run_coupled_2d3d_mc(int L, int W, const std::vector<int>& targets, int K,
                                  int clear_mask, const std::vector<double>& gamma_clr,
                                  const std::vector<bool>& is_blocked,
                                  int trials, uint64_t seed) {
    const int N = L * W;
    const int M = static_cast<int>(targets.size());
    std::mt19937_64 rng(seed);

    // Cell states:
    // 0 = air (empty)
    // 1 = crimson_roots (replaceable by trees, compostable)
    // 2 = crimson_fungus (protected, grows w.p. p_g=0.4)
    // 3 = warped_fungus (protected, compostable at harvest)
    // 4 = static_blocked
    // 5 = huge_stem (permanent jam/block)
    // 6 = nether_wart_block (dynamic block at y_plat+1; permanent jam if on cleared target)
    std::vector<int> state(N, 0);
    std::vector<int> cell_to_t(N, -1);
    for (int d = 0; d < M; ++d) cell_to_t[targets[d]] = d;

    double sum_f = 0.0, sum_f2 = 0.0, sum_braw = 0.0, sum_comp = 0.0;
    double sum_wart = 0.0, sum_pop = 0.0, sum_jstem = 0.0, sum_jwart = 0.0;

    auto grow_3d_hat_y1 = [&](int z, double& wart_cnt, double& pop_cnt, double& jwart_cnt) {
        state[z] = 5; // 1x1 huge_stem at z
        int zr = z / W, zc = z % W;

        // Exact HugeFungusFeature.java lines 54-57, 114-115
        int totalHeight = 4 + static_cast<int>(rng() % 10); // Unif{4..13}
        if ((rng() % 12) == 0) totalHeight *= 2;
        int hatHeight = std::min(static_cast<int>(rng() % (1 + totalHeight / 3)) + 5, totalHeight);
        int hatStartY = totalHeight - hatHeight;

        if (hatStartY != 0) return; // canopy does not reach y_plat + 1

        // At dy = 0 (y_plat + 1), radius is always 2 (hatHeight <= 7 <= 8, 0 < totalHeight - nextInt(3))
        for (int dx = -2; dx <= 2; ++dx) {
            for (int dz = -2; dz <= 2; ++dz) {
                if (dx == 0 && dz == 0) continue; // stem cell
                int r = zr + dx, col = zc + dz;
                if (r < 0 || r >= L || col < 0 || col >= W) continue;
                int y = r * W + col;
                // isReplaceable(level, pos, false): true only for air (0) or crimson_roots (1)
                if (state[y] == 0 || state[y] == 1) {
                    if (state[y] == 1) {
                        pop_cnt += 1.0; // destroyBlock pops roots into compost
                        state[y] = 0;
                    }
                    bool inside = (std::abs(dx) < 2 && std::abs(dz) < 2);
                    if (!inside) {
                        // placeHatDropBlock: below is nylium (not wart), so 15% wart block
                        // rng() < 0.15 * 2^32 (exact float 0.15F)
                        if ((rng() & 0xFFFFFFFFULL) < static_cast<uint64_t>(0.15 * 4294967296.0)) {
                            state[y] = 6; // nether_wart_block
                            wart_cnt += 1.0;
                            if (cell_to_t[y] >= 0 && (clear_mask & (1 << cell_to_t[y]))) {
                                jwart_cnt += 1.0;
                            }
                        }
                    }
                }
            }
        }
    };

    for (int t = 0; t < trials; ++t) {
        std::fill(state.begin(), state.end(), 0);
        for (int x = 0; x < N; ++x) if (is_blocked[x]) state[x] = 4;

        double f_grown = 0.0, b_raw = 0.0, comp = 0.0;
        double wart_cnt = 0.0, pop_cnt = 0.0, jstem_cnt = 0.0, jwart_cnt = 0.0;

        for (int c = 0; c < K; ++c) {
            for (int d = 0; d < M; ++d) {
                int td = targets[d];
                if (state[td] != 0) continue; // dispenser only fires if target is air
                b_raw += 1.0;
                int dr = td / W, dc = td % W;
                for (int draw = 0; draw < 9; ++draw) {
                    int di = static_cast<int>(rng() % 3) - static_cast<int>(rng() % 3);
                    int dj = static_cast<int>(rng() % 3) - static_cast<int>(rng() % 3);
                    int r = dr + di, col = dc + dj;
                    if (r < 0 || r >= L || col < 0 || col >= W) continue;
                    int x = r * W + col;
                    if (state[x] != 0) continue;
                    int fol = static_cast<int>(rng() % 99);
                    if (fol < 87) state[x] = 1;
                    else if (fol < 98) state[x] = 2;
                    else state[x] = 3;
                }
            }

            if (c < K - 1 && clear_mask != 0) {
                std::vector<int> newly_grown;
                for (int d = 0; d < M; ++d) {
                    if (!(clear_mask & (1 << d))) continue;
                    int td = targets[d];
                    if (state[td] == 0 || state[td] >= 4) continue;
                    if (state[td] == 2 && gamma_clr[d] > 0.0) {
                        double u = static_cast<double>(rng() & 0xFFFFFFFFULL) / 4294967296.0;
                        if (u < gamma_clr[d]) {
                            f_grown += 1.0;
                            jstem_cnt += 1.0;
                            newly_grown.push_back(td);
                            continue;
                        }
                    }
                    // Not grown -> cleared by downward piston into compost (theta=1)
                    comp += 1.0;
                    state[td] = 0;
                }
                for (int z : newly_grown) {
                    grow_3d_hat_y1(z, wart_cnt, pop_cnt, jwart_cnt);
                }
            }
        }

        // End of harvest: cleared cells get gamma_clr[d], uncleared cells get 1.0
        for (int x = 0; x < N; ++x) {
            if (state[x] == 1 || state[x] == 3) {
                comp += 1.0;
            } else if (state[x] == 2) {
                int d = cell_to_t[x];
                double g = (d >= 0 && (clear_mask & (1 << d))) ? gamma_clr[d] : 1.0;
                double u = static_cast<double>(rng() & 0xFFFFFFFFULL) / 4294967296.0;
                if (u < g) f_grown += 1.0;
                else comp += 1.0;
            }
        }
        comp += pop_cnt;

        sum_f += f_grown;
        sum_f2 += f_grown * f_grown;
        sum_braw += b_raw;
        sum_comp += comp;
        sum_wart += wart_cnt;
        sum_pop += pop_cnt;
        sum_jstem += jstem_cnt;
        sum_jwart += jwart_cnt;
    }

    Sim2D3DResult out;
    out.f_real = sum_f / trials;
    double var = (sum_f2 / trials) - out.f_real * out.f_real;
    out.f_real_se = std::sqrt(std::max(0.0, var) / trials);
    out.b_raw = sum_braw / trials;
    out.c_comp1 = sum_comp / trials;
    out.wart_y1 = sum_wart / trials;
    out.popped_roots = sum_pop / trials;
    out.jam_stem = sum_jstem / trials;
    out.jam_wart = sum_jwart / trials;
    return out;
}

// Pairs + Kirkwood with PBLOCK mean-field dynamic blocking (Paper 01 Eq. sigma^(c)(y))
// and permanent stem jamming.
struct PBlockResult {
    double f_real = 0.0;
    double b_raw = 0.0;
    double c_comp1 = 0.0;
};

PBlockResult eval_kirkwood_pblock(int L, int W, const std::vector<int>& targets, int K,
                                  int clear_mask, const std::vector<double>& gamma_clr,
                                  const std::vector<bool>& is_blocked, bool use_pblock) {
    const int N = L * W;
    const int M = static_cast<int>(targets.size());
    std::vector<double> Q(N, 1.0), Q_old(N);
    std::vector<std::vector<double>> P(M, std::vector<double>(N, 1.0)), P_old(M, std::vector<double>(N));
    std::vector<double> a(M, 1.0);
    std::vector<double> g_tot(N, 0.0), g_clr_grown(N, 0.0);

    for (int x = 0; x < N; ++x) {
        if (is_blocked[x]) {
            Q[x] = 0.0;
            for (int e = 0; e < M; ++e) P[e][x] = 0.0;
        }
    }

    double b_raw = 0.0;
    for (int c = 0; c < K; ++c) {
        std::vector<double> g_cyc(N, 0.0);
        for (int d = 0; d < M; ++d) {
            int td = targets[d], dr = td / W, dc = td % W;
            b_raw += Q[td];
            Q_old = Q;
            P_old = P;

            for (int x = 0; x < N; ++x) {
                if (is_blocked[x]) continue;
                double p = cell_hit_prob(dr, dc, x / W, x % W);
                if (p > 0.0) {
                    double inc = (1.0 - p9(1.0 - p)) * P_old[d][x];
                    Q[x] = Q_old[x] - inc;
                    g_tot[x] += inc;
                    g_cyc[x] += inc;
                }
            }
            const double p_td = cell_hit_prob(dr, dc, dr, dc);
            for (int x = 0; x < N; ++x) {
                if (is_blocked[x]) continue;
                if (x == td) P[d][x] = Q[td];
                else P[d][x] = p9(1.0 - cell_hit_prob(dr, dc, x / W, x % W) - p_td) * P_old[d][x];
            }
            for (int e = 0; e < M; ++e) {
                if (e == d) continue;
                int te = targets[e], er = te / W, ec = te % W;
                double pte = cell_hit_prob(dr, dc, er, ec);
                for (int x = 0; x < N; ++x) {
                    if (is_blocked[x]) continue;
                    if (x == te) {
                        P[e][x] = Q[te];
                    } else if (x == td) {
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

        if (c < K - 1 && clear_mask != 0) {
            std::vector<double> grown_z(M, 0.0);
            for (int d = 0; d < M; ++d) {
                if (!(clear_mask & (1 << d))) continue;
                int td = targets[d];
                double lam = gamma_clr[d] / 9.0;
                double occ = std::max(0.0, a[d] - Q[td]);
                grown_z[d] = lam * occ;
                g_clr_grown[td] += grown_z[d];

                double a_old = a[d];
                a[d] = (1.0 - lam) * a_old + lam * Q[td];
                Q[td] = a[d];
                for (int x = 0; x < N; ++x) {
                    if (is_blocked[x] || x == td) continue;
                    double p_clear = std::max(P[d][x], a_old * Q[x] - (1.0 - a_old));
                    p_clear = std::min(p_clear, a_old * Q[x]);
                    P[d][x] = (1.0 - lam) * p_clear + lam * P[d][x];
                }
                for (int e = 0; e < M; ++e) {
                    if (e != d) P[e][td] = P[d][targets[e]];
                }
                P[d][td] = Q[td];
            }

            if (use_pblock) {
                // Compute sigma^(c)(y) from ring-2 wart marginal psi_z(y) = 33/800
                std::vector<double> sigma(N, 1.0);
                for (int d = 0; d < M; ++d) {
                    if (!(clear_mask & (1 << d)) || grown_z[d] <= 0.0) continue;
                    int zr = targets[d] / W, zc = targets[d] % W;
                    for (int dx = -2; dx <= 2; ++dx) {
                        for (int dz = -2; dz <= 2; ++dz) {
                            if (std::abs(dx) < 2 && std::abs(dz) < 2) continue;
                            int r = zr + dx, col = zc + dz;
                            if (r < 0 || r >= L || col < 0 || col >= W) continue;
                            int y = r * W + col;
                            sigma[y] *= (1.0 - grown_z[d] * (33.0 / 800.0));
                        }
                    }
                }
                for (int x = 0; x < N; ++x) {
                    if (is_blocked[x]) continue;
                    Q[x] *= sigma[x];
                }
                for (int e = 0; e < M; ++e) {
                    int te = targets[e];
                    for (int x = 0; x < N; ++x) {
                        if (is_blocked[x]) continue;
                        if (x == te) P[e][x] = Q[te];
                        else P[e][x] *= sigma[x] * sigma[te];
                    }
                }
            }
        }
    }

    double f_real = 0.0, c_comp1 = 0.0;
    for (int x = 0; x < N; ++x) {
        if (is_blocked[x]) continue;
        // Check if x is cleared
        int clr_d = -1;
        for (int d = 0; d < M; ++d) if ((clear_mask & (1 << d)) && targets[d] == x) clr_d = d;
        if (clr_d >= 0) {
            // Note: g_tot[x] - g_clr_grown[x]*9? Wait: inter-cycle grown fungi = g_clr_grown[x],
            // final cycle occupancy at x is (a[clr_d] - Q[x]), so final-cycle grown = gamma * (a[clr_d] - Q[x]) / 9.
            double g_fin = std::max(0.0, a[clr_d] - Q[x]);
            double f_x = g_clr_grown[x] + (gamma_clr[clr_d] / 9.0) * g_fin;
            f_real += f_x;
            c_comp1 += (g_tot[x] - f_x);
        } else {
            double f_x = g_tot[x] / 9.0;
            f_real += f_x;
            c_comp1 += (8.0 / 9.0) * g_tot[x];
        }
    }
    return {f_real, b_raw, c_comp1};
}

void run_case(const char* name, int L, int W, const std::vector<int>& T, int K,
              int cm, const std::vector<double>& g_clr, const std::vector<bool>& blk, int trials) {
    auto stat = eval_kirkwood_pblock(L, W, T, K, cm, g_clr, blk, false);
    auto pblk = eval_kirkwood_pblock(L, W, T, K, cm, g_clr, blk, true);
    auto mc = run_coupled_2d3d_mc(L, W, T, K, cm, g_clr, blk, trials, 424242ULL);

    double diff_stat_pct = 100.0 * (mc.f_real - stat.f_real) / mc.f_real;
    double diff_pblk_pct = 100.0 * (mc.f_real - pblk.f_real) / mc.f_real;
    std::cout << "=== " << name << " ===\n";
    std::cout << "  Static 2D : F_real=" << stat.f_real << " B_raw=" << stat.b_raw << " C_comp1=" << stat.c_comp1 << "\n";
    std::cout << "  PBLOCK 2D : F_real=" << pblk.f_real << " B_raw=" << pblk.b_raw << " C_comp1=" << pblk.c_comp1 << "\n";
    std::cout << "  2D+3D MC  : F_real=" << mc.f_real << " +- " << mc.f_real_se
              << " B_raw=" << mc.b_raw << " C_comp1=" << mc.c_comp1 << "\n";
    std::cout << "  3D events : wart_y1=" << mc.wart_y1 << " popped_roots=" << mc.popped_roots
              << " jam_stem=" << mc.jam_stem << " jam_wart=" << mc.jam_wart << "\n";
    std::cout << "  MC vs Static: " << std::setprecision(3) << diff_stat_pct << "% | MC vs PBLOCK: "
              << diff_pblk_pct << "%\n" << std::setprecision(6);
}

} // namespace

int main() {
    std::cout << std::fixed << std::setprecision(6);
    const int TRIALS = 400000;

    // 1. Paper 01 Worked Example C (6x5, M=3, K=4, C_clr={t1=(0,1), t2=(2,3)}, t3=(4,2))
    run_case("Example C (6x5, M=3, K=4, edge t1 + int t2)",
             6, 5, {1, 2 * 5 + 3, 4 * 5 + 2}, 4, (1 << 0) | (1 << 1), {0.4, 0.0, 0.0},
             std::vector<bool>(30, false), TRIALS);

    // 2. 5x4 benchmark (M=4, K=4, C_clr={(3,3)} edge)
    run_case("5x4 Benchmark (M=4, K=4, edge (3,3) cleared)",
             5, 4, {0 * 4 + 1, 1 * 4 + 2, 2 * 4 + 1, 3 * 4 + 3}, 4, (1 << 3), {0.0, 0.0, 0.0, 0.4},
             std::vector<bool>(20, false), TRIALS);

    // 3. 5x5 centre-blocked (M=4, K=5, all 4 edge corners cleared)
    {
        std::vector<bool> blk(25, false);
        blk[2 * 5 + 2] = true;
        run_case("5x5 centre-blocked (M=4, K=5, 4 edge corners cleared)",
                 5, 5, {0, 4, 20, 24}, 5, 15, {0.4, 0.4, 0.4, 0.4}, blk, TRIALS);
    }

    // 4. 5x5 centre-blocked (M=4, K=10, 4 edge centres cleared: (0,2),(2,4),(4,2),(2,0))
    {
        std::vector<bool> blk(25, false);
        blk[2 * 5 + 2] = true;
        run_case("5x5 centre-blocked (M=4, K=10, 4 edge centres cleared)",
                 5, 5, {0 * 5 + 2, 2 * 5 + 4, 4 * 5 + 2, 2 * 5 + 0}, 10, 15, {0.4, 0.4, 0.4, 0.4}, blk, TRIALS);
    }

    return 0;
}
