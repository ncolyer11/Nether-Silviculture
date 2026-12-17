#include "kirkwood_ibp.hpp"

#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

using namespace silviculture;

namespace {

struct TimingResult {
    double f_stand = 0.0;
    double f_gen = 0.0;
    double f_real_static = 0.0;
    double f_real_timed = 0.0;
    double b_raw = 0.0;
    double b_grow_timed = 0.0;
    double c_comp1_timed = 0.0;
    std::vector<std::vector<double>> g_cyc; // [K][N]
};

inline double s_prob(int dr, int dc, int xr, int xc) {
    double p = cell_hit_prob(dr, dc, xr, xc);
    return p > 0.0 ? (1.0 - p9(1.0 - p)) : 0.0;
}

// Exact 2^M evaluation with between-cycle clearing, optional edge stem jamming,
// and arbitrary cycle-indexed growth efficiencies gamma[c][x].
TimingResult eval_exact_timed(int L, int W, const std::vector<int>& targets, int K,
                              int clear_mask, bool jam_mode,
                              const std::vector<std::vector<double>>& gamma_c,
                              const std::vector<bool>& is_edge_clr,
                              const std::vector<bool>& is_blocked) {
    const int N = L * W;
    const int M = static_cast<int>(targets.size());
    const int full_mask = (1 << M) - 1;
    // State per cell x: Q(x union subset_of_T) AND jam bits for cleared edge targets.
    // For clarity and exactness on M<=4, store joint distribution over target-emptiness (2^M)
    // and jam-survival (2^M) directly on the M targets, or per cell x:
    // Actually, exact joint state over (targets empty mask, targets jammed mask) has 4^M states?
    // Even simpler: for cell x not in T, cell x's emptiness evolves conditioned on targets!
    // Wait: if we evolve the full 2^M target-emptiness x jam-state? Since M <= 4 in our verification,
    // 2^(2M) <= 256 states per cell x! Let's check: when target t_d jams, t_d is permanently non-empty
    // (occupied by stem), so Q({x} union S) only needs to track which targets are unjammed?
    // Wait: if t_d is jammed, it is NOT empty (A_{t_d} is false), so any subset S containing t_d has Q(S)=0!
    // Wait: in stem jamming, if t_d jams at end of cycle c, then in cycle c+1, t_d stays occupied (A_{t_d}=0) forever!
    // So jamming is ALREADY captured in the target emptiness event A_{t_d}^c! We just don't reset A_{t_d} to empty!
    // Specifically, at clearing between c and c+1, for each cleared t_d:
    // if t_d was occupied at end of c, with prob lam_d = gamma_c[c][t_d]/9 it stays occupied (jammed),
    // and with prob 1 - lam_d it becomes empty (cleared)!
    // Wait: if we just want exactness for general clear_mask + jam_mode, let's check:
    // If t_d is cleared and jams (becomes stem), it stays occupied AND is never cleared again!
    //Wait: if t_d is cleared again at c+1, a stem CANNOT be cleared, whereas new foliage CAN be cleared!
    // So we DO need a 1-bit jam state per cleared target!
    // With M <= 4, (mask_T in 0..2^M-1, jam_mask in 0..2^M-1) where only valid pairs (jam_mask & ~clear_mask == 0,
    // and if bit d is in jam_mask then bit d is NOT in empty_mask) is at most 3^M = 81 states!
    // Let's represent per-cell x: prob(x empty AND T_empty = em AND T_jam = jm) for all (em, jm),
    // Wait: we don't even need per-cell joint with all 3^M if we just track P(T_empty=em, T_jam=jm) globally (3^M states)
    // and for each cell x not in T, P(x empty, T_empty=em, T_jam=jm) (3^M states)!
    // That's 100% exact, works for ANY M<=5, ANY clearing, ANY jamming, and ANY gamma_c[c][x]!

    // Encode (em, jm) where for each d: 0 = occupied-by-foliage, 1 = empty, 2 = jammed-stem.
    // Total states S_cnt = 3^M.
    int S_cnt = 1;
    for (int i = 0; i < M; ++i) S_cnt *= 3;
    auto get_trit = [](int code, int d) {
        for (int i = 0; i < d; ++i) code /= 3;
        return code % 3;
    };
    auto set_trit = [](int code, int d, int val) {
        int p3 = 1;
        for (int i = 0; i < d; ++i) p3 *= 3;
        int cur = (code / p3) % 3;
        return code + (val - cur) * p3;
    };

    // Map cell -> target index (-1 if not a target)
    std::vector<int> cell_to_t(N, -1);
    for (int d = 0; d < M; ++d) cell_to_t[targets[d]] = d;

    // p_joint[s] = Prob(target state = s)
    // p_x_joint[x][s] = Prob(cell x empty AND target state = s) for x not in T
    std::vector<double> p_joint(S_cnt, 0.0);
    std::vector<std::vector<double>> p_x_joint(N, std::vector<double>(S_cnt, 0.0));
    int init_s = 0;
    for (int d = 0; d < M; ++d) init_s = set_trit(init_s, d, 1); // all empty
    p_joint[init_s] = 1.0;
    for (int x = 0; x < N; ++x) {
        if (!is_blocked[x] && cell_to_t[x] < 0) {
            p_x_joint[x][init_s] = 1.0;
        }
    }

    TimingResult res;
    res.g_cyc.assign(K, std::vector<double>(N, 0.0));

    // Helper: probability a single firing of dispenser d hits target subset H_mask (among targets)
    // Wait: a firing of d does 9 i.i.d. draws. Rather than inclusion-exclusion over 2^M subsets of T,
    // we can do inclusion-exclusion over ONLY the targets in d's 5x5 window! Or simpler:
    // Actually, for M<=4, 2^M <= 16, we can compute exact transition probabilities for target empty mask!
    // Given current empty target mask `em_mask` (bits d where trit==1), when d fires (if d is empty):
    // Each draw hits at most one cell! On each of 9 i.i.d. draws, draw lands on target k with prob p_d(t_k),
    // or on cell x with prob p_d(x), or elsewhere with remaining prob.
    // Let's compute transition prob P(new_em_subset_of_em | old_em, d fires) via 2^M Mobius inversion or direct DP over 9 draws!
    // Direct DP over 9 draws for M<=4? Wait: there are only <= 2^M = 16 subsets of empty targets!
    // Even simpler: for any subset A of currently-empty targets, Prob(all targets in A are MISSED in 9 draws) = (1 - sum_{k in A} p_d(t_k))^9!
    // By Mobius inversion on the subset lattice of T (size 2^M <= 16), we get exact Prob(hit_mask == H) in O(M 2^M) operations!
    // And for cell x not in T: Prob(x empty AND hit_mask == H) = Mobius_inversion of (1 - p_d(x) - sum_{k in A} p_d(t_k))^9!
    // That is super fast, O(N * M * 2^M) per firing, and 100% exact!

    std::vector<double> trans_T(1 << M);
    std::vector<double> trans_xT(1 << M);

    for (int c = 0; c < K; ++c) {
        for (int d = 0; d < M; ++d) {
            int td = targets[d];
            int dr = td / W, dc = td % W;

            // Compute miss probs for every subset A of T: m_T[A] = (1 - sum_{k in A} p_d(t_k))^9
            std::vector<double> p_dt(M, 0.0);
            for (int k = 0; k < M; ++k) {
                p_dt[k] = cell_hit_prob(dr, dc, targets[k] / W, targets[k] % W);
            }
            // By inclusion-exclusion: for any mask H of targets that ARE hit,
            // P(newly hit targets == H) = sum_{B subset H} (-1)^{|H|-|B|} P(all of (T \ B) missed)?
            // Better: P(surviving empty mask == E_new | old empty mask == E_old)
            // Let F_miss(A) = (1 - sum_{k in A} p_d(t_k))^9 = Prob(no target in A is hit).
            // Then Prob(surviving empty among E_old is E_new) = sum_{U: E_new <= U <= E_old} (-1)^{|U \ E_new|} F_miss(U).
            std::vector<double> F_miss(1 << M, 1.0);
            for (int mask = 0; mask < (1 << M); ++mask) {
                double sp = 0.0;
                for (int k = 0; k < M; ++k) {
                    if (mask & (1 << k)) sp += p_dt[k];
                }
                F_miss[mask] = p9(1.0 - sp);
            }

            // Update p_joint
            std::vector<double> next_p_joint(S_cnt, 0.0);
            for (int s = 0; s < S_cnt; ++s) {
                double ps = p_joint[s];
                if (ps == 0.0) continue;
                if (get_trit(s, d) != 1) {
                    // d is occupied or jammed -> does not fire!
                    next_p_joint[s] += ps;
                    continue;
                }
                res.b_raw += ps;
                // Extract E_old bitmask
                int E_old = 0;
                for (int k = 0; k < M; ++k) {
                    if (get_trit(s, k) == 1) E_old |= (1 << k);
                }
                // Iterate over submasks E_new of E_old
                for (int E_new = E_old; ; E_new = (E_new - 1) & E_old) {
                    double prob = 0.0;
                    int diff = E_old ^ E_new;
                    for (int sub = diff; ; sub = (sub - 1) & diff) {
                        int U = E_new | sub;
                        int pop = __builtin_popcount(sub);
                        prob += (pop & 1 ? -1.0 : 1.0) * F_miss[U];
                        if (sub == 0) break;
                    }
                    // Build new state s_new: targets in E_old \ E_new become 0 (occupied)
                    int s_new = s;
                    for (int k = 0; k < M; ++k) {
                        if ((E_old & (1 << k)) && !(E_new & (1 << k))) {
                            s_new = set_trit(s_new, k, 0);
                            double inc = ps * prob;
                            res.g_cyc[c][targets[k]] += inc;
                        }
                    }
                    next_p_joint[s_new] += ps * prob;
                    if (E_new == 0) break;
                }
            }
            p_joint.swap(next_p_joint);

            // Update p_x_joint for each non-target active cell x
            for (int x = 0; x < N; ++x) {
                if (is_blocked[x] || cell_to_t[x] >= 0) continue;
                double px = cell_hit_prob(dr, dc, x / W, x % W);
                std::vector<double> F_miss_x(1 << M, 1.0);
                for (int mask = 0; mask < (1 << M); ++mask) {
                    double sp = px;
                    for (int k = 0; k < M; ++k) {
                        if (mask & (1 << k)) sp += p_dt[k];
                    }
                    F_miss_x[mask] = p9(1.0 - sp);
                }
                std::vector<double> next_px(S_cnt, 0.0);
                for (int s = 0; s < S_cnt; ++s) {
                    double ps = p_x_joint[x][s];
                    if (ps == 0.0) continue;
                    if (get_trit(s, d) != 1) {
                        next_px[s] += ps;
                        continue;
                    }
                    int E_old = 0;
                    for (int k = 0; k < M; ++k) {
                        if (get_trit(s, k) == 1) E_old |= (1 << k);
                    }
                    for (int E_new = E_old; ; E_new = (E_new - 1) & E_old) {
                        double prob_x_surv = 0.0;
                        double prob_tot = 0.0;
                        int diff = E_old ^ E_new;
                        for (int sub = diff; ; sub = (sub - 1) & diff) {
                            int U = E_new | sub;
                            int pop = __builtin_popcount(sub);
                            double sgn = (pop & 1 ? -1.0 : 1.0);
                            prob_x_surv += sgn * F_miss_x[U];
                            prob_tot += sgn * F_miss[U];
                            if (sub == 0) break;
                        }
                        int s_new = s;
                        for (int k = 0; k < M; ++k) {
                            if ((E_old & (1 << k)) && !(E_new & (1 << k))) {
                                s_new = set_trit(s_new, k, 0);
                            }
                        }
                        next_px[s_new] += ps * prob_x_surv;
                        double hit_x_prob = ps * (prob_tot - prob_x_surv);
                        res.g_cyc[c][x] += hit_x_prob;
                        if (E_new == 0) break;
                    }
                }
                p_x_joint[x].swap(next_px);
            }
        } // end firing loop for cycle c

        // Between-cycle clearing if c < K - 1
        if (c < K - 1 && clear_mask != 0) {
            for (int d = 0; d < M; ++d) {
                if (!(clear_mask & (1 << d))) continue;
                double lam = (jam_mode && is_edge_clr[d]) ? (gamma_c[c][targets[d]] / 9.0) : 0.0;
                std::vector<double> next_p(S_cnt, 0.0);
                for (int s = 0; s < S_cnt; ++s) {
                    if (p_joint[s] == 0.0) continue;
                    int tr = get_trit(s, d);
                    if (tr == 0) {
                        // occupied by foliage -> clears to 1 w.p. (1 - lam), jams to 2 w.p. lam
                        next_p[set_trit(s, d, 1)] += (1.0 - lam) * p_joint[s];
                        if (lam > 0.0) next_p[set_trit(s, d, 2)] += lam * p_joint[s];
                    } else {
                        next_p[s] += p_joint[s];
                    }
                }
                p_joint.swap(next_p);

                for (int x = 0; x < N; ++x) {
                    if (is_blocked[x] || cell_to_t[x] >= 0) continue;
                    std::vector<double> next_px(S_cnt, 0.0);
                    for (int s = 0; s < S_cnt; ++s) {
                        if (p_x_joint[x][s] == 0.0) continue;
                        int tr = get_trit(s, d);
                        if (tr == 0) {
                            next_px[set_trit(s, d, 1)] += (1.0 - lam) * p_x_joint[x][s];
                            if (lam > 0.0) next_px[set_trit(s, d, 2)] += lam * p_x_joint[x][s];
                        } else {
                            next_px[s] += p_x_joint[x][s];
                        }
                    }
                    p_x_joint[x].swap(next_px);
                }
            }
        }
    } // end cycle loop

    // Compute F_stand, F_gen, F_real_timed, C_comp1_timed
    for (int x = 0; x < N; ++x) {
        if (is_blocked[x]) continue;
        double q_end = 0.0;
        if (cell_to_t[x] >= 0) {
            int d = cell_to_t[x];
            for (int s = 0; s < S_cnt; ++s) {
                if (get_trit(s, d) == 1) q_end += p_joint[s];
            }
        } else {
            for (int s = 0; s < S_cnt; ++s) q_end += p_x_joint[x][s];
        }
        res.f_stand += (1.0 - q_end) / 9.0;
        for (int c = 0; c < K; ++c) {
            res.f_gen += res.g_cyc[c][x] / 9.0;
            res.f_real_timed += gamma_c[c][x] * res.g_cyc[c][x] / 9.0;
            res.c_comp1_timed += (1.0 - gamma_c[c][x] / 9.0) * res.g_cyc[c][x];
        }
    }
    res.b_grow_timed = 2.5 * res.f_real_timed;
    return res;
}

// Monte Carlo simulator with cycle-indexed stop-on-grow attempts r_c[c][x]
struct MCResult {
    double f_real_timed = 0.0;
    double f_real_se = 0.0;
    double b_raw = 0.0;
    double b_grow_timed = 0.0;
    double c_comp1_timed = 0.0;
};

MCResult run_mc_timed(int L, int W, const std::vector<int>& targets, int K,
                      int clear_mask, bool jam_mode,
                      const std::vector<std::vector<int>>& attempts_c,
                      const std::vector<bool>& is_edge_clr,
                      const std::vector<bool>& is_blocked,
                      int trials, uint64_t seed) {
    const int N = L * W;
    const int M = static_cast<int>(targets.size());
    std::mt19937_64 rng(seed);

    double sum_f = 0.0, sum_f2 = 0.0, sum_braw = 0.0, sum_bgrow = 0.0, sum_comp = 0.0;
    std::vector<int> state(N, 0); // 0=empty, 1=roots, 2=crimson_fungus, 3=warped_fungus, 4=jammed_stem, 5=blocked
    std::vector<int> gen_cyc(N, -1);

    for (int t = 0; t < trials; ++t) {
        std::fill(state.begin(), state.end(), 0);
        std::fill(gen_cyc.begin(), gen_cyc.end(), -1);
        for (int x = 0; x < N; ++x) if (is_blocked[x]) state[x] = 5;

        double f_grown = 0.0, b_raw = 0.0, b_grow = 0.0, comp = 0.0;

        for (int c = 0; c < K; ++c) {
            for (int d = 0; d < M; ++d) {
                int td = targets[d];
                if (state[td] != 0) continue;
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
                    gen_cyc[x] = c;
                }
            }
            if (c < K - 1 && clear_mask != 0) {
                for (int d = 0; d < M; ++d) {
                    if (!(clear_mask & (1 << d))) continue;
                    int td = targets[d];
                    if (state[td] == 0 || state[td] == 4) continue;
                    // Side growth attempts for cleared cell
                    bool grew = false;
                    if (state[td] == 2) {
                        int att = attempts_c[c][td];
                        for (int a = 0; a < att; ++a) {
                            b_grow += 1.0;
                            if ((rng() % 10) < 4) { grew = true; break; }
                        }
                    }
                    if (grew) {
                        f_grown += 1.0;
                        if (jam_mode && is_edge_clr[d]) {
                            state[td] = 4; // jammed
                        } else {
                            state[td] = 0;
                        }
                    } else {
                        comp += 1.0; // theta=1: ungrown fungus & roots composted
                        state[td] = 0;
                    }
                }
            }
        }
        // End of harvest: attempt growth on all remaining cells according to attempts_c[gen_cyc[x]][x]
        for (int x = 0; x < N; ++x) {
            if (state[x] == 1 || state[x] == 3) {
                comp += 1.0;
            } else if (state[x] == 2) {
                int c = gen_cyc[x];
                int att = attempts_c[c][x];
                bool grew = false;
                if (att >= 1000) {
                    // Unlimited attempts limit: geometric(0.4)
                    grew = true;
                    while ((rng() % 10) >= 4) b_grow += 1.0;
                    b_grow += 1.0;
                } else {
                    for (int a = 0; a < att; ++a) {
                        b_grow += 1.0;
                        if ((rng() % 10) < 4) { grew = true; break; }
                    }
                }
                if (grew) f_grown += 1.0;
                else comp += 1.0;
            }
        }
        sum_f += f_grown;
        sum_f2 += f_grown * f_grown;
        sum_braw += b_raw;
        sum_bgrow += b_grow;
        sum_comp += comp;
    }
    MCResult out;
    out.f_real_timed = sum_f / trials;
    double var = (sum_f2 / trials) - out.f_real_timed * out.f_real_timed;
    out.f_real_se = std::sqrt(std::max(0.0, var) / trials);
    out.b_raw = sum_braw / trials;
    out.b_grow_timed = sum_bgrow / trials;
    out.c_comp1_timed = sum_comp / trials;
    return out;
}

} // namespace

int main() {
    std::cout << std::fixed << std::setprecision(6);

    // Benchmark 1: Paper 01 Worked Example B (6x5, M=3, uncleared) under Stage-1 + Stage-2 timing
    // Targets: (0,1), (2,3), (4,2)
    {
        int L = 6, W = 5, K = 4;
        std::vector<int> T = {0 * W + 1, 2 * W + 3, 4 * W + 2};
        std::vector<bool> blk(L * W, false), edge(3, false);

        // Static limit: r = inf (gamma = 1.0)
        std::vector<std::vector<double>> g_inf(K, std::vector<double>(L * W, 1.0));
        auto ex_inf = eval_exact_timed(L, W, T, K, 0, false, g_inf, edge, blk);

        std::cout << "=== 1. Paper 01 Worked Example B (6x5, M=3, K=4, uncleared) ===\n";
        std::cout << "  Static (gamma=1.0): F_real=" << ex_inf.f_real_timed
                  << " B_grow=" << ex_inf.b_grow_timed << " C_comp=" << ex_inf.c_comp1_timed << "\n";

        for (int r_pre : {0, 1, 2, 4}) {
            std::vector<std::vector<double>> g_t(K, std::vector<double>(L * W, 0.0));
            std::vector<std::vector<int>> att_t(K, std::vector<int>(L * W, 0));
            for (int c = 0; c < K; ++c) {
                int r = (K - c) + r_pre; // 4gt cycle c..K-1 plus r_pre Stage-2 attempts
                double val = 1.0 - std::pow(0.6, r);
                for (int x = 0; x < L * W; ++x) {
                    g_t[c][x] = val;
                    att_t[c][x] = r;
                }
            }
            auto ex_t = eval_exact_timed(L, W, T, K, 0, false, g_t, edge, blk);
            auto mc_t = run_mc_timed(L, W, T, K, 0, false, att_t, edge, blk, 400000, 12345 + r_pre);
            double rel_loss = 100.0 * (ex_inf.f_real_timed - ex_t.f_real_timed) / ex_inf.f_real_timed;
            std::cout << "  Timed r_pre=" << r_pre << " (r_0=" << (K + r_pre) << "..r_{K-1}=" << (1 + r_pre) << "): "
                      << "Exact F_real=" << ex_t.f_real_timed << " (-" << std::setprecision(3) << rel_loss << "%), "
                      << std::setprecision(6) << "MC=" << mc_t.f_real_timed << " +- " << mc_t.f_real_se
                      << ", |Ex-MC|=" << std::abs(ex_t.f_real_timed - mc_t.f_real_timed)
                      << ", B_grow(Ex/MC)=" << ex_t.b_grow_timed << "/" << mc_t.b_grow_timed << "\n";
        }
    }

    // Benchmark 2: Paper 01 Worked Example C (6x5, M=3, K=4, C_clr={t1, t2} with stem jamming)
    // t1=(0,1) edge cleared, t2=(2,3) interior cleared, t3=(4,2) uncleared
    {
        int L = 6, W = 5, K = 4;
        std::vector<int> T = {0 * W + 1, 2 * W + 3, 4 * W + 2};
        std::vector<bool> blk(L * W, false);
        std::vector<bool> edge = {true, false, false};
        int cm = (1 << 0) | (1 << 1);

        std::vector<std::vector<double>> g_stat(K, std::vector<double>(L * W, 1.0));
        for (int c = 0; c < K; ++c) {
            g_stat[c][T[0]] = 0.4; // edge cleared: 1 side attempt
            g_stat[c][T[1]] = 0.0; // interior cleared: 0 attempts
        }
        auto ex_stat = eval_exact_timed(L, W, T, K, cm, true, g_stat, edge, blk);

        std::cout << "\n=== 2. Paper 01 Worked Example C (6x5, M=3, K=4, C_clr={t1,t2}, stem jamming) ===\n";
        std::cout << "  Static (gamma_fin=1 on unclr): F_real=" << ex_stat.f_real_timed
                  << " B_raw=" << ex_stat.b_raw << " B_grow=" << ex_stat.b_grow_timed
                  << " C_comp=" << ex_stat.c_comp1_timed << "\n";

        for (int r_pre : {0, 1, 2}) {
            std::vector<std::vector<double>> g_t(K, std::vector<double>(L * W, 0.0));
            std::vector<std::vector<int>> att_t(K, std::vector<int>(L * W, 0));
            for (int c = 0; c < K; ++c) {
                int r = (K - c) + r_pre;
                double val = 1.0 - std::pow(0.6, r);
                for (int x = 0; x < L * W; ++x) {
                    g_t[c][x] = val;
                    att_t[c][x] = r;
                }
                g_t[c][T[0]] = 0.4; att_t[c][T[0]] = 1;
                g_t[c][T[1]] = 0.0; att_t[c][T[1]] = 0;
            }
            auto ex_t = eval_exact_timed(L, W, T, K, cm, true, g_t, edge, blk);
            auto mc_t = run_mc_timed(L, W, T, K, cm, true, att_t, edge, blk, 400000, 99999 + r_pre);
            double rel_loss = 100.0 * (ex_stat.f_real_timed - ex_t.f_real_timed) / ex_stat.f_real_timed;
            std::cout << "  Timed r_pre=" << r_pre << ": Exact F_real=" << ex_t.f_real_timed
                      << " (-" << std::setprecision(3) << rel_loss << "%), "
                      << std::setprecision(6) << "MC=" << mc_t.f_real_timed << " +- " << mc_t.f_real_se
                      << ", |Ex-MC|=" << std::abs(ex_t.f_real_timed - mc_t.f_real_timed)
                      << ", B_grow(Ex/MC)=" << ex_t.b_grow_timed << "/" << mc_t.b_grow_timed << "\n";
        }
    }

    // Benchmark 3: Cycle count K sweep (5x4, M=3, uncleared) showing timing gap vs K
    {
        int L = 5, W = 4;
        std::vector<int> T = {0 * W + 1, 2 * W + 2, 3 * W + 1};
        std::vector<bool> blk(L * W, false), edge(3, false);
        std::cout << "\n=== 3. Stage-1/Stage-2 Timing Gap vs Cycle Count K (5x4, M=3, r_pre=1) ===\n";
        for (int K : {2, 3, 4, 5, 8}) {
            std::vector<std::vector<double>> g_inf(K, std::vector<double>(L * W, 1.0));
            std::vector<std::vector<double>> g_t(K, std::vector<double>(L * W, 0.0));
            for (int c = 0; c < K; ++c) {
                double val = 1.0 - std::pow(0.6, (K - c) + 1);
                for (int x = 0; x < L * W; ++x) g_t[c][x] = val;
            }
            auto ex_inf = eval_exact_timed(L, W, T, K, 0, false, g_inf, edge, blk);
            auto ex_t = eval_exact_timed(L, W, T, K, 0, false, g_t, edge, blk);
            double rel_loss = 100.0 * (ex_inf.f_real_timed - ex_t.f_real_timed) / ex_inf.f_real_timed;
            std::cout << "  K=" << K << " (Stage1=" << 4 * K << "gt): "
                      << "F_static=" << ex_inf.f_real_timed
                      << " F_timed=" << ex_t.f_real_timed
                      << " gap=-" << std::setprecision(3) << rel_loss << "%\n" << std::setprecision(6);
        }
    }
    return 0;
}
