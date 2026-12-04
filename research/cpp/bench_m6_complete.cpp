#include <iostream>
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <functional>
#include <chrono>
#include <iomanip>
#include <thread>
#include <atomic>
#include <mutex>

using namespace std;

inline double p9(double x) { double x3 = x*x*x; return x3*x3*x3; }
constexpr int L = 5, W = 5, N = 25;
double P_CELL[25][25], S_CELL[25][25];
vector<int> WIN_CELLS[25];

void init_tables() {
    for (int d = 0; d < N; ++d) {
        WIN_CELLS[d].clear();
        int dr = d / W, dc = d % W;
        for (int x = 0; x < N; ++x) {
            int r = abs(dr - x / W), c = abs(dc - x % W);
            double p = (r <= 2 && c <= 2) ? ((3 - r) * (3 - c)) / 81.0 : 0.0;
            P_CELL[d][x] = p;
            S_CELL[d][x] = (p > 0.0) ? (1.0 - p9(1.0 - p)) : 0.0;
            if (p > 0.0) WIN_CELLS[d].push_back(x);
        }
    }
}

double eval_kirkwood(const int* order, int M, int K) {
    double Q[25], Q_old[25], P[12][25], P_old[12][25];
    for (int x = 0; x < N; ++x) { Q[x] = 1.0; for (int d = 0; d < M; ++d) P[d][x] = 1.0; }
    for (int cyc = 0; cyc < K; ++cyc) {
        for (int d = 0; d < M; ++d) {
            int td = order[d];
            for (int x = 0; x < N; ++x) Q_old[x] = Q[x];
            for (int e = 0; e < M; ++e) for (int x = 0; x < N; ++x) P_old[e][x] = P[e][x];
            for (int x : WIN_CELLS[td]) Q[x] = Q_old[x] - S_CELL[td][x] * P_old[d][x];
            double p_td = P_CELL[td][td];
            for (int x = 0; x < N; ++x) {
                if (x == td) P[d][x] = Q[td];
                else P[d][x] = p9(1.0 - P_CELL[td][x] - p_td) * P_old[d][x];
            }
            for (int e = 0; e < M; ++e) if (e != d) {
                int te = order[e];
                double pte = P_CELL[td][te];
                for (int x = 0; x < N; ++x) {
                    if (x == te) P[e][x] = Q[te];
                    else if (x == td) { if (pte > 0.0 || p_td > 0.0) P[e][x] = p9(1.0 - p_td - pte) * P_old[e][td]; }
                    else {
                        double px = P_CELL[td][x], pS = px + pte;
                        if (pS > 0.0) {
                            double qx = Q_old[x], qte = Q_old[te], qtd = Q_old[td];
                            double qxe = P_old[e][x], qxd = P_old[d][x], qed = P_old[e][td];
                            double kap = (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15) ? (qxe * qxd * qed) / (qx * qte * qtd) : 0.0;
                            double lo = max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
                            double hi = min({qxe, qxd, qed});
                            kap = max(lo, min(hi, kap));
                            P[e][x] = P_old[e][x] - (1.0 - p9(1.0 - pS)) * kap;
                        }
                    }
                }
            }
        }
    }
    double f = 0.0; for (int x = 0; x < N; ++x) f += (1.0 - Q[x]);
    return f / 9.0;
}

struct BoxState { double Q_lb[25], Q_ub[25], P_lb[8][25], P_ub[8][25]; };
inline double eval_g(double alpha, double qxe, double qxd, double qed, double qx, double qte, double qtd) {
    double kap;
    if (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15) {
        kap = (qxe * qxd * qed) / (qx * qte * qtd);
    } else {
        kap = (qxe > 0.0 && qxd > 0.0 && qed > 0.0) ? min({qxe, qxd, qed}) : 0.0;
    }
    double lo = max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
    double hi = min({qxe, qxd, qed});
    return qxe - alpha * max(lo, min(hi, kap));
}
inline pair<double, double> pe_step_bounds(double alpha, double qxe_l, double qxe_u, double qxd_l, double qxd_u, double qed_l, double qed_u, double qx_l, double qx_u, double qte_l, double qte_u, double qtd_l, double qtd_u) {
    auto opt_over_qxe = [&](double qxd, double qed, double qx, double qte, double qtd, bool is_max) {
        double best = eval_g(alpha, qxe_l, qxd, qed, qx, qte, qtd);
        auto upd = [&](double v) { if (v < qxe_l || v > qxe_u) return; double gv = eval_g(alpha, v, qxd, qed, qx, qte, qtd); best = is_max ? max(best, gv) : min(best, gv); };
        upd(qxe_u);
        if (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15) {
            double rho = (qxd * qed) / (qx * qte * qtd);
            if (fabs(rho) > 1e-15) { upd(max(0.0, qxd + qed - qtd) / rho); upd(min(qxd, qed) / rho); }
            if (fabs(rho - 1.0) > 1e-12) { upd((qxd - qx) / (rho - 1.0)); upd((qed - qte) / (rho - 1.0)); }
        }
        return best;
    };
    double hi_b = opt_over_qxe(qxd_l, qed_l, qx_u, qte_u, qtd_u, true);
    double lo_b = opt_over_qxe(qxd_u, qed_u, qx_l, qte_l, qtd_l, false);
    lo_b = max(0.0, lo_b); hi_b = min(qxe_u, hi_b);
    return {min(lo_b, hi_b), hi_b};
}
void exact_step_box(const int* S, int M, int d, BoxState& st) {
    int td = S[d]; BoxState old = st; double p_td = P_CELL[td][td];
    for (int x : WIN_CELLS[td]) {
        double s = S_CELL[td][x];
        if (x == td) { st.Q_lb[x] = (1.0 - s) * old.Q_lb[x]; st.Q_ub[x] = (1.0 - s) * old.Q_ub[x]; }
        else {
            double c_ub = (old.Q_lb[x] > 1e-15) ? min(1.0, old.P_ub[d][x] / old.Q_lb[x]) : 1.0;
            double c_lb = (old.Q_ub[x] > 1e-15) ? min(1.0, old.P_lb[d][x] / old.Q_ub[x]) : 0.0;
            st.Q_lb[x] = max({(1.0 - s) * old.Q_lb[x], old.Q_lb[x] - s * old.P_ub[d][x], old.Q_lb[x] * (1.0 - s * c_ub)});
            st.Q_ub[x] = max(st.Q_lb[x], min(old.Q_ub[x] - s * old.P_lb[d][x], old.Q_ub[x] * (1.0 - s * c_lb)));
        }
    }
    for (int x = 0; x < N; ++x) {
        if (x == td) { st.P_lb[d][x] = st.Q_lb[td]; st.P_ub[d][x] = st.Q_ub[td]; }
        else { double m = p9(1.0 - P_CELL[td][x] - p_td); st.P_lb[d][x] = m * old.P_lb[d][x]; st.P_ub[d][x] = m * old.P_ub[d][x]; }
    }
    for (int e = 0; e < M; ++e) if (e != d) {
        int te = S[e]; double pte = P_CELL[td][te];
        st.P_lb[e][te] = st.Q_lb[te]; st.P_ub[e][te] = st.Q_ub[te];
        st.P_lb[e][td] = p9(1.0 - p_td - pte) * old.P_lb[e][td];
        st.P_ub[e][td] = min({p9(1.0 - p_td - pte) * old.P_ub[e][td], st.Q_ub[td], st.Q_ub[te]});
        if (pte > 0.0) {
            for (int x = 0; x < N; ++x) if (x != te && x != td) {
                auto [lb, ub] = pe_step_bounds(1.0 - p9(1.0 - P_CELL[td][x] - pte), old.P_lb[e][x], old.P_ub[e][x], old.P_lb[d][x], old.P_ub[d][x], old.P_lb[e][td], old.P_ub[e][td], old.Q_lb[x], old.Q_ub[x], old.Q_lb[te], old.Q_ub[te], old.Q_lb[td], old.Q_ub[td]);
                st.P_lb[e][x] = lb; st.P_ub[e][x] = min({ub, st.Q_ub[x], st.Q_ub[te]}); st.P_lb[e][x] = min(st.P_lb[e][x], st.P_ub[e][x]);
            }
        } else {
            for (int x : WIN_CELLS[td]) if (x != te && x != td) {
                auto [lb, ub] = pe_step_bounds(S_CELL[td][x], old.P_lb[e][x], old.P_ub[e][x], old.P_lb[d][x], old.P_ub[d][x], old.P_lb[e][td], old.P_ub[e][td], old.Q_lb[x], old.Q_ub[x], old.Q_lb[te], old.Q_ub[te], old.Q_lb[td], old.Q_ub[td]);
                st.P_lb[e][x] = lb; st.P_ub[e][x] = min({ub, st.Q_ub[x], st.Q_ub[te]}); st.P_lb[e][x] = min(st.P_lb[e][x], st.P_ub[e][x]);
            }
        }
    }
}
void join_box(BoxState& dst, const BoxState& src, int M) {
    for (int x = 0; x < N; ++x) { dst.Q_lb[x] = min(dst.Q_lb[x], src.Q_lb[x]); dst.Q_ub[x] = max(dst.Q_ub[x], src.Q_ub[x]); }
    for (int e = 0; e < M; ++e) for (int x = 0; x < N; ++x) { dst.P_lb[e][x] = min(dst.P_lb[e][x], src.P_lb[e][x]); dst.P_ub[e][x] = max(dst.P_ub[e][x], src.P_ub[e][x]); }
}
void fast_1box_tail_tight(BoxState& st, const int* S, int M, int prefix_eff, int c_start, int K) {
    for (int c = c_start; c < K; ++c) {
        if (c > 0) for (int d = 0; d < prefix_eff; ++d) exact_step_box(S, M, d, st);
        if (prefix_eff >= M) continue;
        BoxState B = st; double P_end_all_lb[8][25];
        for (int e = 0; e < M; ++e) {
            int te = S[e];
            for (int x = 0; x < N; ++x) {
                double p = B.P_lb[e][x];
                for (int d = prefix_eff; d < M; ++d) p *= p9(1.0 - P_CELL[S[d]][x] - P_CELL[S[d]][te]);
                P_end_all_lb[e][x] = p;
            }
        }
        for (int x = 0; x < N; ++x) {
            int self_d = -1; for (int d = prefix_eff; d < M; ++d) if (S[d] == x) { self_d = d; break; }
            double prod_all = 1.0; for (int d = prefix_eff; d < M; ++d) prod_all *= (1.0 - S_CELL[S[d]][x]);
            double q_mul = B.Q_lb[x], q_sub = B.Q_lb[x];
            if (self_d != -1) { double f0 = 1.0 - S_CELL[S[self_d]][x]; q_mul *= f0; q_sub *= f0; }
            for (int d = prefix_eff; d < M; ++d) {
                if (d == self_d) continue;
                double s = S_CELL[S[d]][x]; if (s == 0.0) continue;
                double q_excl_d = B.Q_lb[x] * (prod_all / (1.0 - s));
                double c_ub = (q_excl_d > 1e-15) ? min(1.0, B.P_ub[d][x] / q_excl_d) : 1.0;
                q_mul *= (1.0 - s * c_ub); q_sub -= s * B.P_ub[d][x];
            }
            st.Q_lb[x] = max(q_mul, q_sub);
            double qu = B.Q_ub[x]; if (self_d != -1) qu *= (1.0 - S_CELL[S[self_d]][x]);
            for (int d = prefix_eff; d < M; ++d) {
                if (d == self_d) continue;
                double s = S_CELL[S[d]][x]; if (s == 0.0) continue;
                qu -= s * P_end_all_lb[d][x];
            }
            st.Q_ub[x] = max(st.Q_lb[x], qu);
        }
        for (int e = 0; e < M; ++e) {
            int te = S[e];
            for (int x = 0; x < N; ++x) {
                if (x == te) { st.P_lb[e][x] = st.Q_lb[te]; st.P_ub[e][x] = st.Q_ub[te]; continue; }
                double pl = P_end_all_lb[e][x], pu = B.P_ub[e][x];
                for (int d = prefix_eff; d < M; ++d) if (d != e) {
                    int td = S[d];
                    if (td == x) pu *= p9(1.0 - P_CELL[td][td] - P_CELL[td][te]);
                    else {
                        double pS = P_CELL[td][x] + P_CELL[td][te];
                        if (pS > 0.0) {
                            double alpha = 1.0 - p9(1.0 - pS), denom = B.Q_ub[x] * B.Q_ub[te] * B.Q_ub[td];
                            if (denom > 1e-15) {
                                double R = (P_end_all_lb[d][x] * P_end_all_lb[e][td]) / denom;
                                double R_safe = min(R, 1.0 / max(alpha, 1e-15));
                                if (R_safe * B.P_ub[e][x] <= min(P_end_all_lb[d][x], P_end_all_lb[e][td])) pu *= max(1.0 - alpha, 1.0 - alpha * R_safe);
                            }
                        }
                    }
                }
                if (e >= prefix_eff) pu *= p9(1.0 - P_CELL[te][x] - P_CELL[te][te]);
                st.P_lb[e][x] = pl; st.P_ub[e][x] = min({pu, st.Q_ub[x], st.Q_ub[te]});
                st.P_lb[e][x] = min(st.P_lb[e][x], st.P_ub[e][x]);
            }
        }
    }
}

double run_subset_dp(const BoxState& pref_st, const int* S, int M, int h, int K, int req_u1=-1, int req_v1=-1, int req_u2=-1, int req_v2=-1) {
    int prefix_eff = (h >= M - 1) ? M : h;
    int R = M - prefix_eff;
    BoxState st = pref_st;
    int Nmask = 1 << R;
    vector<BoxState> dp(Nmask); vector<bool> vis(Nmask, false);
    int bu1 = (req_u1 >= prefix_eff) ? (1 << (req_u1 - prefix_eff)) : -1;
    int bv1 = (req_v1 >= prefix_eff) ? (1 << (req_v1 - prefix_eff)) : -1;
    int bu2 = (req_u2 >= prefix_eff) ? (1 << (req_u2 - prefix_eff)) : -1;
    int bv2 = (req_v2 >= prefix_eff) ? (1 << (req_v2 - prefix_eff)) : -1;
    for (int c = 0; c < K; ++c) {
        if (c > 0) for (int d = 0; d < prefix_eff; ++d) exact_step_box(S, M, d, st);
        if (R == 0) continue;
        fill(vis.begin(), vis.end(), false); dp[0] = st; vis[0] = true;
        for (int mask = 0; mask < Nmask - 1; ++mask) if (vis[mask]) {
            for (int j = 0; j < R; ++j) if (!(mask & (1 << j))) {
                int nj_bit = 1 << j;
                if (bu1 > 0 && bv1 > 0 && nj_bit == bv1 && !(mask & bu1)) continue;
                if (bu2 > 0 && bv2 > 0 && nj_bit == bv2 && !(mask & bu2)) continue;
                BoxState nxt = dp[mask]; exact_step_box(S, M, prefix_eff + j, nxt);
                int nmask = mask | nj_bit;
                if (!vis[nmask]) { dp[nmask] = nxt; vis[nmask] = true; }
                else join_box(dp[nmask], nxt, M);
            }
        }
        st = dp[Nmask - 1];
    }
    double f = 0; for (int x = 0; x < N; ++x) f += 1.0 - st.Q_lb[x];
    return f / 9.0;
}

double kirkwood_ub_fast(const BoxState& pref_st, const int* S, int M, int h, int K, double best_so_far, bool allow_split) {
    int prefix_eff = (h >= M - 1) ? M : h;
    int R = M - prefix_eff;
    if (R >= 2) {
        BoxState s1 = pref_st; fast_1box_tail_tight(s1, S, M, prefix_eff, 0, K);
        double f1 = 0; for (int x = 0; x < N; ++x) f1 += 1.0 - s1.Q_lb[x]; f1 /= 9.0;
        if (f1 < best_so_far - 1e-12 || R > 6) return f1;
    }
    double ub = run_subset_dp(pref_st, S, M, h, K);
    if (!allow_split || ub < best_so_far - 1e-12 || R <= 2) return ub;
    struct PairE { int u, v; double s; };
    vector<PairE> pe;
    for (int u = prefix_eff; u < M; ++u) for (int v = u + 1; v < M; ++v) {
        double s = S_CELL[S[u]][S[v]]; if (s > 0.0) pe.push_back({u, v, s});
    }
    if (pe.empty()) return ub;
    sort(pe.begin(), pe.end(), [](const PairE& a, const PairE& b){ return a.s > b.s; });
    double u1 = run_subset_dp(pref_st, S, M, h, K, pe[0].u, pe[0].v);
    if (u1 >= best_so_far - 1e-12) return ub;
    double u2 = run_subset_dp(pref_st, S, M, h, K, pe[0].v, pe[0].u);
    double b1 = max(u1, u2);
    if (b1 < best_so_far - 1e-12 || pe.size() < 2 || R < 4 || h > 0) return b1;
    double b2 = 0.0;
    for (int s1 = 0; s1 < 2; ++s1) {
        int a1 = s1 ? pe[0].v : pe[0].u, b1p = s1 ? pe[0].u : pe[0].v;
        for (int s2 = 0; s2 < 2; ++s2) {
            int a2 = s2 ? pe[1].v : pe[1].u, b2p = s2 ? pe[1].u : pe[1].v;
            if (a1 == b2p && b1p == a2) continue;
            double v2 = run_subset_dp(pref_st, S, M, h, K, a1, b1p, a2, b2p);
            if (v2 >= best_so_far - 1e-12) return b1;
            b2 = max(b2, v2);
        }
    }
    return b2;
}

vector<vector<int>> gen_canonical(int M) {
    array<int, 25> smap[8];
    for (int r = 0; r < L; ++r) for (int c = 0; c < W; ++c) {
        int idx = r * W + c;
        smap[0][idx]=idx; smap[1][idx]=(L-1-r)*W+c; smap[2][idx]=r*W+(W-1-c); smap[3][idx]=(L-1-r)*W+(W-1-c);
        smap[4][idx]=c*W+r; smap[5][idx]=(W-1-c)*W+r; smap[6][idx]=c*W+(L-1-r); smap[7][idx]=(W-1-c)*W+(L-1-r);
    }
    vector<vector<int>> res; vector<int> comb(M), tmp(M);
    function<void(int,int)> gen = [&](int s, int d){
        if (d == M) {
            for (int si=1; si<8; ++si){ for(int i=0;i<M;++i) tmp[i]=smap[si][comb[i]]; sort(tmp.begin(),tmp.end()); if(tmp<comb) return; }
            res.push_back(comb); return;
        }
        for (int i = s; i <= N - (M - d); ++i) { comb[d] = i; gen(i + 1, d + 1); }
    };
    gen(0, 0); return res;
}

void run_bnb(int M, int K, int n_threads) {
    auto t0 = chrono::high_resolution_clock::now();
    auto sets = gen_canonical(M);
    long long lex_evals = (long long)sets.size(), two_opt_evals = 0;
    vector<pair<double, int>> init_scores(sets.size());
    for (int i = 0; i < (int)sets.size(); ++i) init_scores[i] = {eval_kirkwood(sets[i].data(), M, K), i};
    sort(init_scores.rbegin(), init_scores.rend());
    double init_best = init_scores[0].first; vector<int> best_ord = sets[init_scores[0].second];
    for (int ti = 0; ti < min(100, (int)sets.size()); ++ti) {
        vector<int> cur = sets[init_scores[ti].second];
        double cur_v = init_scores[ti].first;
        bool imp = true;
        while (imp) {
            imp = false;
            for (int i = 0; i < M; ++i) for (int j = i + 1; j < M; ++j) {
                swap(cur[i], cur[j]);
                two_opt_evals++;
                double v = eval_kirkwood(cur.data(), M, K);
                if (v > cur_v + 1e-12) { cur_v = v; imp = true; } else swap(cur[i], cur[j]);
            }
        }
        if (cur_v > init_best) { init_best = cur_v; best_ord = cur; }
    }
    atomic<double> best_atomic{init_best}; mutex mtx;
    atomic<long long> entered{0}, visited_nodes{0}, leaf_evals{0}, surviving_leaves{0};
    atomic<int> next_i{0}; int nsets = (int)sets.size();
    BoxState init_st; for (int x=0;x<N;++x){init_st.Q_lb[x]=init_st.Q_ub[x]=1.0; for(int d=0;d<M;++d)init_st.P_lb[d][x]=init_st.P_ub[d][x]=1.0;}
    vector<thread> ths;
    for (int th = 0; th < n_threads; ++th) ths.emplace_back([&](){
        while (true) {
            int idx = next_i.fetch_add(1); if (idx >= nsets) break;
            visited_nodes.fetch_add(1);
            int arr[8]; for (int i = 0; i < M; ++i) arr[i] = sets[idx][i];
            double cur_b = best_atomic.load(memory_order_relaxed);
            double ub0 = kirkwood_ub_fast(init_st, arr, M, 0, K, cur_b, true);
            if (ub0 < cur_b - 1e-12) continue;
            entered.fetch_add(1);
            function<void(int, const BoxState&)> dfs = [&](int k, const BoxState& st_k) {
                if (k >= M - 1) {
                    leaf_evals.fetch_add(1);
                    surviving_leaves.fetch_add(1);
                    double v = eval_kirkwood(arr, M, K);
                    if (v > best_atomic.load()) { lock_guard<mutex> lk(mtx); if (v > best_atomic.load()) { best_atomic.store(v); best_ord.assign(arr, arr+M); } }
                    return;
                }
                struct Ch { int j; double ub; BoxState nxt; };
                vector<Ch> ch; double b_now = best_atomic.load(memory_order_relaxed);
                for (int j = k; j < M; ++j) {
                    visited_nodes.fetch_add(1);
                    swap(arr[k], arr[j]); BoxState nxt = st_k; exact_step_box(arr, M, k, nxt);
                    double ub;
                    if (k+1 >= M-1) {
                        leaf_evals.fetch_add(1);
                        ub = eval_kirkwood(arr, M, K);
                    } else {
                        ub = kirkwood_ub_fast(nxt, arr, M, k+1, K, b_now, true);
                    }
                    ch.push_back({j, ub, nxt}); swap(arr[k], arr[j]);
                }
                sort(ch.begin(), ch.end(), [](const Ch& a, const Ch& b){ return a.ub > b.ub; });
                for (auto& c : ch) {
                    if (c.ub < best_atomic.load(memory_order_relaxed) - 1e-12) continue;
                    swap(arr[k], arr[c.j]);
                    if (k+1 >= M-1) {
                        surviving_leaves.fetch_add(1);
                        if (c.ub > best_atomic.load()) { lock_guard<mutex> lk(mtx); if (c.ub > best_atomic.load()) { best_atomic.store(c.ub); best_ord.assign(arr, arr+M); } }
                    } else dfs(k+1, c.nxt);
                    swap(arr[k], arr[c.j]);
                }
            };
            dfs(0, init_st);
        }
    });
    for (auto& th : ths) th.join();
    auto t1 = chrono::high_resolution_clock::now();
    double s = chrono::duration<double>(t1 - t0).count();
    cout << fixed << setprecision(6) << "BnB M=" << M << " K=" << K << " (" << n_threads << "c):"
         << " sets=" << nsets
         << " init_best=" << init_best
         << " lex_evals=" << lex_evals
         << " two_opt_evals=" << two_opt_evals
         << " entered=" << entered.load() << " (" << setprecision(2) << 100.0*entered.load()/nsets << "%)"
         << " visited_nodes=" << visited_nodes.load()
         << " bnb_leaf_evals=" << leaf_evals.load()
         << " surviving_leaves=" << surviving_leaves.load()
         << " total_full_evals=" << (lex_evals + two_opt_evals + leaf_evals.load())
         << setprecision(6) << " best=" << best_atomic.load()
         << " time=" << setprecision(3) << s << "s\n" << flush;
}

int main() {
    init_tables();
    run_bnb(3, 5, 1);
    run_bnb(4, 5, 1);
    run_bnb(5, 5, 6);
    run_bnb(6, 4, 6);
    run_bnb(6, 5, 6);
    return 0;
}
