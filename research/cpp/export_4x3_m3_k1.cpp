#include <iostream>
#include <fstream>
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <functional>
#include <iomanip>

using namespace std;

inline double p9(double x) { double x3 = x*x*x; return x3*x3*x3; }
constexpr int L = 4, W = 3, N = 12, M = 3, K = 1;
double P_CELL[12][12], S_CELL[12][12];
vector<int> WIN_CELLS[12];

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

double eval_kirkwood(const int* order) {
    double Q[12], Q_old[12], P[3][12], P_old[3][12];
    for (int x = 0; x < N; ++x) { Q[x] = 1.0; for (int d = 0; d < M; ++d) P[d][x] = 1.0; }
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
                else if (x == td) {
                    if (pte > 0.0 || p_td > 0.0) P[e][x] = p9(1.0 - p_td - pte) * P_old[e][td];
                } else {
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
    double f = 0.0; for (int x = 0; x < N; ++x) f += (1.0 - Q[x]);
    return f / 9.0;
}

struct BoxState {
    double Q_lb[12], Q_ub[12];
    double P_lb[3][12], P_ub[3][12];
};

inline double eval_g_zero(double alpha, double qxe, double qxd, double qed, double qx, double qte, double qtd) {
    double lo = max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
    return qxe - alpha * lo;
}

inline double eval_g_ratio(double alpha, double qxe, double qxd, double qed, double qx, double qte, double qtd) {
    double kap = (qxe * qxd * qed) / (qx * qte * qtd);
    double lo = max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
    double hi = min({qxe, qxd, qed});
    return qxe - alpha * max(lo, min(hi, kap));
}

inline double eval_g(double alpha, double qxe, double qxd, double qed, double qx, double qte, double qtd) {
    if (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15) {
        return eval_g_ratio(alpha, qxe, qxd, qed, qx, qte, qtd);
    }
    return eval_g_zero(alpha, qxe, qxd, qed, qx, qte, qtd);
}

inline pair<double, double> pe_step_bounds(double alpha, double qxe_l, double qxe_u,
                                    double qxd_l, double qxd_u, double qed_l, double qed_u,
                                    double qx_l, double qx_u, double qte_l, double qte_u, double qtd_l, double qtd_u) {
    auto opt_over_qxe_ratio = [&](double qxd, double qed, double qx, double qte, double qtd, bool is_max) {
        double best = eval_g_ratio(alpha, qxe_l, qxd, qed, qx, qte, qtd);
        auto upd = [&](double v) {
            if (!isfinite(v) || v < qxe_l || v > qxe_u) return;
            double gv = eval_g_ratio(alpha, v, qxd, qed, qx, qte, qtd);
            best = is_max ? max(best, gv) : min(best, gv);
        };
        upd(qxe_u);
        double rho = (qxd * qed) / (qx * qte * qtd);
        if (rho > 0.0) {
            upd(max(0.0, qxd + qed - qtd) / rho);
            upd(min(qxd, qed) / rho);
        }
        if (fabs(rho - 1.0) > 1e-12) {
            upd((qxd - qx) / (rho - 1.0));
            upd((qed - qte) / (rho - 1.0));
        }
        return best;
    };
    const bool has_zero = (qx_l <= 1e-15 || qte_l <= 1e-15 || qtd_l <= 1e-15);
    const bool has_ratio = (qx_u > 1e-15 && qte_u > 1e-15 && qtd_u > 1e-15);
    double hi_b, lo_b;
    if (!has_zero) {
        hi_b = opt_over_qxe_ratio(qxd_l, qed_l, qx_u, qte_u, qtd_u, true);
        lo_b = opt_over_qxe_ratio(qxd_u, qed_u, qx_l, qte_l, qtd_l, false);
    } else {
        hi_b = eval_g_zero(alpha, qxe_u, qxd_l, qed_l, qx_u, qte_u, qtd_u);
        lo_b = eval_g_zero(alpha, qxe_l, qxd_u, qed_u, qx_l, qte_l, qtd_l);
        if (has_ratio) {
            double hi_r = opt_over_qxe_ratio(qxd_l, qed_l, qx_u, qte_u, qtd_u, true);
            double lo_r = opt_over_qxe_ratio(qxd_u, qed_u, max(qx_l, 1e-15), max(qte_l, 1e-15), max(qtd_l, 1e-15), false);
            hi_b = max(hi_b, hi_r);
            lo_b = min(lo_b, lo_r);
        }
    }
    lo_b = max(0.0, lo_b); hi_b = min(qxe_u, hi_b);
    if (lo_b > hi_b) lo_b = hi_b;
    return {lo_b, hi_b};
}

void exact_step_box(const int* S, int d, BoxState& st) {
    int td = S[d];
    BoxState old = st;
    double p_td = P_CELL[td][td];
    for (int x : WIN_CELLS[td]) {
        double s = S_CELL[td][x];
        if (x == td) {
            st.Q_lb[x] = (1.0 - s) * old.Q_lb[x];
            st.Q_ub[x] = (1.0 - s) * old.Q_ub[x];
        } else {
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
        int te = S[e];
        double pte = P_CELL[td][te];
        st.P_lb[e][te] = st.Q_lb[te]; st.P_ub[e][te] = st.Q_ub[te];
        st.P_lb[e][td] = p9(1.0 - p_td - pte) * old.P_lb[e][td];
        st.P_ub[e][td] = min({p9(1.0 - p_td - pte) * old.P_ub[e][td], st.Q_ub[td], st.Q_ub[te]});
        for (int x = 0; x < N; ++x) if (x != te && x != td) {
            double pS = P_CELL[td][x] + pte;
            if (pS > 0.0) {
                auto [lb, ub] = pe_step_bounds(1.0 - p9(1.0 - pS), old.P_lb[e][x], old.P_ub[e][x], old.P_lb[d][x], old.P_ub[d][x], old.P_lb[e][td], old.P_ub[e][td], old.Q_lb[x], old.Q_ub[x], old.Q_lb[te], old.Q_ub[te], old.Q_lb[td], old.Q_ub[td]);
                st.P_lb[e][x] = lb; st.P_ub[e][x] = min({ub, st.Q_ub[x], st.Q_ub[te]});
                st.P_lb[e][x] = min(st.P_lb[e][x], st.P_ub[e][x]);
            }
        }
    }
}

void join_box(BoxState& dst, const BoxState& src) {
    for (int x = 0; x < N; ++x) { dst.Q_lb[x] = min(dst.Q_lb[x], src.Q_lb[x]); dst.Q_ub[x] = max(dst.Q_ub[x], src.Q_ub[x]); }
    for (int e = 0; e < M; ++e) for (int x = 0; x < N; ++x) { dst.P_lb[e][x] = min(dst.P_lb[e][x], src.P_lb[e][x]); dst.P_ub[e][x] = max(dst.P_ub[e][x], src.P_ub[e][x]); }
}

double kirkwood_ub_k1(const BoxState& pref_st, const int* S, int h) {
    int prefix_eff = (h >= M - 1) ? M : h;
    int R = M - prefix_eff;
    int Nmask = 1 << R;
    BoxState dp[8]; bool vis[8] = {false};
    dp[0] = pref_st; vis[0] = true;
    for (int mask = 0; mask < Nmask - 1; ++mask) if (vis[mask]) {
        for (int j = 0; j < R; ++j) if (!(mask & (1 << j))) {
            BoxState nxt = dp[mask];
            exact_step_box(S, prefix_eff + j, nxt);
            int nm = mask | (1 << j);
            if (!vis[nm]) { dp[nm] = nxt; vis[nm] = true; }
            else join_box(dp[nm], nxt);
        }
    }
    double f = 0.0; for (int x = 0; x < N; ++x) f += (1.0 - dp[Nmask - 1].Q_lb[x]);
    return f / 9.0;
}

struct Node {
    int id, parent_id, depth, step, set_idx;
    vector<int> S_coords, prefix;
    double ub, f_inc, score;
    string status;
    bool is_global_opt = false;
};

int main(int argc, char** argv) {
    init_tables();
    array<int, 12> smap[4];
    for (int r = 0; r < L; ++r) for (int c = 0; c < W; ++c) {
        int i = r * W + c;
        smap[0][i] = i; smap[1][i] = (L-1-r)*W + c;
        smap[2][i] = r*W + (W-1-c); smap[3][i] = (L-1-r)*W + (W-1-c);
    }
    vector<vector<int>> sets; vector<int> comb(M), tmp(M);
    function<void(int,int)> gen = [&](int s, int d){
        if (d == M) {
            for (int si = 1; si < 4; ++si) {
                for (int i = 0; i < M; ++i) tmp[i] = smap[si][comb[i]];
                sort(tmp.begin(), tmp.end());
                if (tmp < comb) return;
            }
            sets.push_back(comb); return;
        }
        for (int i = s; i <= N - (M - d); ++i) { comb[d] = i; gen(i + 1, d + 1); }
    };
    gen(0, 0);

    BoxState init_st;
    for (int x = 0; x < N; ++x) { init_st.Q_lb[x] = init_st.Q_ub[x] = 1.0; for (int d = 0; d < M; ++d) init_st.P_lb[d][x] = init_st.P_ub[d][x] = 1.0; }

    double best = 0.0;
    int step_counter = 0, next_id = 0;
    vector<Node> nodes;

    for (int si = 0; si < (int)sets.size(); ++si) {
        auto S = sets[si];
        double ub0 = kirkwood_ub_k1(init_st, S.data(), 0);
        Node root;
        root.id = next_id++;
        root.parent_id = -1;
        root.depth = 0;
        root.step = step_counter++;
        root.set_idx = si;
        root.S_coords = S;
        root.ub = ub0;
        root.f_inc = best;
        root.score = -1.0;
        if (ub0 < best - 1e-12) {
            root.status = "pruned";
            nodes.push_back(root);
            continue;
        }
        root.status = "open";
        nodes.push_back(root);

        int arr[3]; for (int i = 0; i < 3; ++i) arr[i] = S[i];
        function<void(int, int, const BoxState&)> dfs = [&](int k, int pid, const BoxState& st_k) {
            struct Ch { int j; double ub; BoxState nxt; };
            vector<Ch> ch;
            for (int j = k; j < M; ++j) {
                swap(arr[k], arr[j]);
                BoxState nxt = st_k;
                if (j != k) {
                    for (int x = 0; x < N; ++x) {
                        swap(nxt.P_lb[k][x], nxt.P_lb[j][x]);
                        swap(nxt.P_ub[k][x], nxt.P_ub[j][x]);
                    }
                }
                exact_step_box(arr, k, nxt);
                double ub = (k + 1 >= M - 1) ? eval_kirkwood(arr) : kirkwood_ub_k1(nxt, arr, k + 1);
                ch.push_back({j, ub, nxt});
                swap(arr[k], arr[j]);
            }
            sort(ch.begin(), ch.end(), [](const Ch& a, const Ch& b){ return a.ub > b.ub; });
            for (auto& c : ch) {
                swap(arr[k], arr[c.j]);
                if (k + 1 >= M - 1) {
                    double v = c.ub;
                    Node lf;
                    lf.id = next_id++;
                    lf.parent_id = pid;
                    lf.depth = 2;
                    lf.step = step_counter++;
                    lf.set_idx = si;
                    lf.S_coords = S;
                    lf.prefix = {arr[0], arr[1], arr[2]};
                    lf.ub = v;
                    lf.f_inc = best;
                    lf.score = v;
                    if (v > best + 1e-12) {
                        best = v;
                        lf.status = "leaf_incumbent";
                    } else {
                        lf.status = "leaf_subopt";
                    }
                    nodes.push_back(lf);
                } else {
                    if (c.ub < best - 1e-12) {
                        Node pr;
                        pr.id = next_id++;
                        pr.parent_id = pid;
                        pr.depth = 1;
                        pr.step = step_counter++;
                        pr.set_idx = si;
                        pr.S_coords = S;
                        pr.prefix = {arr[0]};
                        pr.ub = c.ub;
                        pr.f_inc = best;
                        pr.score = -1.0;
                        pr.status = "pruned";
                        nodes.push_back(pr);
                    } else {
                        Node op;
                        op.id = next_id++;
                        op.parent_id = pid;
                        op.depth = 1;
                        op.step = step_counter++;
                        op.set_idx = si;
                        op.S_coords = S;
                        op.prefix = {arr[0]};
                        op.ub = c.ub;
                        op.f_inc = best;
                        op.score = -1.0;
                        op.status = "open";
                        nodes.push_back(op);
                        dfs(k + 1, op.id, c.nxt);
                    }
                }
                swap(arr[k], arr[c.j]);
            }
        };
        dfs(0, root.id, init_st);
    }

    int d0_open=0, d0_pr=0, d1_open=0, d1_pr=0, leaves=0, opt_cnt=0;
    for (auto& n : nodes) {
        if (n.depth == 0) { if (n.status == "open") d0_open++; else d0_pr++; }
        else if (n.depth == 1) { if (n.status == "open") d1_open++; else d1_pr++; }
        else if (n.depth == 2) {
            leaves++;
            if (fabs(n.score - best) < 1e-9) { n.is_global_opt = true; opt_cnt++; }
        }
    }
    cout << fixed << setprecision(6);
    cout << "total_nodes=" << nodes.size() << " d0_open=" << d0_open << " d0_pruned=" << d0_pr
         << " d1_open=" << d1_open << " d1_pruned=" << d1_pr
         << " leaves=" << leaves << " opt_cnt=" << opt_cnt << " best=" << best << "\n";

    const char* out_path = (argc > 1) ? argv[1] : "../python/data/m3_4x3_k1_trace.json";
    ofstream out(out_path);
    out << fixed << setprecision(6) << "{\n  \"grid\":\"4x3 Crimson\", \"M\":3, \"K\":1, \"sets\":60, \"final_best\":" << best << ",\n  \"nodes\":[\n";
    for (size_t i = 0; i < nodes.size(); ++i) {
        auto& n = nodes[i];
        out << "    {\"id\":" << n.id << ",\"parent_id\":" << n.parent_id << ",\"depth\":" << n.depth
            << ",\"step\":" << n.step << ",\"set_idx\":" << n.set_idx << ",\"S\":[";
        for (int j = 0; j < 3; ++j) out << "[" << n.S_coords[j]/W << "," << n.S_coords[j]%W << "]" << (j<2?",":"");
        out << "],\"prefix\":[";
        for (size_t j = 0; j < n.prefix.size(); ++j) out << "[" << n.prefix[j]/W << "," << n.prefix[j]%W << "]" << (j+1<n.prefix.size()?",":"");
        out << "],\"ub\":" << n.ub << ",\"f_inc\":" << n.f_inc << ",\"score\":" << n.score
            << ",\"status\":\"" << n.status << "\",\"is_global_opt\":" << (n.is_global_opt?"true":"false") << "}"
            << (i + 1 < nodes.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
    return 0;
}
