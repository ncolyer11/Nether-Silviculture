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
    }
    double f = 0.0; for (int x = 0; x < N; ++x) f += (1.0 - Q[x]);
    return f / 9.0;
}

vector<vector<int>> gen_canonical(int M) {
    array<int, 25> smap[8];
    for (int r = 0; r < L; ++r) for (int c = 0; c < W; ++c) {
        int idx = r * W + c;
        smap[0][idx] = r * W + c; smap[1][idx] = (L-1-r)*W + c;
        smap[2][idx] = r*W + (W-1-c); smap[3][idx] = (L-1-r)*W + (W-1-c);
        smap[4][idx] = c*W + r; smap[5][idx] = (W-1-c)*W + r;
        smap[6][idx] = c*W + (L-1-r); smap[7][idx] = (W-1-c)*W + (L-1-r);
    }
    vector<vector<int>> res; vector<int> comb(M), tmp(M);
    function<void(int,int)> gen = [&](int s, int d){
        if (d == M) {
            for (int si = 1; si < 8; ++si) {
                for (int i = 0; i < M; ++i) tmp[i] = smap[si][comb[i]];
                sort(tmp.begin(), tmp.end());
                if (tmp < comb) return;
            }
            res.push_back(comb); return;
        }
        for (int i = s; i <= N - (M - d); ++i) { comb[d] = i; gen(i + 1, d + 1); }
    };
    gen(0, 0); return res;
}

struct SetRes {
    double fmin, fmax, flex;
    vector<int> best_perm;
};

int main() {
    init_tables();
    int n_threads = max(1u, thread::hardware_concurrency());
    cout << fixed << setprecision(6);
    for (int M : {2, 3, 4, 5, 6}) {
        int K = 5;
        auto t0 = chrono::high_resolution_clock::now();
        auto sets = gen_canonical(M);
        int nsets = (int)sets.size();
        vector<SetRes> res(nsets);
        atomic<int> next_i{0};
        vector<thread> threads;
        for (int th = 0; th < n_threads; ++th) {
            threads.emplace_back([&]() {
                while (true) {
                    int idx = next_i.fetch_add(1);
                    if (idx >= nsets) break;
                    vector<int> p = sets[idx];
                    double mn = 1e9, mx = -1e9, flx = 0;
                    vector<int> bp;
                    bool first = true;
                    do {
                        double v = eval_kirkwood(p.data(), M, K);
                        if (first) { flx = v; first = false; }
                        if (v < mn) mn = v;
                        if (v > mx) { mx = v; bp = p; }
                    } while (next_permutation(p.begin(), p.end()));
                    res[idx] = {mn, mx, flx, bp};
                }
            });
        }
        for (auto& th : threads) th.join();

        double best_f = -1, d_glob = -1, wg_fmin = 0, wg_fmax = 0;
        int best_idx = -1, wg_idx = -1;
        for (int i = 0; i < nsets; ++i) {
            if (res[i].fmax > best_f) { best_f = res[i].fmax; best_idx = i; }
            double g = res[i].fmax - res[i].fmin;
            if (g > d_glob) { d_glob = g; wg_idx = i; wg_fmin = res[i].fmin; wg_fmax = res[i].fmax; }
        }
        int pass_glob = 0, pass_oracle = 0, within_10pct = 0;
        for (int i = 0; i < nsets; ++i) {
            double g = res[i].fmax - res[i].fmin;
            if (res[i].flex + d_glob >= best_f - 1e-12) pass_glob++;
            if (res[i].flex + g >= best_f - 1e-12) pass_oracle++;
            if (res[i].flex >= best_f * 0.9 - 1e-12) within_10pct++;
        }
        auto t1 = chrono::high_resolution_clock::now();
        double s = chrono::duration<double>(t1 - t0).count();
        cout << "M=" << M << " K=5 (" << setprecision(2) << s << "s on " << n_threads << "t): sets=" << nsets
             << setprecision(6) << " best_F*=" << best_f
             << " (opt_Fmin=" << res[best_idx].fmin << ", opt_Flex=" << res[best_idx].flex
             << ", opt_gap=" << (res[best_idx].fmax - res[best_idx].fmin) << ")"
             << "\n  Delta_global=" << d_glob << " (" << 100.0*d_glob/best_f << "%)"
             << " pass_glob=" << pass_glob << "/" << nsets << " (" << 100.0*pass_glob/nsets << "%)"
             << " pass_oracle=" << pass_oracle << "/" << nsets
             << " within10%=" << within_10pct
             << "\n  opt_order:";
        for (int x : res[best_idx].best_perm) cout << "(" << x/W << "," << x%W << ")";
        cout << "\n  worst_gap_set:";
        for (int x : sets[wg_idx]) cout << "(" << x/W << "," << x%W << ")";
        cout << " Fmin=" << wg_fmin << " Fmax=" << wg_fmax << "\n" << flush;
    }
    return 0;
}
