#include <iostream>
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <functional>
#include <iomanip>
#include <thread>
#include <atomic>

using namespace std;

inline double p9(double x) { double x3 = x*x*x; return x3*x3*x3; }
double p_cell_grid(int r1, int c1, int r2, int c2) {
    int dr = abs(r1 - r2), dc = abs(c1 - c2);
    return (dr <= 2 && dc <= 2) ? ((3 - dr) * (3 - dc)) / 81.0 : 0.0;
}

double eval_light_g(int L, int W, const int* order, int M, int K) {
    int N = L * W;
    vector<double> A(N, 1.0);
    double s0 = 1.0 - p9(1.0 - 9.0/81.0);
    for (int cyc = 0; cyc < K; ++cyc) for (int k = 0; k < M; ++k) {
        int t = order[k], tr = t / W, tc = t % W;
        double dt = A[t];
        for (int x = 0; x < N; ++x) {
            if (x == t) A[x] *= (1.0 - s0);
            else { double p = p_cell_grid(tr, tc, x/W, x%W); if (p > 0.0) A[x] *= (1.0 - dt*(1.0 - p9(1.0 - p))); }
        }
    }
    double f = 0.0; for (double a : A) f += (1.0 - a);
    return f / 9.0;
}

double eval_kirkwood_g(int L, int W, const int* order, int M, int K) {
    int N = L * W;
    vector<double> Q(N, 1.0), Q_old(N);
    vector<vector<double>> P(M, vector<double>(N, 1.0)), P_old(M, vector<double>(N));
    for (int cyc = 0; cyc < K; ++cyc) for (int d = 0; d < M; ++d) {
        int td = order[d], dr = td / W, dc = td % W;
        Q_old = Q; P_old = P;
        for (int x = 0; x < N; ++x) { double p = p_cell_grid(dr, dc, x/W, x%W); if (p > 0.0) Q[x] = Q_old[x] - (1.0 - p9(1.0 - p)) * P_old[d][x]; }
        double ptd = p_cell_grid(dr, dc, dr, dc);
        for (int x = 0; x < N; ++x) { if (x == td) P[d][x] = Q[td]; else P[d][x] = p9(1.0 - p_cell_grid(dr, dc, x/W, x%W) - ptd) * P_old[d][x]; }
        for (int e = 0; e < M; ++e) if (e != d) {
            int te = order[e], er = te / W, ec = te % W;
            double pte = p_cell_grid(dr, dc, er, ec);
            for (int x = 0; x < N; ++x) {
                if (x == te) P[e][x] = Q[te];
                else if (x == td) { if (pte > 0.0 || ptd > 0.0) P[e][x] = p9(1.0 - ptd - pte) * P_old[e][td]; }
                else {
                    double px = p_cell_grid(dr, dc, x/W, x%W), pS = px + pte;
                    if (pS > 0.0) {
                        double qx = Q_old[x], qte = Q_old[te], qtd = Q_old[td], qxe = P_old[e][x], qxd = P_old[d][x], qed = P_old[e][td];
                        double kap = (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15) ? (qxe*qxd*qed)/(qx*qte*qtd) : 0.0;
                        double lo = max({0.0, qxe+qxd-qx, qxe+qed-qte, qxd+qed-qtd}), hi = min({qxe, qxd, qed});
                        kap = max(lo, min(hi, kap));
                        P[e][x] = P_old[e][x] - (1.0 - p9(1.0 - pS)) * kap;
                    }
                }
            }
        }
    }
    double f = 0.0; for (double q : Q) f += (1.0 - q);
    return f / 9.0;
}

double eval_exact_g(int L, int W, const int* order, int M, int K) {
    int N = L * W, Nmask = 1 << M;
    vector<double> Q_T(Nmask, 1.0), Q_T_old(Nmask);
    vector<vector<double>> Q_C(N, vector<double>(Nmask, 1.0));
    vector<int> is_t(N, -1); for (int i = 0; i < M; ++i) is_t[order[i]] = i;
    for (int cyc = 0; cyc < K; ++cyc) for (int d = 0; d < M; ++d) {
        int td = order[d], dr = td / W, dc = td % W, dbit = 1 << d;
        vector<double> pt(M); for (int e = 0; e < M; ++e) pt[e] = p_cell_grid(dr, dc, order[e]/W, order[e]%W);
        Q_T_old = Q_T;
        for (int m = 1; m < Nmask; ++m) {
            double pS = 0.0; for (int e = 0; e < M; ++e) if (m & (1 << e)) pS += pt[e];
            if (pS > 0.0) Q_T[m] = Q_T_old[m] - (1.0 - p9(1.0 - pS)) * Q_T_old[m | dbit];
        }
        for (int x = 0; x < N; ++x) if (is_t[x] == -1) {
            double px = p_cell_grid(dr, dc, x/W, x%W);
            vector<double> old_row = Q_C[x];
            for (int m = 0; m < Nmask; ++m) {
                double pS = px; for (int e = 0; e < M; ++e) if (m & (1 << e)) pS += pt[e];
                if (pS > 0.0) Q_C[x][m] = old_row[m] - (1.0 - p9(1.0 - pS)) * old_row[m | dbit];
            }
        }
    }
    double f = 0.0;
    for (int x = 0; x < N; ++x) f += (is_t[x] != -1) ? (1.0 - Q_T[1 << is_t[x]]) : (1.0 - Q_C[x][0]);
    return f / 9.0;
}

vector<vector<int>> gen_can(int L, int W, int M) {
    int N = L * W, nsym = (L == W) ? 8 : 4;
    vector<vector<int>> smap(nsym, vector<int>(N));
    for (int r = 0; r < L; ++r) for (int c = 0; c < W; ++c) {
        int i = r * W + c;
        smap[0][i] = i; smap[1][i] = (L-1-r)*W+c; smap[2][i] = r*W+(W-1-c); smap[3][i] = (L-1-r)*W+(W-1-c);
        if (L == W) { smap[4][i]=c*W+r; smap[5][i]=(W-1-c)*W+r; smap[6][i]=c*W+(L-1-r); smap[7][i]=(W-1-c)*W+(L-1-r); }
    }
    vector<vector<int>> res; vector<int> comb(M), tmp(M);
    function<void(int,int)> gen = [&](int s, int d){
        if (d == M) {
            for (int si=1; si<nsym; ++si) { for(int i=0;i<M;++i) tmp[i]=smap[si][comb[i]]; sort(tmp.begin(),tmp.end()); if(tmp<comb) return; }
            res.push_back(comb); return;
        }
        for (int i = s; i <= N - (M - d); ++i) { comb[d] = i; gen(i + 1, d + 1); }
    };
    gen(0, 0); return res;
}

void cmp_grid(int L, int W, int M, int K) {
    auto sets = gen_can(L, W, M);
    double bl = -1, bk = -1, be = -1;
    vector<int> blp, bkp, bep;
    for (auto& S : sets) {
        vector<int> p = S;
        do {
            double vl = eval_light_g(L, W, p.data(), M, K);
            double vk = eval_kirkwood_g(L, W, p.data(), M, K);
            double ve = eval_exact_g(L, W, p.data(), M, K);
            if (vl > bl) { bl = vl; blp = p; }
            if (vk > bk) { bk = vk; bkp = p; }
            if (ve > be) { be = ve; bep = p; }
        } while (next_permutation(p.begin(), p.end()));
    }
    double bl_exact = eval_exact_g(L, W, blp.data(), M, K);
    double bk_exact = eval_exact_g(L, W, bkp.data(), M, K);
    cout << fixed << setprecision(6);
    cout << L << "x" << W << " M=" << M << " K=" << K << " (" << sets.size() << " sets):\n"
         << "  Light best:    Fl=" << bl << " (true Exact=" << bl_exact << ") order:"; for(int x:blp) cout<<"("<<x/W<<","<<x%W<<")"; cout << "\n"
         << "  Kirkwood best: Fk=" << bk << " (true Exact=" << bk_exact << ") order:"; for(int x:bkp) cout<<"("<<x/W<<","<<x%W<<")"; cout << "\n"
         << "  Exact best:    Fe=" << be << " order:"; for(int x:bep) cout<<"("<<x/W<<","<<x%W<<")"; cout << "\n";
}

int main() {
    cmp_grid(4, 3, 3, 1);
    cmp_grid(4, 3, 3, 4);
    cmp_grid(4, 4, 4, 4);
    return 0;
}
