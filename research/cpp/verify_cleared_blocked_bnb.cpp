// Harness 2: Regression Tests (Bugs A4, C1, C2), Exhaustive Componentwise Box-Enclosure
// Soundness Verification & End-to-End BnB vs Brute Force Benchmarks for Cleared Dispensers
// and Blocked Blocks (Pairs + Kirkwood).
//
// Usage: ./verify_cleared_blocked_bnb [--quick]
//   default : Part 1 regressions + all 44 Part 2 exhaustive configs + all 13 Part 3 benchmarks
//   --quick : Part 1 regressions + representative Part 2 & Part 3 configs (< 5s, make verify default)

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

using namespace std;

static inline double p9(double x) {
    double x3 = x * x * x;
    return x3 * x3 * x3;
}

enum class ObjMode { STAND, L2A_REAL, L2A_JAM };

// ============================================================================
// General Compacted L x W Blocked + Cleared Pairs + Kirkwood IBP Engine
// ============================================================================
struct BlockedClearedGridEngine {
    static constexpr int MAX_N = 25;
    static constexpr int MAX_M = 8;

    int L = 0, W = 0, N_raw = 0, Na = 0;
    vector<int> act_to_raw;
    vector<int> raw_to_act;
    vector<bool> is_blocked_raw;
    bool IS_EDGE[MAX_N]{};

    double P_CELL[MAX_N][MAX_N]{};
    double S_CELL[MAX_N][MAX_N]{};
    double M9_SELF[MAX_N][MAX_N]{};
    vector<int> WIN_CELLS[MAX_N];

    // Restricted symmetry subgroup G_B acting on ACTIVE cell indices 0..Na-1
    vector<vector<int>> sym_act;

    struct BoxState {
        double Q_lb[MAX_N], Q_ub[MAX_N];
        double P_lb[MAX_M][MAX_N], P_ub[MAX_M][MAX_N];
        double a_lb[MAX_M], a_ub[MAX_M];
        double comp_int_ub[MAX_M];
        double clr_harv_real_ub = 0.0;
        double clr_harv_gen_ub = 0.0;
    };

    struct PointState {
        double Q[MAX_N];
        double P[MAX_M][MAX_N];
        double a[MAX_M];
        double comp_int[MAX_M];
        double clr_harv_real = 0.0;
        double clr_harv_gen = 0.0;
    };

    BlockedClearedGridEngine(int l, int w, const vector<int>& blocked_raw)
        : L(l), W(w), N_raw(l * w), is_blocked_raw(l * w, false) {
        for (int b : blocked_raw) {
            assert(b >= 0 && b < N_raw);
            is_blocked_raw[b] = true;
        }
        raw_to_act.assign(N_raw, -1);
        for (int x = 0; x < N_raw; ++x) {
            if (!is_blocked_raw[x]) {
                raw_to_act[x] = Na;
                act_to_raw.push_back(x);
                int r = x / W, c = x % W;
                IS_EDGE[Na] = (r == 0 || r == L - 1 || c == 0 || c == W - 1);
                ++Na;
            }
        }
        assert(Na <= MAX_N);

        for (int d = 0; d < Na; ++d) {
            WIN_CELLS[d].clear();
            int dr = act_to_raw[d] / W, dc = act_to_raw[d] % W;
            for (int x = 0; x < Na; ++x) {
                int xr = act_to_raw[x] / W, xc = act_to_raw[x] % W;
                int r = abs(dr - xr), c = abs(dc - xc);
                double p = (r <= 2 && c <= 2) ? ((3 - r) * (3 - c)) / 81.0 : 0.0;
                P_CELL[d][x] = p;
                S_CELL[d][x] = (p > 0.0) ? (1.0 - p9(1.0 - p)) : 0.0;
                if (p > 0.0) WIN_CELLS[d].push_back(x);
            }
            double p_td = P_CELL[d][d];
            for (int x = 0; x < Na; ++x) {
                M9_SELF[d][x] = p9(1.0 - P_CELL[d][x] - p_td);
            }
        }

        // Build stabilizer subgroup G_B <= D4 (if L==W) or D2 (if L!=W)
        int nsym = (L == W) ? 8 : 4;
        for (int si = 0; si < nsym; ++si) {
            vector<int> mp_raw(N_raw);
            for (int r = 0; r < L; ++r) {
                for (int c = 0; c < W; ++c) {
                    int nr = r, nc = c;
                    switch (si) {
                        case 0: nr = r; nc = c; break;
                        case 1: nr = L - 1 - r; nc = c; break;
                        case 2: nr = r; nc = W - 1 - c; break;
                        case 3: nr = L - 1 - r; nc = W - 1 - c; break;
                        case 4: nr = c; nc = r; break;
                        case 5: nr = W - 1 - c; nc = r; break;
                        case 6: nr = c; nc = L - 1 - r; break;
                        case 7: nr = W - 1 - c; nc = L - 1 - r; break;
                    }
                    mp_raw[r * W + c] = nr * W + nc;
                }
            }
            bool preserves_b = true;
            for (int x = 0; x < N_raw; ++x) {
                if (is_blocked_raw[x] != is_blocked_raw[mp_raw[x]]) {
                    preserves_b = false;
                    break;
                }
            }
            if (preserves_b) {
                vector<int> mp_act(Na);
                for (int a = 0; a < Na; ++a) mp_act[a] = raw_to_act[mp_raw[act_to_raw[a]]];
                sym_act.push_back(mp_act);
            }
        }
    }

    string fmt_act(int a) const {
        int raw = act_to_raw[a];
        ostringstream oss;
        oss << "(" << (raw / W) << "," << (raw % W) << ")";
        return oss.str();
    }

    vector<vector<int>> gen_canonical_placements(int M) const {
        vector<vector<int>> res;
        vector<int> comb(M), tmp(M);
        function<void(int, int)> gen = [&](int s, int d) {
            if (d == M) {
                for (size_t si = 1; si < sym_act.size(); ++si) {
                    for (int i = 0; i < M; ++i) tmp[i] = sym_act[si][comb[i]];
                    sort(tmp.begin(), tmp.end());
                    if (tmp < comb) return;
                }
                res.push_back(comb);
                return;
            }
            for (int i = s; i <= Na - (M - d); ++i) {
                comb[d] = i;
                gen(i + 1, d + 1);
            }
        };
        gen(0, 0);
        return res;
    }

    // Canonical cleared masks under Stab_{G_B}(T), with 0 and (1<<M)-1 first
    vector<int> canonical_cleared_masks(const vector<int>& T) const {
        int M = (int)T.size();
        // Find permutations of T induced by symmetries in Stab_{G_B}(T)
        vector<vector<int>> stab_perms;
        for (const auto& mp : sym_act) {
            vector<int> p(M, -1);
            bool ok = true;
            for (int i = 0; i < M; ++i) {
                int img = mp[T[i]];
                auto it = find(T.begin(), T.end(), img);
                if (it == T.end()) { ok = false; break; }
                p[i] = (int)(it - T.begin());
            }
            if (ok) stab_perms.push_back(p);
        }

        vector<int> masks;
        int nmask = 1 << M;
        for (int cm = 0; cm < nmask; ++cm) {
            bool is_min = true;
            for (const auto& p : stab_perms) {
                int img_cm = 0;
                for (int i = 0; i < M; ++i) {
                    if (cm & (1 << i)) img_cm |= (1 << p[i]);
                }
                if (img_cm < cm) { is_min = false; break; }
            }
            if (is_min) masks.push_back(cm);
        }
        // Order: 0 first, (nmask-1) second (matches Stemlight)
        vector<int> ordered;
        ordered.push_back(0);
        if (nmask > 1) ordered.push_back(nmask - 1);
        for (int cm : masks) {
            if (cm != 0 && cm != nmask - 1) ordered.push_back(cm);
        }
        return ordered;
    }

    // Orbit representatives for first dispenser under Stab_{G_B}(T, clear_mask)
    vector<int> stabilizer_first_choices(const int* T, int M, int cm) const {
        vector<int> pos_in_T(Na, -1);
        for (int i = 0; i < M; ++i) pos_in_T[T[i]] = i;
        vector<vector<int>> stab_perms;
        for (const auto& mp : sym_act) {
            vector<int> p(M, -1);
            bool ok = true;
            for (int i = 0; i < M; ++i) {
                int j = pos_in_T[mp[T[i]]];
                if (j < 0) { ok = false; break; }
                bool ci = (cm & (1 << i)) != 0;
                bool cj = (cm & (1 << j)) != 0;
                if (ci != cj) { ok = false; break; }
                p[i] = j;
            }
            if (ok) stab_perms.push_back(p);
        }
        vector<int> choices;
        for (int i = 0; i < M; ++i) {
            int mn = i;
            for (const auto& p : stab_perms) mn = min(mn, p[i]);
            if (mn == i) choices.push_back(i);
        }
        return choices;
    }

    BoxState fresh_box(int M) const {
        BoxState st;
        st.clr_harv_real_ub = 0.0;
        st.clr_harv_gen_ub = 0.0;
        for (int d = 0; d < MAX_M; ++d) {
            st.a_lb[d] = st.a_ub[d] = 1.0;
            st.comp_int_ub[d] = 0.0;
        }
        for (int x = 0; x < Na; ++x) {
            st.Q_lb[x] = st.Q_ub[x] = 1.0;
            for (int d = 0; d < M; ++d) st.P_lb[d][x] = st.P_ub[d][x] = 1.0;
        }
        return st;
    }

    PointState fresh_point(int M) const {
        PointState pt;
        pt.clr_harv_real = 0.0;
        pt.clr_harv_gen = 0.0;
        for (int d = 0; d < MAX_M; ++d) {
            pt.a[d] = 1.0;
            pt.comp_int[d] = 0.0;
        }
        for (int x = 0; x < Na; ++x) {
            pt.Q[x] = 1.0;
            for (int d = 0; d < M; ++d) pt.P[d][x] = 1.0;
        }
        return pt;
    }

    // Exact point-state single firing step
    void point_step(const int* S, int M, int d, PointState& pt) const {
        int td = S[d];
        PointState old = pt;
        double p_td = P_CELL[td][td];
        for (int x : WIN_CELLS[td]) pt.Q[x] = old.Q[x] - S_CELL[td][x] * old.P[d][x];
        for (int x = 0; x < Na; ++x) {
            if (x == td) pt.P[d][x] = pt.Q[td];
            else pt.P[d][x] = M9_SELF[td][x] * old.P[d][x];
        }
        for (int e = 0; e < M; ++e) {
            if (e == d) continue;
            int te = S[e];
            double pte = P_CELL[td][te];
            for (int x = 0; x < Na; ++x) {
                if (x == te) {
                    pt.P[e][x] = pt.Q[te];
                } else if (x == td) {
                    pt.P[e][x] = p9(1.0 - p_td - pte) * old.P[e][td];
                } else {
                    double px = P_CELL[td][x], pS = px + pte;
                    if (pS > 0.0) {
                        double qx = old.Q[x], qte = old.Q[te], qtd = old.Q[td];
                        double qxe = old.P[e][x], qxd = old.P[d][x], qed = old.P[e][td];
                        double kap = (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15)
                                         ? (qxe * qxd * qed) / (qx * qte * qtd)
                                         : 0.0;
                        double lo = max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
                        double hi = min({qxe, qxd, qed});
                        kap = max(lo, min(hi, kap));
                        pt.P[e][x] = old.P[e][x] - (1.0 - p9(1.0 - pS)) * kap;
                    }
                }
            }
        }
    }

    // Exact point-state between-cycle clear (clear_mask is bitmask over dispenser indices 0..M-1)
    void point_clear(const int* S, int M, int clear_mask, PointState& pt, bool jam_mode = false) const {
        if (clear_mask == 0) return;
        if (!jam_mode) {
            for (int k = 0; k < M; ++k) {
                if (clear_mask & (1 << k)) {
                    int tk = S[k];
                    double fol = 1.0 - pt.Q[tk];
                    pt.clr_harv_gen += fol / 9.0;
                    if (IS_EDGE[tk]) pt.clr_harv_real += 0.4 * fol / 9.0;
                }
            }
            for (int k = 0; k < M; ++k) {
                if (clear_mask & (1 << k)) pt.Q[S[k]] = 1.0;
            }
            for (int k = 0; k < M; ++k) {
                if (clear_mask & (1 << k)) {
                    for (int x = 0; x < Na; ++x) pt.P[k][x] = pt.Q[x];
                }
            }
            for (int k = 0; k < M; ++k) {
                int tk = S[k];
                for (int j = 0; j < M; ++j) {
                    if (clear_mask & (1 << j)) pt.P[k][S[j]] = pt.Q[tk];
                }
            }
            return;
        }

        // Permanent stem jamming on exterior cleared targets (lam = 0.4/9),
        // pure production on interior cleared targets (lam = 0, 100% composted).
        PointState old = pt;
        int clr_at[MAX_N];
        for (int x = 0; x < Na; ++x) clr_at[x] = -1;
        double lam[MAX_M];
        for (int k = 0; k < M; ++k) {
            bool is_c = (clear_mask & (1 << k)) != 0;
            lam[k] = (is_c && IS_EDGE[S[k]]) ? (0.4 / 9.0) : 0.0;
            if (is_c) {
                int tk = S[k];
                clr_at[tk] = k;
                double fresh_occ = old.a[k] - old.Q[tk];
                pt.clr_harv_gen += fresh_occ / 9.0;
                pt.clr_harv_real += lam[k] * fresh_occ;
                if (lam[k] == 0.0) pt.comp_int[k] += fresh_occ; // theta=1: 100% composted
                pt.a[k] = (1.0 - lam[k]) * old.a[k] + lam[k] * old.Q[tk];
                pt.Q[tk] = pt.a[k];
            }
        }
        for (int e = 0; e < M; ++e) {
            int te = S[e];
            bool ce = (clear_mask & (1 << e)) != 0;
            double le = ce ? lam[e] : 1.0;
            for (int x = 0; x < Na; ++x) {
                if (x == te) {
                    pt.P[e][x] = pt.Q[te];
                } else if (clr_at[x] >= 0) {
                    int d = clr_at[x];
                    double ld = lam[d];
                    double p_ex = old.P[e][x];
                    if (ce) {
                        pt.P[e][x] = (1.0 - ld) * (1.0 - le) * max(p_ex, old.a[d] * old.a[e])
                                   + (1.0 - ld) * le * max(p_ex, old.a[d] * old.Q[te])
                                   + ld * (1.0 - le) * max(p_ex, old.a[e] * old.Q[x])
                                   + ld * le * p_ex;
                    } else {
                        pt.P[e][x] = (1.0 - ld) * max(p_ex, old.a[d] * old.Q[te]) + ld * p_ex;
                    }
                } else if (ce) {
                    double p_ex = old.P[e][x];
                    pt.P[e][x] = (1.0 - le) * max(p_ex, old.a[e] * old.Q[x]) + le * p_ex;
                }
            }
        }
    }

    double eval_point_obj(const PointState& pt, const int* S, int M, int clear_mask, ObjMode obj) const {
        if (obj == ObjMode::STAND) {
            double f = 0.0;
            for (int x = 0; x < Na; ++x) f += (1.0 - pt.Q[x]);
            return f / 9.0;
        } else if (obj == ObjMode::L2A_REAL) {
            bool is_clr[MAX_N]{};
            for (int k = 0; k < M; ++k) if (clear_mask & (1 << k)) is_clr[S[k]] = true;
            double f = 0.0;
            for (int x = 0; x < Na; ++x) {
                double w = is_clr[x] ? (IS_EDGE[x] ? 0.4 : 0.0) : 1.0;
                f += w * (1.0 - pt.Q[x]);
            }
            return pt.clr_harv_real + f / 9.0;
        } else {
            // L2A_JAM: exact telescoped formula (cross-checked against accumulator!)
            int clr_at[MAX_N];
            for (int x = 0; x < Na; ++x) clr_at[x] = -1;
            for (int k = 0; k < M; ++k) if (clear_mask & (1 << k)) clr_at[S[k]] = k;
            double f_tele = 0.0;
            double f_acc = pt.clr_harv_real;
            for (int x = 0; x < Na; ++x) {
                if (clr_at[x] >= 0) {
                    int k = clr_at[x];
                    double lf = IS_EDGE[x] ? (0.4 / 9.0) : 0.0;
                    f_tele += (1.0 - lf) * (1.0 - pt.a[k]) + lf * (1.0 - pt.Q[x]);
                    f_acc += lf * (pt.a[k] - pt.Q[x]);
                } else {
                    f_tele += (1.0 - pt.Q[x]) / 9.0;
                    f_acc += (1.0 - pt.Q[x]) / 9.0;
                }
            }
            assert(fabs(f_tele - f_acc) < 1e-13);
            return f_tele;
        }
    }

    // Exact compostable foliage C_comp^(theta=1) under L2A_JAM (theta=1: ungrown cleared fungi composted)
    double eval_point_comp_jam(const PointState& pt, const int* S, int M, int clear_mask) const {
        int clr_at[MAX_N];
        for (int x = 0; x < Na; ++x) clr_at[x] = -1;
        for (int k = 0; k < M; ++k) if (clear_mask & (1 << k)) clr_at[S[k]] = k;
        double comp = 0.0;
        for (int x = 0; x < Na; ++x) {
            if (clr_at[x] >= 0) {
                int k = clr_at[x];
                if (IS_EDGE[x]) {
                    double l = 0.4 / 9.0;
                    double phi = 1.0 - l;
                    comp += (phi / l) * (1.0 - pt.a[k]) + phi * (pt.a[k] - pt.Q[x]);
                } else {
                    comp += pt.comp_int[k] + (1.0 - pt.Q[x]);
                }
            } else {
                comp += (8.0 / 9.0) * (1.0 - pt.Q[x]);
            }
        }
        return comp;
    }

    double eval_kirkwood(const int* S, int M, int K, int clear_mask, ObjMode obj,
                         vector<PointState>* pre_clear_hist = nullptr,
                         vector<PointState>* post_clear_hist = nullptr) const {
        bool jam_mode = (obj == ObjMode::L2A_JAM);
        PointState pt = fresh_point(M);
        if (pre_clear_hist) pre_clear_hist->clear();
        if (post_clear_hist) post_clear_hist->clear();
        for (int c = 0; c < K; ++c) {
            for (int d = 0; d < M; ++d) point_step(S, M, d, pt);
            if (pre_clear_hist) pre_clear_hist->push_back(pt);
            if (c < K - 1 && clear_mask != 0) point_clear(S, M, clear_mask, pt, jam_mode);
            if (post_clear_hist) post_clear_hist->push_back(pt);
        }
        return eval_point_obj(pt, S, M, clear_mask, obj);
    }

    // Tightened probability-manifold union_clear (Paper 02 Theorem 8.1) + Level 2a harvest & stem-jamming UB.
    // Under union_clear=true, free_mask selects which dispensers are free to be cleared or uncleared
    // (default -1 => all M dispensers free; pinned cleared dispensers sit in clear_mask & ~free_mask,
    //  pinned uncleared sit in ~clear_mask & ~free_mask).
    void apply_cycle_clear_box(BoxState& st, const int* S, int M,
                               int clear_mask, bool union_clear,
                               bool jam_mode = false, int free_mask = -1) const {
        if (!jam_mode) {
            if (union_clear) {
                for (int k = 0; k < M; ++k) {
                    int tk = S[k];
                    double fol_ub = 1.0 - st.Q_lb[tk];
                    st.clr_harv_gen_ub += fol_ub / 9.0;
                    if (IS_EDGE[tk]) st.clr_harv_real_ub += 0.4 * fol_ub / 9.0;
                }
                for (int k = 0; k < M; ++k) st.Q_ub[S[k]] = 1.0;
                for (int k = 0; k < M; ++k) {
                    for (int x = 0; x < Na; ++x) {
                        st.P_ub[k][x] = st.Q_ub[x];
                    }
                }
            } else if (clear_mask != 0) {
                for (int k = 0; k < M; ++k) {
                    if (clear_mask & (1 << k)) {
                        int tk = S[k];
                        double fol_ub = 1.0 - st.Q_lb[tk];
                        st.clr_harv_gen_ub += fol_ub / 9.0;
                        if (IS_EDGE[tk]) st.clr_harv_real_ub += 0.4 * fol_ub / 9.0;
                    }
                }
                for (int k = 0; k < M; ++k) {
                    if (clear_mask & (1 << k)) {
                        int tk = S[k];
                        st.Q_lb[tk] = 1.0;
                        st.Q_ub[tk] = 1.0;
                    }
                }
                for (int k = 0; k < M; ++k) {
                    if (clear_mask & (1 << k)) {
                        for (int x = 0; x < Na; ++x) {
                            st.P_lb[k][x] = st.Q_lb[x];
                            st.P_ub[k][x] = st.Q_ub[x];
                        }
                    }
                }
                for (int k = 0; k < M; ++k) {
                    int tk = S[k];
                    for (int j = 0; j < M; ++j) {
                        if (clear_mask & (1 << j)) {
                            int tj = S[j];
                            st.P_lb[k][tj] = st.Q_lb[tk];
                            st.P_ub[k][tj] = st.Q_ub[tk];
                        }
                    }
                }
            }
            return;
        }

        // Permanent stem-jamming mode (fixed mask, full union_clear, or partial pinned union_clear)
        int fmask = union_clear ? (free_mask < 0 ? ((1 << M) - 1) : (free_mask & ((1 << M) - 1))) : 0;
        int fixed_cm = clear_mask & ~fmask;

        // Step A: Apply exact monotone fixed-mask clear on fixed_cm
        if (fixed_cm != 0) {
            BoxState old = st;
            int clr_at[MAX_N];
            for (int x = 0; x < Na; ++x) clr_at[x] = -1;
            double lam[MAX_M];
            for (int k = 0; k < M; ++k) {
                bool is_c = (fixed_cm & (1 << k)) != 0;
                lam[k] = (is_c && IS_EDGE[S[k]]) ? (0.4 / 9.0) : 0.0;
                if (is_c) {
                    int tk = S[k];
                    clr_at[tk] = k;
                    if (lam[k] == 0.0) st.comp_int_ub[k] += (1.0 - old.Q_lb[tk]);
                    st.a_lb[k] = (1.0 - lam[k]) * old.a_lb[k] + lam[k] * old.Q_lb[tk];
                    st.a_ub[k] = (1.0 - lam[k]) * old.a_ub[k] + lam[k] * old.Q_ub[tk];
                    st.Q_lb[tk] = st.a_lb[k];
                    st.Q_ub[tk] = st.a_ub[k];
                }
            }
            for (int e = 0; e < M; ++e) {
                int te = S[e];
                bool ce = (fixed_cm & (1 << e)) != 0;
                double le = ce ? lam[e] : 1.0;
                for (int x = 0; x < Na; ++x) {
                    if (x == te) {
                        st.P_lb[e][x] = st.Q_lb[te];
                        st.P_ub[e][x] = st.Q_ub[te];
                    } else if (clr_at[x] >= 0) {
                        int d = clr_at[x];
                        double ld = lam[d];
                        double pl = old.P_lb[e][x], pu = old.P_ub[e][x];
                        if (ce) {
                            st.P_lb[e][x] = (1.0 - ld) * (1.0 - le) * max(pl, old.a_lb[d] * old.a_lb[e])
                                          + (1.0 - ld) * le * max(pl, old.a_lb[d] * old.Q_lb[te])
                                          + ld * (1.0 - le) * max(pl, old.a_lb[e] * old.Q_lb[x])
                                          + ld * le * pl;
                            st.P_ub[e][x] = (1.0 - ld) * (1.0 - le) * max(pu, old.a_ub[d] * old.a_ub[e])
                                          + (1.0 - ld) * le * max(pu, old.a_ub[d] * old.Q_ub[te])
                                          + ld * (1.0 - le) * max(pu, old.a_ub[e] * old.Q_ub[x])
                                          + ld * le * pu;
                        } else {
                            st.P_lb[e][x] = (1.0 - ld) * max(pl, old.a_lb[d] * old.Q_lb[te]) + ld * pl;
                            st.P_ub[e][x] = (1.0 - ld) * max(pu, old.a_ub[d] * old.Q_ub[te]) + ld * pu;
                        }
                    } else if (ce) {
                        double pl = old.P_lb[e][x], pu = old.P_ub[e][x];
                        st.P_lb[e][x] = (1.0 - le) * max(pl, old.a_lb[e] * old.Q_lb[x]) + le * pl;
                        st.P_ub[e][x] = (1.0 - le) * max(pu, old.a_ub[e] * old.Q_ub[x]) + le * pu;
                    }
                }
            }
        }

        // Step B: If union_clear, enclose all 2^{|fmask|} free-mask choices (leaving P_lb, Q_lb un-clamped!)
        if (fmask != 0) {
            bool is_free_cell[MAX_N]{};
            for (int k = 0; k < M; ++k) {
                if (fmask & (1 << k)) {
                    int tk = S[k];
                    is_free_cell[tk] = true;
                    double lk = IS_EDGE[tk] ? (0.4 / 9.0) : 0.0;
                    if (lk > 0.0) {
                        st.a_lb[k] = (1.0 - lk) * st.a_lb[k] + lk * st.Q_lb[tk];
                        st.a_ub[k] = 1.0;
                        st.Q_ub[tk] = 1.0 - lk * (1.0 - st.Q_ub[tk]);
                    } else {
                        st.comp_int_ub[k] += (1.0 - st.Q_lb[tk]);
                        st.a_lb[k] = 1.0;
                        st.a_ub[k] = 1.0;
                        st.Q_ub[tk] = 1.0;
                    }
                }
            }
            for (int k = 0; k < M; ++k) {
                bool kf = (fmask & (1 << k)) != 0;
                int tk = S[k];
                for (int x = 0; x < Na; ++x) {
                    if (kf || is_free_cell[x]) {
                        st.P_ub[k][x] = min(st.Q_ub[x], st.Q_ub[tk]);
                    }
                }
            }
        }
    }

    static inline double eval_g_zero(double alpha, double qxe, double qxd, double qed,
                                     double qx, double qte, double qtd) {
        double lo = max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
        return qxe - alpha * lo;
    }

    static inline double eval_g_ratio(double alpha, double qxe, double qxd, double qed,
                                      double qx, double qte, double qtd) {
        double kap = (qxe * qxd * qed) / (qx * qte * qtd);
        double lo = max({0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd});
        double hi = min({qxe, qxd, qed});
        return qxe - alpha * max(lo, min(hi, kap));
    }

    static inline double eval_g(double alpha, double qxe, double qxd, double qed,
                                double qx, double qte, double qtd) {
        if (qx > 1e-15 && qte > 1e-15 && qtd > 1e-15) {
            return eval_g_ratio(alpha, qxe, qxd, qed, qx, qte, qtd);
        }
        return eval_g_zero(alpha, qxe, qxd, qed, qx, qte, qtd);
    }

    // Endpoint-only exact 6-D box bounds (Paper 02 Prop. A.2: g'(qxe) in [1-alpha, 1] >= 0 everywhere)
    static inline pair<double, double> pe_step_bounds(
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
                                           max(qx_l, 1e-15),
                                           max(qte_l, 1e-15),
                                           max(qtd_l, 1e-15));
                hi_b = max(hi_b, hi_r);
                lo_b = min(lo_b, lo_r);
            }
        }
        lo_b = max(0.0, lo_b);
        hi_b = min(qxe_u, hi_b);
        return {min(lo_b, hi_b), hi_b};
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
                double c_ub = (old.Q_lb[x] > 1e-15) ? min(1.0, old.P_ub[d][x] / old.Q_lb[x]) : 1.0;
                double c_lb = (old.Q_ub[x] > 1e-15) ? min(1.0, old.P_lb[d][x] / old.Q_ub[x]) : 0.0;
                st.Q_lb[x] = max({(1.0 - s) * old.Q_lb[x], old.Q_lb[x] - s * old.P_ub[d][x],
                                  old.Q_lb[x] * (1.0 - s * c_ub)});
                st.Q_ub[x] = max(st.Q_lb[x],
                                 min(old.Q_ub[x] - s * old.P_lb[d][x],
                                     old.Q_ub[x] * (1.0 - s * c_lb)));
            }
        }
        for (int x = 0; x < Na; ++x) {
            if (x == td) {
                st.P_lb[d][x] = st.Q_lb[td];
                st.P_ub[d][x] = st.Q_ub[td];
            } else {
                double m = M9_SELF[td][x];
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
            double m_td_te = p9(1.0 - p_td - pte);
            st.P_lb[e][td] = m_td_te * old.P_lb[e][td];
            st.P_ub[e][td] = min({m_td_te * old.P_ub[e][td], st.Q_ub[td], st.Q_ub[te]});
            st.P_lb[e][td] = min(st.P_lb[e][td], st.P_ub[e][td]);
            if (pte > 0.0) {
                for (int x = 0; x < Na; ++x) {
                    if (x == te || x == td) continue;
                    auto [lb, ub] = pe_step_bounds(1.0 - p9(1.0 - P_CELL[td][x] - pte),
                                                   old.P_lb[e][x], old.P_ub[e][x],
                                                   old.P_lb[d][x], old.P_ub[d][x],
                                                   old.P_lb[e][td], old.P_ub[e][td],
                                                   old.Q_lb[x], old.Q_ub[x],
                                                   old.Q_lb[te], old.Q_ub[te],
                                                   old.Q_lb[td], old.Q_ub[td]);
                    st.P_lb[e][x] = lb;
                    st.P_ub[e][x] = min({ub, st.Q_ub[x], st.Q_ub[te]});
                    st.P_lb[e][x] = min(st.P_lb[e][x], st.P_ub[e][x]);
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
                    st.P_ub[e][x] = min({ub, st.Q_ub[x], st.Q_ub[te]});
                    st.P_lb[e][x] = min(st.P_lb[e][x], st.P_ub[e][x]);
                }
            }
        }
    }

    void swap_box_rows(BoxState& st, int i, int j) const {
        if (i == j) return;
        swap(st.a_lb[i], st.a_lb[j]);
        swap(st.a_ub[i], st.a_ub[j]);
        swap(st.comp_int_ub[i], st.comp_int_ub[j]);
        for (int x = 0; x < Na; ++x) {
            swap(st.P_lb[i][x], st.P_lb[j][x]);
            swap(st.P_ub[i][x], st.P_ub[j][x]);
        }
    }

    void join_box(BoxState& dst, const BoxState& src, int M) const {
        for (int x = 0; x < Na; ++x) {
            dst.Q_lb[x] = min(dst.Q_lb[x], src.Q_lb[x]);
            dst.Q_ub[x] = max(dst.Q_ub[x], src.Q_ub[x]);
        }
        for (int e = 0; e < M; ++e) {
            dst.a_lb[e] = min(dst.a_lb[e], src.a_lb[e]);
            dst.a_ub[e] = max(dst.a_ub[e], src.a_ub[e]);
            dst.comp_int_ub[e] = max(dst.comp_int_ub[e], src.comp_int_ub[e]);
            for (int x = 0; x < Na; ++x) {
                dst.P_lb[e][x] = min(dst.P_lb[e][x], src.P_lb[e][x]);
                dst.P_ub[e][x] = max(dst.P_ub[e][x], src.P_ub[e][x]);
            }
        }
        dst.clr_harv_real_ub = max(dst.clr_harv_real_ub, src.clr_harv_real_ub);
        dst.clr_harv_gen_ub = max(dst.clr_harv_gen_ub, src.clr_harv_gen_ub);
    }

    double eval_box_obj(const BoxState& st, const int* S, int M,
                        int clear_mask, bool union_clear, ObjMode obj, int free_mask = -1) const {
        if (obj == ObjMode::STAND) {
            double f = 0.0;
            for (int x = 0; x < Na; ++x) f += (1.0 - st.Q_lb[x]);
            return f / 9.0;
        } else if (obj == ObjMode::L2A_REAL) {
            if (union_clear) {
                double f = 0.0;
                for (int x = 0; x < Na; ++x) f += (1.0 - st.Q_lb[x]);
                return st.clr_harv_real_ub + f / 9.0;
            } else {
                bool is_clr[MAX_N]{};
                for (int k = 0; k < M; ++k) if (clear_mask & (1 << k)) is_clr[S[k]] = true;
                double f = 0.0;
                for (int x = 0; x < Na; ++x) {
                    double w = is_clr[x] ? (IS_EDGE[x] ? 0.4 : 0.0) : 1.0;
                    f += w * (1.0 - st.Q_lb[x]);
                }
                return st.clr_harv_real_ub + f / 9.0;
            }
        } else {
            // L2A_JAM: exact telescoped upper bound (no accumulator wrapping!)
            int fmask = union_clear ? (free_mask < 0 ? ((1 << M) - 1) : (free_mask & ((1 << M) - 1))) : 0;
            int fixed_cm = clear_mask & ~fmask;
            int disp_at[MAX_N];
            for (int x = 0; x < Na; ++x) disp_at[x] = -1;
            for (int k = 0; k < M; ++k) disp_at[S[k]] = k;
            double f = 0.0;
            for (int x = 0; x < Na; ++x) {
                int k = disp_at[x];
                if (k >= 0 && (fmask & (1 << k))) {
                    double lf = IS_EDGE[x] ? (0.4 / 9.0) : 0.0;
                    double u_unclr = (1.0 - st.Q_lb[x]) / 9.0;
                    double u_clr = (1.0 - lf) * (1.0 - st.a_lb[k]) + lf * (1.0 - st.Q_lb[x]);
                    f += max(u_unclr, u_clr);
                } else if (k >= 0 && (fixed_cm & (1 << k))) {
                    double lf = IS_EDGE[x] ? (0.4 / 9.0) : 0.0;
                    f += (1.0 - lf) * (1.0 - st.a_lb[k]) + lf * (1.0 - st.Q_lb[x]);
                } else {
                    f += (1.0 - st.Q_lb[x]) / 9.0;
                }
            }
            return f;
        }
    }

    // Telescoped + interior-accumulated compostable foliage upper bound C_comp^(theta=1) under L2A_JAM
    double eval_box_comp_jam_ub(const BoxState& st, const int* S, int M,
                                int clear_mask, bool union_clear, int free_mask = -1) const {
        int fmask = union_clear ? (free_mask < 0 ? ((1 << M) - 1) : (free_mask & ((1 << M) - 1))) : 0;
        int fixed_cm = clear_mask & ~fmask;
        int disp_at[MAX_N];
        for (int x = 0; x < Na; ++x) disp_at[x] = -1;
        for (int k = 0; k < M; ++k) disp_at[S[k]] = k;
        double comp = 0.0;
        for (int x = 0; x < Na; ++x) {
            int k = disp_at[x];
            if (k >= 0 && (fmask & (1 << k))) {
                double c_unclr = (8.0 / 9.0) * (1.0 - st.Q_lb[x]);
                double c_clr;
                if (IS_EDGE[x]) {
                    double l = 0.4 / 9.0;
                    double phi = 1.0 - l;
                    c_clr = (phi / l) * (1.0 - st.a_lb[k]) + phi * (st.a_lb[k] - st.Q_lb[x]);
                } else {
                    c_clr = st.comp_int_ub[k] + (1.0 - st.Q_lb[x]);
                }
                comp += max(c_unclr, c_clr);
            } else if (k >= 0 && (fixed_cm & (1 << k))) {
                if (IS_EDGE[x]) {
                    double l = 0.4 / 9.0;
                    double phi = 1.0 - l;
                    comp += (phi / l) * (1.0 - st.a_lb[k]) + phi * (st.a_lb[k] - st.Q_lb[x]);
                } else {
                    comp += st.comp_int_ub[k] + (1.0 - st.Q_lb[x]);
                }
            } else {
                comp += (8.0 / 9.0) * (1.0 - st.Q_lb[x]);
            }
        }
        return comp;
    }

    void fast_1box_tail_tight(BoxState& st, const int* S, int M, int prefix_eff, int K,
                              int clear_mask, bool union_clear,
                              vector<BoxState>* pre_clear_hist = nullptr,
                              vector<BoxState>* post_clear_hist = nullptr,
                              bool jam_mode = false, int free_mask = -1) const {
        if (pre_clear_hist) pre_clear_hist->clear();
        if (post_clear_hist) post_clear_hist->clear();
        for (int c = 0; c < K; ++c) {
            if (c > 0) {
                for (int d = 0; d < prefix_eff; ++d) exact_step_box(S, M, d, st);
            }
            if (prefix_eff < M) {
                BoxState B = st;
                double P_end_all_lb[MAX_M][MAX_N];
                for (int e = 0; e < M; ++e) {
                    int te = S[e];
                    for (int x = 0; x < Na; ++x) {
                        double p = B.P_lb[e][x];
                        for (int d = prefix_eff; d < M; ++d) {
                            p *= p9(1.0 - P_CELL[S[d]][x] - P_CELL[S[d]][te]);
                        }
                        P_end_all_lb[e][x] = p;
                    }
                }
                for (int x = 0; x < Na; ++x) {
                    int self_d = -1;
                    for (int d = prefix_eff; d < M; ++d) {
                        if (S[d] == x) { self_d = d; break; }
                    }
                    // Safe prefix/suffix product (avoids 0/0 if any s == 1)
                    int R = M - prefix_eff;
                    double pref[MAX_M], suff[MAX_M];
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
                        double c_ub = (q_excl_d > 1e-15) ? min(1.0, B.P_ub[d][x] / q_excl_d) : 1.0;
                        q_mul *= (1.0 - s * c_ub);
                        q_sub -= s * B.P_ub[d][x];
                    }
                    st.Q_lb[x] = max(q_mul, q_sub);
                    double qu = B.Q_ub[x];
                    if (self_d != -1) qu *= (1.0 - S_CELL[S[self_d]][x]);
                    for (int d = prefix_eff; d < M; ++d) {
                        if (d == self_d) continue;
                        double s = S_CELL[S[d]][x];
                        if (s == 0.0) continue;
                        qu -= s * P_end_all_lb[d][x];
                    }
                    st.Q_ub[x] = max(st.Q_lb[x], qu);
                }
                for (int e = 0; e < M; ++e) {
                    int te = S[e];
                    for (int x = 0; x < Na; ++x) {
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
                                        double R_safe = min(R, 1.0 / max(alpha, 1e-15));
                                        if (R_safe * B.P_ub[e][x] <= min(P_end_all_lb[d][x], P_end_all_lb[e][td])) {
                                            pu *= max(1.0 - alpha, 1.0 - alpha * R_safe);
                                        }
                                    }
                                }
                            }
                        }
                        if (e >= prefix_eff) pu *= M9_SELF[te][x];
                        st.P_lb[e][x] = pl;
                        st.P_ub[e][x] = min({pu, st.Q_ub[x], st.Q_ub[te]});
                        st.P_lb[e][x] = min(st.P_lb[e][x], st.P_ub[e][x]);
                    }
                }
            }
            if (pre_clear_hist) pre_clear_hist->push_back(st);
            if (c < K - 1 && (clear_mask != 0 || union_clear)) {
                apply_cycle_clear_box(st, S, M, clear_mask, union_clear, jam_mode, free_mask);
            }
            if (post_clear_hist) post_clear_hist->push_back(st);
        }
    }

    BoxState run_subset_dp_box(const BoxState& pref_st, const int* S, int M, int h, int K,
                               int clear_mask, bool union_clear,
                               int req_u1 = -1, int req_v1 = -1, int req_u2 = -1, int req_v2 = -1,
                               vector<BoxState>* pre_clear_hist = nullptr,
                               vector<BoxState>* post_clear_hist = nullptr,
                               bool jam_mode = false, int free_mask = -1) const {
        int R = M - h;
        BoxState st = pref_st;
        int Nmask = 1 << R;
        vector<BoxState> dp(Nmask);
        vector<bool> vis(Nmask, false);
        int bu1 = (req_u1 >= h) ? (1 << (req_u1 - h)) : -1;
        int bv1 = (req_v1 >= h) ? (1 << (req_v1 - h)) : -1;
        int bu2 = (req_u2 >= h) ? (1 << (req_u2 - h)) : -1;
        int bv2 = (req_v2 >= h) ? (1 << (req_v2 - h)) : -1;
        if (pre_clear_hist) pre_clear_hist->clear();
        if (post_clear_hist) post_clear_hist->clear();

        for (int c = 0; c < K; ++c) {
            if (c > 0) {
                for (int d = 0; d < h; ++d) exact_step_box(S, M, d, st);
            }
            if (R > 0) {
                fill(vis.begin(), vis.end(), false);
                dp[0] = st;
                vis[0] = true;
                for (int mask = 0; mask < Nmask - 1; ++mask) {
                    if (!vis[mask]) continue;
                    for (int j = 0; j < R; ++j) {
                        int nj_bit = 1 << j;
                        if (mask & nj_bit) continue;
                        if (bu1 > 0 && bv1 > 0 && nj_bit == bv1 && !(mask & bu1)) continue;
                        if (bu2 > 0 && bv2 > 0 && nj_bit == bv2 && !(mask & bu2)) continue;
                        BoxState nxt = dp[mask];
                        exact_step_box(S, M, h + j, nxt);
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
            if (pre_clear_hist) pre_clear_hist->push_back(st);
            if (c < K - 1 && (clear_mask != 0 || union_clear)) {
                apply_cycle_clear_box(st, S, M, clear_mask, union_clear, jam_mode, free_mask);
            }
            if (post_clear_hist) post_clear_hist->push_back(st);
        }
        return st;
    }

    double run_1box_ub(const BoxState& pref_st, const int* S, int M, int h, int K,
                       int clear_mask, bool union_clear, ObjMode obj, int free_mask = -1) const {
        bool jm = (obj == ObjMode::L2A_JAM);
        if (M - h <= 1) {
            BoxState st = run_subset_dp_box(pref_st, S, M, h, K, clear_mask, union_clear,
                                            -1, -1, -1, -1, nullptr, nullptr, jm, free_mask);
            return eval_box_obj(st, S, M, clear_mask, union_clear, obj, free_mask);
        }
        BoxState s1 = pref_st;
        fast_1box_tail_tight(s1, S, M, h, K, clear_mask, union_clear, nullptr, nullptr, jm, free_mask);
        return eval_box_obj(s1, S, M, clear_mask, union_clear, obj, free_mask);
    }

    double run_subset_dp_ub(const BoxState& pref_st, const int* S, int M, int h, int K,
                            int clear_mask, bool union_clear, ObjMode obj,
                            int req_u1 = -1, int req_v1 = -1, int req_u2 = -1, int req_v2 = -1,
                            int free_mask = -1) const {
        bool jm = (obj == ObjMode::L2A_JAM);
        BoxState st = run_subset_dp_box(pref_st, S, M, h, K, clear_mask, union_clear,
                                        req_u1, req_v1, req_u2, req_v2, nullptr, nullptr, jm, free_mask);
        return eval_box_obj(st, S, M, clear_mask, union_clear, obj, free_mask);
    }

    double kirkwood_ub_fast(const BoxState& pref_st, const int* S, int M, int h, int K,
                            int clear_mask, bool union_clear, ObjMode obj,
                            double best_so_far, bool allow_split, int free_mask = -1) const {
        int R = M - h;
        if (R >= 2) {
            double f1 = run_1box_ub(pref_st, S, M, h, K, clear_mask, union_clear, obj, free_mask);
            if (f1 < best_so_far - 1e-12 || R > 6) return f1;
        }
        double ub = run_subset_dp_ub(pref_st, S, M, h, K, clear_mask, union_clear, obj, -1, -1, -1, -1, free_mask);
        if (!allow_split || ub < best_so_far - 1e-12 || R <= 2) return ub;
        struct PairE { int u, v; double s; };
        vector<PairE> pe;
        for (int u = h; u < M; ++u) {
            for (int v = u + 1; v < M; ++v) {
                double s = max(S_CELL[S[u]][S[v]], S_CELL[S[v]][S[u]]);
                if (s > 0.0) pe.push_back({u, v, s});
            }
        }
        if (pe.empty()) return ub;
        sort(pe.begin(), pe.end(), [](const PairE& a, const PairE& b) { return a.s > b.s; });
        double u1 = run_subset_dp_ub(pref_st, S, M, h, K, clear_mask, union_clear, obj, pe[0].u, pe[0].v, -1, -1, free_mask);
        if (u1 >= best_so_far - 1e-12) return ub;
        double u2 = run_subset_dp_ub(pref_st, S, M, h, K, clear_mask, union_clear, obj, pe[0].v, pe[0].u, -1, -1, free_mask);
        double b1 = max(u1, u2);
        if (b1 < best_so_far - 1e-12 || pe.size() < 2 || R < 4 || h > 0) return b1;
        double b2 = 0.0;
        for (int s1 = 0; s1 < 2; ++s1) {
            int a1 = s1 ? pe[0].v : pe[0].u, b1p = s1 ? pe[0].u : pe[0].v;
            for (int s2 = 0; s2 < 2; ++s2) {
                int a2 = s2 ? pe[1].v : pe[1].u, b2p = s2 ? pe[1].u : pe[1].v;
                if (a1 == b2p && b1p == a2) continue;
                double v2 = run_subset_dp_ub(pref_st, S, M, h, K, clear_mask, union_clear, obj, a1, b1p, a2, b2p, free_mask);
                if (v2 >= best_so_far - 1e-12) return b1;
                b2 = max(b2, v2);
            }
        }
        return b2;
    }
};

// ============================================================================
// Componentwise Enclosure Checker
// ============================================================================
struct ViolReport {
    bool found = false;
    string stage;
    string grid_name;
    int M = 0, K = 0, h = 0, cyc = 0;
    bool post_clear = false;
    bool is_union = false;
    int clear_mask = 0;
    vector<int> perm;
    string comp;
    double lb = 0.0, true_v = 0.0, ub = 0.0, mag = 0.0;
};

static bool check_enclosure(const BlockedClearedGridEngine& eng,
                            const BlockedClearedGridEngine::BoxState& box,
                            const BlockedClearedGridEngine::PointState& pt,
                            const int* perm_inv_map, // box disp idx -> perm disp idx (for P alignment!)
                            int M, double tol,
                            string& comp_out, double& lb_out, double& tv_out, double& ub_out, double& mag_out) {
    // Note: S_box[b] == S_perm[perm_inv_map[b]]
    for (int x = 0; x < eng.Na; ++x) {
        if (pt.Q[x] < box.Q_lb[x] - tol) {
            comp_out = "Q_lb[" + eng.fmt_act(x) + "]";
            lb_out = box.Q_lb[x]; tv_out = pt.Q[x]; ub_out = box.Q_ub[x];
            mag_out = box.Q_lb[x] - pt.Q[x];
            return false;
        }
        if (pt.Q[x] > box.Q_ub[x] + tol) {
            comp_out = "Q_ub[" + eng.fmt_act(x) + "]";
            lb_out = box.Q_lb[x]; tv_out = pt.Q[x]; ub_out = box.Q_ub[x];
            mag_out = pt.Q[x] - box.Q_ub[x];
            return false;
        }
    }
    for (int b = 0; b < M; ++b) {
        int pe = perm_inv_map[b];
        for (int x = 0; x < eng.Na; ++x) {
            double tv = pt.P[pe][x];
            if (tv < box.P_lb[b][x] - tol) {
                comp_out = "P_lb[e=" + to_string(b) + "][" + eng.fmt_act(x) + "]";
                lb_out = box.P_lb[b][x]; tv_out = tv; ub_out = box.P_ub[b][x];
                mag_out = box.P_lb[b][x] - tv;
                return false;
            }
            if (tv > box.P_ub[b][x] + tol) {
                comp_out = "P_ub[e=" + to_string(b) + "][" + eng.fmt_act(x) + "]";
                lb_out = box.P_lb[b][x]; tv_out = tv; ub_out = box.P_ub[b][x];
                mag_out = tv - box.P_ub[b][x];
                return false;
            }
        }
    }
    if (pt.clr_harv_real > box.clr_harv_real_ub + tol) {
        comp_out = "clr_harv_real_ub";
        lb_out = 0.0; tv_out = pt.clr_harv_real; ub_out = box.clr_harv_real_ub;
        mag_out = pt.clr_harv_real - box.clr_harv_real_ub;
        return false;
    }
    if (pt.clr_harv_gen > box.clr_harv_gen_ub + tol) {
        comp_out = "clr_harv_gen_ub";
        lb_out = 0.0; tv_out = pt.clr_harv_gen; ub_out = box.clr_harv_gen_ub;
        mag_out = pt.clr_harv_gen - box.clr_harv_gen_ub;
        return false;
    }
    return true;
}

static bool check_jam_enclosure(const BlockedClearedGridEngine& eng,
                                const BlockedClearedGridEngine::BoxState& box,
                                const BlockedClearedGridEngine::PointState& pt,
                                const int* perm_inv_map,
                                int M, double tol,
                                string& comp_out, double& lb_out, double& tv_out, double& ub_out, double& mag_out) {
    for (int x = 0; x < eng.Na; ++x) {
        if (pt.Q[x] < box.Q_lb[x] - tol) {
            comp_out = "Q_lb[" + eng.fmt_act(x) + "]";
            lb_out = box.Q_lb[x]; tv_out = pt.Q[x]; ub_out = box.Q_ub[x];
            mag_out = box.Q_lb[x] - pt.Q[x];
            return false;
        }
        if (pt.Q[x] > box.Q_ub[x] + tol) {
            comp_out = "Q_ub[" + eng.fmt_act(x) + "]";
            lb_out = box.Q_lb[x]; tv_out = pt.Q[x]; ub_out = box.Q_ub[x];
            mag_out = pt.Q[x] - box.Q_ub[x];
            return false;
        }
    }
    for (int b = 0; b < M; ++b) {
        int pe = perm_inv_map[b];
        if (pt.a[pe] < box.a_lb[b] - tol) {
            comp_out = "a_lb[e=" + to_string(b) + "]";
            lb_out = box.a_lb[b]; tv_out = pt.a[pe]; ub_out = box.a_ub[b];
            mag_out = box.a_lb[b] - pt.a[pe];
            return false;
        }
        if (pt.a[pe] > box.a_ub[b] + tol) {
            comp_out = "a_ub[e=" + to_string(b) + "]";
            lb_out = box.a_lb[b]; tv_out = pt.a[pe]; ub_out = box.a_ub[b];
            mag_out = pt.a[pe] - box.a_ub[b];
            return false;
        }
        if (pt.comp_int[pe] > box.comp_int_ub[b] + tol) {
            comp_out = "comp_int_ub[e=" + to_string(b) + "]";
            lb_out = 0.0; tv_out = pt.comp_int[pe]; ub_out = box.comp_int_ub[b];
            mag_out = pt.comp_int[pe] - box.comp_int_ub[b];
            return false;
        }
        for (int x = 0; x < eng.Na; ++x) {
            double tv = pt.P[pe][x];
            if (tv < box.P_lb[b][x] - tol) {
                comp_out = "P_lb[e=" + to_string(b) + "][" + eng.fmt_act(x) + "]";
                lb_out = box.P_lb[b][x]; tv_out = tv; ub_out = box.P_ub[b][x];
                mag_out = box.P_lb[b][x] - tv;
                return false;
            }
            if (tv > box.P_ub[b][x] + tol) {
                comp_out = "P_ub[e=" + to_string(b) + "][" + eng.fmt_act(x) + "]";
                lb_out = box.P_lb[b][x]; tv_out = tv; ub_out = box.P_ub[b][x];
                mag_out = tv - box.P_ub[b][x];
                return false;
            }
        }
    }
    return true;
}

// ============================================================================
// PART 2: Exhaustive Componentwise Box-Enclosure & Objective Soundness Stress Test
// ============================================================================
struct StressConfig {
    string name;
    int L, W;
    vector<int> blocked;
    vector<pair<int, int>> mk_list; // (M, K)
};

void run_exhaustive_enclosure_test(const StressConfig& cfg, atomic<long long>& global_viol) {
    BlockedClearedGridEngine eng(cfg.L, cfg.W, cfg.blocked);
    int n_threads = max(1u, thread::hardware_concurrency());
    constexpr double TOL = 1e-12;

    for (auto [M, K] : cfg.mk_list) {
        auto t0 = chrono::high_resolution_clock::now();
        auto sets = eng.gen_canonical_placements(M);
        int nsets = (int)sets.size();
        int nmasks = 1 << M;

        atomic<int> next_i{0};
        atomic<long long> viol_cnt{0};
        atomic<long long> box_checks{0};
        mutex rep_mtx;
        ViolReport first_viol;
        vector<double> min_slack_stand_fixed_t(n_threads, 1e9);
        vector<double> min_slack_stand_union_t(n_threads, 1e9);
        vector<double> min_slack_real_fixed_t(n_threads, 1e9);
        vector<double> min_slack_real_union_t(n_threads, 1e9);

        vector<thread> ths;
        for (int th = 0; th < n_threads; ++th) {
            ths.emplace_back([&, th]() {
                double ms_sf = 1e9, ms_su = 1e9, ms_rf = 1e9, ms_ru = 1e9;
                long long local_checks = 0;

                auto record_viol = [&](const string& stage, int h, int cyc, bool post_c,
                                       bool is_u, int cm, const vector<int>& perm,
                                       const string& comp, double lb, double tv, double ub, double mag) {
                    viol_cnt.fetch_add(1);
                    lock_guard<mutex> lk(rep_mtx);
                    if (!first_viol.found) {
                        first_viol = {true, stage, cfg.name, M, K, h, cyc, post_c, is_u, cm, perm, comp, lb, tv, ub, mag};
                    }
                };

                while (true) {
                    int idx = next_i.fetch_add(1);
                    if (idx >= nsets) break;
                    const vector<int>& T = sets[idx];

                    // Precompute all M! permutations and their true Kirkwood trajectories for all 2^M masks
                    vector<vector<int>> perms;
                    {
                        vector<int> p = T;
                        sort(p.begin(), p.end());
                        do { perms.push_back(p); } while (next_permutation(p.begin(), p.end()));
                    }
                    int nperms = (int)perms.size();

                    // For each perm & mask: pre_hist[K], post_hist[K], f_stand, f_real
                    // Note: clear_mask here is bitmask over T (cell-based): bit i means T[i] is cleared!
                    struct PermEval {
                        vector<BlockedClearedGridEngine::PointState> pre_h, post_h;
                        double f_stand, f_real;
                    };
                    vector<vector<PermEval>> evals(nperms, vector<PermEval>(nmasks));
                    for (int pi = 0; pi < nperms; ++pi) {
                        for (int cm_T = 0; cm_T < nmasks; ++cm_T) {
                            // Map cell-based cm_T to perm-indexed cm_p
                            int cm_p = 0;
                            for (int d = 0; d < M; ++d) {
                                int pos_in_T = (int)(find(T.begin(), T.end(), perms[pi][d]) - T.begin());
                                if (cm_T & (1 << pos_in_T)) cm_p |= (1 << d);
                            }
                            auto& ev = evals[pi][cm_T];
                            ev.f_stand = eng.eval_kirkwood(perms[pi].data(), M, K, cm_p, ObjMode::STAND,
                                                           &ev.pre_h, &ev.post_h);
                            ev.f_real = eng.eval_point_obj(ev.post_h.back(), perms[pi].data(), M, cm_p, ObjMode::L2A_REAL);
                        }
                    }

                    // Recursive prefix-tree traversal over all prefixes of length h = 0..M-2
                    // cur_S[0..h-1] is fixed prefix; cur_S[h..M-1] is sorted remaining tail
                    vector<int> cur_S = T;
                    sort(cur_S.begin(), cur_S.end());

                    function<void(int, const BlockedClearedGridEngine::BoxState&, const vector<int>&)> dfs =
                        [&](int h, const BlockedClearedGridEngine::BoxState& pref_box, const vector<int>& matching_pis) {
                        int R = M - h;
                        // Determine strongest interfering pair in tail [h..M-1]
                        int best_u = -1, best_v = -1;
                        double best_s = 0.0;
                        for (int u = h; u < M; ++u) {
                            for (int v = u + 1; v < M; ++v) {
                                double s = max(eng.S_CELL[cur_S[u]][cur_S[v]], eng.S_CELL[cur_S[v]][cur_S[u]]);
                                if (s > best_s) { best_s = s; best_u = u; best_v = v; }
                            }
                        }

                        // Helper to run Stages 1, 2, 3 for either union_clear=true or a fixed cm_T
                        auto test_mode = [&](bool is_union, int cm_T) {
                            int cm_S = 0;
                            if (!is_union) {
                                for (int d = 0; d < M; ++d) {
                                    int pos_in_T = (int)(find(T.begin(), T.end(), cur_S[d]) - T.begin());
                                    if (cm_T & (1 << pos_in_T)) cm_S |= (1 << d);
                                }
                            }

                            // Stage 1: 1-Box
                            vector<BlockedClearedGridEngine::BoxState> b1_pre, b1_post;
                            auto b1 = pref_box;
                            eng.fast_1box_tail_tight(b1, cur_S.data(), M, h, K, cm_S, is_union, &b1_pre, &b1_post);
                            double ub1_stand = eng.eval_box_obj(b1, cur_S.data(), M, cm_S, is_union, ObjMode::STAND);
                            double ub1_real  = eng.eval_box_obj(b1, cur_S.data(), M, cm_S, is_union, ObjMode::L2A_REAL);

                            // Stage 2: Subset-DP
                            vector<BlockedClearedGridEngine::BoxState> b2_pre, b2_post;
                            auto b2 = eng.run_subset_dp_box(pref_box, cur_S.data(), M, h, K, cm_S, is_union,
                                                            -1, -1, -1, -1, &b2_pre, &b2_post);
                            double ub2_stand = eng.eval_box_obj(b2, cur_S.data(), M, cm_S, is_union, ObjMode::STAND);
                            double ub2_real  = eng.eval_box_obj(b2, cur_S.data(), M, cm_S, is_union, ObjMode::L2A_REAL);

                            // Stage 3: 1-Pair Split (if interfering pair exists and R >= 2)
                            bool has_split = (best_u >= 0 && R >= 2);
                            vector<BlockedClearedGridEngine::BoxState> b3a_pre, b3a_post, b3b_pre, b3b_post;
                            double ub3_stand = ub2_stand, ub3_real = ub2_real;
                            if (has_split) {
                                auto b3a = eng.run_subset_dp_box(pref_box, cur_S.data(), M, h, K, cm_S, is_union,
                                                                 best_u, best_v, -1, -1, &b3a_pre, &b3a_post);
                                auto b3b = eng.run_subset_dp_box(pref_box, cur_S.data(), M, h, K, cm_S, is_union,
                                                                 best_v, best_u, -1, -1, &b3b_pre, &b3b_post);
                                ub3_stand = max(eng.eval_box_obj(b3a, cur_S.data(), M, cm_S, is_union, ObjMode::STAND),
                                                eng.eval_box_obj(b3b, cur_S.data(), M, cm_S, is_union, ObjMode::STAND));
                                ub3_real  = max(eng.eval_box_obj(b3a, cur_S.data(), M, cm_S, is_union, ObjMode::L2A_REAL),
                                                eng.eval_box_obj(b3b, cur_S.data(), M, cm_S, is_union, ObjMode::L2A_REAL));
                            }

                            int cm_beg = is_union ? 0 : cm_T;
                            int cm_end = is_union ? (nmasks - 1) : cm_T;

                            for (int pi : matching_pis) {
                                const auto& perm = perms[pi];
                                // Alignment map: cur_S[b] == perm[perm_map[b]]
                                int perm_map[BlockedClearedGridEngine::MAX_M];
                                for (int b = 0; b < M; ++b) {
                                    perm_map[b] = (int)(find(perm.begin(), perm.end(), cur_S[b]) - perm.begin());
                                }
                                bool u_before_v = false;
                                if (has_split) u_before_v = (perm_map[best_u] < perm_map[best_v]);

                                for (int cm_chk = cm_beg; cm_chk <= cm_end; ++cm_chk) {
                                    const auto& ev = evals[pi][cm_chk];
                                    local_checks++;

                                    // Check objective bounds
                                    for (auto [st_name, ub_s, ub_r] : {
                                            tuple<const char*, double, double>{"Stage1-1Box", ub1_stand, ub1_real},
                                            tuple<const char*, double, double>{"Stage2-SubsetDP", ub2_stand, ub2_real},
                                            tuple<const char*, double, double>{"Stage3-PairSplit", ub3_stand, ub3_real}}) {
                                        double sl_s = ub_s - ev.f_stand;
                                        double sl_r = ub_r - ev.f_real;
                                        if (is_union) { ms_su = min(ms_su, sl_s); ms_ru = min(ms_ru, sl_r); }
                                        else { ms_sf = min(ms_sf, sl_s); ms_rf = min(ms_rf, sl_r); }
                                        if (sl_s < -TOL) {
                                            record_viol(st_name, h, K - 1, true, is_union, cm_chk, perm,
                                                        "OBJ_F_stand", 0.0, ev.f_stand, ub_s, -sl_s);
                                        }
                                        if (sl_r < -TOL) {
                                            record_viol(st_name, h, K - 1, true, is_union, cm_chk, perm,
                                                        "OBJ_F_real", 0.0, ev.f_real, ub_r, -sl_r);
                                        }
                                    }

                                    // Componentwise enclosure at EVERY cycle end (pre-clear AND post-clear)
                                    string comp;
                                    double lb, tv, ub, mag;
                                    for (int c = 0; c < K; ++c) {
                                        if (!check_enclosure(eng, b1_pre[c], ev.pre_h[c], perm_map, M, TOL, comp, lb, tv, ub, mag))
                                            record_viol("Stage1-1Box", h, c, false, is_union, cm_chk, perm, comp, lb, tv, ub, mag);
                                        if (!check_enclosure(eng, b1_post[c], ev.post_h[c], perm_map, M, TOL, comp, lb, tv, ub, mag))
                                            record_viol("Stage1-1Box", h, c, true, is_union, cm_chk, perm, comp, lb, tv, ub, mag);

                                        if (!check_enclosure(eng, b2_pre[c], ev.pre_h[c], perm_map, M, TOL, comp, lb, tv, ub, mag))
                                            record_viol("Stage2-SubsetDP", h, c, false, is_union, cm_chk, perm, comp, lb, tv, ub, mag);
                                        if (!check_enclosure(eng, b2_post[c], ev.post_h[c], perm_map, M, TOL, comp, lb, tv, ub, mag))
                                            record_viol("Stage2-SubsetDP", h, c, true, is_union, cm_chk, perm, comp, lb, tv, ub, mag);

                                        if (has_split) {
                                            const auto& b3_pre = u_before_v ? b3a_pre[c] : b3b_pre[c];
                                            const auto& b3_post = u_before_v ? b3a_post[c] : b3b_post[c];
                                            if (!check_enclosure(eng, b3_pre, ev.pre_h[c], perm_map, M, TOL, comp, lb, tv, ub, mag))
                                                record_viol("Stage3-PairSplit", h, c, false, is_union, cm_chk, perm, comp, lb, tv, ub, mag);
                                            if (!check_enclosure(eng, b3_post, ev.post_h[c], perm_map, M, TOL, comp, lb, tv, ub, mag))
                                                record_viol("Stage3-PairSplit", h, c, true, is_union, cm_chk, perm, comp, lb, tv, ub, mag);
                                        }
                                    }
                                }
                            }
                        };

                        // Test union_clear once for this prefix (against all 2^M masks!)
                        test_mode(true, 0);
                        // Test fixed-mask for every cleared mask cm_T in 0..2^M-1
                        for (int cm_T = 0; cm_T < nmasks; ++cm_T) {
                            test_mode(false, cm_T);
                        }

                        // Recurse to h + 1 if h + 1 <= M - 2
                        if (h + 1 <= M - 2) {
                            for (int j = h; j < M; ++j) {
                                swap(cur_S[h], cur_S[j]);
                                auto nxt_box = pref_box;
                                eng.swap_box_rows(nxt_box, h, j);
                                eng.exact_step_box(cur_S.data(), M, h, nxt_box);
                                vector<int> sub_pis;
                                for (int pi : matching_pis) {
                                    if (perms[pi][h] == cur_S[h]) sub_pis.push_back(pi);
                                }
                                dfs(h + 1, nxt_box, sub_pis);
                                swap(cur_S[h], cur_S[j]);
                            }
                        }
                    };

                    vector<int> all_pis(nperms);
                    iota(all_pis.begin(), all_pis.end(), 0);
                    auto fresh = eng.fresh_box(M);
                    dfs(0, fresh, all_pis);
                }
                min_slack_stand_fixed_t[th] = ms_sf;
                min_slack_stand_union_t[th] = ms_su;
                min_slack_real_fixed_t[th] = ms_rf;
                min_slack_real_union_t[th] = ms_ru;
                box_checks.fetch_add(local_checks);
            });
        }
        for (auto& th : ths) th.join();

        auto t1 = chrono::high_resolution_clock::now();
        double dt = chrono::duration<double>(t1 - t0).count();
        double ms_sf = *min_element(min_slack_stand_fixed_t.begin(), min_slack_stand_fixed_t.end());
        double ms_su = *min_element(min_slack_stand_union_t.begin(), min_slack_stand_union_t.end());
        double ms_rf = *min_element(min_slack_real_fixed_t.begin(), min_slack_real_fixed_t.end());
        double ms_ru = *min_element(min_slack_real_union_t.begin(), min_slack_real_union_t.end());
        global_viol.fetch_add(viol_cnt.load());

        cout << left << setw(28) << cfg.name << right
             << " |A|=" << setw(2) << eng.Na << " |G|=" << eng.sym_act.size()
             << " M=" << M << " K=" << K
             << " sets=" << setw(4) << nsets
             << " chk=" << setw(9) << box_checks.load()
             << " viol=" << setw(4) << viol_cnt.load()
             << fixed << setprecision(6)
             << " sl_fix=" << ms_sf << "/" << ms_rf
             << " sl_uni=" << ms_su << "/" << ms_ru
             << setprecision(2) << " (" << dt << "s)\n";

        if (first_viol.found) {
            cout << "  !!! COUNTEREXAMPLE FOUND !!!\n"
                 << "    Stage=" << first_viol.stage << " union=" << first_viol.is_union
                 << " h=" << first_viol.h << " cyc=" << first_viol.cyc
                 << " post_clear=" << first_viol.post_clear
                 << " cm_T=" << first_viol.clear_mask << "\n"
                 << "    perm=";
            for (int x : first_viol.perm) cout << eng.fmt_act(x) << " ";
            cout << "\n    comp=" << first_viol.comp
                 << " box=[" << setprecision(12) << first_viol.lb << ", " << first_viol.ub
                 << "] true=" << first_viol.true_v << " violation=" << scientific << first_viol.mag << fixed << "\n";
        }
    }
}

// ============================================================================
// PART 3: Full End-to-End BnB vs Brute Force Verification & Timing Benchmarks
// ============================================================================
struct BnbStats {
    double best_f = -1.0;
    vector<int> best_order;
    int best_cm = 0;
    long long canon_sets = 0;
    long long union_pruned_sets = 0;
    long long mask_tasks_total = 0;
    long long mask_root_pruned = 0;
    long long visited_nodes = 0;
    long long bnb_leaves = 0;
    long long seed_evals = 0;
    double elapsed_s = 0.0;
};

BnbStats run_brute_force(const BlockedClearedGridEngine& eng, int M, int K, ObjMode obj) {
    auto t0 = chrono::high_resolution_clock::now();
    auto sets = eng.gen_canonical_placements(M);
    int nsets = (int)sets.size();
    int n_threads = max(1u, thread::hardware_concurrency());
    atomic<int> next_i{0};
    atomic<long long> leaves{0};
    mutex mtx;
    BnbStats st;
    st.canon_sets = nsets;

    vector<thread> ths;
    for (int th = 0; th < n_threads; ++th) {
        ths.emplace_back([&]() {
            double lbest = -1.0;
            vector<int> lord;
            int lcm = 0;
            long long lleaves = 0;
            while (true) {
                int idx = next_i.fetch_add(1);
                if (idx >= nsets) break;
                const auto& T = sets[idx];
                auto masks = eng.canonical_cleared_masks(T);
                for (int cm_T : masks) {
                    auto firsts = eng.stabilizer_first_choices(T.data(), M, cm_T);
                    for (int f_idx : firsts) {
                        vector<int> rest;
                        rest.reserve(M - 1);
                        for (int i = 0; i < M; ++i) if (i != f_idx) rest.push_back(i);
                        vector<int> ord(M);
                        ord[0] = T[f_idx];
                        do {
                            int cm_p = (cm_T & (1 << f_idx)) ? 1 : 0;
                            for (int i = 0; i < M - 1; ++i) {
                                ord[i + 1] = T[rest[i]];
                                if (cm_T & (1 << rest[i])) cm_p |= (1 << (i + 1));
                            }
                            double v = eng.eval_kirkwood(ord.data(), M, K, cm_p, obj);
                            lleaves++;
                            if (v > lbest) {
                                lbest = v;
                                lord = ord;
                                lcm = cm_p;
                            }
                        } while (next_permutation(rest.begin(), rest.end()));
                    }
                }
            }
            leaves.fetch_add(lleaves);
            lock_guard<mutex> lk(mtx);
            if (lbest > st.best_f) {
                st.best_f = lbest;
                st.best_order = lord;
                st.best_cm = lcm;
            }
        });
    }
    for (auto& th : ths) th.join();
    st.bnb_leaves = leaves.load();
    st.elapsed_s = chrono::duration<double>(chrono::high_resolution_clock::now() - t0).count();
    return st;
}

BnbStats run_full_bnb(const BlockedClearedGridEngine& eng, int M, int K, ObjMode obj, int union_mode) {
    // union_mode: 0 = off, 1 = Stage-1 1-Box union filter only, 2 = full Stage 1-3 union filter
    auto t0 = chrono::high_resolution_clock::now();
    auto sets = eng.gen_canonical_placements(M);
    int nsets = (int)sets.size();
    int n_threads = max(1u, thread::hardware_concurrency());

    BnbStats stats;
    stats.canon_sets = nsets;

    // 1. Warm-start seeding: evaluate uncleared + all-cleared in lex order for every canonical set
    vector<pair<double, int>> init_scores(nsets);
    atomic<int> seed_i{0};
    atomic<long long> seed_evals{0};
    {
        vector<thread> ths;
        for (int th = 0; th < n_threads; ++th) {
            ths.emplace_back([&]() {
                long long le = 0;
                while (true) {
                    int idx = seed_i.fetch_add(1);
                    if (idx >= nsets) break;
                    double f0 = eng.eval_kirkwood(sets[idx].data(), M, K, 0, obj);
                    double fa = eng.eval_kirkwood(sets[idx].data(), M, K, (1 << M) - 1, obj);
                    le += 2;
                    init_scores[idx] = {max(f0, fa), idx};
                }
                seed_evals.fetch_add(le);
            });
        }
        for (auto& th : ths) th.join();
    }
    sort(init_scores.begin(), init_scores.end(), [](auto& a, auto& b) { return a.first > b.first; });

    double best_f = -1.0;
    vector<int> best_order;
    int best_cm = 0;
    int top_k = min(64, nsets);
    for (int i = 0; i < top_k; ++i) {
        int idx = init_scores[i].second;
        for (int cm_init : {0, (1 << M) - 1}) {
            vector<int> ord = sets[idx];
            int cm = cm_init;
            double cur = eng.eval_kirkwood(ord.data(), M, K, cm, obj);
            seed_evals.fetch_add(1);
            // Simple 2-opt swap + single-bit clear flip hill climb
            bool improved = true;
            while (improved) {
                improved = false;
                for (int a = 0; a < M; ++a) {
                    for (int b = a + 1; b < M; ++b) {
                        swap(ord[a], ord[b]);
                        int cm2 = cm;
                        bool ba = (cm & (1 << a)) != 0, bb = (cm & (1 << b)) != 0;
                        if (ba != bb) cm2 ^= ((1 << a) | (1 << b));
                        double v = eng.eval_kirkwood(ord.data(), M, K, cm2, obj);
                        seed_evals.fetch_add(1);
                        if (v > cur + 1e-12) {
                            cur = v; cm = cm2; improved = true;
                        } else {
                            swap(ord[a], ord[b]);
                        }
                    }
                    int cm2 = cm ^ (1 << a);
                    double v = eng.eval_kirkwood(ord.data(), M, K, cm2, obj);
                    seed_evals.fetch_add(1);
                    if (v > cur + 1e-12) {
                        cur = v; cm = cm2; improved = true;
                    }
                }
            }
            if (cur > best_f) {
                best_f = cur;
                best_order = ord;
                best_cm = cm;
            }
        }
    }

    // 2. Parallel BnB search
    atomic<double> best_atomic{best_f};
    mutex best_mtx;
    atomic<int> next_i{0};
    atomic<long long> union_pruned{0}, mask_total{0}, mask_root_pruned{0}, visited{0}, leaves{0};

    auto fresh = eng.fresh_box(M);
    vector<thread> ths;
    for (int th = 0; th < n_threads; ++th) {
        ths.emplace_back([&]() {
            long long l_up = 0, l_mt = 0, l_mrp = 0, l_vis = 0, l_lv = 0;
            while (true) {
                int s_ord_idx = next_i.fetch_add(1);
                if (s_ord_idx >= nsets) break;
                // Process in descending seed score order for tighter live incumbent
                const auto& T = sets[init_scores[s_ord_idx].second];

                // Outer union_clear filter across all 2^M masks at once!
                if (union_mode > 0) {
                    double cur_b = best_atomic.load(memory_order_relaxed);
                    double u_ub = (union_mode == 1)
                                      ? eng.run_1box_ub(fresh, T.data(), M, 0, K, 0, true, obj)
                                      : eng.kirkwood_ub_fast(fresh, T.data(), M, 0, K, 0, true, obj, cur_b, true);
                    l_vis++;
                    if (u_ub < cur_b - 1e-12) {
                        l_up++;
                        continue;
                    }
                }

                auto masks = eng.canonical_cleared_masks(T);
                for (int cm_T : masks) {
                    l_mt++;
                    double cur_b = best_atomic.load(memory_order_relaxed);
                    double r_ub = eng.kirkwood_ub_fast(fresh, T.data(), M, 0, K, cm_T, false, obj, cur_b, true);
                    l_vis++;
                    if (r_ub < cur_b - 1e-12) {
                        l_mrp++;
                        continue;
                    }

                    // DFS over firing orders (keeping clear bit tied to each dispenser!)
                    auto firsts = eng.stabilizer_first_choices(T.data(), M, cm_T);

                    int arr[BlockedClearedGridEngine::MAX_M];
                    bool clr[BlockedClearedGridEngine::MAX_M];
                    for (int i = 0; i < M; ++i) {
                        arr[i] = T[i];
                        clr[i] = (cm_T & (1 << i)) != 0;
                    }

                    auto pack_cm = [&]() {
                        int cm = 0;
                        for (int i = 0; i < M; ++i) if (clr[i]) cm |= (1 << i);
                        return cm;
                    };

                    function<void(int, const BlockedClearedGridEngine::BoxState&)> dfs =
                        [&](int k, const BlockedClearedGridEngine::BoxState& st_k) {
                        struct Child {
                            int j;
                            double ub;
                            bool is_leaf;
                            BlockedClearedGridEngine::BoxState nxt;
                        };
                        vector<Child> children;
                        vector<int> cand_js;
                        if (k == 0) {
                            cand_js = firsts;
                        } else {
                            for (int j = k; j < M; ++j) cand_js.push_back(j);
                        }

                        for (int j : cand_js) {
                            swap(arr[k], arr[j]);
                            swap(clr[k], clr[j]);
                            int cm_now = pack_cm();
                            if (k + 1 >= M - 1) {
                                double v = eng.eval_kirkwood(arr, M, K, cm_now, obj);
                                l_lv++;
                                double cur_b2 = best_atomic.load(memory_order_relaxed);
                                if (v > cur_b2) {
                                    lock_guard<mutex> lk(best_mtx);
                                    if (v > best_f) {
                                        best_f = v;
                                        best_order.assign(arr, arr + M);
                                        best_cm = cm_now;
                                        best_atomic.store(v, memory_order_relaxed);
                                    }
                                }
                            } else {
                                auto nxt = st_k;
                                eng.swap_box_rows(nxt, k, j);
                                eng.exact_step_box(arr, M, k, nxt);
                                double b_now = best_atomic.load(memory_order_relaxed);
                                double ub = eng.kirkwood_ub_fast(nxt, arr, M, k + 1, K, cm_now, false, obj, b_now, true);
                                l_vis++;
                                if (ub >= b_now - 1e-12) {
                                    children.push_back({j, ub, false, nxt});
                                }
                            }
                            swap(arr[k], arr[j]);
                            swap(clr[k], clr[j]);
                        }
                        sort(children.begin(), children.end(), [](const Child& a, const Child& b) {
                            return a.ub > b.ub;
                        });
                        for (const auto& ch : children) {
                            if (ch.ub < best_atomic.load(memory_order_relaxed) - 1e-12) continue;
                            swap(arr[k], arr[ch.j]);
                            swap(clr[k], clr[ch.j]);
                            dfs(k + 1, ch.nxt);
                            swap(arr[k], arr[ch.j]);
                            swap(clr[k], clr[ch.j]);
                        }
                    };
                    dfs(0, fresh);
                }
            }
            union_pruned.fetch_add(l_up);
            mask_total.fetch_add(l_mt);
            mask_root_pruned.fetch_add(l_mrp);
            visited.fetch_add(l_vis);
            leaves.fetch_add(l_lv);
        });
    }
    for (auto& th : ths) th.join();

    stats.best_f = best_f;
    stats.best_order = best_order;
    stats.best_cm = best_cm;
    stats.union_pruned_sets = union_pruned.load();
    stats.mask_tasks_total = mask_total.load();
    stats.mask_root_pruned = mask_root_pruned.load();
    stats.visited_nodes = visited.load();
    stats.bnb_leaves = leaves.load();
    stats.seed_evals = seed_evals.load();
    stats.elapsed_s = chrono::duration<double>(chrono::high_resolution_clock::now() - t0).count();
    return stats;
}

static inline int cid(int r, int c, int W) { return r * W + c; }

static string fmt_sol(const BlockedClearedGridEngine& eng, const vector<int>& ord, int cm) {
    ostringstream oss;
    for (size_t i = 0; i < ord.size(); ++i) {
        if (i > 0) oss << "->";
        oss << eng.fmt_act(ord[i]);
        if (cm & (1 << i)) oss << "*";
    }
    return oss.str();
}

// ============================================================================
// PART 1: Regression Tests for Bugs C1, C2, A4 & Large-K (K in [15, 22]) Regime
// ============================================================================
long long run_regression_suite() {
    cout << "==================================================================================================\n";
    cout << "PART 1: REGRESSION TESTS (Bugs C1, C2, A4 & Real Trajectory K in [15, 22] denom_lb Regime)\n";
    cout << "==================================================================================================\n";
    long long reg_viol = 0;

    // 1a. Bug C1: Point-box soundness at tiny Q = 5e-16
    {
        double alpha = 0.7, qx = 5e-16, qte = 0.5, qtd = 0.5;
        double qxe = 2e-16, qxd = 2e-16, qed = 0.3;
        double tv = BlockedClearedGridEngine::eval_g(alpha, qxe, qxd, qed, qx, qte, qtd);
        auto [lo, hi] = BlockedClearedGridEngine::pe_step_bounds(
            alpha, qxe, qxe, qxd, qxd, qed, qed, qx, qx, qte, qte, qtd, qtd);
        bool ok = (fabs(tv - 2e-16) < 1e-30 && lo <= tv + 1e-30 && tv <= hi + 1e-30 && fabs(hi - lo) < 1e-30);
        if (!ok) reg_viol++;
        cout << "  [Reg 1a: Bug C1 point-box Q=5e-16]  true=" << scientific << setprecision(6) << tv
             << " box=[" << lo << ", " << hi << "]  " << (ok ? "PASS" : "FAIL!") << "\n";
    }

    // 1b. Bug C2: Straddle soundness across 1e-15 (exact + 20,000 random straddling boxes)
    {
        long long v_c2 = 0;
        double alpha = 0.7, qte = 0.5, qtd = 0.5, qxe = 2e-16, qxd = 2e-16, qed = 0.3;
        auto [lo0, hi0] = BlockedClearedGridEngine::pe_step_bounds(
            alpha, qxe, qxe, qxd, qxd, qed, qed, 4e-16, 2e-15, qte, qte, qtd, qtd);
        for (double qx : {4e-16, 9e-16, 1e-15, 1.0001e-15, 1.1e-15, 2e-15}) {
            double tv = BlockedClearedGridEngine::eval_g(alpha, qxe, qxd, qed, qx, qte, qtd);
            if (tv < lo0 - 1e-30 || tv > hi0 + 1e-30) v_c2++;
        }
        mt19937_64 rng(0xC0FFEE12345ULL);
        uniform_real_distribution<double> u01(0.0, 1.0);
        for (int t = 0; t < 20000; ++t) {
            double a = u01(rng);
            auto gen_range = [&](bool near_thr) -> pair<double, double> {
                if (near_thr) {
                    double l = u01(rng) * 1.2e-15;
                    double u = l + u01(rng) * 3e-15;
                    return {l, min(1.0, u)};
                }
                double x1 = u01(rng), x2 = u01(rng);
                return {min(x1, x2), max(x1, x2)};
            };
            int mode = t % 4;
            auto [qx_l, qx_u] = gen_range(mode == 0 || mode == 3);
            auto [qte_l, qte_u] = gen_range(mode == 1 || mode == 3);
            auto [qtd_l, qtd_u] = gen_range(mode == 2 || mode == 3);
            double qxe_u = min(qx_u, qte_u), qxd_u = min(qx_u, qtd_u), qed_u = min(qte_u, qtd_u);
            double qxe_l = u01(rng) * qxe_u, qxd_l = u01(rng) * qxd_u, qed_l = u01(rng) * qed_u;
            auto [lb, ub] = BlockedClearedGridEngine::pe_step_bounds(
                a, qxe_l, qxe_u, qxd_l, qxd_u, qed_l, qed_u, qx_l, qx_u, qte_l, qte_u, qtd_l, qtd_u);
            for (int s = 0; s < 16; ++s) {
                auto sample = [&](double l, double u) {
                    if (s == 0) return l;
                    if (s == 1) return u;
                    if (s == 2 && l <= 1e-15 && u > 1e-15) return 1e-15;
                    if (s == 3 && l <= 1e-15 && u > 1e-15) return min(u, 1.000001e-15);
                    return l + u01(rng) * (u - l);
                };
                double vx = sample(qx_l, qx_u), vte = sample(qte_l, qte_u), vtd = sample(qtd_l, qtd_u);
                double vxe = sample(qxe_l, qxe_u), vxd = sample(qxd_l, qxd_u), ved = sample(qed_l, qed_u);
                double lo_f = max({0.0, vxe + vxd - vx, vxe + ved - vte, vxd + ved - vtd});
                double hi_f = min({vxe, vxd, ved});
                if (vxe > vx || vxe > vte || vxd > vx || vxd > vtd || ved > vte || ved > vtd || lo_f > hi_f) continue;
                double tv = BlockedClearedGridEngine::eval_g(a, vxe, vxd, ved, vx, vte, vtd);
                if (tv < lb - 1e-28 || tv > ub + 1e-28) v_c2++;
            }
        }
        reg_viol += v_c2;
        cout << "  [Reg 1b: Bug C2 straddle guard]     20,000 random straddling boxes, viol=" << v_c2
             << "  " << (v_c2 == 0 ? "PASS" : "FAIL!") << "\n";
    }

    // 1c. Bug A4: Synthetic counterexample + Real 3x3 cleared trajectory K in {15, 16, 18, 20, 22}
    {
        BlockedClearedGridEngine eng(3, 3, {});
        constexpr double TOL = 1e-12;
        long long v_a4 = 0, checks_a4 = 0;
        double min_prod_seen = 1.0, min_q_seen = 1.0;

        // Synthetic counterexample from referee_04_audit.md Sec. 2.3
        {
            int S[2] = {0, 1};
            auto st = eng.fresh_box(2);
            auto pt = eng.fresh_point(2);
            for (int x = 0; x < eng.Na; ++x) {
                st.Q_lb[x] = 9e-6; st.Q_ub[x] = 1e-4; pt.Q[x] = 9e-6;
                for (int d = 0; d < 2; ++d) {
                    st.P_lb[d][x] = (x == S[d]) ? st.Q_lb[x] : 1e-6;
                    st.P_ub[d][x] = (x == S[d]) ? st.Q_ub[x] : 1e-6;
                    pt.P[d][x] = (x == S[d]) ? pt.Q[x] : 1e-6;
                }
            }
            auto box_res = st;
            eng.fast_1box_tail_tight(box_res, S, 2, 0, 1, 0, false);
            for (int perm = 0; perm < 2; ++perm) {
                int ord[2] = {S[perm], S[1 - perm]};
                auto p = pt;
                if (perm == 1) {
                    for (int x = 0; x < eng.Na; ++x) swap(p.P[0][x], p.P[1][x]);
                }
                eng.point_step(ord, 2, 0, p);
                eng.point_step(ord, 2, 1, p);
                int pmap[2] = {perm, 1 - perm};
                string comp; double lb, tv, ub, mag;
                if (!check_enclosure(eng, box_res, p, pmap, 2, 1e-18, comp, lb, tv, ub, mag)) v_a4++;
            }
        }

        // Real trajectory: 3x3, T = {0, 1, 4} ((0,0),(0,1),(1,1)), all masks C subset T, K in {15,16,18,20,22}
        vector<int> T = {0, 1, 4};
        int M = 3;
        vector<vector<int>> perms;
        {
            vector<int> p = T;
            do { perms.push_back(p); } while (next_permutation(p.begin(), p.end()));
        }
        for (int K : {15, 16, 18, 20, 22}) {
            for (int cm_T = 0; cm_T < (1 << M); ++cm_T) {
                // Check all prefixes h=0,1 and both fixed-mask and union_clear
                for (int is_u = 0; is_u <= 1; ++is_u) {
                    if (is_u == 1 && cm_T > 0) continue; // union_clear tested once against all cm_chk
                    // Root (h=0) and depth-1 (h=1)
                    auto fresh = eng.fresh_box(M);
                    auto run_prefix_check = [&](int h, const vector<int>& cur_S, const BlockedClearedGridEngine::BoxState& pref_box) {
                        int cm_S = 0;
                        if (!is_u) {
                            for (int d = 0; d < M; ++d) {
                                int pos = (int)(find(T.begin(), T.end(), cur_S[d]) - T.begin());
                                if (cm_T & (1 << pos)) cm_S |= (1 << d);
                            }
                        }
                        vector<BlockedClearedGridEngine::BoxState> b1_pre, b1_post, b2_pre, b2_post;
                        auto b1 = pref_box;
                        eng.fast_1box_tail_tight(b1, cur_S.data(), M, h, K, cm_S, is_u != 0, &b1_pre, &b1_post);
                        eng.run_subset_dp_box(pref_box, cur_S.data(), M, h, K, cm_S, is_u != 0, -1, -1, -1, -1, &b2_pre, &b2_post);

                        for (const auto& perm : perms) {
                            bool match = true;
                            for (int i = 0; i < h; ++i) if (perm[i] != cur_S[i]) { match = false; break; }
                            if (!match) continue;
                            int pmap[3];
                            for (int b = 0; b < M; ++b) pmap[b] = (int)(find(perm.begin(), perm.end(), cur_S[b]) - perm.begin());

                            int cbeg = is_u ? 0 : cm_T, cend = is_u ? ((1 << M) - 1) : cm_T;
                            for (int cm_chk = cbeg; cm_chk <= cend; ++cm_chk) {
                                int cm_p = 0;
                                for (int d = 0; d < M; ++d) {
                                    int pos = (int)(find(T.begin(), T.end(), perm[d]) - T.begin());
                                    if (cm_chk & (1 << pos)) cm_p |= (1 << d);
                                }
                                vector<BlockedClearedGridEngine::PointState> pre_h, post_h;
                                eng.eval_kirkwood(perm.data(), M, K, cm_p, ObjMode::STAND, &pre_h, &post_h);
                                checks_a4++;
                                for (int c = 0; c < K; ++c) {
                                    for (int x = 0; x < eng.Na; ++x) min_q_seen = min(min_q_seen, pre_h[c].Q[x]);
                                    min_prod_seen = min(min_prod_seen, pre_h[c].Q[3] * pre_h[c].Q[1] * pre_h[c].Q[4]);
                                    string comp; double lb, tv, ub, mag;
                                    if (!check_enclosure(eng, b1_pre[c], pre_h[c], pmap, M, TOL, comp, lb, tv, ub, mag)) v_a4++;
                                    if (!check_enclosure(eng, b1_post[c], post_h[c], pmap, M, TOL, comp, lb, tv, ub, mag)) v_a4++;
                                    if (!check_enclosure(eng, b2_pre[c], pre_h[c], pmap, M, TOL, comp, lb, tv, ub, mag)) v_a4++;
                                    if (!check_enclosure(eng, b2_post[c], post_h[c], pmap, M, TOL, comp, lb, tv, ub, mag)) v_a4++;
                                }
                            }
                        }
                    };
                    run_prefix_check(0, T, fresh);
                    for (int j = 0; j < M; ++j) {
                        vector<int> cur_S = T;
                        swap(cur_S[0], cur_S[j]);
                        auto nxt = fresh;
                        eng.swap_box_rows(nxt, 0, j);
                        eng.exact_step_box(cur_S.data(), M, 0, nxt);
                        run_prefix_check(1, cur_S, nxt);
                    }
                }
            }
        }
        reg_viol += v_a4;
        cout << "  [Reg 1c: Bug A4 K=15..22 denom_lb]  checks=" << checks_a4
             << " min(Q[3]*Q[1]*Q[4])=" << scientific << setprecision(3) << min_prod_seen
             << " min(Q)=" << min_q_seen << fixed
             << " viol=" << v_a4 << "  " << (v_a4 == 0 ? "PASS" : "FAIL!") << "\n";
    }
    cout << "PART 1 REGRESSION TOTAL VIOLATIONS = " << reg_viol << "\n\n";
    return reg_viol;
}

int main(int argc, char** argv) {
    bool quick = (argc > 1 && strcmp(argv[1], "--quick") == 0);
    auto T0 = chrono::high_resolution_clock::now();

    long long reg_viol = run_regression_suite();

    // ========================================================================
    // PART 2: Exhaustive Componentwise Box-Enclosure & Objective Soundness
    // ========================================================================
    cout << "==================================================================================================\n";
    cout << "PART 2: EXHAUSTIVE COMPONENTWISE BOX-ENCLOSURE & OBJECTIVE SOUNDNESS STRESS TEST\n";
    cout << "  (Every canonical T, every C subset T, every perm pi, every prefix h=0..M-2, every cycle c=0..K-1\n";
    cout << "   pre-clear & post-clear; Stages 1, 2, 3; Fixed-mask AND union_clear; F_stand AND L2a F_real)\n";
    cout << "==================================================================================================\n";

    vector<StressConfig> stress_cfgs = quick
        ? vector<StressConfig>{
              {"4x3 unblocked", 4, 3, {}, {{2,3},{3,3}}},
              {"4x3 asym-blk(2)", 4, 3, {cid(0,1,3), cid(2,2,3)}, {{3,4}}},
              {"4x4 1axis-blk(2)", 4, 4, {cid(0,1,4), cid(0,2,4)}, {{3,3}}},
              {"5x5 center-blk(1)", 5, 5, {cid(2,2,5)}, {{3,3}}},
          }
        : vector<StressConfig>{
              {"4x3 unblocked", 4, 3, {}, {{2,2},{2,3},{2,4},{2,5},{3,2},{3,3},{3,4},{3,5},{4,3},{4,4}}},
              {"4x3 asym-blk(2)", 4, 3, {cid(0,1,3), cid(2,2,3)}, {{2,2},{2,3},{2,5},{3,2},{3,3},{3,4},{3,5},{4,3}}},
              {"4x3 asym-blk(3)", 4, 3, {cid(0,0,3), cid(1,2,3), cid(3,1,3)}, {{2,3},{2,5},{3,3},{3,5},{4,3}}},
              {"4x4 1axis-blk(2)", 4, 4, {cid(0,1,4), cid(0,2,4)}, {{2,3},{2,4},{3,2},{3,3},{3,4}}},
              {"4x4 asym-blk(3)", 4, 4, {cid(0,1,4), cid(1,3,4), cid(3,0,4)}, {{2,3},{2,4},{3,3},{3,4}}},
              {"5x5 corner-blk(1)", 5, 5, {cid(0,0,5)}, {{2,3},{2,4},{3,2},{3,3}}},
              {"5x5 center-blk(1)", 5, 5, {cid(2,2,5)}, {{2,3},{2,5},{3,2},{3,3},{3,4},{4,3}}},
              {"5x5 asym-blk(3)", 5, 5, {cid(0,1,5), cid(2,2,5), cid(4,4,5)}, {{2,3},{3,3}}},
          };

    atomic<long long> global_viol{0};
    for (const auto& cfg : stress_cfgs) {
        run_exhaustive_enclosure_test(cfg, global_viol);
    }
    cout << "\nPART 2 TOTAL VIOLATIONS = " << global_viol.load() << "\n\n";

    // ========================================================================
    // PART 3: End-to-End BnB vs Brute Force Verification & Timing Benchmarks
    // ========================================================================
    cout << "==================================================================================================\n";
    cout << "PART 3: END-TO-END BnB vs BRUTE FORCE VERIFICATION & PRUNING BENCHMARKS\n";
    cout << "==================================================================================================\n";

    struct BenchCfg {
        string name;
        int L, W;
        vector<int> blocked;
        int M, K;
        ObjMode obj;
        bool run_bf;
    };

    vector<BenchCfg> bench_cfgs = quick
        ? vector<BenchCfg>{
              {"4x3 unblk M=3 K=4 [STAND]", 4, 3, {}, 3, 4, ObjMode::STAND, true},
              {"4x3 unblk M=3 K=4 [L2A]",   4, 3, {}, 3, 4, ObjMode::L2A_REAL, true},
              {"4x3 asym2 M=3 K=4 [STAND]", 4, 3, {cid(0,1,3), cid(2,2,3)}, 3, 4, ObjMode::STAND, true},
              {"5x5 ctr1 M=4 K=4 [STAND]",  5, 5, {cid(2,2,5)}, 4, 4, ObjMode::STAND, true},
              {"5x5 ctr1 M=4 K=4 [L2A]",    5, 5, {cid(2,2,5)}, 4, 4, ObjMode::L2A_REAL, true},
          }
        : vector<BenchCfg>{
              {"4x3 unblk M=3 K=4 [STAND]", 4, 3, {}, 3, 4, ObjMode::STAND, true},
              {"4x3 unblk M=3 K=4 [L2A]",   4, 3, {}, 3, 4, ObjMode::L2A_REAL, true},
              {"4x3 asym2 M=3 K=4 [STAND]", 4, 3, {cid(0,1,3), cid(2,2,3)}, 3, 4, ObjMode::STAND, true},
              {"4x3 asym2 M=4 K=3 [STAND]", 4, 3, {cid(0,1,3), cid(2,2,3)}, 4, 3, ObjMode::STAND, true},
              {"4x3 asym2 M=4 K=3 [L2A]",   4, 3, {cid(0,1,3), cid(2,2,3)}, 4, 3, ObjMode::L2A_REAL, true},
              {"4x4 1ax2 M=4 K=3 [STAND]",  4, 4, {cid(0,1,4), cid(0,2,4)}, 4, 3, ObjMode::STAND, true},
              {"4x4 asym3 M=3 K=4 [STAND]", 4, 4, {cid(0,1,4), cid(1,3,4), cid(3,0,4)}, 3, 4, ObjMode::STAND, true},
              {"5x4 unblk M=4 K=3 [STAND]", 5, 4, {}, 4, 3, ObjMode::STAND, true},
              {"5x4 unblk M=4 K=3 [L2A]",   5, 4, {}, 4, 3, ObjMode::L2A_REAL, true},
              {"5x5 ctr1 M=4 K=4 [STAND]",  5, 5, {cid(2,2,5)}, 4, 4, ObjMode::STAND, true},
              {"5x5 ctr1 M=4 K=4 [L2A]",    5, 5, {cid(2,2,5)}, 4, 4, ObjMode::L2A_REAL, true},
              {"5x5 ctr1 M=5 K=4 [STAND]",  5, 5, {cid(2,2,5)}, 5, 4, ObjMode::STAND, false},
              {"5x5 crn1 M=4 K=3 [STAND]",  5, 5, {cid(0,0,5)}, 4, 3, ObjMode::STAND, true},
          };

    int bnb_mismatch = 0;
    for (const auto& bc : bench_cfgs) {
        BlockedClearedGridEngine eng(bc.L, bc.W, bc.blocked);
        auto bnb_u1 = run_full_bnb(eng, bc.M, bc.K, bc.obj, 1);
        auto bnb_u2 = run_full_bnb(eng, bc.M, bc.K, bc.obj, 2);
        auto bnb_nu = run_full_bnb(eng, bc.M, bc.K, bc.obj, 0);

        assert(fabs(bnb_u1.best_f - bnb_nu.best_f) < 1e-12);
        assert(fabs(bnb_u2.best_f - bnb_nu.best_f) < 1e-12);

        cout << "\n" << bc.name << " (|A|=" << eng.Na << ", |G_B|=" << eng.sym_act.size()
             << ", canon_sets=" << bnb_u2.canon_sets << ")\n";
        cout << fixed << setprecision(6)
             << "  BnB+u1box : F*=" << bnb_u1.best_f
             << " union_pruned=" << bnb_u1.union_pruned_sets << "/" << bnb_u1.canon_sets
             << " (" << setprecision(1) << (100.0 * bnb_u1.union_pruned_sets / bnb_u1.canon_sets) << "%)"
             << " masks=" << bnb_u1.mask_tasks_total << " (root_pr=" << bnb_u1.mask_root_pruned << ")"
             << " nodes=" << bnb_u1.visited_nodes << " leaves=" << bnb_u1.bnb_leaves
             << " t=" << setprecision(3) << bnb_u1.elapsed_s << "s\n";
        cout << fixed << setprecision(6)
             << "  BnB+ufull : F*=" << bnb_u2.best_f
             << " union_pruned=" << bnb_u2.union_pruned_sets << "/" << bnb_u2.canon_sets
             << " (" << setprecision(1) << (100.0 * bnb_u2.union_pruned_sets / bnb_u2.canon_sets) << "%)"
             << " masks=" << bnb_u2.mask_tasks_total << " (root_pr=" << bnb_u2.mask_root_pruned << ")"
             << " nodes=" << bnb_u2.visited_nodes << " leaves=" << bnb_u2.bnb_leaves
             << " seeds=" << bnb_u2.seed_evals << " t=" << setprecision(3) << bnb_u2.elapsed_s << "s\n";
        cout << fixed << setprecision(6)
             << "  BnB-noun  : F*=" << bnb_nu.best_f
             << " masks=" << bnb_nu.mask_tasks_total << " (root_pr=" << bnb_nu.mask_root_pruned << ")"
             << " nodes=" << bnb_nu.visited_nodes << " leaves=" << bnb_nu.bnb_leaves
             << " t=" << setprecision(3) << bnb_nu.elapsed_s << "s\n";
        cout << "  Opt layout: " << fmt_sol(eng, bnb_u2.best_order, bnb_u2.best_cm) << "\n";

        if (bc.run_bf) {
            auto bf = run_brute_force(eng, bc.M, bc.K, bc.obj);
            double diff = fabs(bnb_u2.best_f - bf.best_f);
            if (diff > 1e-12) bnb_mismatch++;
            cout << fixed << setprecision(6)
                 << "  BruteForce: F*=" << bf.best_f
                 << " leaves=" << bf.bnb_leaves << " t=" << setprecision(3) << bf.elapsed_s << "s"
                 << " |BnB-BF|=" << scientific << setprecision(2) << diff << fixed
                 << (diff <= 1e-12 ? " [MATCH]" : " [MISMATCH!]") << "\n";
        }
    }

    // ========================================================================
    // PART 4: Permanent Stem-Jamming & Pinned Partial union_clear Soundness
    // ========================================================================
    cout << "\n==================================================================================================\n";
    cout << "PART 4: PERMANENT STEM-JAMMING & PINNED PARTIAL union_clear EXHAUSTIVE SOUNDNESS + BnB\n";
    cout << "  (Checks Q, P, survival a_d, telescoped F_jam, AND compost C_comp_jam across fixed masks,\n";
    cout << "   full union_clear, and pinned partial union_clear across Stages 1, 2, 3)\n";
    cout << "==================================================================================================\n";

    atomic<long long> jam_viol{0};
    vector<StressConfig> jam_cfgs = quick
        ? vector<StressConfig>{
              {"4x3 unblocked [JAM]", 4, 3, {}, {{2,3},{3,3}}},
              {"4x3 asym-blk(2) [JAM]", 4, 3, {cid(0,1,3), cid(2,2,3)}, {{3,4}}},
              {"4x4 1axis-blk(2) [JAM]", 4, 4, {cid(0,1,4), cid(0,2,4)}, {{3,3}}},
              {"5x5 center-blk(1) [JAM]", 5, 5, {cid(2,2,5)}, {{3,3}}},
          }
        : vector<StressConfig>{
              {"4x3 unblocked [JAM]", 4, 3, {}, {{2,3},{3,3},{3,4},{4,3}}},
              {"4x3 asym-blk(2) [JAM]", 4, 3, {cid(0,1,3), cid(2,2,3)}, {{3,3},{3,4}}},
              {"4x4 1axis-blk(2) [JAM]", 4, 4, {cid(0,1,4), cid(0,2,4)}, {{3,3},{3,4}}},
              {"5x5 center-blk(1) [JAM]", 5, 5, {cid(2,2,5)}, {{3,3},{3,4}}},
          };

    for (const auto& cfg : jam_cfgs) {
        BlockedClearedGridEngine eng(cfg.L, cfg.W, cfg.blocked);
        int n_threads = max(1u, thread::hardware_concurrency());
        constexpr double TOL = 1e-12;
        for (auto [M, K] : cfg.mk_list) {
            auto t0 = chrono::high_resolution_clock::now();
            auto sets = eng.gen_canonical_placements(M);
            int nsets = (int)sets.size();
            int nmasks = 1 << M;
            atomic<int> next_i{0};
            atomic<long long> viol_cnt{0}, box_checks{0};
            mutex rep_mtx;
            string first_msg;
            vector<thread> ths;
            for (int th = 0; th < n_threads; ++th) {
                ths.emplace_back([&]() {
                    long long lc = 0;
                    auto rec = [&](const string& msg) {
                        viol_cnt.fetch_add(1);
                        lock_guard<mutex> lk(rep_mtx);
                        if (first_msg.empty()) first_msg = msg;
                    };
                    while (true) {
                        int idx = next_i.fetch_add(1);
                        if (idx >= nsets) break;
                        const vector<int>& T = sets[idx];
                        vector<vector<int>> perms;
                        {
                            vector<int> p = T;
                            sort(p.begin(), p.end());
                            do { perms.push_back(p); } while (next_permutation(p.begin(), p.end()));
                        }
                        int nperms = (int)perms.size();
                        struct EvalJ {
                            vector<BlockedClearedGridEngine::PointState> pre_h, post_h;
                            double f_jam, c_jam;
                        };
                        vector<vector<EvalJ>> evals(nperms, vector<EvalJ>(nmasks));
                        for (int pi = 0; pi < nperms; ++pi) {
                            for (int cm_T = 0; cm_T < nmasks; ++cm_T) {
                                int cm_p = 0;
                                for (int d = 0; d < M; ++d) {
                                    int pos = (int)(find(T.begin(), T.end(), perms[pi][d]) - T.begin());
                                    if (cm_T & (1 << pos)) cm_p |= (1 << d);
                                }
                                auto& ev = evals[pi][cm_T];
                                ev.f_jam = eng.eval_kirkwood(perms[pi].data(), M, K, cm_p, ObjMode::L2A_JAM,
                                                             &ev.pre_h, &ev.post_h);
                                ev.c_jam = eng.eval_point_comp_jam(ev.post_h.back(), perms[pi].data(), M, cm_p);
                            }
                        }

                        // Check h=0 (full union, pinned partial union, and every fixed mask) + h=1..M-2
                        auto verify_box_run = [&](const vector<int>& cur_S, int h,
                                                  const BlockedClearedGridEngine::BoxState& pref_box,
                                                  int cm_cur, bool is_u, int fmask_cur,
                                                  const vector<int>& matching_perms,
                                                  const vector<int>& matching_cm_Ts) {
                            int R = M - h;
                            vector<BlockedClearedGridEngine::BoxState> pre1, post1, pre2, post2;
                            if (R >= 2) {
                                auto b1 = pref_box;
                                eng.fast_1box_tail_tight(b1, cur_S.data(), M, h, K, cm_cur, is_u,
                                                         &pre1, &post1, true, fmask_cur);
                            }
                            eng.run_subset_dp_box(pref_box, cur_S.data(), M, h, K, cm_cur, is_u,
                                                  -1, -1, -1, -1, &pre2, &post2, true, fmask_cur);
                            double u1_f = (R >= 2) ? eng.eval_box_obj(post1.back(), cur_S.data(), M, cm_cur, is_u, ObjMode::L2A_JAM, fmask_cur) : 0.0;
                            double u2_f = eng.eval_box_obj(post2.back(), cur_S.data(), M, cm_cur, is_u, ObjMode::L2A_JAM, fmask_cur);
                            double u1_c = (R >= 2) ? eng.eval_box_comp_jam_ub(post1.back(), cur_S.data(), M, cm_cur, is_u, fmask_cur) : 0.0;
                            double u2_c = eng.eval_box_comp_jam_ub(post2.back(), cur_S.data(), M, cm_cur, is_u, fmask_cur);

                            // Stage 3 pair-split on strongest interfering pair when R >= 2
                            int pu = -1, pv = -1;
                            double best_s = 0.0;
                            for (int a = h; a < M; ++a)
                                for (int b = a + 1; b < M; ++b) {
                                    double s = max(eng.S_CELL[cur_S[a]][cur_S[b]], eng.S_CELL[cur_S[b]][cur_S[a]]);
                                    if (s > best_s) { best_s = s; pu = a; pv = b; }
                                }
                            double u3_f = u2_f, u3_c = u2_c;
                            if (R >= 2 && pu >= 0) {
                                auto s3a = eng.run_subset_dp_box(pref_box, cur_S.data(), M, h, K, cm_cur, is_u,
                                                                 pu, pv, -1, -1, nullptr, nullptr, true, fmask_cur);
                                auto s3b = eng.run_subset_dp_box(pref_box, cur_S.data(), M, h, K, cm_cur, is_u,
                                                                 pv, pu, -1, -1, nullptr, nullptr, true, fmask_cur);
                                u3_f = max(eng.eval_box_obj(s3a, cur_S.data(), M, cm_cur, is_u, ObjMode::L2A_JAM, fmask_cur),
                                           eng.eval_box_obj(s3b, cur_S.data(), M, cm_cur, is_u, ObjMode::L2A_JAM, fmask_cur));
                                u3_c = max(eng.eval_box_comp_jam_ub(s3a, cur_S.data(), M, cm_cur, is_u, fmask_cur),
                                           eng.eval_box_comp_jam_ub(s3b, cur_S.data(), M, cm_cur, is_u, fmask_cur));
                            }

                            for (int pi : matching_perms) {
                                int inv_map[BlockedClearedGridEngine::MAX_M];
                                for (int b = 0; b < M; ++b) {
                                    inv_map[b] = (int)(find(perms[pi].begin(), perms[pi].end(), cur_S[b]) - perms[pi].begin());
                                }
                                for (int cm_T : matching_cm_Ts) {
                                    const auto& ev = evals[pi][cm_T];
                                    string comp; double lb, tv, ub, mag;
                                    for (int cyc = 0; cyc < K; ++cyc) {
                                        if (R >= 2) {
                                            lc++;
                                            if (!check_jam_enclosure(eng, pre1[cyc], ev.pre_h[cyc], inv_map, M, TOL, comp, lb, tv, ub, mag))
                                                rec("Stage1 pre " + comp + " mag=" + to_string(mag));
                                            lc++;
                                            if (!check_jam_enclosure(eng, post1[cyc], ev.post_h[cyc], inv_map, M, TOL, comp, lb, tv, ub, mag))
                                                rec("Stage1 post " + comp + " mag=" + to_string(mag));
                                        }
                                        lc++;
                                        if (!check_jam_enclosure(eng, pre2[cyc], ev.pre_h[cyc], inv_map, M, TOL, comp, lb, tv, ub, mag))
                                            rec("Stage2 pre " + comp + " mag=" + to_string(mag));
                                        lc++;
                                        if (!check_jam_enclosure(eng, post2[cyc], ev.post_h[cyc], inv_map, M, TOL, comp, lb, tv, ub, mag))
                                            rec("Stage2 post " + comp + " mag=" + to_string(mag));
                                    }
                                    if (R >= 2 && ev.f_jam > u1_f + TOL) rec("Stage1 F_jam viol");
                                    if (R >= 2 && ev.c_jam > u1_c + TOL) rec("Stage1 C_jam viol");
                                    if (ev.f_jam > u2_f + TOL) rec("Stage2 F_jam viol");
                                    if (ev.c_jam > u2_c + TOL) rec("Stage2 C_jam viol");
                                    if (ev.f_jam > u3_f + TOL) rec("Stage3 F_jam viol");
                                    if (ev.c_jam > u3_c + TOL) rec("Stage3 C_jam viol");
                                }
                            }
                        };

                        auto fresh = eng.fresh_box(M);
                        vector<int> all_perms(nperms), all_masks(nmasks);
                        iota(all_perms.begin(), all_perms.end(), 0);
                        iota(all_masks.begin(), all_masks.end(), 0);

                        // 1) Root full union_clear over all 2^M masks
                        verify_box_run(T, 0, fresh, 0, true, (1 << M) - 1, all_perms, all_masks);

                        // 2) Root pinned partial union_clear (if M >= 3: pin T[0] cleared, pin T[1] uncleared, rest free!)
                        if (M >= 3) {
                            int pin_clr_bit = 1 << 0;
                            int free_bits = ((1 << M) - 1) & ~((1 << 0) | (1 << 1));
                            vector<int> pin_masks;
                            for (int cm_T = 0; cm_T < nmasks; ++cm_T) {
                                if ((cm_T & (1 << 0)) && !(cm_T & (1 << 1))) pin_masks.push_back(cm_T);
                            }
                            verify_box_run(T, 0, fresh, pin_clr_bit, true, free_bits, all_perms, pin_masks);
                        }

                        // 3) All fixed masks at h=0 and h=1..M-2
                        for (int cm_T = 0; cm_T < nmasks; ++cm_T) {
                            verify_box_run(T, 0, fresh, cm_T, false, 0, all_perms, {cm_T});
                        }
                        if (M >= 3) {
                            // Also check every depth h=1 prefix across all fixed masks
                            for (int first = 0; first < M; ++first) {
                                vector<int> cur_S = T;
                                swap(cur_S[0], cur_S[first]);
                                sort(cur_S.begin() + 1, cur_S.end());
                                auto pref = fresh;
                                eng.exact_step_box(cur_S.data(), M, 0, pref);
                                vector<int> mp;
                                for (int pi = 0; pi < nperms; ++pi) if (perms[pi][0] == cur_S[0]) mp.push_back(pi);
                                for (int cm_T = 0; cm_T < nmasks; ++cm_T) {
                                    int cm_cur = 0;
                                    for (int d = 0; d < M; ++d) {
                                        int pos = (int)(find(T.begin(), T.end(), cur_S[d]) - T.begin());
                                        if (cm_T & (1 << pos)) cm_cur |= (1 << d);
                                    }
                                    verify_box_run(cur_S, 1, pref, cm_cur, false, 0, mp, {cm_T});
                                }
                            }
                        }
                    }
                    box_checks.fetch_add(lc);
                });
            }
            for (auto& th : ths) th.join();
            double dt = chrono::duration<double>(chrono::high_resolution_clock::now() - t0).count();
            jam_viol.fetch_add(viol_cnt.load());
            cout << left << setw(28) << cfg.name << right
                 << " |A|=" << setw(2) << eng.Na << " |G|=" << eng.sym_act.size()
                 << " M=" << M << " K=" << K
                 << " sets=" << setw(4) << nsets
                 << " chk=" << setw(9) << box_checks.load()
                 << " viol=" << setw(4) << viol_cnt.load()
                 << " (" << fixed << setprecision(2) << dt << "s)\n";
            if (!first_msg.empty()) cout << "  FIRST VIOL: " << first_msg << "\n";
        }
    }
    cout << "PART 4a JAM ENCLOSURE TOTAL VIOLATIONS = " << jam_viol.load() << "\n";

    // Part 4b: End-to-end BnB vs Brute Force under ObjMode::L2A_JAM
    vector<BenchCfg> jam_benches = quick
        ? vector<BenchCfg>{
              {"4x3 unblk M=3 K=4 [JAM]", 4, 3, {}, 3, 4, ObjMode::L2A_JAM, true},
              {"4x3 asym2 M=3 K=4 [JAM]", 4, 3, {cid(0,1,3), cid(2,2,3)}, 3, 4, ObjMode::L2A_JAM, true},
              {"5x5 ctr1 M=4 K=4 [JAM]",  5, 5, {cid(2,2,5)}, 4, 4, ObjMode::L2A_JAM, true},
          }
        : vector<BenchCfg>{
              {"4x3 unblk M=3 K=4 [JAM]", 4, 3, {}, 3, 4, ObjMode::L2A_JAM, true},
              {"4x3 asym2 M=3 K=4 [JAM]", 4, 3, {cid(0,1,3), cid(2,2,3)}, 3, 4, ObjMode::L2A_JAM, true},
              {"5x4 unblk M=4 K=3 [JAM]", 5, 4, {}, 4, 3, ObjMode::L2A_JAM, true},
              {"5x5 ctr1 M=4 K=4 [JAM]",  5, 5, {cid(2,2,5)}, 4, 4, ObjMode::L2A_JAM, true},
          };

    for (const auto& bc : jam_benches) {
        BlockedClearedGridEngine eng(bc.L, bc.W, bc.blocked);
        auto bnb_u1 = run_full_bnb(eng, bc.M, bc.K, bc.obj, 1);
        auto bnb_u2 = run_full_bnb(eng, bc.M, bc.K, bc.obj, 2);
        auto bnb_nu = run_full_bnb(eng, bc.M, bc.K, bc.obj, 0);
        assert(fabs(bnb_u1.best_f - bnb_nu.best_f) < 1e-12);
        assert(fabs(bnb_u2.best_f - bnb_nu.best_f) < 1e-12);
        auto bf = run_brute_force(eng, bc.M, bc.K, bc.obj);
        double diff = fabs(bnb_u2.best_f - bf.best_f);
        if (diff > 1e-12) bnb_mismatch++;
        cout << "\n" << bc.name << " (|A|=" << eng.Na << ", |G_B|=" << eng.sym_act.size()
             << ", canon_sets=" << bnb_u2.canon_sets << ")\n";
        cout << fixed << setprecision(6)
             << "  BnB+u1box : F*=" << bnb_u1.best_f
             << " union_pruned=" << bnb_u1.union_pruned_sets << "/" << bnb_u1.canon_sets
             << " (" << setprecision(1) << (100.0 * bnb_u1.union_pruned_sets / bnb_u1.canon_sets) << "%)"
             << " leaves=" << bnb_u1.bnb_leaves << " t=" << setprecision(3) << bnb_u1.elapsed_s << "s\n";
        cout << fixed << setprecision(6)
             << "  BnB+ufull : F*=" << bnb_u2.best_f
             << " union_pruned=" << bnb_u2.union_pruned_sets << "/" << bnb_u2.canon_sets
             << " (" << setprecision(1) << (100.0 * bnb_u2.union_pruned_sets / bnb_u2.canon_sets) << "%)"
             << " leaves=" << bnb_u2.bnb_leaves << " t=" << setprecision(3) << bnb_u2.elapsed_s << "s\n";
        cout << fixed << setprecision(6)
             << "  BnB-noun  : F*=" << bnb_nu.best_f
             << " leaves=" << bnb_nu.bnb_leaves << " t=" << setprecision(3) << bnb_nu.elapsed_s << "s\n";
        cout << "  Opt layout: " << fmt_sol(eng, bnb_u2.best_order, bnb_u2.best_cm) << "\n";
        cout << fixed << setprecision(6)
             << "  BruteForce: F*=" << bf.best_f
             << " leaves=" << bf.bnb_leaves << " t=" << setprecision(3) << bf.elapsed_s << "s"
             << " |BnB-BF|=" << scientific << setprecision(2) << diff << fixed
             << (diff <= 1e-12 ? " [MATCH]" : " [MISMATCH!]") << "\n";
    }

    auto T1 = chrono::high_resolution_clock::now();
    cout << "\nHarness 2 finished in " << fixed << setprecision(2)
         << chrono::duration<double>(T1 - T0).count() << "s. (reg_viol=" << reg_viol
         << ", enclosure_viol=" << global_viol.load()
         << ", jam_viol=" << jam_viol.load()
         << ", bnb_mismatch=" << bnb_mismatch << ")\n";
    return (reg_viol == 0 && global_viol.load() == 0 && jam_viol.load() == 0 && bnb_mismatch == 0) ? 0 : 1;
}
