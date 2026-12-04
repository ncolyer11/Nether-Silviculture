// Cross-grid comparison of Light vs Pairs+Kirkwood vs Exact 2^M optimal layouts (Appendix B).

#include "kirkwood_ibp.hpp"

#include <algorithm>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace std;
using namespace silviculture;

void run_case(int L, int W, int M, int K, int top_n = 1000000) {
    auto sets = gen_canonical_grid(L, W, M);
    vector<pair<double, vector<int>>> ranked;
    ranked.reserve(sets.size());
    for (const auto& S : sets) ranked.push_back({eval_light_grid(L, W, S.data(), M, K).fungi, S});
    sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    int lim = min(top_n, (int)ranked.size());

    double bl = -1, bk = -1, be = -1;
    vector<int> blp, bkp, bep;
    for (int i = 0; i < lim; ++i) {
        vector<int> p = ranked[i].second;
        do {
            double vl = eval_light_grid(L, W, p.data(), M, K).fungi;
            double vk = eval_kirkwood_grid(L, W, p.data(), M, K).fungi;
            double ve = eval_exact_grid(L, W, p.data(), M, K).fungi;
            if (vl > bl) { bl = vl; blp = p; }
            if (vk > bk) { bk = vk; bkp = p; }
            if (ve > be) { be = ve; bep = p; }
        } while (next_permutation(p.begin(), p.end()));
    }
    auto same_set = [](vector<int> a, vector<int> b) {
        sort(a.begin(), a.end());
        sort(b.begin(), b.end());
        return a == b;
    };
    int tie_sets_light = 0, near_sets_light = 0;
    for (int i = 0; i < lim; ++i) {
        vector<int> p = ranked[i].second;
        double mx = -1;
        do {
            mx = max(mx, eval_light_grid(L, W, p.data(), M, K).fungi);
        } while (next_permutation(p.begin(), p.end()));
        if (mx >= bl - 1e-9) tie_sets_light++;
        if (mx >= bl * 0.999) near_sets_light++;
    }
    cout << fixed << setprecision(6);
    cout << L << "x" << W << " M=" << M << " K=" << K << " (checked " << lim << "/" << sets.size() << "):\n";
    cout << "  LIGHT: opt=" << bl << " exact_at_light=" << eval_exact_grid(L, W, blp.data(), M, K).fungi
         << " ties=" << tie_sets_light << " within_0.1%=" << near_sets_light << "\n";
    cout << "  KIRK : opt=" << bk << " exact_at_kirk=" << eval_exact_grid(L, W, bkp.data(), M, K).fungi
         << " same_set_as_exact=" << same_set(bkp, bep) << "\n";
    cout << "  EXACT: opt=" << be << " same_set_light_vs_exact=" << same_set(blp, bep) << "\n";
}

int main() {
    run_case(4, 3, 3, 4);
    run_case(4, 3, 4, 4);
    run_case(4, 4, 4, 4);
    run_case(5, 5, 4, 4);
    run_case(5, 5, 5, 4, 300);
    return 0;
}
