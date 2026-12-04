"""Minimal reference implementations for expected crimson fungi and bone meal
on an uncleared nylium platform (Java Edition rules, 9 draws per firing).
"""


def active_cells(L, W, blocked=()):
    """Return unblocked (row, col) cells on an L x W platform."""
    blocked_set = set(blocked)
    return [(r, c) for r in range(L) for c in range(W) if (r, c) not in blocked_set]


def draw_prob(target, cell):
    """Single-draw probability that bone-mealing `target` hits `cell`."""
    dr, dc = abs(target[0] - cell[0]), abs(target[1] - cell[1])
    return ((3 - dr) * (3 - dc)) / 81.0 if dr <= 2 and dc <= 2 else 0.0


def crimson_light(L, W, targets, cycles, blocked=()):
    """Uncorrelated single-cell marginal estimate (Light)."""
    cells = active_cells(L, W, blocked)
    Q = {x: 1.0 for x in cells}
    bm = 0.0
    for _ in range(cycles):
        for td in targets:
            qt = Q[td]
            bm += qt
            Q_next = {}
            for x in cells:
                s = 1.0 - (1.0 - draw_prob(td, x)) ** 9
                Q_next[x] = Q[x] * (1.0 - s) if x == td else Q[x] - s * qt * Q[x]
            Q = Q_next
    return sum(1.0 - Q[x] for x in cells) / 9.0, bm


def crimson_kirkwood(L, W, targets, cycles, blocked=()):
    """Correlated Pairs + Frechet-clipped Kirkwood closure for crimson fungi."""
    cells = active_cells(L, W, blocked)
    M = len(targets)
    Q = {x: 1.0 for x in cells}
    P = [{x: 1.0 for x in cells} for _ in range(M)]  # P[e][x] = Q({x, targets[e]})
    bm = 0.0
    for _ in range(cycles):
        for d, td in enumerate(targets):
            bm += Q[td]
            Q0, P0 = Q, [pe.copy() for pe in P]
            p_td = draw_prob(td, td)
            Q = {x: Q0[x] - (1.0 - (1.0 - draw_prob(td, x)) ** 9) * P0[d][x] for x in cells}
            P[d] = {x: Q[td] if x == td else (1.0 - draw_prob(td, x) - p_td) ** 9 * P0[d][x] for x in cells}
            for e, te in enumerate(targets):
                if e == d:
                    continue
                pte = draw_prob(td, te)
                for x in cells:
                    if x == te:
                        P[e][x] = Q[te]
                    elif x == td:
                        P[e][x] = ((1.0 - p_td - pte) ** 9) * P0[e][td]
                    else:
                        qx, qte, qtd = Q0[x], Q0[te], Q0[td]
                        qxe, qxd, qed = P0[e][x], P0[d][x], P0[e][td]
                        raw = (qxe * qxd * qed) / (qx * qte * qtd) if qx * qte * qtd > 1e-15 else 0.0
                        lo = max(0.0, qxe + qxd - qx, qxe + qed - qte, qxd + qed - qtd)
                        kap = max(lo, min(min(qxe, qxd, qed), raw))
                        alpha = 1.0 - (1.0 - draw_prob(td, x) - pte) ** 9
                        P[e][x] = P0[e][x] - alpha * kap
    return sum(1.0 - Q[x] for x in cells) / 9.0, bm


def crimson_exact(L, W, targets, cycles, blocked=()):
    """Exact 2^M subset-emptiness recursion for crimson fungi and bone meal."""
    cells = active_cells(L, W, blocked)
    M = len(targets)
    t_idx = {t: i for i, t in enumerate(targets)}
    Q = {x: [1.0] * (1 << M) for x in cells}  # Q[x][mask] = P(x & mask targets empty)
    bm = 0.0
    for _ in range(cycles):
        for d, td in enumerate(targets):
            db = 1 << d
            bm += Q[td][db]
            pt = [draw_prob(td, te) for te in targets]
            Q0 = {x: row[:] for x, row in Q.items()}
            for x in cells:
                px = draw_prob(td, x)
                ix = t_idx.get(x, -1)
                for m in range(1 << M):
                    pS = sum(pt[e] for e in range(M) if (m >> e) & 1)
                    if ix == -1 or not ((m >> ix) & 1):
                        pS += px
                    Q[x][m] = Q0[x][m] - (1.0 - (1.0 - pS) ** 9) * Q0[x][m | db]
    return sum(1.0 - Q[x][0] for x in cells) / 9.0, bm


if __name__ == "__main__":
    for label, L, W, disp, K in [
        ("Paper 01 Ex A (5x5, M=2, K=3)", 5, 5, [(2, 2), (1, 3)], 3),
        ("Paper 01 Ex B (6x5, M=3, K=4)", 6, 5, [(1, 1), (2, 3), (4, 2)], 4),
    ]:
        print(label)
        print("  crimson_light   :", tuple(round(v, 4) for v in crimson_light(L, W, disp, K)))
        print("  crimson_kirkwood:", tuple(round(v, 4) for v in crimson_kirkwood(L, W, disp, K)))
        print("  crimson_exact   :", tuple(round(v, 4) for v in crimson_exact(L, W, disp, K)))
