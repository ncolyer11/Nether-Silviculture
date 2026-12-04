import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TRACE_PATH = REPO / "research" / "python" / "data" / "m3_4x3_k1_trace.json"
SVG_PATH = REPO / "shared" / "figures" / "bnb_full_tree_4x3_M3_K1.svg"
PNG_PATH = REPO / "shared" / "figures" / "bnb_full_tree_4x3_M3_K1.png"

data = json.load(open(TRACE_PATH))
nodes = data["nodes"]

BG = "#0d1117"
PANEL = "#161b22"
BORDER = "#30363d"
TEXT = "#e6edf3"
MUTED = "#8b949e"
CYAN = "#58a6ff"
GREEN = "#39d353"
AMBER = "#d29922"
RED = "#f85149"
SLATE_LEAF = "#7d8590"

def blend_hex(fg_hex, bg_hex, alpha):
    fr, fg, fb = int(fg_hex[1:3], 16), int(fg_hex[3:5], 16), int(fg_hex[5:7], 16)
    br, bg_, bb = int(bg_hex[1:3], 16), int(bg_hex[3:5], 16), int(bg_hex[5:7], 16)
    r = int(round(fr * alpha + br * (1 - alpha)))
    g = int(round(fg * alpha + bg_ * (1 - alpha)))
    b = int(round(fb * alpha + bb * (1 - alpha)))
    return f"#{r:02x}{g:02x}{b:02x}"

FILL_OPEN_0 = blend_hex(CYAN, PANEL, 0.14)
FILL_OPEN_1 = blend_hex(CYAN, PANEL, 0.12)
FILL_PRUNED = blend_hex(RED, BG, 0.24)
FILL_LEAF_SUB = blend_hex("#30363d", BG, 0.72)
FILL_LEAF_INC = blend_hex(AMBER, BG, 0.24)
FILL_LEAF_OPT = blend_hex(GREEN, BG, 0.28)
FILL_OPT_PATH = blend_hex(GREEN, BG, 0.18)

def esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

def fmt_coord(rc):
    return f"({rc[0]},{rc[1]})"

def draw_x_badge(cx, cy, r=7.0):
    d = r * 0.44
    return (
        f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{RED}" stroke="{BG}" stroke-width="1.2"/>'
        f'<line x1="{cx-d:.1f}" y1="{cy-d:.1f}" x2="{cx+d:.1f}" y2="{cy+d:.1f}" stroke="#ffffff" stroke-width="1.8" stroke-linecap="round"/>'
        f'<line x1="{cx-d:.1f}" y1="{cy+d:.1f}" x2="{cx+d:.1f}" y2="{cy-d:.1f}" stroke="#ffffff" stroke-width="1.8" stroke-linecap="round"/>'
    )

def draw_star_badge(cx, cy, r=8.5):
    pts = []
    for k in range(10):
        ang = -math.pi / 2 + k * math.pi / 5
        rad = r * 0.74 if k % 2 == 0 else r * 0.33
        pts.append(f"{cx + rad * math.cos(ang):.1f},{cy + rad * math.sin(ang):.1f}")
    return (
        f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{GREEN}" stroke="{BG}" stroke-width="1.3"/>'
        f'<polygon points="{" ".join(pts)}" fill="{BG}"/>'
    )

def draw_up_badge(cx, cy, r=6.8):
    pts = f"{cx:.1f},{cy-4.0:.1f} {cx-3.6:.1f},{cy+2.8:.1f} {cx+3.6:.1f},{cy+2.8:.1f}"
    return (
        f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{AMBER}" stroke="{BG}" stroke-width="1.2"/>'
        f'<polygon points="{pts}" fill="{BG}"/>'
    )

def draw_4x3_grid_svg(x0, y0, cell, coords, title, subtitle, accent=CYAN, order_labels=None, title_sz=15, sub_sz=13, cell_sz=13):
    out = []
    w = cell * 3
    h = cell * 4
    out.append(f'<text x="{x0 + w/2}" y="{y0 - 9}" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="{title_sz}" font-weight="bold">{esc(title)}</text>')
    coord_set = {tuple(c): idx for idx, c in enumerate(coords)}
    disp_fill = blend_hex(accent, PANEL, 0.38)
    for r in range(4):
        for c in range(3):
            cx = x0 + c * cell
            cy = y0 + r * cell
            if (r, c) in coord_set:
                idx = coord_set[(r, c)]
                lbl = str(order_labels[idx]) if order_labels else f"D{idx+1}"
                out.append(f'<rect x="{cx+1}" y="{cy+1}" width="{cell-2}" height="{cell-2}" rx="3" fill="{disp_fill}" stroke="{accent}" stroke-width="2"/>')
                out.append(f'<text x="{cx + cell/2}" y="{cy + cell/2 + cell_sz*0.36:.1f}" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="{cell_sz}" font-weight="bold">{lbl}</text>')
            else:
                hits = sum(1 for dr, dc in coords if abs(dr - r) <= 2 and abs(dc - c) <= 2)
                op = min(0.24, 0.06 * hits)
                cfill = blend_hex(accent, BG, op)
                out.append(f'<rect x="{cx}" y="{cy}" width="{cell}" height="{cell}" fill="{cfill}" stroke="{BORDER}" stroke-width="1"/>')
    out.append(f'<rect x="{x0}" y="{y0}" width="{w}" height="{h}" fill="none" stroke="{MUTED}" stroke-width="1.6"/>')
    if subtitle:
        out.append(f'<text x="{x0 + w/2}" y="{y0 + h + 17}" text-anchor="middle" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="{sub_sz}">{esc(subtitle)}</text>')
    return "\n".join(out)

by_id = {n["id"]: n for n in nodes}
children = {n["id"]: [] for n in nodes}
h0_nodes = []
for n in nodes:
    if n["parent_id"] == -1:
        h0_nodes.append(n["id"])
    else:
        children[n["parent_id"]].append(n["id"])

opt_set_idx = [n["set_idx"] for n in nodes if n["is_global_opt"]][0]
opt_leaf_id = [n["id"] for n in nodes if n["is_global_opt"]][0]
# Trace exact path from h=0 to green optimal leaf
opt_path_ids = set()
cur = opt_leaf_id
while cur != -1:
    opt_path_ids.add(cur)
    cur = by_id[cur]["parent_id"]
opt_subtree_ids = {n["id"] for n in nodes if n["set_idx"] == opt_set_idx}

# Assign widths across ALL 60 canonical sets (174 terminal nodes: 17@d0 + 101@d1 + 56@d2)
W_IMG, H_IMG = 6800, 2400
TREE_LEFT = 225
TREE_RIGHT = W_IMG - 60
AVAIL_W = TREE_RIGHT - TREE_LEFT  # 6515 px

def slot_width(nid):
    n = by_id[nid]
    ch = children[nid]
    if not ch:
        if n["depth"] == 0:
            return 34.0
        elif n["depth"] == 1:
            return 28.0
        else:
            return 27.0
    return sum(slot_width(c) for c in ch)

GAP_H0 = 12.0
raw_widths = [slot_width(nid) for nid in h0_nodes]
scale = (AVAIL_W - GAP_H0 * (len(h0_nodes) - 1)) / sum(raw_widths)

node_x, node_y, node_box_dims = {}, {}, {}
stagger = {"h0_pr": 0, "h0_op": 0, "h1_pr": 0, "h1_op": 0, "h2": 0}

Y_ROOT = 355
Y_H0_OPEN_TIERS = [575, 652]
Y_H0_PRUNED_TIERS = [748, 822]
Y_H1_OPEN_TIERS = [1110, 1166]
Y_H1_PRUNED_TIERS = [1235, 1290, 1345]
Y_H2_SUB_TIERS = [1655, 1715, 1775]
Y_H2_OPT = 1908

def assign_pos(nid, x0):
    n = by_id[nid]
    ch = children[nid]
    if not ch:
        w = slot_width(nid) * scale
        cx = x0 + w / 2.0
        node_x[nid] = cx
        d = n["depth"]
        if d == 0:
            t = stagger["h0_pr"] % 2
            stagger["h0_pr"] += 1
            node_y[nid] = Y_H0_PRUNED_TIERS[t]
            node_box_dims[nid] = (78, 56)
        elif d == 1:
            t = stagger["h1_pr"] % 3
            stagger["h1_pr"] += 1
            node_y[nid] = Y_H1_PRUNED_TIERS[t]
            node_box_dims[nid] = (68, 40)
        else:
            if n["is_global_opt"]:
                node_y[nid] = Y_H2_OPT
                node_box_dims[nid] = (108, 48)
            else:
                t = stagger["h2"] % 3
                stagger["h2"] += 1
                node_y[nid] = Y_H2_SUB_TIERS[t]
                node_box_dims[nid] = (74, 42)
        return x0 + w

    cur_x = x0
    cxs = []
    for c in ch:
        cur_x = assign_pos(c, cur_x)
        cxs.append(node_x[c])
    cx = (cxs[0] + cxs[-1]) / 2.0
    node_x[nid] = cx
    d = n["depth"]
    if d == 0:
        t = stagger["h0_op"] % 2
        stagger["h0_op"] += 1
        node_y[nid] = Y_H0_OPEN_TIERS[t]
        node_box_dims[nid] = (106, 62)
    else:
        t = stagger["h1_op"] % 2
        stagger["h1_op"] += 1
        node_y[nid] = Y_H1_OPEN_TIERS[t]
        node_box_dims[nid] = (68, 42)
    return cur_x

cur_x = TREE_LEFT
for nid in h0_nodes:
    cur_x = assign_pos(nid, cur_x)
    cur_x += GAP_H0

ROOT_X = (TREE_LEFT + TREE_RIGHT) / 2.0
ROOT_W, ROOT_H = 740, 74

# Overlap check
all_boxes = [("root", ROOT_X, Y_ROOT, ROOT_W, ROOT_H)]
for nid in node_x:
    bw, bh = node_box_dims[nid]
    all_boxes.append((f"n_{nid}_d{by_id[nid]['depth']}", node_x[nid], node_y[nid], bw, bh))

overlaps = []
for i in range(len(all_boxes)):
    l1, x1, y1, w1, h1 = all_boxes[i]
    for j in range(i + 1, len(all_boxes)):
        l2, x2, y2, w2, h2 = all_boxes[j]
        if abs(x1 - x2) < (w1 + w2) / 2.0 - 0.5 and abs(y1 - y2) < (h1 + h2) / 2.0 - 0.5:
            overlaps.append((l1, l2, x1, y1, x2, y2))

print(f"Total boxes checked: {len(all_boxes)}, Overlaps found: {len(overlaps)}")
for o in overlaps[:15]:
    print("  OVERLAP:", o)

svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W_IMG}" height="{H_IMG}">']
svg.append(f'<rect width="{W_IMG}" height="{H_IMG}" fill="{BG}"/>')

# Depth guide bands
bands = [
    (295, 425, "ROOT", "Full Search Space", "60 D2 sets × 6 orders = 360", TEXT),
    (495, 895, "h = 0", "Layout Set Bound", "43 open  |  17 red pruned", CYAN),
    (1065, 1405, "h = 1", "1st Dispenser Fired", "28 open  |  101 red pruned", CYAN),
    (1585, 1835, "h = 2", "Evaluated Leaves", "55 suboptimal evaluated", SLATE_LEAF),
    (1855, 2005, "OPTIMAL", "Unique Global Max F*", "1 leaf: (3,1)→(1,2)→(0,0)", GREEN),
]
for y1, y2, tag, tb, sb, col in bands:
    bfill = blend_hex(GREEN, BG, 0.07) if tag == "OPTIMAL" else blend_hex(PANEL, BG, 0.55 if tag in ("h = 0", "h = 2") else 0.25)
    svg.append(f'<rect x="20" y="{y1}" width="{W_IMG - 40}" height="{y2 - y1}" rx="10" fill="{bfill}" stroke="{BORDER}" stroke-width="1"/>')
    ym = (y1 + y2) / 2.0
    svg.append(f'<text x="40" y="{ym - 14:.1f}" fill="{col}" font-family="DejaVu Sans, sans-serif" font-size="21" font-weight="bold">{esc(tag)}</text>')
    svg.append(f'<text x="40" y="{ym + 10:.1f}" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="13.5" font-weight="bold">{esc(tb)}</text>')
    svg.append(f'<text x="40" y="{ym + 29:.1f}" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="12">{esc(sb)}</text>')

# Header Banner
svg.append(f'<rect x="20" y="18" width="{W_IMG - 40}" height="258" rx="14" fill="{PANEL}" stroke="{BORDER}" stroke-width="2"/>')
svg.append(f'<text x="52" y="70" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="35" font-weight="bold">Complete Branch-and-Bound Tree (Kirkwood Solver) — 4×3 Crimson, M = 3 Dispensers, K = 1 Cycle</text>')
svg.append(f'<text x="52" y="104" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="18.5">Every single node of all 60 D2-canonical sets drawn individually (246 nodes total, starting F_inc = 0): real dispenser overlap prunes 118 branches in RED and leaves 1 unique GREEN optimum</text>')

stats_cards = [
    ("360", "Total Firing Orders", "(60 D2-canonical sets × 6)", CYAN),
    ("17 + 101", "Early-Stop Red Cuts", "17 @ h=0  +  101 @ h=1", RED),
    ("56 (15.6%)", "Evaluated Leaves", "Exact Kirkwood evaluations", AMBER),
    ("0.864391", "Unique Global Optimum", "(3,1)→(1,2)→(0,0) in Set #35", GREEN),
]
sx = 52
for val, lbl, subl, col in stats_cards:
    cw = 320
    svg.append(f'<rect x="{sx}" y="128" width="{cw}" height="122" rx="10" fill="{blend_hex(col, BG, 0.11)}" stroke="{col}" stroke-width="1.8"/>')
    svg.append(f'<text x="{sx + 16}" y="170" fill="{col}" font-family="DejaVu Sans, sans-serif" font-size="28" font-weight="bold">{esc(val)}</text>')
    svg.append(f'<text x="{sx + 16}" y="201" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="16" font-weight="bold">{esc(lbl)}</text>')
    svg.append(f'<text x="{sx + 16}" y="226" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="13.5">{esc(subl)}</text>')
    sx += cw + 18

# Legend
lx0 = 1430
svg.append(f'<rect x="{lx0}" y="128" width="1760" height="122" rx="10" fill="{BG}" stroke="{BORDER}" stroke-width="1.5"/>')
svg.append(f'<text x="{lx0 + 20}" y="156" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="16.5" font-weight="bold">Visual Key (Read Any Node in Isolation)</text>')
leg_items = [
    (lx0 + 22, 174, FILL_OPEN_1, CYAN, "Open Branch (U_h ≥ F_inc)", "Expands downward", None),
    (lx0 + 370, 174, FILL_PRUNED, RED, "Red Pruned Node (U_h < F_inc)", "Stops early — 0 children tested", "x"),
    (lx0 + 750, 174, FILL_LEAF_INC, AMBER, "New Record Leaf (F > F_inc)", "Raises cutoff F_inc", "up"),
    (lx0 + 1100, 174, FILL_LEAF_SUB, BORDER, "Suboptimal Leaf", "Evaluated at bottom", None),
    (lx0 + 1410, 174, FILL_LEAF_OPT, GREEN, "Unique Optimal Leaf (F*)", "0.864391 max fungi", "star"),
]
for bx, by, fl, st, t1, t2, badge in leg_items:
    svg.append(f'<rect x="{bx}" y="{by}" width="30" height="23" rx="5" fill="{fl}" stroke="{st}" stroke-width="2"/>')
    if badge == "x":
        svg.append(draw_x_badge(bx + 28, by + 2, 6.2))
    elif badge == "up":
        svg.append(draw_up_badge(bx + 28, by + 2, 6.2))
    elif badge == "star":
        svg.append(draw_star_badge(bx + 28, by + 2, 6.8))
    svg.append(f'<text x="{bx + 42}" y="{by + 11}" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="13.5" font-weight="bold">{esc(t1)}</text>')
    svg.append(f'<text x="{bx + 42}" y="{by + 29}" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="12">{esc(t2)}</text>')
svg.append(f'<text x="{lx0 + 22}" y="234" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="13">Note how every layout on 4×3 overlaps: even inside Optimal Set #35, branch [(1,2)] prunes in RED at h=1 and only 1 of 6 orders achieves F* = 0.864391.</text>')

# Why 4x3 M=3 K=1 is crisp: Incumbent Board Progression strip + 2 side-by-side 4x3 boards on far right!
svg.append(f'<rect x="3220" y="128" width="2780" height="122" rx="10" fill="{BG}" stroke="{BORDER}" stroke-width="1.5"/>')
svg.append(f'<text x="3244" y="156" fill="{CYAN}" font-family="DejaVu Sans, sans-serif" font-size="16" font-weight="bold">Incumbent Layout Progression Across the 60-Set Scan (Best Board Found So Far)</text>')
snaps = [
    ([[0,0],[0,1],[0,2]], "#0: 0.7131", RED, ["3","2","1"]),
    ([[0,0],[0,1],[1,2]], "#2: 0.7850", AMBER, ["3","2","1"]),
    ([[0,0],[0,1],[2,2]], "#4: 0.8184", AMBER, ["2","3","1"]),
    ([[0,0],[0,2],[3,0]], "#13: 0.8364", AMBER, ["3","2","1"]),
    ([[0,0],[1,1],[3,0]], "#17: 0.8442", AMBER, ["3","1","2"]),
    ([[0,0],[1,2],[3,0]], "#19: 0.8572", CYAN, ["2","1","3"]),
    ([[0,0],[1,2],[3,1]], "#35: 0.8644*", GREEN, ["3","2","1"]),
]
bx_s = 3255
for idx_s, (bc, bsub, bcol, blb) in enumerate(snaps):
    svg.append(draw_4x3_grid_svg(bx_s, 162, 16, bc, "", bsub, accent=bcol, order_labels=blb, title_sz=11, sub_sz=11.5, cell_sz=10))
    if idx_s + 1 < len(snaps):
        ax1, ax2, ay = bx_s + 64, bx_s + 114, 194
        svg.append(f'<line x1="{ax1}" y1="{ay}" x2="{ax2}" y2="{ay}" stroke="{MUTED}" stroke-width="2"/>')
        svg.append(f'<polygon points="{ax2},{ay} {ax2-6},{ay-4} {ax2-6},{ay+4}" fill="{MUTED}"/>')
    bx_s += 135

# Also put concise Kirkwood-vs-Light note inside right side of that panel (x = 4230 .. 5960)
svg.append(f'<text x="4250" y="160" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="15.5" font-weight="bold">Why 4×3, M=3, K=1 Shows True Firing-Order Pruning</text>')
svg.append(f'<text x="4250" y="187" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="14">• Every dispenser target lies inside at least one neighbor’s 5×5 window on 4×3.</text>')
svg.append(f'<text x="4250" y="211" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="14">• Even on optimal Set #35, order scores span 0.8547–0.8644; only (3,1)→(1,2)→(0,0) wins.</text>')
svg.append(f'<text x="4250" y="235" fill="{GREEN}" font-family="DejaVu Sans, sans-serif" font-size="14" font-weight="bold">• Exact Subset-Box-IBP bounds all 360 permutations with 0 violations (6.4× leaf speedup).</text>')

# Two larger 4x3 comparison boards on far right of header
svg.append(draw_4x3_grid_svg(6120, 48, 40, [[0,0],[0,1],[0,2]], "First Tested: Set #0", "Best order: F = 0.7131", accent=RED, order_labels=["3","2","1"], title_sz=15.5, sub_sz=13.5, cell_sz=14))
svg.append(draw_4x3_grid_svg(6430, 48, 40, [[0,0],[1,2],[3,1]], "Optimum: Set #35", "1st (3,1)→2nd (1,2)→3rd (0,0)", accent=GREEN, order_labels=["3","2","1"], title_sz=15.5, sub_sz=13.5, cell_sz=14))

# Highlight Set #35 subtree box!
sub_xs = [node_x[nid] for nid in opt_subtree_ids]
sx_min, sx_max = min(sub_xs) - 56, max(sub_xs) + 56
svg.append(f'<rect x="{sx_min:.1f}" y="535" width="{sx_max - sx_min:.1f}" height="1462" rx="14" fill="{blend_hex(GREEN, BG, 0.055)}" stroke="{GREEN}" stroke-width="1.8" stroke-dasharray="8,6"/>')
svg.append(f'<rect x="{sx_min + 12:.1f}" y="1946" width="{sx_max - sx_min - 24:.1f}" height="40" rx="6" fill="{BG}" stroke="{GREEN}" stroke-width="1.2"/>')
svg.append(f'<text x="{(sx_min+sx_max)/2:.1f}" y="1963" text-anchor="middle" fill="{GREEN}" font-family="DejaVu Sans, sans-serif" font-size="11.5" font-weight="bold">SET #35 OPTIMAL SUBTREE</text>')
svg.append(f'<text x="{(sx_min+sx_max)/2:.1f}" y="1979" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="10.5">1 green optimum + 1 red cut @ h=1</text>')

# Edges first
def bezier(x1, y1, x2, y2, col, w=1.7, dashed=False):
    dy = y2 - y1
    c1y, c2y = y1 + dy * 0.45, y2 - dy * 0.45
    dash = ' stroke-dasharray="6,4"' if dashed else ''
    return f'<path d="M {x1:.1f},{y1:.1f} C {x1:.1f},{c1y:.1f} {x2:.1f},{c2y:.1f} {x2:.1f},{y2:.1f}" fill="none" stroke="{col}" stroke-width="{w}"{dash}/>'

root_b = Y_ROOT + ROOT_H / 2.0
for nid in h0_nodes:
    cx, cy = node_x[nid], node_y[nid]
    _, ch = node_box_dims[nid]
    st = by_id[nid]["status"]
    if st == "pruned":
        svg.append(bezier(ROOT_X, root_b, cx, cy - ch / 2.0, blend_hex(RED, BORDER, 0.78), w=1.7, dashed=True))
    elif nid in opt_path_ids:
        svg.append(bezier(ROOT_X, root_b, cx, cy - ch / 2.0, GREEN, w=3.0))
    else:
        svg.append(bezier(ROOT_X, root_b, cx, cy - ch / 2.0, blend_hex(CYAN, BORDER, 0.78), w=1.8))

for n in nodes:
    pid = n["parent_id"]
    if pid == -1:
        continue
    nid = n["id"]
    px, py = node_x[pid], node_y[pid]
    _, ph = node_box_dims[pid]
    cx, cy = node_x[nid], node_y[nid]
    _, ch = node_box_dims[nid]
    st = n["status"]
    if st == "pruned":
        svg.append(bezier(px, py + ph / 2.0, cx, cy - ch / 2.0, blend_hex(RED, BG, 0.85), w=1.7, dashed=True))
    elif nid in opt_path_ids:
        svg.append(bezier(px, py + ph / 2.0, cx, cy - ch / 2.0, GREEN, w=3.2))
    elif st == "leaf_incumbent":
        svg.append(bezier(px, py + ph / 2.0, cx, cy - ch / 2.0, AMBER, w=2.0))
    elif st == "leaf_subopt":
        svg.append(bezier(px, py + ph / 2.0, cx, cy - ch / 2.0, blend_hex(SLATE_LEAF, BG, 0.75), w=1.4))
    else:
        svg.append(bezier(px, py + ph / 2.0, cx, cy - ch / 2.0, blend_hex(CYAN, BG, 0.78), w=1.8))

# Draw Root
svg.append(f'<rect x="{ROOT_X - ROOT_W/2:.1f}" y="{Y_ROOT - ROOT_H/2:.1f}" width="{ROOT_W}" height="{ROOT_H}" rx="12" fill="{blend_hex(CYAN, PANEL, 0.18)}" stroke="{CYAN}" stroke-width="2.6"/>')
svg.append(f'<text x="{ROOT_X:.1f}" y="{Y_ROOT - 7:.1f}" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="22" font-weight="bold">4×3 Crimson Search Root — All 60 D2-Canonical 3-Dispenser Sets (K = 1)</text>')
svg.append(f'<text x="{ROOT_X:.1f}" y="{Y_ROOT + 19:.1f}" text-anchor="middle" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="15.5">360 total permutations scanned chronologically (Kirkwood solver, initial F_inc = 0.0000)</text>')

# Draw all 245 nodes
for n in nodes:
    nid = n["id"]
    x, y = node_x[nid], node_y[nid]
    w, h = node_box_dims[nid]
    d = n["depth"]
    st = n["status"]
    in_opt = nid in opt_path_ids
    if d == 0:
        S = n["S"]
        coords_s = f'{fmt_coord(S[0])}{fmt_coord(S[1])}'
        coords_s2 = f'{fmt_coord(S[2])}'
        if st == "pruned":
            svg.append(f'<rect x="{x - w/2:.1f}" y="{y - h/2:.1f}" width="{w}" height="{h}" rx="7" fill="{FILL_PRUNED}" stroke="{RED}" stroke-width="1.9"/>')
            svg.append(f'<text x="{x:.1f}" y="{y - 12:.1f}" text-anchor="middle" fill="#ff938b" font-family="DejaVu Sans, sans-serif" font-size="9.2" font-weight="bold">#{n["set_idx"]} • U0={n["ub"]:.3f}</text>')
            svg.append(f'<text x="{x:.1f}" y="{y + 3:.1f}" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold">{esc(coords_s)}</text>')
            svg.append(f'<text x="{x:.1f}" y="{y + 17:.1f}" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold">{esc(coords_s2)}</text>')
            svg.append(draw_x_badge(x + w/2 - 2, y - h/2 + 2, 6.2))
        else:
            fill = FILL_OPT_PATH if in_opt else FILL_OPEN_0
            stroke = GREEN if in_opt else CYAN
            tcol = GREEN if in_opt else CYAN
            svg.append(f'<rect x="{x - w/2:.1f}" y="{y - h/2:.1f}" width="{w}" height="{h}" rx="8" fill="{fill}" stroke="{stroke}" stroke-width="{2.6 if in_opt else 2.0}"/>')
            svg.append(f'<text x="{x:.1f}" y="{y - 12:.1f}" text-anchor="middle" fill="{tcol}" font-family="DejaVu Sans, sans-serif" font-size="9.5" font-weight="bold">Set #{n["set_idx"]} • U0={n["ub"]:.4f}</text>')
            svg.append(f'<text x="{x:.1f}" y="{y + 4:.1f}" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold">{esc(coords_s)}{esc(coords_s2)}</text>')
            svg.append(f'<text x="{x:.1f}" y="{y + 19:.1f}" text-anchor="middle" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="8.8">F_inc={n["f_inc"]:.4f}</text>')
            if in_opt:
                svg.append(draw_star_badge(x + w/2 - 2, y - h/2 + 2, 7.5))
    elif d == 1:
        placed = fmt_coord(n["prefix"][0])
        if st == "pruned":
            svg.append(f'<rect x="{x - w/2:.1f}" y="{y - h/2:.1f}" width="{w}" height="{h}" rx="6" fill="{FILL_PRUNED}" stroke="{RED}" stroke-width="1.8"/>')
            svg.append(f'<text x="{x:.1f}" y="{y - 2:.1f}" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="10.5" font-weight="bold">{esc(placed)}</text>')
            svg.append(f'<text x="{x:.1f}" y="{y + 12:.1f}" text-anchor="middle" fill="#ff938b" font-family="DejaVu Sans, sans-serif" font-size="9.2" font-weight="bold">U1={n["ub"]:.4f}</text>')
            svg.append(draw_x_badge(x + w/2 - 2, y - h/2 + 2, 6.2))
        else:
            fill = FILL_OPT_PATH if in_opt else FILL_OPEN_1
            stroke = GREEN if in_opt else CYAN
            svg.append(f'<rect x="{x - w/2:.1f}" y="{y - h/2:.1f}" width="{w}" height="{h}" rx="6" fill="{fill}" stroke="{stroke}" stroke-width="{2.3 if in_opt else 1.7}"/>')
            svg.append(f'<text x="{x:.1f}" y="{y - 2:.1f}" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="10.5" font-weight="bold">{esc(placed)}</text>')
            svg.append(f'<text x="{x:.1f}" y="{y + 12:.1f}" text-anchor="middle" fill="{GREEN if in_opt else MUTED}" font-family="DejaVu Sans, sans-serif" font-size="9.2">U1={n["ub"]:.4f}</text>')
    else:
        p1 = fmt_coord(n["prefix"][0])
        p2 = fmt_coord(n["prefix"][1])
        p3 = fmt_coord(n["prefix"][2])
        if n["is_global_opt"]:
            svg.append(f'<rect x="{x - w/2:.1f}" y="{y - h/2:.1f}" width="{w}" height="{h}" rx="8" fill="{FILL_LEAF_OPT}" stroke="{GREEN}" stroke-width="2.6"/>')
            svg.append(f'<text x="{x:.1f}" y="{y - 4:.1f}" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold">{esc(p1)}→{esc(p2)}→{esc(p3)}</text>')
            svg.append(f'<text x="{x:.1f}" y="{y + 14:.1f}" text-anchor="middle" fill="{GREEN}" font-family="DejaVu Sans, sans-serif" font-size="12" font-weight="bold">F* = {n["score"]:.6f}</text>')
            svg.append(draw_star_badge(x + w/2 - 2, y - h/2 + 2, 8.5))
        elif st == "leaf_incumbent":
            l1 = f'{p2.replace("(","").replace(")","")}→{p3.replace("(","").replace(")","")}'
            svg.append(f'<rect x="{x - w/2:.1f}" y="{y - h/2:.1f}" width="{w}" height="{h}" rx="6" fill="{FILL_LEAF_INC}" stroke="{AMBER}" stroke-width="1.9"/>')
            svg.append(f'<text x="{x:.1f}" y="{y - 2:.1f}" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="9.5" font-weight="bold">{esc(l1)}</text>')
            svg.append(f'<text x="{x:.1f}" y="{y + 12:.1f}" text-anchor="middle" fill="{AMBER}" font-family="DejaVu Sans, sans-serif" font-size="10" font-weight="bold">{n["score"]:.4f}</text>')
            svg.append(draw_up_badge(x + w/2 - 2, y - h/2 + 2, 5.8))
        else:
            l1 = f'{p2.replace("(","").replace(")","")}→{p3.replace("(","").replace(")","")}'
            svg.append(f'<rect x="{x - w/2:.1f}" y="{y - h/2:.1f}" width="{w}" height="{h}" rx="6" fill="{FILL_LEAF_SUB}" stroke="{BORDER}" stroke-width="1.4"/>')
            svg.append(f'<text x="{x:.1f}" y="{y - 2:.1f}" text-anchor="middle" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="9.5" font-weight="bold">{esc(l1)}</text>')
            svg.append(f'<text x="{x:.1f}" y="{y + 12:.1f}" text-anchor="middle" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="9.5">{n["score"]:.4f}</text>')

# Bottom Incumbent Trajectory Strip
svg.append(f'<rect x="20" y="2030" width="{W_IMG - 40}" height="350" rx="12" fill="{PANEL}" stroke="{BORDER}" stroke-width="1.8"/>')
svg.append(f'<text x="52" y="2070" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="21" font-weight="bold">Incumbent Threshold Climbing Across Sets #0–#59 (F_inc: 0.0000 → 0.864391)</text>')
svg.append(f'<text x="52" y="2097" fill="{MUTED}" font-family="DejaVu Sans, sans-serif" font-size="14.5">Every gold record leaf raises F_inc, causing weaker sets after Set #35 (especially #36–#59) to terminate earlier at h=0 or h=1 in RED.</text>')

cx0, cy0, cw_ch, ch_ch = 52, 2122, 4200, 232
svg.append(f'<rect x="{cx0}" y="{cy0}" width="{cw_ch}" height="{ch_ch}" rx="8" fill="{BG}" stroke="{BORDER}" stroke-width="1.4"/>')
inc_pts = [(node_x[n["id"]], n["score"]) for n in nodes if n["status"] == "leaf_incumbent"]

def mx(tx): return cx0 + 78 + (tx - TREE_LEFT) / (TREE_RIGHT - TREE_LEFT) * (cw_ch - 110)
def my(fv): return cy0 + ch_ch - 26 - (fv - 0.65) / 0.25 * (ch_ch - 48)

for gf in [0.70, 0.78, 0.864391]:
    gy = my(gf)
    is_opt = abs(gf - 0.864391) < 1e-4
    col = GREEN if is_opt else BORDER
    dash = ' stroke-dasharray="6,4"' if is_opt else ''
    svg.append(f'<line x1="{cx0 + 78}" y1="{gy:.1f}" x2="{cx0 + cw_ch - 32}" y2="{gy:.1f}" stroke="{col}" stroke-width="1.3"{dash}/>')
    lbl = f'F*={gf:.4f}' if is_opt else f'{gf:.2f}'
    svg.append(f'<text x="{cx0 + 10}" y="{gy + 4:.1f}" fill="{GREEN if is_opt else MUTED}" font-family="DejaVu Sans, sans-serif" font-size="11.5" font-weight="bold">{lbl}</text>')

ppts = []
prev_y = my(0.65)
for i, (tx, fv) in enumerate(inc_pts):
    px, py = mx(tx), my(fv)
    if i == 0: ppts.append(f"{px:.1f},{prev_y:.1f}")
    ppts.append(f"{px:.1f},{prev_y:.1f}")
    ppts.append(f"{px:.1f},{py:.1f}")
    prev_y = py
ppts.append(f"{cx0 + cw_ch - 32:.1f},{prev_y:.1f}")
svg.append(f'<polyline points="{" ".join(ppts)}" fill="none" stroke="{AMBER}" stroke-width="2.8"/>')
for tx, fv in inc_pts:
    px, py = mx(tx), my(fv)
    col = GREEN if abs(fv - 0.864391) < 1e-5 else AMBER
    svg.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="5.5" fill="{col}" stroke="{BG}" stroke-width="1.5"/>')

# Right box in bottom strip
bx_r = 4300
svg.append(f'<rect x="{bx_r}" y="2050" width="2440" height="305" rx="10" fill="{BG}" stroke="{BORDER}" stroke-width="1.4"/>')
svg.append(f'<text x="{bx_r + 24}" y="2088" fill="{CYAN}" font-family="DejaVu Sans, sans-serif" font-size="19" font-weight="bold">Key Insights from the 4×3 (M = 3, K = 1) Kirkwood Search Tree</text>')
bullets = [
    "• Unlike 5×5 with M=4 (where spread-out targets avoid each other), EVERY 3-dispenser set on 4×3 overlaps.",
    "• All 60 D2-canonical sets (4 symmetries) are shown individually at h=0: 17 prune immediately in RED, 43 enter.",
    "• Inside those 43 sets, 101 first-choice branches fail U1 < F_inc and stop in RED at h=1, leaving 56 leaf evaluations.",
    "• Optimal Set #35 {(0,0),(1,2),(3,1)} spans 0.8547–0.8644 across its 6 permutations: [(1,2)] prunes in RED at h=1,",
    "  and only the single firing order (3,1) → (1,2) → (0,0) reaches the GREEN global maximum F* = 0.864391."
]
by_t = 2124
for b in bullets:
    svg.append(f'<text x="{bx_r + 24}" y="{by_t}" fill="{TEXT}" font-family="DejaVu Sans, sans-serif" font-size="15.5">{esc(b)}</text>')
    by_t += 42

svg.append('</svg>')
with open(SVG_PATH, "w") as f:
    f.write("\n".join(svg))
print("Wrote SVG:", SVG_PATH)
