import ctypes
import json
import math
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TRACE_PATH = REPO / "research" / "python" / "data" / "m3_4x3_k1_trace.json"
OUT_MP4 = REPO / "shared" / "figures" / "bnb_animation_4x3_M3_K1.mp4"
TEST_DIR = REPO / "research" / "python" / "data" / "vid_minimal_test"

# ---------------------------------------------------------------------
# Cairo ctypes bindings
# ---------------------------------------------------------------------
cairo = ctypes.CDLL("libcairo.so.2")
CAIRO_FORMAT_ARGB32 = 0
CAIRO_FONT_SLANT_NORMAL = 0
CAIRO_FONT_WEIGHT_NORMAL = 0
CAIRO_FONT_WEIGHT_BOLD = 1

class TextExtents(ctypes.Structure):
    _fields_ = [
        ("x_bearing", ctypes.c_double),
        ("y_bearing", ctypes.c_double),
        ("width", ctypes.c_double),
        ("height", ctypes.c_double),
        ("x_advance", ctypes.c_double),
        ("y_advance", ctypes.c_double),
    ]

cairo.cairo_image_surface_create.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int]
cairo.cairo_image_surface_create.restype = ctypes.c_void_p
cairo.cairo_image_surface_get_data.argtypes = [ctypes.c_void_p]
cairo.cairo_image_surface_get_data.restype = ctypes.c_void_p
cairo.cairo_surface_flush.argtypes = [ctypes.c_void_p]
cairo.cairo_surface_destroy.argtypes = [ctypes.c_void_p]
cairo.cairo_surface_write_to_png.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
cairo.cairo_create.argtypes = [ctypes.c_void_p]
cairo.cairo_create.restype = ctypes.c_void_p
cairo.cairo_destroy.argtypes = [ctypes.c_void_p]
cairo.cairo_set_source_rgb.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_double]
cairo.cairo_set_source_rgba.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double]
cairo.cairo_set_line_width.argtypes = [ctypes.c_void_p, ctypes.c_double]
cairo.cairo_set_dash.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_double), ctypes.c_int, ctypes.c_double]
cairo.cairo_new_path.argtypes = [ctypes.c_void_p]
cairo.cairo_move_to.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double]
cairo.cairo_line_to.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double]
cairo.cairo_curve_to.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double]
cairo.cairo_arc.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double]
cairo.cairo_close_path.argtypes = [ctypes.c_void_p]
cairo.cairo_fill.argtypes = [ctypes.c_void_p]
cairo.cairo_fill_preserve.argtypes = [ctypes.c_void_p]
cairo.cairo_stroke.argtypes = [ctypes.c_void_p]
cairo.cairo_rectangle.argtypes = [ctypes.c_void_p, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double]
cairo.cairo_select_font_face.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_int, ctypes.c_int]
cairo.cairo_set_font_size.argtypes = [ctypes.c_void_p, ctypes.c_double]
cairo.cairo_text_extents.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.POINTER(TextExtents)]
cairo.cairo_show_text.argtypes = [ctypes.c_void_p, ctypes.c_char_p]

def hex_rgb(h):
    return (int(h[1:3], 16) / 255.0, int(h[3:5], 16) / 255.0, int(h[5:7], 16) / 255.0)

def blend(fg, bg, a):
    return (fg[0]*a + bg[0]*(1-a), fg[1]*a + bg[1]*(1-a), fg[2]*a + bg[2]*(1-a))

def set_rgb(cr, c, a=1.0):
    if a >= 0.999:
        cairo.cairo_set_source_rgb(cr, c[0], c[1], c[2])
    else:
        cairo.cairo_set_source_rgba(cr, c[0], c[1], c[2], a)

def round_rect(cr, x, y, w, h, r):
    r = min(r, w / 2.0, h / 2.0)
    cairo.cairo_new_path(cr)
    cairo.cairo_arc(cr, x + w - r, y + r, r, -math.pi/2, 0)
    cairo.cairo_arc(cr, x + w - r, y + h - r, r, 0, math.pi/2)
    cairo.cairo_arc(cr, x + r, y + h - r, r, math.pi/2, math.pi)
    cairo.cairo_arc(cr, x + r, y + r, r, math.pi, 3*math.pi/2)
    cairo.cairo_close_path(cr)

def draw_text(cr, text, x, y, size, color, bold=False, align="left", alpha=1.0, mono=False):
    face = b"DejaVu Sans Mono" if mono else b"DejaVu Sans"
    cairo.cairo_select_font_face(cr, face, CAIRO_FONT_SLANT_NORMAL, CAIRO_FONT_WEIGHT_BOLD if bold else CAIRO_FONT_WEIGHT_NORMAL)
    cairo.cairo_set_font_size(cr, size)
    b = text.encode("utf-8")
    ext = TextExtents()
    if align != "left":
        cairo.cairo_text_extents(cr, b, ctypes.byref(ext))
        if align == "center": x -= ext.x_advance / 2.0
        elif align == "right": x -= ext.x_advance
    set_rgb(cr, color, alpha)
    cairo.cairo_move_to(cr, x, y)
    cairo.cairo_show_text(cr, b)

# Minimalist dark palette
C_BG     = hex_rgb("#0b0f17")
C_LINE   = hex_rgb("#1c2432")
C_TEXT   = hex_rgb("#e6edf3")
C_MUTED  = hex_rgb("#7d8590")
C_CYAN   = hex_rgb("#58a6ff")
C_GREEN  = hex_rgb("#39d353")
C_AMBER  = hex_rgb("#e3b341")
C_RED    = hex_rgb("#f85149")
C_SLATE  = hex_rgb("#5a6575")

# ---------------------------------------------------------------------
# Load Trace & Build Compact Classic CS Circular Tree Layout
# ---------------------------------------------------------------------
data = json.load(open(TRACE_PATH))
nodes = data["nodes"]
by_id = {n["id"]: n for n in nodes}
children = {n["id"]: [] for n in nodes}
h0_nodes = []
for n in nodes:
    if n["parent_id"] == -1:
        h0_nodes.append(n["id"])
    else:
        children[n["parent_id"]].append(n["id"])

opt_leaf_id = [n["id"] for n in nodes if n["is_global_opt"]][0]
opt_set_idx = by_id[opt_leaf_id]["set_idx"]
opt_path_ids = set()
cur = opt_leaf_id
while cur != -1:
    opt_path_ids.add(cur)
    cur = by_id[cur]["parent_id"]

W, H = 1920, 1080
TREE_X0, TREE_X1 = 155.0, 1855.0
AVAIL_W = TREE_X1 - TREE_X0

def slot_w(nid):
    n = by_id[nid]
    ch = children[nid]
    if not ch:
        return 1.35 if n["depth"] == 0 else (1.05 if n["depth"] == 1 else 1.0)
    return sum(slot_w(c) for c in ch)

GAP_SET = 0.72
tot_units = sum(slot_w(nid) for nid in h0_nodes) + GAP_SET * (len(h0_nodes) - 1)
u_px = AVAIL_W / tot_units

Y_ROOT = 128.0
Y_H0 = [308.0, 344.0]
Y_H1 = [540.0, 568.0, 596.0]
Y_H2 = [790.0, 818.0]
Y_H2_OPT = 845.0

nx, ny, nr = {}, {}, {}
stg = {"0": 0, "1": 0, "2": 0}

def place(nid, x0):
    n = by_id[nid]
    ch = children[nid]
    d = n["depth"]
    if not ch:
        w = slot_w(nid) * u_px
        nx[nid] = x0 + w / 2.0
        if d == 0:
            ny[nid] = Y_H0[stg["0"] % 2]; stg["0"] += 1
            nr[nid] = 6.2
        elif d == 1:
            ny[nid] = Y_H1[stg["1"] % 3]; stg["1"] += 1
            nr[nid] = 4.6
        else:
            if n["is_global_opt"]:
                ny[nid] = Y_H2_OPT
                nr[nid] = 8.8
            else:
                ny[nid] = Y_H2[stg["2"] % 2]; stg["2"] += 1
                nr[nid] = 4.8 if n["status"] == "leaf_subopt" else 5.8
        return x0 + w
    cx = x0
    xs = []
    for c in ch:
        cx = place(c, cx)
        xs.append(nx[c])
    nx[nid] = (xs[0] + xs[-1]) / 2.0
    if d == 0:
        ny[nid] = Y_H0[stg["0"] % 2]; stg["0"] += 1
        nr[nid] = 8.4 if nid in opt_path_ids else 7.2
    else:
        ny[nid] = Y_H1[stg["1"] % 3]; stg["1"] += 1
        nr[nid] = 6.6 if nid in opt_path_ids else 5.4
    return cx

cur_x = TREE_X0
for nid in h0_nodes:
    cur_x = place(nid, cur_x) + GAP_SET * u_px
ROOT_X = (TREE_X0 + TREE_X1) / 2.0
ROOT_R = 14.0

# Verify zero circle overlap
pts = [("root", ROOT_X, Y_ROOT, ROOT_R)] + [(nid, nx[nid], ny[nid], nr[nid]) for nid in nx]
ov = 0
for i in range(len(pts)):
    for j in range(i+1, len(pts)):
        d2 = (pts[i][1] - pts[j][1])**2 + (pts[i][2] - pts[j][2])**2
        if d2 < (pts[i][3] + pts[j][3] - 0.5)**2:
            ov += 1
print(f"Nodes placed: {len(pts)}, circle overlaps: {ov}")

# ---------------------------------------------------------------------
# Smooth 20.0s timeline (1200 frames @ 60fps)
# ---------------------------------------------------------------------
FPS = 60
TOTAL_DUR = 20.0
N_FRAMES = int(FPS * TOTAL_DUR)

reveal_t = {}
for n in nodes:
    st = n["step"]
    if st <= 52:
        t = 0.85 + (st / 52.0) * (5.20 - 0.85)
    elif st <= 150:
        t = 5.20 + ((st - 52) / 98.0) * (10.20 - 5.20)
    elif st <= 158:
        offsets = {
            151: 10.45,
            152: 10.85,
            153: 11.35,  # GLOBAL OPTIMUM!
            154: 12.15,
            155: 12.45,
            156: 12.70,
            157: 12.95,
            158: 13.30,
        }
        t = offsets[st]
    else:
        t = 13.60 + ((st - 158) / 86.0) * (17.20 - 13.60)
    reveal_t[n["id"]] = t

set_inc_hist = []
for n in nodes:
    if n["status"] == "leaf_incumbent":
        set_inc_hist.append((n["id"], reveal_t[n["id"]], n["set_idx"], nx[n["id"]], n["score"]))

def clamp01(v): return 0.0 if v < 0.0 else (1.0 if v > 1.0 else v)
def ease_out_back(u):
    u = clamp01(u)
    return 1.0 + 2.4 * ((u - 1.0)**3) + 1.4 * ((u - 1.0)**2)

def draw_tiny_grid(cr, x0, y0, cell, coords, accent, order_map):
    coord_map = {tuple(c): i for i, c in enumerate(coords)}
    for r in range(4):
        for c in range(3):
            cx, cy = x0 + c * cell, y0 + r * cell
            if (r, c) in coord_map:
                idx = coord_map[(r, c)]
                round_rect(cr, cx + 1.5, cy + 1.5, cell - 3, cell - 3, 3)
                set_rgb(cr, blend(accent, C_BG, 0.36)); cairo.cairo_fill_preserve(cr)
                set_rgb(cr, accent, 0.9); cairo.cairo_set_line_width(cr, 1.4); cairo.cairo_stroke(cr)
                if idx in order_map:
                    draw_text(cr, str(order_map[idx]), cx + cell/2.0, cy + cell/2.0 + 3.5, 9.5, C_TEXT, bold=True, align="center")
            else:
                round_rect(cr, cx + 1, cy + 1, cell - 2, cell - 2, 2)
                set_rgb(cr, C_LINE, 0.45); cairo.cairo_fill(cr)

def render_frame(cr, fidx):
    t = fidx / float(FPS)
    cairo.cairo_rectangle(cr, 0, 0, W, H)
    set_rgb(cr, C_BG); cairo.cairo_fill(cr)

    vis = [n for n in nodes if reveal_t[n["id"]] <= t]
    active = vis[-1] if vis else None
    opt_done = t >= reveal_t[opt_leaf_id]
    finale_fade = clamp01((t - 17.5) / 1.0)  # dim non-opt slightly at end

    cur_finc = 0.0
    for _, rt, _, _, fv in set_inc_hist:
        if rt <= t: cur_finc = fv

    c_pruned = sum(1 for n in vis if n["status"] == "pruned")
    c_leaves = sum(1 for n in vis if n["depth"] == 2)

    # Subtle minimal layer guide hairlines
    for y_g, lbl in [(Y_ROOT, "root"), (326.0, "h = 0"), (568.0, "h = 1"), (804.0, "h = 2")]:
        set_rgb(cr, C_LINE, 0.65)
        cairo.cairo_set_line_width(cr, 1.0)
        cairo.cairo_move_to(cr, 115, y_g); cairo.cairo_line_to(cr, TREE_X1 + 15, y_g); cairo.cairo_stroke(cr)
        draw_text(cr, lbl, 96, y_g + 4, 11.5, C_MUTED, align="right")

    # Minimal Top Header (clean typography, zero heavy boxes)
    draw_text(cr, "4×3 Crimson (M = 3, K = 1)", 64, 52, 20, C_TEXT, bold=True)
    draw_text(cr, "Branch-and-Bound · 60 D2-canonical sets · 360 firing orders", 64, 74, 12.5, C_MUTED)

    # Top-right minimal KPI strip
    draw_text(cr, "PRUNED", 1420, 40, 10.5, C_MUTED, bold=True)
    draw_text(cr, f"{c_pruned}", 1420, 64, 20, C_RED if c_pruned else C_MUTED, bold=True, mono=True)
    draw_text(cr, "LEAVES", 1565, 40, 10.5, C_MUTED, bold=True)
    draw_text(cr, f"{c_leaves} / 56", 1565, 64, 20, C_TEXT, bold=True, mono=True)
    draw_text(cr, "F_inc", 1745, 40, 10.5, C_MUTED, bold=True)
    draw_text(cr, f"{cur_finc:.6f}", 1745, 64, 20, C_GREEN if opt_done else C_AMBER, bold=True, mono=True)

    # Subtle vertical beam on Set #35 once reached
    if t >= reveal_t[151]:
        oa = clamp01((t - reveal_t[151]) / 0.35)
        ox = nx[opt_leaf_id]
        set_rgb(cr, C_GREEN, 0.06 * oa)
        round_rect(cr, ox - 28, Y_H0[0] - 26, 56, (Y_H2_OPT - Y_H0[0]) + 56, 18)
        cairo.cairo_fill(cr)

    # Draw Tree Edges (smooth curved Bezier stems)
    for n in vis:
        nid = n["id"]
        pid = n["parent_id"]
        x1, y1 = (ROOT_X, Y_ROOT) if pid == -1 else (nx[pid], ny[pid])
        x2, y2 = nx[nid], ny[nid]
        ym = (y1 + y2) / 2.0
        dt = clamp01((t - reveal_t[nid]) / 0.14)

        is_opt = (nid in opt_path_ids) and opt_done
        dim = (1.0 - 0.55 * finale_fade) if (finale_fade > 0 and not is_opt) else 1.0

        if is_opt:
            cairo.cairo_new_path(cr)
            cairo.cairo_move_to(cr, x1, y1); cairo.cairo_curve_to(cr, x1, ym, x2, ym, x2, y2)
            set_rgb(cr, C_GREEN, 0.25); cairo.cairo_set_line_width(cr, 8.0); cairo.cairo_stroke(cr)
            col, lw, a, dashed = C_GREEN, 2.8, 0.98, False
        elif n["status"] == "pruned":
            col, lw, a, dashed = C_RED, 1.0, 0.45 * dim, True
        elif n["status"] == "leaf_incumbent":
            col, lw, a, dashed = C_AMBER, 1.5, 0.78 * dim, False
        elif n["status"] == "leaf_subopt":
            col, lw, a, dashed = C_SLATE, 0.9, 0.42 * dim, False
        else:
            col, lw, a, dashed = C_CYAN, 1.2 if n["depth"] == 0 else 1.0, 0.55 * dim, False

        if dashed:
            da = (ctypes.c_double * 2)(4.0, 4.0)
            cairo.cairo_set_dash(cr, da, 2, 0.0)
        else:
            cairo.cairo_set_dash(cr, None, 0, 0.0)

        cairo.cairo_new_path(cr)
        cairo.cairo_move_to(cr, x1, y1)
        if dt >= 0.99:
            cairo.cairo_curve_to(cr, x1, ym, x2, ym, x2, y2)
        else:
            x01, y01 = x1, y1 + (ym - y1) * dt
            x12, y12 = x1 + (x2 - x1) * dt, ym
            x23, y23 = x2, ym + (y2 - ym) * dt
            x012, y012 = x01 + (x12 - x01) * dt, y01 + (y12 - y01) * dt
            x123, y123 = x12 + (x23 - x12) * dt, y12 + (y23 - y12) * dt
            xf, yf = x012 + (x123 - x012) * dt, y012 + (y123 - y012) * dt
            cairo.cairo_curve_to(cr, x01, y01, x012, y012, xf, yf)
        set_rgb(cr, col, a); cairo.cairo_set_line_width(cr, lw); cairo.cairo_stroke(cr)
        cairo.cairo_set_dash(cr, None, 0, 0.0)

    # Draw Root Circle
    rp = ease_out_back(clamp01(t / 0.45)) if t < 0.45 else 1.0
    if rp > 0.02:
        cairo.cairo_new_path(cr)
        cairo.cairo_arc(cr, ROOT_X, Y_ROOT, ROOT_R * rp, 0, 2*math.pi)
        set_rgb(cr, blend(C_GREEN if opt_done else C_CYAN, C_BG, 0.35)); cairo.cairo_fill_preserve(cr)
        set_rgb(cr, C_GREEN if opt_done else C_CYAN); cairo.cairo_set_line_width(cr, 2.4); cairo.cairo_stroke(cr)

    # Draw Circular CS Tree Nodes
    for n in vis:
        nid = n["id"]
        x, y, r = nx[nid], ny[nid], nr[nid]
        age = t - reveal_t[nid]
        pop = ease_out_back(clamp01(age / 0.18)) if age < 0.18 else 1.0
        rc = r * pop
        is_opt_n = (nid in opt_path_ids) and opt_done
        dim = (1.0 - 0.50 * finale_fade) if (finale_fade > 0 and not is_opt_n) else 1.0

        if n["is_global_opt"]:
            scol = C_GREEN
            fcol = blend(C_GREEN, C_BG, 0.45)
        elif n["status"] == "pruned":
            scol = C_RED
            fcol = blend(C_RED, C_BG, 0.28)
        elif n["status"] == "leaf_incumbent":
            scol = C_AMBER
            fcol = blend(C_AMBER, C_BG, 0.38)
        elif n["status"] == "leaf_subopt":
            scol = C_SLATE
            fcol = blend(C_SLATE, C_BG, 0.25)
        elif is_opt_n:
            scol = C_GREEN
            fcol = blend(C_GREEN, C_BG, 0.35)
        else:
            scol = C_CYAN
            fcol = blend(C_CYAN, C_BG, 0.25)

        # Arrival / Optimum ripple ring
        if 0.0 <= age < 0.45:
            ra = (1.0 - age / 0.45) * 0.65
            cairo.cairo_new_path(cr)
            cairo.cairo_arc(cr, x, y, rc + 14.0 * (age / 0.45), 0, 2*math.pi)
            set_rgb(cr, scol, ra); cairo.cairo_set_line_width(cr, 2.0); cairo.cairo_stroke(cr)
        elif n["is_global_opt"] and age >= 0:
            pulse = 0.5 + 0.5 * math.sin(age * 4.5)
            cairo.cairo_new_path(cr)
            cairo.cairo_arc(cr, x, y, rc + 5.0 + 4.0 * pulse, 0, 2*math.pi)
            set_rgb(cr, C_GREEN, 0.35 - 0.20 * pulse); cairo.cairo_set_line_width(cr, 2.0); cairo.cairo_stroke(cr)

        cairo.cairo_new_path(cr)
        cairo.cairo_arc(cr, x, y, rc, 0, 2*math.pi)
        set_rgb(cr, fcol, dim); cairo.cairo_fill_preserve(cr)
        set_rgb(cr, scol, dim); cairo.cairo_set_line_width(cr, 2.4 if is_opt_n else 1.5); cairo.cairo_stroke(cr)

        # Clean tiny inner X on pruned nodes
        if n["status"] == "pruned" and pop > 0.7:
            d = rc * 0.44
            cairo.cairo_new_path(cr)
            cairo.cairo_move_to(cr, x - d, y - d); cairo.cairo_line_to(cr, x + d, y + d)
            cairo.cairo_move_to(cr, x - d, y + d); cairo.cairo_line_to(cr, x + d, y - d)
            set_rgb(cr, C_TEXT, 0.9 * dim); cairo.cairo_set_line_width(cr, 1.3); cairo.cairo_stroke(cr)

    # Clean floating label on Global Optimum once found
    if opt_done:
        oa = clamp01((t - reveal_t[opt_leaf_id]) / 0.35)
        ox, oy = nx[opt_leaf_id], ny[opt_leaf_id]
        draw_text(cr, "F* = 0.864391", ox, oy + 26, 12.5, C_GREEN, bold=True, align="center", alpha=oa, mono=True)
        draw_text(cr, "Set #35: (3,1)→(1,2)→(0,0)", ox, oy + 42, 11.0, C_TEXT, align="center", alpha=oa * 0.85, mono=True)

    # -----------------------------------------------------------------
    # Ultra-Minimal Bottom Strip (no heavy boxes!)
    # -----------------------------------------------------------------
    focus = active if (active and t < 17.4) else by_id[opt_leaf_id]
    f_col = C_GREEN if focus["is_global_opt"] else (C_RED if focus["status"] == "pruned" else (C_AMBER if focus["status"] == "leaf_incumbent" else C_CYAN))
    omap = {}
    if focus["prefix"]:
        for i_p, pc in enumerate(focus["prefix"]):
            for si, sc in enumerate(focus["S"]):
                if sc[0] == pc[0] and sc[1] == pc[1]: omap[si] = i_p + 1

    # Tiny 4x3 layout preview bottom-left
    draw_tiny_grid(cr, 56, 932, 22, focus["S"], f_col, omap)
    draw_text(cr, f"Set #{focus['set_idx']}", 89, 1038, 11.0, f_col, bold=True, align="center", mono=True)

    # Spatial-aligned F_inc line underneath the 60 sets (x = TREE_X0..TREE_X1)
    cy0, ch = 928.0, 96.0
    def gy(fv): return cy0 + ch - ((fv - 0.56) / 0.34) * ch

    # Subtle target line F*
    y_opt = gy(0.864391)
    da = (ctypes.c_double * 2)(5.0, 4.0)
    cairo.cairo_set_dash(cr, da, 2, 0.0)
    set_rgb(cr, C_GREEN, 0.35); cairo.cairo_set_line_width(cr, 1.1)
    cairo.cairo_move_to(cr, TREE_X0, y_opt); cairo.cairo_line_to(cr, TREE_X1, y_opt); cairo.cairo_stroke(cr)
    cairo.cairo_set_dash(cr, None, 0, 0.0)
    draw_text(cr, "F*", TREE_X0 - 10, y_opt + 4, 10.5, C_GREEN, align="right", alpha=0.7)

    # Base axis
    set_rgb(cr, C_LINE, 0.8); cairo.cairo_set_line_width(cr, 1.0)
    cairo.cairo_move_to(cr, TREE_X0, cy0 + ch); cairo.cairo_line_to(cr, TREE_X1, cy0 + ch); cairo.cairo_stroke(cr)
    draw_text(cr, "F_inc threshold", TREE_X0, cy0 + ch + 18, 11.0, C_MUTED)

    vis_inc = [pt for pt in set_inc_hist if pt[1] <= t]
    cur_scan_x = nx[vis[-1]["id"]] if vis else TREE_X0
    if t >= 17.2: cur_scan_x = TREE_X1
    if vis_inc:
        cairo.cairo_new_path(cr)
        py = cy0 + ch
        for idx, (_, _, _, px_s, fv) in enumerate(vis_inc):
            py_n = gy(fv)
            if idx == 0:
                cairo.cairo_move_to(cr, TREE_X0, py); cairo.cairo_line_to(cr, px_s, py)
            else:
                cairo.cairo_line_to(cr, px_s, py)
            cairo.cairo_line_to(cr, px_s, py_n)
            py = py_n
        cairo.cairo_line_to(cr, max(cur_scan_x, vis_inc[-1][3]), py)
        set_rgb(cr, C_AMBER, 0.9); cairo.cairo_set_line_width(cr, 2.2); cairo.cairo_stroke(cr)

        for _, _, _, px_s, fv in vis_inc:
            py_n = gy(fv)
            is_o = abs(fv - 0.864391) < 1e-5
            cairo.cairo_new_path(cr)
            cairo.cairo_arc(cr, px_s, py_n, 4.5 if is_o else 3.2, 0, 2*math.pi)
            set_rgb(cr, C_GREEN if is_o else C_AMBER); cairo.cairo_fill(cr)

    # Minimal vertical cursor connecting scan tree -> F_inc graph
    if vis and t < 17.4:
        set_rgb(cr, C_CYAN, 0.25); cairo.cairo_set_line_width(cr, 1.2)
        cairo.cairo_move_to(cr, cur_scan_x, Y_H0[0] - 20); cairo.cairo_line_to(cr, cur_scan_x, cy0 + ch); cairo.cairo_stroke(cr)

def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "test"
    surf = cairo.cairo_image_surface_create(CAIRO_FORMAT_ARGB32, W, H)
    cr = cairo.cairo_create(surf)
    data_ptr = cairo.cairo_image_surface_get_data(surf)
    buf_len = W * H * 4

    if mode == "test":
        TEST_DIR.mkdir(parents=True, exist_ok=True)
        for label, ft in [("early", 3.5), ("opt35", 11.7), ("end", 19.0)]:
            render_frame(cr, int(ft * FPS))
            cairo.cairo_surface_flush(surf)
            p = TEST_DIR / f"min_{label}.png"
            cairo.cairo_surface_write_to_png(surf, str(p).encode("utf-8"))
            print("Wrote:", p)
    elif mode == "encode":
        t0 = time.time()
        cmd = [
            "ffmpeg", "-y", "-f", "rawvideo", "-pix_fmt", "bgra",
            "-s", f"{W}x{H}", "-r", str(FPS), "-i", "-",
            "-c:v", "libx264", "-preset", "medium", "-crf", "16",
            "-pix_fmt", "yuv420p", "-movflags", "+faststart", str(OUT_MP4),
        ]
        proc = subprocess.Popen(cmd, stdin=subprocess.PIPE)
        for fidx in range(N_FRAMES):
            render_frame(cr, fidx)
            cairo.cairo_surface_flush(surf)
            proc.stdin.write(ctypes.string_at(data_ptr, buf_len))
            if (fidx + 1) % 300 == 0:
                print(f"Rendered {fidx+1}/{N_FRAMES} ({time.time()-t0:.1f}s)", flush=True)
        proc.stdin.close()
        ret = proc.wait()
        print(f"ffmpeg exited {ret} in {time.time()-t0:.1f}s -> {OUT_MP4}")

    cairo.cairo_destroy(cr)
    cairo.cairo_surface_destroy(surf)

if __name__ == "__main__":
    main()
