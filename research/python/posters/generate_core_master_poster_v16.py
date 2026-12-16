#!/usr/bin/env python3
"""Generate v16 panoramic left-to-right architectural infographic
for the Playerless Crimson Fungi Core (Light & Dark modes).
"""

import base64
import struct
import subprocess
from pathlib import Path

ROOT = Path("/home/nc/dev/nether-silviculture")
SPRITES_DIR = Path("/home/nc/dev/Stemlight/src/assets/images/sprites")
OUT_DIR = ROOT / "shared" / "figures"

W, H = 3400, 1080  # 3.15:1 panoramic architectural schematic

# Exact verified worked numbers from Stemlight for:
# 5x5 ctr-blk (2,2), M=4 [(0,2) edge clr, (2,3) int clr, (4,1) unclr, (1,3) unclr],
# K=4, r_pre=1, reset=8 gt, eta_blast=0.65, eta_col=0.825, L2 overhead occlusion
WORKED_DES_GRID = [
    [0.068, 0.094, 0.122, 0.098, 0.086],
    [0.053, 0.090, 0.099, 0.103, 0.090],
    [0.048, 0.089, 0.000, 0.000, 0.091],
    [0.042, 0.077, 0.085, 0.090, 0.073],
    [0.054, 0.098, 0.076, 0.074, 0.046],
]


def b64_sprite(name: str) -> str:
    return "data:image/png;base64," + base64.b64encode((SPRITES_DIR / name).read_bytes()).decode("ascii")


THEMES = {
    "light": {
        "bg": "#FAF8F3",
        "grid": "#ECE7DA",
        "surface": "#FFFFFF",
        "tint": "#F2EDE1",
        "border": "#C5BCA5",
        "ink": "#141B24",
        "muted": "#2B3544",
        "crimson": "#B02E23",
        "crimson_bg": "#FBE9E7",
        "amber": "#A85E08",
        "amber_bg": "#FDF2DE",
        "teal": "#0B695F",
        "teal_bg": "#E2F4F2",
        "violet": "#533B78",
        "violet_bg": "#EFEAF7",
        "badge_ink": "#FFFFFF",
        "coral": "#B02E23",
        "coral_ink": "#FFFFFF",
        "pill_bg": "rgba(20,27,36,0.92)",
        "pill_fg": "#FFFFFF",
        "heat_mid": "#F8D7D4",
        "heat_low": "#FDF4F3",
    },
    "dark": {
        "bg": "#0C1118",
        "grid": "#17202D",
        "surface": "#131B26",
        "tint": "#192332",
        "border": "#304059",
        "ink": "#F2F6FC",
        "muted": "#DCE5F2",
        "crimson": "#E06156",
        "crimson_bg": "#2E1A1D",
        "amber": "#F4AE42",
        "amber_bg": "#2E2314",
        "teal": "#3AD4C4",
        "teal_bg": "#132B2B",
        "violet": "#BFA9EB",
        "violet_bg": "#231D33",
        "badge_ink": "#FFFFFF",
        "coral": "#FF7A6E",
        "coral_ink": "#0C1118",
        "pill_bg": "rgba(12,17,24,0.94)",
        "pill_fg": "#F2F6FC",
        "heat_mid": "#5E262A",
        "heat_low": "#1E2430",
    },
}


def esc(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def _load_ttf_widths(path: str):
    data = Path(path).read_bytes()
    num_tables = struct.unpack(">H", data[4:6])[0]
    tables = {}
    for i in range(num_tables):
        tag, _, off, length = struct.unpack(">4sIII", data[12 + 16 * i : 12 + 16 * (i + 1)])
        tables[tag.decode("ascii")] = data[off : off + length]
    upm = struct.unpack(">H", tables["head"][18:20])[0]
    num_hmetrics = struct.unpack(">H", tables["hhea"][34:36])[0]
    hmtx = tables["hmtx"]
    advances = [struct.unpack(">H", hmtx[4 * i : 4 * i + 2])[0] for i in range(num_hmetrics)]
    last_adv = advances[-1]
    cmap = tables["cmap"]
    num_sub = struct.unpack(">H", cmap[2:4])[0]
    sub_off = None
    for i in range(num_sub):
        pid, eid, off = struct.unpack(">HHI", cmap[4 + 8 * i : 4 + 8 * (i + 1)])
        if (pid, eid) in ((3, 1), (0, 3)):
            sub_off = off
    fmt = struct.unpack(">H", cmap[sub_off : sub_off + 2])[0]
    mapping = {}
    if fmt == 4:
        seg_count = struct.unpack(">H", cmap[sub_off + 6 : sub_off + 8])[0] // 2
        end_codes = struct.unpack(f">{seg_count}H", cmap[sub_off + 14 : sub_off + 14 + 2 * seg_count])
        start_codes = struct.unpack(f">{seg_count}H", cmap[sub_off + 16 + 2 * seg_count : sub_off + 16 + 4 * seg_count])
        id_deltas = struct.unpack(f">{seg_count}h", cmap[sub_off + 16 + 4 * seg_count : sub_off + 16 + 6 * seg_count])
        id_ro_off = sub_off + 16 + 6 * seg_count
        id_ro = struct.unpack(f">{seg_count}H", cmap[id_ro_off : id_ro_off + 2 * seg_count])
        for i in range(seg_count):
            sc, ec, delta, ro = start_codes[i], end_codes[i], id_deltas[i], id_ro[i]
            if sc == 0xFFFF:
                break
            for cp in range(sc, ec + 1):
                if ro == 0:
                    gid = (cp + delta) & 0xFFFF
                else:
                    idx = id_ro_off + 2 * i + ro + 2 * (cp - sc)
                    gid = struct.unpack(">H", cmap[idx : idx + 2])[0]
                    if gid != 0:
                        gid = (gid + delta) & 0xFFFF
                mapping[cp] = advances[gid] if gid < num_hmetrics else last_adv
    return upm, mapping


_FONT_METRICS = {
    ("DejaVu Sans", "normal"): _load_ttf_widths("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"),
    ("DejaVu Sans", "bold"): _load_ttf_widths("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"),
    ("DejaVu Serif", "normal"): _load_ttf_widths("/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf"),
    ("DejaVu Serif", "bold"): _load_ttf_widths("/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf"),
}


def text_width(s: str, size: float, weight: str = "normal", family: str = "DejaVu Sans") -> float:
    upm, mapping = _FONT_METRICS.get((family, weight), _FONT_METRICS[("DejaVu Sans", "normal")])
    default_adv = mapping.get(ord("n"), upm * 0.6)
    space_adv = mapping.get(ord(" "), upm * 0.32)
    total = 0
    for ch in s:
        total += space_adv if ch == "\u00a0" else mapping.get(ord(ch), default_adv)
    return total / upm * size


def parse_math_runs(s: str):
    """Parse _x / _{xy} and ^x / ^{xy} with proper brace-depth matching; \\_ is literal _."""
    runs = []
    buf = []
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "\\" and i + 1 < len(s) and s[i + 1] in ("_", "^"):
            buf.append(s[i + 1])
            i += 2
            continue
        if ch in ("_", "^") and i + 1 < len(s):
            if buf:
                runs.append(("base", "".join(buf)))
                buf = []
            kind = "sub" if ch == "_" else "sup"
            if s[i + 1] == "{":
                depth = 1
                j = i + 2
                while j < len(s) and depth > 0:
                    if s[j] == "{":
                        depth += 1
                    elif s[j] == "}":
                        depth -= 1
                    j += 1
                if depth == 0:
                    inner = s[i + 2 : j - 1].replace("{", "").replace("}", "")
                    runs.append((kind, inner))
                    i = j
                    continue
            runs.append((kind, s[i + 1]))
            i += 2
            continue
        buf.append(ch)
        i += 1
    if buf:
        runs.append(("base", "".join(buf)))
    return runs


def nbsp_edges(s: str) -> str:
    if not s:
        return s
    if s[0] == " ":
        s = "\u00a0" + s[1:]
    if s[-1] == " ":
        s = s[:-1] + "\u00a0"
    return s


def build_svg(mode: str, sprites: dict) -> str:
    c = THEMES[mode]
    parts = []
    add = parts.append

    add(
        f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
        f'width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )

    add(f'<rect x="0" y="0" width="{W}" height="{H}" fill="{c["bg"]}"/>')
    add('<g opacity="0.34">')
    for gx in range(50, W, 50):
        sw = "1.1" if gx % 250 == 0 else "0.5"
        add(f'<line x1="{gx}" y1="0" x2="{gx}" y2="{H}" stroke="{c["grid"]}" stroke-width="{sw}"/>')
    for gy in range(50, H, 50):
        sw = "1.1" if gy % 250 == 0 else "0.5"
        add(f'<line x1="0" y1="{gy}" x2="{W}" y2="{gy}" stroke="{c["grid"]}" stroke-width="{sw}"/>')
    add("</g>")

    def txt(x, y, s, size=14, col=None, weight="normal", family="DejaVu Sans", anchor="start", math=False):
        col = col or c["ink"]
        if not math or ("_" not in s and "^" not in s):
            add(
                f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="{family}" font-weight="{weight}" '
                f'font-size="{size}" fill="{col}">{esc(s)}</text>'
            )
            return

        runs = [(k, nbsp_edges(t)) for k, t in parse_math_runs(s)]
        sub_size = max(9.6, size * 0.74)
        run_widths = [
            text_width(r_txt, size if kind == "base" else sub_size, weight, family)
            for kind, r_txt in runs
        ]
        gaps = [
            (1.3 if kind in ("sub", "sup") else 0.7) if idx < len(runs) - 1 else 0.0
            for idx, (kind, _) in enumerate(runs)
        ]
        total_w = sum(run_widths) + sum(gaps)
        if anchor == "middle":
            cur_x = x - total_w / 2.0
        elif anchor == "end":
            cur_x = x - total_w
        else:
            cur_x = float(x)

        for (kind, r_txt), rw, gp in zip(runs, run_widths, gaps):
            if kind == "base":
                ry = y
                rsz = size
            elif kind == "sub":
                ry = y + size * 0.24
                rsz = sub_size
            else:
                ry = y - size * 0.34
                rsz = sub_size
            add(
                f'<text x="{cur_x:.1f}" y="{ry:.1f}" text-anchor="start" font-family="{family}" '
                f'font-weight="{weight}" font-size="{rsz:.1f}" fill="{col}">{esc(r_txt)}</text>'
            )
            cur_x += rw + gp

    def pill(x, y, w, h, label, bg, fg, stroke=None, size=12, math=False):
        st = stroke or fg
        add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="12" fill="{bg}" stroke="{st}" stroke-width="1.3"/>')
        txt(x + w / 2, y + h / 2 + size * 0.35, label, size=size, col=fg, weight="bold", anchor="middle", math=math)

    def h_arrow(x1, x2, y, col, bidir=False):
        sx = x1 + 10 if bidir else x1
        add(f'<line x1="{sx}" y1="{y}" x2="{x2-10}" y2="{y}" stroke="{col}" stroke-width="3.2"/>')
        add(f'<polygon points="{x2-12},{y-7} {x2},{y} {x2-12},{y+7}" fill="{col}"/>')
        if bidir:
            add(f'<polygon points="{x1+12},{y-7} {x1},{y} {x1+12},{y+7}" fill="{col}"/>')

    # =========================================================================
    # TOP HEADER + UNIFORM STAGE-GROUPED TIMELINE SPINE (y = 20..180)
    # =========================================================================
    txt(56, 50, "PLAYERLESS CRIMSON FUNGI CORE", size=30, weight="bold", family="DejaVu Serif")
    txt(
        56,
        77,
        "Chronological flow from t = 0 gt to stems/hr & net bone-meal balance  (Worked Example: 5×5 ctr-blk, M=4, K=4, r_{pre}=1, reset=8 gt → 28 gt / round)",
        size=13.5,
        col=c["muted"],
        math=True,
    )

    for sp, lbl, lx in [
        ("dispenser.png", "Uncleared Disp.", 2445),
        ("cleared_dispenser.png", "Cleared (piston)", 2600),
        ("crimson_nylium.png", "Nylium", 2765),
        ("blocked_block.png", "Blocked B", 2875),
    ]:
        add(f'<image x="{lx}" y="33" width="22" height="22" xlink:href="{sprites[sp]}" style="image-rendering:pixelated"/>')
        txt(lx + 28, 49, lbl, size=12.5, col=c["muted"])
    pill(3045, 30, 298, 28, "2,571.4 rounds / hr  (72,000 / 28 gt)", c["teal_bg"], c["teal"], size=12)

    add(f'<rect x="90" y="94" width="340" height="20" rx="5" fill="{c["tint"]}" stroke="{c["border"]}" stroke-width="1.1"/>')
    txt(260, 108, "SETUP  (t = 0 gt)", size=11.5, col=c["ink"], weight="bold", anchor="middle")

    add(f'<rect x="540" y="94" width="1220" height="20" rx="5" fill="{c["crimson_bg"]}" stroke="{c["crimson"]}" stroke-width="1.1"/>')
    txt(
        1150,
        108,
        "STAGE 1:  4K gt = 16 gt  (Deposition + Concurrent Clearing & y_{plat} + 1 Coupling per Cycle c = 0..K−2)",
        size=11.5,
        col=c["crimson"],
        weight="bold",
        anchor="middle",
        math=True,
    )
    add(f'<rect x="1860" y="94" width="360" height="20" rx="5" fill="{c["teal_bg"]}" stroke="{c["teal"]}" stroke-width="1.1"/>')
    txt(2040, 108, "STAGE 2a:  16 → 20 gt  (Post-Round Growth)", size=11.5, col=c["teal"], weight="bold", anchor="middle")

    add(f'<rect x="2360" y="94" width="400" height="20" rx="5" fill="{c["violet_bg"]}" stroke="{c["violet"]}" stroke-width="1.1"/>')
    txt(2560, 108, "STAGE 2b:  20 → 28 gt  (3D Occlusion & Reset)", size=11.5, col=c["violet"], weight="bold", anchor="middle")

    add(f'<rect x="2940" y="94" width="340" height="20" rx="5" fill="{c["amber_bg"]}" stroke="{c["amber"]}" stroke-width="1.1"/>')
    txt(3110, 108, "END OF ROUND  (t = 28 gt)", size=11.5, col=c["amber"], weight="bold", anchor="middle")

    add(f'<line x1="56" y1="134" x2="3344" y2="134" stroke="{c["border"]}" stroke-width="3"/>')
    spine_nodes = [
        (260, "0 gt", "1. PLATFORM & ZONES", c["crimson"]),
        (815, "0 → 4K gt", "2. DEPOSITION & KERNEL", c["crimson"]),
        (1450, "c = 0..K−2 (per cycle)", "3. CLEAR, JAM & y+1 3D", c["amber"]),
        (2040, "r_{pre} = 1 cycle (4 gt/att)", "4. POST-ROUND GROWTH", c["teal"]),
        (2560, "reset_{gt} = 8 gt", "5. 3D OCCLUSION & RESET", c["violet"]),
        (3110, "Outputs & Optimisers", "6. HEATMAP, BM & STEMS/HR", c["amber"]),
    ]
    for nx, t_lbl, n_lbl, ncol in spine_nodes:
        add(f'<circle cx="{nx}" cy="134" r="9" fill="{ncol}" stroke="{c["bg"]}" stroke-width="3"/>')
        txt(nx, 158, n_lbl, size=12.5, col=c["ink"], weight="bold", anchor="middle")
        txt(nx, 176, t_lbl, size=11, col=ncol, weight="bold", anchor="middle", math=True)

    for dx_div in (510, 1100, 1790, 2290, 2830):
        add(f'<line x1="{dx_div}" y1="192" x2="{dx_div}" y2="510" stroke="{c["border"]}" stroke-width="1" stroke-dasharray="5,5" opacity="0.7"/>')
        add(f'<line x1="{dx_div}" y1="570" x2="{dx_div}" y2="932" stroke="{c["border"]}" stroke-width="1" stroke-dasharray="5,5" opacity="0.7"/>')

    txt(1100, 520, "each cycle", size=10.5, col=c["amber"], weight="bold", anchor="middle")
    txt(1100, 562, "c = 0..K−2", size=10.5, col=c["amber"], weight="bold", anchor="middle")

    h_arrow(482, 538, 540, c["crimson"])
    h_arrow(1070, 1130, 540, c["amber"], bidir=True)
    h_arrow(1762, 1818, 540, c["teal"])
    h_arrow(2262, 2318, 540, c["violet"])
    h_arrow(2802, 2858, 540, c["teal"])

    # =========================================================================
    # STAGE 1: PLATFORM & CELL ZONES (x = 56..480) — Exact Worked M=4 Layout
    # =========================================================================
    gx, gy, cs = 96, 244, 68  # 340x340
    for idx in range(5):
        txt(gx - 8, gy + idx * cs + cs / 2 + 4, f"r{idx}", size=11, col=c["ink"], weight="bold", anchor="end")
        txt(gx + idx * cs + cs / 2, gy + 5 * cs + 16, f"c{idx}", size=11, col=c["ink"], weight="bold", anchor="middle")

    for r in range(5):
        for col in range(5):
            cx, cy = gx + col * cs, gy + r * cs
            add(f'<rect x="{cx}" y="{cy}" width="{cs}" height="{cs}" fill="{c["surface"]}" stroke="{c["border"]}" stroke-width="1.2"/>')
            is_special = (r, col) in ((2, 2), (0, 2), (2, 3), (4, 1), (1, 3), (1, 1))
            op = "0.06" if is_special else ("0.14" if mode == "dark" else "0.18")
            add(f'<image x="{cx+5}" y="{cy+5}" width="{cs-10}" height="{cs-10}" xlink:href="{sprites["crimson_nylium.png"]}" opacity="{op}" style="image-rendering:pixelated"/>')
            if (r, col) == (2, 2):
                add(f'<rect x="{cx}" y="{cy}" width="{cs}" height="{cs}" fill="{c["violet_bg"]}" stroke="{c["violet"]}" stroke-width="2.5"/>')
                add(f'<image x="{cx+14}" y="{cy+4}" width="38" height="38" xlink:href="{sprites["blocked_block.png"]}" style="image-rendering:pixelated"/>')
                add(f'<rect x="{cx+4}" y="{cy+44}" width="60" height="17" rx="4" fill="{c["pill_bg"]}"/>')
                txt(cx + cs / 2, cy + 56, "Blocked B", size=9.8, col=c["pill_fg"], weight="bold", anchor="middle")
            elif (r, col) == (0, 2):
                add(f'<rect x="{cx}" y="{cy}" width="{cs}" height="{cs}" fill="{c["amber_bg"]}" stroke="{c["amber"]}" stroke-width="2.5"/>')
                add(f'<image x="{cx+14}" y="{cy+4}" width="38" height="38" xlink:href="{sprites["cleared_dispenser.png"]}" style="image-rendering:pixelated"/>')
                add(f'<rect x="{cx+4}" y="{cy+44}" width="60" height="17" rx="4" fill="{c["pill_bg"]}"/>')
                txt(cx + cs / 2, cy + 56, "Edge t_1", size=10.2, col=c["pill_fg"], weight="bold", anchor="middle", math=True)
                add(f'<circle cx="{cx+11}" cy="{cy+11}" r="8" fill="{c["amber"]}"/>')
                txt(cx + 11, cy + 14.5, "1", size=9.5, col=c["coral_ink"], weight="bold", anchor="middle")
            elif (r, col) == (2, 3):
                add(f'<rect x="{cx}" y="{cy}" width="{cs}" height="{cs}" fill="{c["teal_bg"]}" stroke="{c["teal"]}" stroke-width="2.5"/>')
                add(f'<image x="{cx+14}" y="{cy+4}" width="38" height="38" xlink:href="{sprites["cleared_dispenser.png"]}" style="image-rendering:pixelated"/>')
                add(f'<rect x="{cx+4}" y="{cy+44}" width="60" height="17" rx="4" fill="{c["pill_bg"]}"/>')
                txt(cx + cs / 2, cy + 56, "Int. t_2", size=10.2, col=c["pill_fg"], weight="bold", anchor="middle", math=True)
                add(f'<circle cx="{cx+11}" cy="{cy+11}" r="8" fill="{c["teal"]}"/>')
                txt(cx + 11, cy + 14.5, "2", size=9.5, col=c["coral_ink"], weight="bold", anchor="middle")
            elif (r, col) == (4, 1):
                add(f'<rect x="{cx}" y="{cy}" width="{cs}" height="{cs}" fill="{c["crimson_bg"]}" stroke="{c["coral"]}" stroke-width="2.5"/>')
                add(f'<image x="{cx+14}" y="{cy+4}" width="38" height="38" xlink:href="{sprites["dispenser.png"]}" style="image-rendering:pixelated"/>')
                add(f'<rect x="{cx+3}" y="{cy+44}" width="62" height="17" rx="4" fill="{c["pill_bg"]}"/>')
                txt(cx + cs / 2, cy + 56, "Unclr t_3", size=10.2, col=c["pill_fg"], weight="bold", anchor="middle", math=True)
                add(f'<circle cx="{cx+11}" cy="{cy+11}" r="8" fill="{c["coral"]}"/>')
                txt(cx + 11, cy + 14.5, "3", size=9.5, col=c["coral_ink"], weight="bold", anchor="middle")
            elif (r, col) == (1, 3):
                add(f'<rect x="{cx}" y="{cy}" width="{cs}" height="{cs}" fill="{c["crimson_bg"]}" stroke="{c["coral"]}" stroke-width="2.5"/>')
                add(f'<image x="{cx+14}" y="{cy+4}" width="38" height="38" xlink:href="{sprites["dispenser.png"]}" style="image-rendering:pixelated"/>')
                add(f'<rect x="{cx+3}" y="{cy+44}" width="62" height="17" rx="4" fill="{c["pill_bg"]}"/>')
                txt(cx + cs / 2, cy + 56, "Unclr t_4", size=10.2, col=c["pill_fg"], weight="bold", anchor="middle", math=True)
                add(f'<circle cx="{cx+11}" cy="{cy+11}" r="8" fill="{c["coral"]}"/>')
                txt(cx + 11, cy + 14.5, "4", size=9.5, col=c["coral_ink"], weight="bold", anchor="middle")
            elif (r, col) == (1, 1):
                add(f'<rect x="{cx+3}" y="{cy+3}" width="{cs-6}" height="{cs-6}" fill="none" stroke="{c["violet"]}" stroke-width="2.2" stroke-dasharray="5,3"/>')
                add(f'<rect x="{cx+5}" y="{cy+16}" width="58" height="36" rx="5" fill="{c["pill_bg"]}"/>')
                txt(cx + cs / 2, cy + 32, "D_{noclr}", size=10.5, col=c["pill_fg"], weight="bold", anchor="middle", math=True)
                txt(cx + cs / 2, cy + 45, "(no clear)", size=9, col=c["pill_fg"], anchor="middle")

    # High-contrast Side p_g badge cleanly above (0,2)
    add(f'<rect x="{gx+2*cs+2}" y="{gy-34}" width="64" height="20" rx="5" fill="{c["amber_bg"]}" stroke="{c["amber"]}" stroke-width="1.4"/>')
    txt(gx + 2 * cs + 34, gy - 20, "Side p_g", size=10.5, col=c["ink"], weight="bold", anchor="middle", math=True)
    add(f'<line x1="{gx+2*cs+34}" y1="{gy-14}" x2="{gx+2*cs+34}" y2="{gy-3}" stroke="{c["amber"]}" stroke-width="2.2"/>')
    add(f'<polygon points="{gx+2*cs+29},{gy-6} {gx+2*cs+34},{gy} {gx+2*cs+39},{gy-6}" fill="{c["amber"]}"/>')

    txt(78, 612, "Dispenser d fires iff cell t_d above it is empty (0 BM if full)", size=11.5, col=c["ink"], weight="bold", math=True)
    txt(78, 630, "Between-cycle piston clears roots/fungi, NOT grown stems!", size=11, col=c["amber"], weight="bold")

    ly = 660
    for col_z, lbl_z, sub_z in [
        (c["amber"], "Edge C_{clr}", "γ=0.4 (side air drop), self-jam λ_d=0.4/9"),
        (c["teal"], "Interior C_{clr}", "γ=0 (surrounded → no side growth)"),
        (c["crimson"], "Uncleared A \\ C_{clr}", "timed γ_c(x) before Stage 2b"),
        (c["violet"], "Blocked B & D_{noclr}", "p_d(B)=0 | no clear piston allowed"),
    ]:
        add(f'<circle cx="86" cy="{ly}" r="6" fill="{col_z}"/>')
        txt(100, ly + 4, lbl_z, size=12, col=col_z, weight="bold", math=True)
        txt(244, ly + 4, sub_z, size=11.3, col=c["muted"], math=True)
        ly += 33

    add(f'<rect x="78" y="796" width="400" height="118" rx="8" fill="{c["tint"]}" stroke="{c["border"]}" stroke-width="1.1"/>')
    txt(94, 820, "Worked M = 4:  t_1(r0,c2), t_2(r2,c3), t_3(r4,c1), t_4(r1,c3)", size=11.4, weight="bold", math=True)
    txt(94, 846, "Active A = G \\ B  (N_{cell} = 24),  D_{noclr} = {(r1,c1)} (no piston)", size=11.2, col=c["ink"], math=True)
    txt(94, 872, "Dihedral symmetry:  G_{B,pin,noclr} ≤ G_B ≤ D_4 / D_2", size=11.2, col=c["muted"], math=True)
    txt(94, 896, "Intra-round clock: 4 cycles × 4 gt = 16 gt Stage 1", size=11.2, col=c["muted"])

    # =========================================================================
    # STAGE 2: DEPOSITION & KERNEL (x = 545..1070)
    # =========================================================================
    pill(556, 198, 508, 28, "Cycle c (4 gt): fire M=4 dispensers (π) → clear C_{clr} (c ≤ K−2)", c["crimson_bg"], c["crimson"], size=11.4, math=True)

    kx, ky, ks = 568, 246, 46
    for r in range(5):
        for col in range(5):
            wk = (3 - abs(r - 2)) * (3 - abs(col - 2))
            bg_k = c["crimson"] if wk == 9 else (c["crimson_bg"] if wk >= 4 else c["surface"])
            fg_k = c["badge_ink"] if wk == 9 else (c["crimson"] if wk >= 4 else c["muted"])
            add(f'<rect x="{kx+col*ks}" y="{ky+r*ks}" width="{ks}" height="{ks}" fill="{bg_k}" stroke="{c["border"]}" stroke-width="1"/>')
            txt(kx + col * ks + ks / 2, ky + r * ks + 28, str(wk), size=13.5, col=fg_k, weight="bold", anchor="middle")
    txt(kx + 115, ky + 252, "p_d(x) = k/81,  k = (3−|dx|)(3−|dy|)", size=12, weight="bold", anchor="middle", math=True)
    txt(kx + 115, ky + 274, "9 draws/use → s_0 = 1 − (8/9)^9 ≈ 0.6536", size=10.8, col=c["crimson"], weight="bold", anchor="middle", math=True)

    fx, fy, fw = 842, 246, 196
    add(f'<rect x="{fx}" y="{fy}" width="{fw}" height="170" rx="5" fill="{c["tint"]}" stroke="{c["border"]}" stroke-width="1.2"/>')
    txt(fx + fw / 2, fy + 76, "87 / 99", size=18, col=c["ink"], weight="bold", anchor="middle")
    txt(fx + fw / 2, fy + 100, "Crimson Roots", size=12, col=c["muted"], anchor="middle")
    txt(fx + fw / 2, fy + 118, "(replaceable)", size=10.8, col=c["muted"], anchor="middle")

    add(f'<rect x="{fx}" y="{fy+174}" width="{fw}" height="38" rx="5" fill="{c["crimson"]}"/>')
    txt(fx + fw / 2, fy + 198, "11/99 Fungi (1/9)", size=12, col=c["badge_ink"], weight="bold", anchor="middle")

    add(f'<rect x="{fx}" y="{fy+216}" width="{fw}" height="16" rx="4" fill="{c["violet"]}"/>')
    add(f'<line x1="{fx+fw/2}" y1="{fy+232}" x2="{fx+fw/2}" y2="{fy+240}" stroke="{c["violet"]}" stroke-width="1.5"/>')
    txt(fx + fw / 2, fy + 254, "1/99 Warped (protected)", size=11.5, col=c["violet"], weight="bold", anchor="middle")
    txt(fx + fw / 2, fy + 274, "Nylium weights (sum 99) per filled cell", size=10.2, col=c["muted"], anchor="middle")

    # Spacious, higher-readability Exact 2^M & Pairs + Kirkwood box
    add(f'<rect x="556" y="542" width="510" height="372" rx="10" fill="{c["surface"]}" stroke="{c["border"]}" stroke-width="1.3"/>')
    txt(576, 572, "Exact 2^M & Pairs + Kirkwood", size=15.5, weight="bold", family="DejaVu Serif", math=True)
    pill(900, 554, 154, 22, "O(2^M) → O(M² K N_{cell})", c["tint"], c["muted"], size=9.8, math=True)

    add(f'<rect x="576" y="592" width="84" height="54" rx="5" fill="{c["crimson_bg"]}" stroke="{c["crimson"]}" stroke-width="1.6"/>')
    add(f'<rect x="628" y="608" width="84" height="54" rx="5" fill="{c["amber_bg"]}" stroke="{c["amber"]}" stroke-width="1.6"/>')
    txt(588, 612, "d", size=13, col=c["crimson"], weight="bold")
    txt(694, 652, "e", size=13, col=c["amber"], weight="bold")
    txt(644, 639, "x", size=13, col=c["ink"], weight="bold", anchor="middle")
    txt(724, 610, "Why Kirkwood? Tracks pair overlaps O(M²), not 2^M:", size=10.8, col=c["ink"], weight="bold", math=True)
    txt(726, 634, "Q(x)=P(empty x),  P_e(x)=P(A_x ∩ A_{t_e})", size=11.6, col=c["muted"], math=True)
    txt(726, 656, "s_d(x)=1−m_d(x),  m_d(S)=(1−∑_{x∈S} p_d(x))^9", size=11.4, col=c["muted"], math=True)

    txt(576, 696, "Exact 2^M:  Q′(S) = Q(S) − (1 − m_d(S)) Q(S ∪ {t_d})", size=12.4, col=c["ink"], weight="bold", math=True)
    txt(576, 728, "Exact Marginal (∀x):  Q′(x) = Q(x) − s_d(x) P_d(x)", size=12.4, col=c["crimson"], weight="bold", math=True)
    txt(576, 760, "Kirkwood (x≠t_d,t_e):  P_e′(x) = P_e(x) − (1 − m_d({x,t_e})) κ", size=12.2, col=c["ink"], weight="bold", math=True)
    txt(576, 790, "κ ∈ [κ_{lo}, κ_{hi}],  κ_{raw} = P_e(x)P_d(x)P_e(t_d) / (Q(x)Q(t_e)Q(t_d))", size=11.6, col=c["muted"], math=True)
    txt(576, 820, "Exact Pairs:  P_d′(x) = m_d({x,t_d}) P_d(x),  P_e′(t_d) = m_d({t_d,t_e}) P_e(t_d)", size=11.5, col=c["muted"], math=True)
    txt(576, 854, "Totals (j=1..N, N=MK):  B_{raw} = ∑_j Q_{j−1}(t_{d(j)})  |  G_{tot}(x) = ∑_c G^{(c)}(x)", size=11.4, col=c["amber"], weight="bold", math=True)
    txt(576, 886, "G^{(c)}(x) = cycle-c generated foliage  |  Error ≤ 0.16% vs Exact 2^M", size=11.5, col=c["teal"], weight="bold", math=True)

    # =========================================================================
    # STAGE 3: BETWEEN-CYCLE CLEAR, JAM & y+1 3D COUPLING (x = 1135..1760)
    # =========================================================================
    txt(1445, 204, "Ring-2 Wart Occlusion ψ_z(y)  (y_{plat} + 1, hat base = 0)", size=14.5, weight="bold", family="DejaVu Serif", anchor="middle", math=True)
    yx, yy, ys = 1165, 224, 50
    for r in range(5):
        for col in range(5):
            cx, cy = yx + col * ys, yy + r * ys
            cheb = max(abs(r - 2), abs(col - 2))
            if cheb == 0:
                add(f'<rect x="{cx}" y="{cy}" width="{ys}" height="{ys}" fill="{c["crimson"]}" stroke="{c["border"]}" stroke-width="1"/>')
                txt(cx + ys / 2, cy + 30, "Stem", size=11, col=c["badge_ink"], weight="bold", anchor="middle")
            elif cheb == 1:
                add(f'<rect x="{cx}" y="{cy}" width="{ys}" height="{ys}" fill="{c["teal_bg"]}" stroke="{c["teal"]}" stroke-width="1.2"/>')
                txt(cx + ys / 2, cy + 29, "0%", size=11.5, col=c["teal"], weight="bold", anchor="middle")
            else:
                add(f'<rect x="{cx}" y="{cy}" width="{ys}" height="{ys}" fill="{c["violet_bg"]}" stroke="{c["violet"]}" stroke-width="1.2"/>')
                txt(cx + ys / 2, cy + 29, "4.1%", size=10.5, col=c["violet"], weight="bold", anchor="middle")
    txt(yx + 125, yy + 276, "Canopy around z (Ring 1: 0%, Ring 2: 4.1%)", size=11.2, col=c["muted"], anchor="middle")

    add(f'<rect x="1435" y="224" width="320" height="118" rx="8" fill="{c["teal_bg"]}" stroke="{c["teal"]}" stroke-width="1.4"/>')
    txt(1450, 246, "Air-Space Root Popping (Ring 1 & 2)", size=13, col=c["teal"], weight="bold")
    txt(1450, 268, "Canopy hat clears 87/99 roots into air:", size=11.8, col=c["ink"])
    txt(1450, 290, "Ring 1: 27.5% air  |  Ring 2: 23.4% air", size=11.8, col=c["ink"], weight="bold")
    txt(1450, 314, "5.94 freed/fungus → +0.75%..+8.69% F_{real}", size=11.4, col=c["teal"], weight="bold", math=True)

    add(f'<rect x="1435" y="356" width="326" height="162" rx="8" fill="{c["violet_bg"]}" stroke="{c["violet"]}" stroke-width="1.4"/>')
    txt(1450, 378, "PBLOCK Wart Occlusion (Ring 2)", size=13, col=c["violet"], weight="bold")
    txt(1450, 400, "ψ_z(y) = 33/800 = 4.125%  (0% on Ring 1)", size=11.5, col=c["ink"], math=True)
    txt(1450, 424, "σ^{(c)}(y) = ∏_{z∈C_{clr}} (1 − (1/9)γ(z)G^{(c)}(z)ψ_z(y))", size=10.6, col=c["ink"], weight="bold", math=True)
    txt(1450, 448, "Q′(S) = (∏_{y∈S} σ^{(c)}(y)) Q(S)  (blocks growth)", size=11.2, col=c["ink"], math=True)
    txt(1450, 474, "Wart on t_e jams even interior t_e!", size=11.4, col=c["violet"], weight="bold", math=True)
    txt(1450, 498, "Self-jam guard: a_z−Q_{pre}^{(c)}(z); totals use G_{tot}", size=11, col=c["muted"], math=True)

    # Bottom half of Stage 3: Stem Jamming Survival Staircase
    add(f'<rect x="1165" y="542" width="596" height="372" rx="10" fill="{c["surface"]}" stroke="{c["amber"]}" stroke-width="1.4"/>')
    txt(1188, 572, "Between-Cycle Clearing & Permanent Stem Jamming", size=14.5, col=c["amber"], weight="bold", family="DejaVu Serif")
    txt(1188, 598, "a_d′ = (1 − λ_d) a_d + λ_d Q(t_d),  Q′(t_d) = a_d′   [Edge λ_d=0.4/9 | Int. 0]", size=11.8, col=c["ink"], weight="bold", math=True)
    txt(1188, 620, "a_c = survival entering cycle c (lone-dispenser curve; a_{K−1} enters c=K−1)", size=11.2, col=c["muted"], math=True)

    sx0, sy0 = 1228, 804
    add(f'<line x1="{sx0}" y1="{sy0}" x2="{sx0+490}" y2="{sy0}" stroke="{c["border"]}" stroke-width="1.5"/>')
    add(f'<line x1="{sx0}" y1="{sy0}" x2="{sx0}" y2="656" stroke="{c["border"]}" stroke-width="1.5"/>')
    txt(sx0 - 6, 670, "1.00", size=10.8, col=c["muted"], anchor="end")
    txt(sx0 - 6, 730, "0.925", size=10.8, col=c["muted"], anchor="end")
    txt(sx0 - 6, 790, "0.85", size=10.8, col=c["muted"], anchor="end")
    txt(sx0 - 8, 810, "//", size=10.5, col=c["amber"], weight="bold", anchor="end")

    steps_a = [(0, 1.000), (1, 0.971), (2, 0.943), (3, 0.915)]
    for idx_s, (sc, aval) in enumerate(steps_a):
        bx_s = sx0 + 28 + idx_s * 115
        bh = (aval - 0.85) / 0.15 * 115 + 15
        by_s = sy0 - bh
        add(f'<rect x="{bx_s}" y="{by_s:.1f}" width="74" height="{bh:.1f}" rx="4" fill="{c["amber_bg"]}" stroke="{c["amber"]}" stroke-width="1.5"/>')
        txt(bx_s + 37, by_s - 8, f"a_{sc} = {aval:.3f}", size=11.5, col=c["amber"], weight="bold", anchor="middle", math=True)
        txt(bx_s + 37, sy0 + 18, f"c = {sc}", size=11.5, col=c["muted"], anchor="middle")
    txt(1188, 856, "Telescoped BnB bound:  ∑_{c=0}^{K−2} Δ_c = 1 − a_d^{(K−1)}", size=12, col=c["ink"], weight="bold", math=True)
    txt(1188, 882, "Pair floor: P_d′(x) ≥ (1−λ_d) max(P_d(x), a_d Q(x)−(1−a_d)) + λ_d P_d(x)", size=11.0, col=c["muted"], math=True)

    # =========================================================================
    # STAGE 4: STAGE 2a POST-ROUND GROWTH (x = 1825..2255)
    # =========================================================================
    txt(2040, 204, "Cycle-Indexed Growth  γ_c(x)", size=16, weight="bold", family="DejaVu Serif", anchor="middle", math=True)
    txt(2040, 228, "All uncleared x ∈ A \\ C_{clr}:  γ_c(x) = 1 − (1 − 0.4)^{K−c+r_{pre}}", size=12, col=c["teal"], weight="bold", anchor="middle", math=True)
    txt(2040, 248, "40%/4 gt attempt (C_{clr} at c=K−1 uses γ_{fin}: 0.4 edge, 0 int.)", size=11, col=c["muted"], anchor="middle", math=True)

    gx4, gy4 = 1860, 560
    add(f'<line x1="{gx4}" y1="{gy4}" x2="{gx4+370}" y2="{gy4}" stroke="{c["ink"]}" stroke-width="1.8"/>')
    bars4 = [
        ("c=0", "5 att", 0.9222, c["teal"]),
        ("c=1", "4 att", 0.8704, c["teal"]),
        ("c=2", "3 att", 0.7840, c["amber"]),
        ("c=3", "2 att", 0.6400, c["crimson"]),
    ]
    for i, (bl, al, gv, bc) in enumerate(bars4):
        bx4 = gx4 + 18 + i * 88
        bh4 = gv * 245
        add(f'<rect x="{bx4}" y="{gy4-bh4:.1f}" width="58" height="{bh4:.1f}" rx="5" fill="{bc}"/>')
        txt(bx4 + 29, gy4 - bh4 - 12, f"{gv*100:.1f}%", size=13, col=bc, weight="bold", anchor="middle")
        txt(bx4 + 29, gy4 + 22, bl, size=12.5, weight="bold", anchor="middle")
        txt(bx4 + 29, gy4 + 40, al, size=11, col=c["muted"], anchor="middle")

    add(f'<rect x="1845" y="640" width="390" height="274" rx="10" fill="{c["surface"]}" stroke="{c["teal"]}" stroke-width="1.4"/>')
    txt(2040, 678, "Realised Grown Fungi", size=14.5, col=c["teal"], weight="bold", anchor="middle", family="DejaVu Serif")
    txt(2040, 714, "F_{real} = (1/9) ∑_{x,c} γ_c(x) G^{(c)}(x)", size=13.5, col=c["ink"], weight="bold", anchor="middle", math=True)
    txt(2040, 750, "Wald BM (1/0.4 = 2.5):  B_{grow} = 2.5 F_{real}", size=12.8, col=c["crimson"], weight="bold", anchor="middle", math=True)
    txt(2040, 788, "Example:  F_{real} = 1.847  →  B_{grow} = 4.62 BM", size=12.5, col=c["teal"], weight="bold", anchor="middle", math=True)
    txt(2040, 826, "r_{pre} = pre-reset growth cycles (4 gt each)", size=11.5, col=c["ink"], anchor="middle", math=True)
    txt(2040, 854, "r_{pre} ∈ {0..10, ∞}:  r_{pre}=0 drops F_{real} −19.4% (6×5 bench.)", size=11, col=c["muted"], anchor="middle", math=True)

    # =========================================================================
    # STAGE 5: 3D SIDE-ELEVATION HARDWARE OCCLUSION & RESET (x = 2325..2795)
    # =========================================================================
    txt(2560, 204, "3D Layer Occlusion & Piston Reset", size=16, weight="bold", family="DejaVu Serif", anchor="middle")
    txt(2560, 228, "True vertical elevation (y_{plat} − 1 to y_{plat} + 3)", size=12, col=c["muted"], anchor="middle", math=True)

    ex0, ey_base, ew, eh = 2395, 550, 112, 70
    for y_pos, y_lbl in [
        (ey_base + 12, "y−1"),
        (ey_base - eh + 12, "y_{plat}"),
        (ey_base - 2 * eh + 12, "y+1"),
        (ey_base - 3 * eh + 12, "y+2 (L2)"),
        (ey_base - 4 * eh + 12, "y+3 (L3)"),
    ]:
        txt(ex0 - 10, y_pos + 24, y_lbl, size=11, weight="bold", anchor="end", math=True)

    for ci, col_lbl in enumerate(["dx = −1", "dx = 0 (z)", "dx = +1 (t_e)"]):
        bx_e = ex0 + ci * ew
        txt(bx_e + ew / 2, ey_base + eh + 18, col_lbl, size=11, col=c["muted"], weight="bold", anchor="middle", math=True)
        add(f'<rect x="{bx_e+2}" y="{ey_base-eh}" width="{ew-4}" height="{eh-4}" rx="4" fill="{c["crimson_bg"]}" stroke="{c["crimson"]}" stroke-width="1.2"/>')
        add(f'<image x="{bx_e+8}" y="{ey_base-eh+14}" width="32" height="32" xlink:href="{sprites["crimson_nylium.png"]}" opacity="0.65" style="image-rendering:pixelated"/>')
        add(f'<rect x="{bx_e+43}" y="{ey_base-eh+20}" width="60" height="20" rx="4" fill="{c["pill_bg"]}"/>')
        txt(bx_e + 73, ey_base - eh + 34, "Nylium", size=10.5, col=c["pill_fg"], weight="bold", anchor="middle")
        if ci == 1:
            add(f'<rect x="{bx_e+2}" y="{ey_base}" width="{ew-4}" height="{eh-4}" rx="4" fill="{c["surface"]}" stroke="{c["border"]}"/>')
            add(f'<image x="{bx_e+8}" y="{ey_base+14}" width="32" height="32" xlink:href="{sprites["dispenser.png"]}" style="image-rendering:pixelated"/>')
            txt(bx_e + 46, ey_base + 35, "Disp z", size=10.8, weight="bold")
        elif ci == 2:
            add(f'<rect x="{bx_e+2}" y="{ey_base}" width="{ew-4}" height="{eh-4}" rx="4" fill="{c["amber_bg"]}" stroke="{c["amber"]}"/>')
            add(f'<image x="{bx_e+8}" y="{ey_base+14}" width="32" height="32" xlink:href="{sprites["cleared_dispenser.png"]}" style="image-rendering:pixelated"/>')
            txt(bx_e + 46, ey_base + 35, "Clr t_e", size=10.8, col=c["amber"], weight="bold", math=True)
        y1 = ey_base - 2 * eh
        if ci == 1:
            add(f'<rect x="{bx_e+2}" y="{y1}" width="{ew-4}" height="{eh-4}" rx="4" fill="{c["crimson"]}"/>')
            txt(bx_e + ew / 2, y1 + 36, "Stem (dy=0)", size=10.8, col=c["badge_ink"], weight="bold", anchor="middle")
        else:
            add(f'<rect x="{bx_e+2}" y="{y1}" width="{ew-4}" height="{eh-4}" rx="4" fill="{c["teal_bg"]}" stroke="{c["teal"]}" stroke-dasharray="4,3"/>')
            txt(bx_e + ew / 2, y1 + 36, "Air / Canopy", size=10.2, col=c["teal"], weight="bold", anchor="middle")
        y2 = ey_base - 3 * eh
        if ci == 2:
            add(f'<rect x="{bx_e+2}" y="{y2}" width="{ew-4}" height="{eh-4}" rx="4" fill="{c["amber_bg"]}" stroke="{c["amber"]}" stroke-width="1.8"/>')
            txt(bx_e + ew / 2, y2 + 27, "Reset Piston ↓", size=10.2, col=c["amber"], weight="bold", anchor="middle")
            txt(bx_e + ew / 2, y2 + 44, "−1.00 stem", size=10, col=c["ink"], anchor="middle")
        else:
            add(f'<rect x="{bx_e+2}" y="{y2}" width="{ew-4}" height="{eh-4}" rx="4" fill="{c["tint"]}" stroke="{c["teal"]}" stroke-width="1.5"/>')
            txt(bx_e + ew / 2, y2 + 27, "L2 Growth (Active)", size=9.8, col=c["teal"], weight="bold", anchor="middle")
            txt(bx_e + ew / 2, y2 + 44, "−1.00s −1.50w", size=10, col=c["ink"], anchor="middle")
        y3 = ey_base - 4 * eh
        add(f'<rect x="{bx_e+2}" y="{y3}" width="{ew-4}" height="{eh-4}" rx="4" fill="{c["surface"]}" stroke="{c["border"]}" stroke-dasharray="4,3"/>')
        txt(bx_e + ew / 2, y3 + 27, "L3 Hoppers (Opt.)", size=9.8, col=c["muted"], weight="bold", anchor="middle")
        txt(bx_e + ew / 2, y3 + 44, "−1.00s −2.39w", size=10, col=c["muted"], anchor="middle")

    txt(2560, 666, "Standalone deltas/fungus (s=stems, w=warts); piston above t_e clears at c ≤ K−2 & reset", size=10.6, col=c["muted"], anchor="middle", math=True)

    add(f'<rect x="2345" y="688" width="430" height="226" rx="10" fill="{c["surface"]}" stroke="{c["violet"]}" stroke-width="1.4"/>')
    txt(2560, 726, "Stage 2b: Piston Reset Sweep (8 gt)", size=14.5, col=c["violet"], weight="bold", anchor="middle", family="DejaVu Serif")
    txt(2560, 762, "Clears stems, warts, roots & ungrown fungi.", size=12, col=c["ink"], anchor="middle")
    txt(2560, 798, "T_{round} = 4K + 4·r_{pre} + reset_{gt} = 28 gt", size=13, col=c["violet"], weight="bold", anchor="middle", math=True)
    txt(2560, 834, "Rounds/hr = 72,000 / 28 = 2,571.4", size=13, col=c["ink"], weight="bold", anchor="middle")
    txt(2560, 870, "Config: 0, Layer 2 (worked), or Layers 2 & 3 occluded", size=11.8, col=c["muted"], anchor="middle")

    # =========================================================================
    # STAGE 6: WORKED 3D HEATMAP, BM WATERFALL & OPTIMISERS (x = 2865..3350)
    # =========================================================================
    txt(3108, 204, "Worked Outputs, Heatmap & Optimisers", size=15.5, weight="bold", family="DejaVu Serif", anchor="middle")
    txt(3108, 226, "5×5 ctr-blk, M=4, K=4, r_{pre}=1, L2, η_{blast}=0.65", size=11.8, col=c["muted"], anchor="middle", math=True)

    hx, hy, hs = 2890, 252, 31  # 155x155 with r0..r4 & c0..c4 ticks
    for idx in range(5):
        txt(hx - 6, hy + idx * hs + hs / 2 + 3.5, f"r{idx}", size=9.2, col=c["muted"], weight="bold", anchor="end")
        txt(hx + idx * hs + hs / 2, hy + 5 * hs + 12, f"c{idx}", size=9.2, col=c["muted"], weight="bold", anchor="middle")
    for r in range(5):
        for col in range(5):
            val = WORKED_DES_GRID[r][col]
            if (r, col) == (2, 2):
                bg_h = c["violet_bg"]
                fg_h = c["ink"]
                lbl_h = "B"
            elif (r, col) == (2, 3):
                bg_h = c["teal_bg"]
                fg_h = c["teal"]
                lbl_h = "0.00"
            elif val >= 0.10:
                bg_h = c["crimson"]
                fg_h = c["badge_ink"]
                lbl_h = f"{val:.2f}"
            elif val >= 0.08:
                bg_h = c["heat_mid"]
                fg_h = c["ink"]
                lbl_h = f"{val:.2f}"
            else:
                bg_h = c["heat_low"]
                fg_h = c["ink"]
                lbl_h = f"{val:.2f}"
            add(f'<rect x="{hx+col*hs}" y="{hy+r*hs}" width="{hs}" height="{hs}" fill="{bg_h}" stroke="{c["border"]}" stroke-width="0.9"/>')
            txt(hx + col * hs + hs / 2, hy + r * hs + 19, lbl_h, size=8.4, col=fg_h, weight="bold", anchor="middle")
    txt(hx + 77, hy + 5 * hs + 28, "E[Fungi]/cell (∑=1.847; t_2=0.00)", size=10.2, col=c["muted"], anchor="middle", math=True)

    add(f'<rect x="3062" y="250" width="282" height="170" rx="10" fill="{c["teal_bg"]}" stroke="{c["teal"]}" stroke-width="1.6"/>')
    txt(3203, 278, "3D Stems / hr", size=14, col=c["teal"], weight="bold", anchor="middle", family="DejaVu Serif")
    txt(3203, 314, "35,802 / hr", size=24, col=c["ink"], weight="bold", anchor="middle")
    txt(3203, 342, "1.847 × 7.537 (3D yield/fungus) = 13.923/rnd", size=10.2, col=c["teal"], weight="bold", anchor="middle")
    txt(3203, 366, "13.923 × 2,571.4 rounds/hr → 35,802", size=11.0, col=c["ink"], anchor="middle")
    txt(3203, 390, "(3D overlap + L2 −1.00s + reset dy=1)", size=10.5, col=c["muted"], anchor="middle")

    # Visual Bone-Meal Balance Bar
    add(f'<rect x="2875" y="458" width="469" height="252" rx="10" fill="{c["surface"]}" stroke="{c["amber"]}" stroke-width="1.5"/>')
    txt(2893, 484, "Net Bone-Meal Balance  (Inputs vs Outputs)", size=13.8, col=c["amber"], weight="bold", family="DejaVu Serif")
    pill(3260, 466, 72, 22, "DEFICIT", c["crimson_bg"], c["crimson"], size=10.5)
    txt(2893, 508, "B_{raw} = 8.83,  C_{comp} = 21.54 (excess roots) → B_{comp} = 1.74", size=10.8, col=c["muted"], math=True)
    txt(2893, 528, "B_{prod} = B_{raw} − B_{comp} = 7.09  (net production cost)", size=10.8, col=c["ink"], weight="bold", math=True)

    bar_x, bar_w = 2978, 128
    txt(2893, 562, "Cost B_{net}", size=11.5, weight="bold", math=True)
    add(f'<rect x="{bar_x}" y="548" width="{bar_w}" height="19" rx="4" fill="{c["crimson"]}"/>')
    txt(bar_x + bar_w + 10, 562, "11.71 BM (7.09 + 4.62)", size=11, col=c["crimson"], weight="bold")

    w_bar = bar_w * (8.54 / 11.71)
    txt(2893, 592, "Wart Return", size=11.5, weight="bold")
    add(f'<rect x="{bar_x}" y="578" width="{w_bar:.1f}" height="19" rx="4" fill="{c["teal"]}"/>')
    txt(bar_x + w_bar + 10, 592, "8.54 BM (0.65×105.8; 1.847×57.3=105.8)", size=10.2, col=c["teal"], weight="bold")

    txt(2893, 628, "Balance: −3.17 BM < 0  (B_{prod}/F_{real} = 3.84 > β_{BM} ≈ 2.12)", size=10.8, col=c["crimson"], weight="bold", math=True)
    txt(2893, 656, "Intentional suboptimal layout (Int. t_2 γ(t_2)=0 wastes BM) → BnB prunes", size=10.8, col=c["muted"], math=True)
    txt(2893, 684, "Composter: η_{col}=0.825 (13/133), 17/137 BM/wart  |  Blast: η_{blast}=0.65", size=10.8, col=c["muted"], math=True)

    # Stemlight Optimisers
    add(f'<rect x="2875" y="722" width="469" height="192" rx="10" fill="{c["violet_bg"]}" stroke="{c["violet"]}" stroke-width="1.5"/>')
    txt(2893, 754, "Stemlight Optimisers & Verification", size=14.5, col=c["violet"], weight="bold", family="DejaVu Serif")
    txt(2893, 788, "• Exact BnB: 2D + B + pins + D_{noclr} + stem jam + BM cap (1.31× pruner)", size=11.4, col=c["ink"], math=True)
    txt(2893, 818, "• Simulated Annealing: Full 2D + 3D y+1 + γ_c + L2/L3 occlusion", size=11.4, col=c["ink"], math=True)
    txt(2893, 848, "• Exact Bounds: union\\_clear, U_{dec} (target-decay exact bound)", size=11.4, col=c["ink"], math=True)
    txt(2893, 882, "Verified: 5.87M C++ IBP (interval) enclosure checks (0 violations)", size=11.0, col=c["teal"], weight="bold")

    # =========================================================================
    # DEDICATED SYMBOL KEY STRIP (y = 942..986) + FOOTER
    # =========================================================================
    add(f'<rect x="56" y="942" width="3288" height="44" rx="8" fill="{c["tint"]}" stroke="{c["border"]}" stroke-width="1.2"/>')
    txt(74, 969, "SYMBOL KEY:", size=12, col=c["crimson"], weight="bold")
    sym_items = [
        (186, "Q(S) = Prob(S empty)"),
        (372, "A_x = cell x empty"),
        (540, "Q_{pre} = pre-clear emptiness"),
        (788, "PBLOCK = y+1 wart occlusion"),
        (1048, "w_0 = 57.3 warts/fungus"),
        (1296, "B_{prod} = B_{raw} − B_{comp}"),
        (1546, "β_{BM} = η_{blast}·w_0/(137/17) − 2.5"),
        (1860, "λ_d = self-jam rate"),
    ]
    for sx_k, s_lbl in sym_items:
        txt(sx_k, 969, s_lbl, size=11.4, col=c["ink"], math=True)

    add(f'<line x1="56" y1="1014" x2="3344" y2="1014" stroke="{c["border"]}" stroke-width="1.2"/>')
    txt(
        56,
        1044,
        "Nether Silviculture Series  •  Foundations (notation\\_and\\_axioms)  •  Paper 01 (Pairs+Kirkwood §§5–6, Clearing & Jamming §§9–10, y+1 PBLOCK §11.1, γ_c §11.2)  •  Paper 02 (Exact BnB, D_{noclr} Cor. 7.2, BM Pruner Thm. 9.1, Jam Bound Prop. 10.2, U_{dec} Prop. 11.1)",
        size=12.2,
        col=c["muted"],
        math=True,
    )

    add("</svg>")
    return "\n".join(parts)


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    sprites = {
        name: b64_sprite(name)
        for name in ("dispenser.png", "cleared_dispenser.png", "crimson_nylium.png", "blocked_block.png")
    }
    for mode in ("light", "dark"):
        svg_path = OUT_DIR / f"playerless_core_v16_{mode}.svg"
        png_path = OUT_DIR / f"playerless_core_v16_{mode}.png"
        svg_path.write_text(build_svg(mode, sprites), encoding="utf-8")
        subprocess.run(
            ["convert", "-density", "144", str(svg_path), "-resize", f"{W}x{H}", str(png_path)],
            check=True,
        )
        print(f"Generated {svg_path} & {png_path}")


if __name__ == "__main__":
    main()
