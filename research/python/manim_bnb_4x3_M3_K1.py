"""Minimalist Manim animation of Branch-and-Bound tree search and pruning
on a 4x3 crimson platform (M = 3, K = 1), written for Manim Community v0.22+.

Render:
    manim -qh --disable_caching research/python/manim_bnb_4x3_M3_K1.py BnBSearchTreeScene
"""

import json
from pathlib import Path
import numpy as np
from manim import *

REPO = Path(__file__).resolve().parents[2]
TRACE_PATH = REPO / "research" / "python" / "data" / "m3_4x3_k1_trace.json"

BG_HEX = "#16191f"
C_LINE = ManimColor("#252a34")
C_TEXT = ManimColor("#e2e6ed")
C_MUTED = ManimColor("#7e8694")
C_OPEN = ManimColor("#899bb0")
C_PRUNE = ManimColor("#c86464")
C_BEST_SO_FAR = ManimColor("#d9ae59")
C_SUBOPT = ManimColor("#555f6e")
C_OPT = ManimColor("#58c182")

FRAME_W = 14.222222222222221
FRAME_H = 8.0


def load_tree_geometry():
    data = json.loads(TRACE_PATH.read_text())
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
    opt_path_ids = set()
    cur = opt_leaf_id
    while cur != -1:
        opt_path_ids.add(cur)
        cur = by_id[cur]["parent_id"]

    x0_px, x1_px = 185.0, 1860.0
    avail_w = x1_px - x0_px

    def slot_w(nid):
        n = by_id[nid]
        ch = children[nid]
        if not ch:
            return 1.35 if n["depth"] == 0 else (1.05 if n["depth"] == 1 else 1.0)
        return sum(slot_w(c) for c in ch)

    gap_set = 0.72
    tot_units = sum(slot_w(nid) for nid in h0_nodes) + gap_set * (len(h0_nodes) - 1)
    u_px = avail_w / tot_units

    y_root = 158.0
    y_h0 = [326.0, 360.0]
    y_h1 = [548.0, 576.0, 604.0]
    y_h2 = [786.0, 814.0]
    y_h2_opt = 840.0

    px_x, px_y, px_r = {}, {}, {}
    stg = {"0": 0, "1": 0, "2": 0}

    def place(nid, cur_x):
        n = by_id[nid]
        ch = children[nid]
        d = n["depth"]
        if not ch:
            w = slot_w(nid) * u_px
            px_x[nid] = cur_x + w / 2.0
            if d == 0:
                px_y[nid] = y_h0[stg["0"] % 2]
                stg["0"] += 1
                px_r[nid] = 6.0
            elif d == 1:
                px_y[nid] = y_h1[stg["1"] % 3]
                stg["1"] += 1
                px_r[nid] = 4.5
            else:
                if n["is_global_opt"]:
                    px_y[nid] = y_h2_opt
                    px_r[nid] = 8.4
                else:
                    px_y[nid] = y_h2[stg["2"] % 2]
                    stg["2"] += 1
                    px_r[nid] = 4.6 if n["status"] == "leaf_subopt" else 5.6
            return cur_x + w

        cx = cur_x
        xs = []
        for c in ch:
            cx = place(c, cx)
            xs.append(px_x[c])
        px_x[nid] = 0.5 * (xs[0] + xs[-1])
        if d == 0:
            px_y[nid] = y_h0[stg["0"] % 2]
            stg["0"] += 1
            px_r[nid] = 8.0 if nid in opt_path_ids else 6.8
        else:
            px_y[nid] = y_h1[stg["1"] % 3]
            stg["1"] += 1
            px_r[nid] = 6.2 if nid in opt_path_ids else 5.2
        return cx

    cx = x0_px
    for nid in h0_nodes:
        cx = place(nid, cx) + gap_set * u_px

    root_px_x = 0.5 * (x0_px + x1_px)
    root_px_r = 13.0

    pts = [("root", root_px_x, y_root, root_px_r)] + [
        (nid, px_x[nid], px_y[nid], px_r[nid]) for nid in px_x
    ]
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            d2 = (pts[i][1] - pts[j][1]) ** 2 + (pts[i][2] - pts[j][2]) ** 2
            assert d2 >= (pts[i][3] + pts[j][3] - 0.5) ** 2, f"Overlap at {pts[i][0]}, {pts[j][0]}"

    scale_px = FRAME_W / 1920.0

    def to_pt(x, y):
        return np.array([(x - 960.0) * scale_px, (540.0 - y) * scale_px, 0.0])

    pos = {"root": to_pt(root_px_x, y_root)}
    rad = {"root": root_px_r * scale_px}
    for nid in px_x:
        pos[nid] = to_pt(px_x[nid], px_y[nid])
        rad[nid] = px_r[nid] * scale_px

    return nodes, by_id, opt_leaf_id, opt_path_ids, pos, rad, to_pt


class BnBSearchTreeScene(Scene):
    def construct(self):
        self.camera.background_color = BG_HEX
        nodes, by_id, opt_leaf_id, opt_path_ids, pos, rad, to_pt = load_tree_geometry()
        step_ordered = sorted(nodes, key=lambda n: n["step"])
        step_tracker = ValueTracker(-1.0)
        self.add(step_tracker)

        # Horizontal depth guide lines (quiet background reference)
        guides = VGroup()
        for y_px, lbl_txt in [(158.0, "root"), (343.0, "h = 0"), (576.0, "h = 1"), (800.0, "h = 2")]:
            p_l = to_pt(150.0, y_px)
            p_r = to_pt(1875.0, y_px)
            guides.add(Line(p_l, p_r, stroke_color=C_LINE, stroke_width=1.0, stroke_opacity=0.75))
            guides.add(Text(lbl_txt, font_size=13, color=C_MUTED).next_to(p_l, LEFT, buff=0.14))
        self.add(guides)

        # Static header & counters (normal capitalisation, clear open margin above tree)
        title_grp = VGroup(
            Text("Branch-and-bound on 4x3 crimson (M = 3, K = 1)", font_size=21, weight=BOLD, color=C_TEXT),
            Text("60 canonical layouts, 360 firing orders", font_size=13, color=C_MUTED),
        ).arrange(DOWN, aligned_edge=LEFT, buff=0.05).to_corner(UL, buff=0.30)

        kpi_pr_x = to_pt(1365.0, 0.0)[0]
        kpi_lv_x = to_pt(1555.0, 0.0)[0]
        kpi_fi_x = to_pt(1775.0, 0.0)[0]
        kpi_lbl_y = to_pt(0.0, 34.0)[1]
        kpi_val_y = to_pt(0.0, 70.0)[1]

        lbl_pr = Text("Pruned", font_size=13, color=C_MUTED).move_to([kpi_pr_x, kpi_lbl_y, 0.0])
        lbl_lv = Text("Leaves checked", font_size=13, color=C_MUTED).move_to([kpi_lv_x, kpi_lbl_y, 0.0])
        lbl_fi = Text("Best score", font_size=13, color=C_MUTED).move_to([kpi_fi_x, kpi_lbl_y, 0.0])
        self.add(title_grp, lbl_pr, lbl_lv, lbl_fi)

        # Bottom threshold reference line and 4x3 preview tile backdrop
        y_base = to_pt(0.0, 1024.0)[1]
        y_top = to_pt(0.0, 928.0)[1]
        x_chart_l = to_pt(185.0, 0.0)[0]
        x_chart_r = to_pt(1860.0, 0.0)[0]

        def gy(fv):
            return y_base + ((fv - 0.56) / 0.34) * (y_top - y_base)

        y_opt_l = gy(0.864391)
        target_line = DashedLine(
            [x_chart_l, y_opt_l, 0.0],
            [x_chart_r, y_opt_l, 0.0],
            dash_length=0.06,
            dashed_ratio=0.5,
            stroke_color=C_OPT,
            stroke_width=1.0,
            stroke_opacity=0.45,
        )
        fstar_lbl = Text("0.864", font_size=11, color=C_OPT).set_opacity(0.75).next_to(
            [x_chart_l, y_opt_l, 0.0], LEFT, buff=0.08
        )
        base_ax = Line([x_chart_l, y_base, 0.0], [x_chart_r, y_base, 0.0], stroke_color=C_LINE, stroke_width=1.2)
        ax_lbl = Text("Best score so far", font_size=12, color=C_MUTED).next_to(
            base_ax.get_left(), DOWN, buff=0.08, aligned_edge=LEFT
        )

        cell_sz = 0.145
        gx0, gy0 = to_pt(46.0, 926.0)[0], to_pt(46.0, 926.0)[1]
        tile_centers = {}
        bg_tiles = VGroup()
        for r in range(4):
            for c in range(3):
                pt_c = np.array([gx0 + (c + 0.5) * cell_sz, gy0 - (r + 0.5) * cell_sz, 0.0])
                tile_centers[(r, c)] = pt_c
                bg_tiles.add(
                    RoundedRectangle(
                        corner_radius=0.02,
                        width=cell_sz * 0.88,
                        height=cell_sz * 0.88,
                        fill_color=C_LINE,
                        fill_opacity=0.55,
                        stroke_width=0.0,
                    ).move_to(pt_c)
                )
        bg_tiles_bottom = bg_tiles.get_bottom().copy()
        self.add(target_line, fstar_lbl, base_ax, ax_lbl, bg_tiles)

        # Build clean tree edges (all solid Bezier lines) and circular CS nodes
        root_circle = Circle(
            radius=rad["root"],
            color=C_OPEN,
            stroke_width=2.4,
            fill_color=interpolate_color(C_OPEN, ManimColor(BG_HEX), 0.72),
            fill_opacity=1.0,
        ).move_to(pos["root"]).set_z_index(10)

        edge_mobs, node_mobs, cross_mobs = {}, {}, {}
        for n in nodes:
            nid = n["id"]
            pid = n["parent_id"]
            p1 = pos["root"] if pid == -1 else pos[pid]
            p2 = pos[nid]
            ym = 0.5 * (p1[1] + p2[1])
            st = n["status"]
            is_opt_leaf = n["is_global_opt"]
            if is_opt_leaf:
                scol, ew, eo = C_OPT, 2.2, 0.95
            elif st == "pruned":
                scol, ew, eo = C_PRUNE, 0.9, 0.44
            elif st == "leaf_incumbent":
                scol, ew, eo = C_BEST_SO_FAR, 1.4, 0.78
            elif st == "leaf_subopt":
                scol, ew, eo = C_SUBOPT, 0.9, 0.42
            else:
                scol, ew, eo = C_OPEN, (1.15 if n["depth"] == 0 else 0.95), 0.58

            edge_mobs[nid] = CubicBezier(
                p1, np.array([p1[0], ym, 0.0]), np.array([p2[0], ym, 0.0]), p2,
                color=scol, stroke_width=ew, stroke_opacity=eo,
            ).set_z_index(5)

            node_mobs[nid] = Circle(
                radius=rad[nid],
                color=scol,
                stroke_width=(2.2 if is_opt_leaf else 1.4),
                fill_color=interpolate_color(scol, ManimColor(BG_HEX), 0.72),
                fill_opacity=1.0,
            ).move_to(p2).set_z_index(10)

            if st == "pruned":
                d = rad[nid] * 0.42
                cross_mobs[nid] = VGroup(
                    Line(p2 + np.array([-d, -d, 0.0]), p2 + np.array([d, d, 0.0]), stroke_color=C_TEXT, stroke_width=1.15),
                    Line(p2 + np.array([-d, d, 0.0]), p2 + np.array([d, -d, 0.0]), stroke_color=C_TEXT, stroke_width=1.15),
                ).set_z_index(12)

        # Pre-cached dynamic labels (zero per-frame TeX calls)
        inc_history = [
            (n["step"], n["set_idx"], pos[n["id"]][0], n["score"])
            for n in step_ordered
            if n["status"] == "leaf_incumbent"
        ]
        inc_str_cache = {
            0.0: Text("0.000000", font_size=19, weight=BOLD, color=C_MUTED).move_to([kpi_fi_x, kpi_val_y, 0.0])
        }
        for _, _, _, fv in inc_history:
            col = C_OPT if abs(fv - 0.864391) < 1e-5 else C_BEST_SO_FAR
            inc_str_cache[fv] = Text(f"{fv:.6f}", font_size=19, weight=BOLD, color=col).move_to(
                [kpi_fi_x, kpi_val_y, 0.0]
            )

        digit_cache = {k: Text(str(k), font_size=10, weight=BOLD, color=C_TEXT) for k in (1, 2, 3)}
        pruned_cache, leaves_cache, set_lbl_cache = {}, {}, {}

        def get_pruned_mob(val):
            if val not in pruned_cache:
                pruned_cache[val] = Text(
                    f"{val}", font_size=19, weight=BOLD, color=(C_PRUNE if val else C_MUTED)
                ).move_to([kpi_pr_x, kpi_val_y, 0.0])
            return pruned_cache[val].copy()

        def get_leaves_mob(val):
            if val not in leaves_cache:
                leaves_cache[val] = Text(
                    f"{val} / 56", font_size=19, weight=BOLD, color=C_TEXT
                ).move_to([kpi_lv_x, kpi_val_y, 0.0])
            return leaves_cache[val].copy()

        def get_set_lbl_mob(sidx, col):
            key = (sidx, str(col))
            if key not in set_lbl_cache:
                set_lbl_cache[key] = Text(
                    f"Layout {sidx}", font_size=12, weight=BOLD, color=col
                ).next_to(bg_tiles_bottom, DOWN, buff=0.07)
            return set_lbl_cache[key].copy()

        dyn_container = VGroup().set_z_index(25)
        last_step_cache = [-999]
        step_path = VMobject(stroke_color=C_BEST_SO_FAR, stroke_width=2.0, stroke_opacity=0.90)

        def update_dyn(mob):
            cur_step = int(step_tracker.get_value())
            if cur_step == last_step_cache[0]:
                return
            last_step_cache[0] = cur_step

            vis = [n for n in step_ordered if n["step"] <= cur_step]
            c_pruned = sum(1 for n in vis if n["status"] == "pruned")
            c_leaves = sum(1 for n in vis if n["depth"] == 2)

            cur_finc = 0.0
            vis_inc = []
            for st_v, _, sx, fv in inc_history:
                if st_v <= cur_step:
                    cur_finc = fv
                    vis_inc.append((sx, fv))

            focus = vis[-1] if (vis and cur_step < 244) else by_id[opt_leaf_id]
            fcol = (
                C_OPT if focus["is_global_opt"] else
                (C_PRUNE if focus["status"] == "pruned" else
                 (C_BEST_SO_FAR if focus["status"] == "leaf_incumbent" else C_OPEN))
            )
            omap = {}
            for i_p, pc in enumerate(focus["prefix"]):
                for si, sc in enumerate(focus["S"]):
                    if sc[0] == pc[0] and sc[1] == pc[1]:
                        omap[si] = i_p + 1

            fg_tiles = VGroup()
            for si, (r, c) in enumerate(focus["S"]):
                pt_c = tile_centers[(r, c)]
                fg_tiles.add(
                    RoundedRectangle(
                        corner_radius=0.02,
                        width=cell_sz * 0.86,
                        height=cell_sz * 0.86,
                        fill_color=interpolate_color(fcol, ManimColor(BG_HEX), 0.65),
                        fill_opacity=1.0,
                        stroke_color=fcol,
                        stroke_width=1.4,
                    ).move_to(pt_c)
                )
                if si in omap:
                    fg_tiles.add(digit_cache[omap[si]].copy().move_to(pt_c))

            chart_items = VGroup()
            cur_scan_x = x_chart_r if cur_step >= 244 else (pos[vis[-1]["id"]][0] if vis else x_chart_l)
            if vis_inc:
                pts = [[x_chart_l, y_base, 0.0]]
                cur_y = y_base
                for px_s, fv in vis_inc:
                    yn = gy(fv)
                    pts.append([px_s, cur_y, 0.0])
                    pts.append([px_s, yn, 0.0])
                    cur_y = yn
                pts.append([max(cur_scan_x, vis_inc[-1][0]), cur_y, 0.0])
                step_path.set_points_as_corners(pts)
                chart_items.add(step_path.copy())
                for px_s, fv in vis_inc:
                    is_o = abs(fv - 0.864391) < 1e-5
                    chart_items.add(
                        Dot(
                            [px_s, gy(fv), 0.0],
                            radius=(0.042 if is_o else 0.028),
                            color=(C_OPT if is_o else C_BEST_SO_FAR),
                        )
                    )

            mob.become(
                VGroup(
                    get_pruned_mob(c_pruned),
                    get_leaves_mob(c_leaves),
                    inc_str_cache[cur_finc].copy(),
                    fg_tiles,
                    get_set_lbl_mob(focus["set_idx"], fcol),
                    chart_items,
                )
            )

        dyn_container.add_updater(update_dyn)
        self.add(dyn_container)

        def node_anim(n):
            nid = n["id"]
            parts = [
                Create(edge_mobs[nid], run_time=0.14),
                GrowFromCenter(node_mobs[nid], run_time=0.18),
            ]
            if nid in cross_mobs:
                parts.append(Create(cross_mobs[nid], run_time=0.10))
            return AnimationGroup(*parts, lag_ratio=0.35)

        # 1. Start from root and sweep through layouts 0..34
        self.play(GrowFromCenter(root_circle, run_time=0.45))

        wave1 = [n for n in step_ordered if 0 <= n["step"] <= 150]
        self.play(
            LaggedStart(*(node_anim(n) for n in wave1), lag_ratio=0.08, run_time=8.2),
            step_tracker.animate(rate_func=linear, run_time=8.2).set_value(150.0),
        )

        # 2. Layout 35 reaches the global optimum F* = 0.864391
        set35_head = [n for n in step_ordered if n["step"] in (151, 152)]
        self.play(
            LaggedStart(*(node_anim(n) for n in set35_head), lag_ratio=0.35, run_time=0.7),
            step_tracker.animate(rate_func=linear, run_time=0.7).set_value(152.0),
        )

        opt_n = by_id[opt_leaf_id]
        self.play(
            node_anim(opt_n),
            step_tracker.animate(rate_func=linear, run_time=0.35).set_value(153.0),
        )
        self.play(
            Flash(node_mobs[opt_leaf_id], color=C_OPT, line_length=0.14, flash_radius=0.16, run_time=0.55),
            Indicate(node_mobs[opt_leaf_id], color=C_OPT, scale_factor=1.30, run_time=0.55),
        )

        opt_recolors = [root_circle.animate.set_color(C_OPT)]
        for nid in sorted(opt_path_ids):
            opt_recolors.append(edge_mobs[nid].animate.set_stroke(color=C_OPT, width=2.3, opacity=0.98))
            opt_recolors.append(
                node_mobs[nid].animate.set_stroke(color=C_OPT, width=2.2).set_fill(
                    interpolate_color(C_OPT, ManimColor(BG_HEX), 0.62)
                )
            )

        opt_tag = VGroup(
            Text("Best: (3,1) -> (1,2) -> (0,0)", font_size=13, color=C_TEXT),
            Text("F = 0.864391 (Layout 35)", font_size=12, weight=BOLD, color=C_OPT),
        ).arrange(DOWN, buff=0.04).next_to(node_mobs[opt_leaf_id], DOWN, buff=0.10).set_z_index(25)

        self.play(*opt_recolors, Write(opt_tag, run_time=0.6))

        set35_tail = [n for n in step_ordered if 154 <= n["step"] <= 158]
        self.play(
            LaggedStart(*(node_anim(n) for n in set35_tail), lag_ratio=0.25, run_time=0.9),
            step_tracker.animate(rate_func=linear, run_time=0.9).set_value(158.0),
        )

        # 3. Remaining layouts 36..59 prune early at depth h=0, then dim non-optimal paths
        wave2 = [n for n in step_ordered if n["step"] >= 159]
        self.play(
            LaggedStart(*(node_anim(n) for n in wave2), lag_ratio=0.08, run_time=3.4),
            step_tracker.animate(rate_func=linear, run_time=3.4).set_value(244.0),
        )

        dim_anims = []
        for n in nodes:
            nid = n["id"]
            if nid not in opt_path_ids:
                dim_anims.append(edge_mobs[nid].animate.set_stroke(opacity=0.22))
                dim_anims.append(node_mobs[nid].animate.set_stroke(opacity=0.35).set_fill(opacity=0.35))
                if nid in cross_mobs:
                    dim_anims.append(cross_mobs[nid].animate.set_stroke(opacity=0.35))
        self.play(*dim_anims, run_time=0.9)
        self.wait(1.8)
