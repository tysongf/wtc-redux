"""Generate crisp dark-slate forensic figures for README.md directly from repo data."""
from __future__ import annotations

import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import numpy as np


ROOT = pathlib.Path(__file__).resolve().parents[1]
ASSETS = ROOT / "reports" / "forensic" / "assets"

BG = "#0f141d"
PANEL = "#151c28"
GRID = "#263244"
FG = "#e6edf3"
MUTED = "#94a3b8"
BLUE = "#60a5fa"
CYAN = "#22d3ee"
RED = "#ef4444"
AMBER = "#f59e0b"
GREEN = "#34d399"


def load_bundle(rel_path: str) -> dict:
    txt = (ROOT / rel_path).read_text()
    return json.loads(txt[txt.index("{"):].rstrip().rstrip(";"))


def style_axes(ax):
    ax.set_facecolor(PANEL)
    ax.tick_params(colors=MUTED, labelsize=8.5)
    for spine in ax.spines.values():
        spine.set_color(GRID)
    ax.grid(True, color=GRID, linestyle=":", linewidth=0.7, alpha=0.8)


def closest_frame(frames: list[dict], target_t: float) -> dict:
    return min(frames, key=lambda f: abs(f["t"] - target_t))


def _roof_half_drops(kf: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (t, east_drop_ft, west_drop_ft) from Floor 47 roofline nodes."""
    frames = kf["frames"]
    pts0 = np.asarray(frames[0]["pts"], dtype=float).reshape(-1, 3)
    roof47 = np.where((pts0[:, 2] > 7100.0) & (pts0[:, 2] < 7450.0))[0]
    xs = pts0[roof47, 0]
    x_mid = 0.5 * (xs.min() + xs.max())
    east = roof47[xs >= x_mid]
    west = roof47[xs < x_mid]
    ts = np.array([float(fr["t"]) for fr in frames])
    east_ft = np.array([
        (pts0[east, 2] - np.asarray(fr["pts"], dtype=float).reshape(-1, 3)[east, 2]).mean() / 12.0
        for fr in frames
    ])
    west_ft = np.array([
        (pts0[west, 2] - np.asarray(fr["pts"], dtype=float).reshape(-1, 3)[west, 2]).mean() / 12.0
        for fr in frames
    ])
    return ts, east_ft, west_ft


def make_wtc7_phase3(p3: dict) -> None:
    kf = p3["keyframes"]["D0"]
    frames = kf["frames"]
    pts0 = np.asarray(frames[0]["pts"], dtype=float).reshape(-1, 3)
    xmin, ymin, _ = pts0.min(axis=0)
    xmax, ymax, zmax = pts0.max(axis=0)
    pad_xy = 250.0

    targets = [
        (0.0, "Intact (47 Storeys)"),
        (4.5, "East Half Drops First"),
        (10.0, "G4: West Core Snaps"),
        (11.75, "End (G4+2s): West -143 ft"),
    ]

    fig = plt.figure(figsize=(13.2, 6.9), facecolor=BG)
    gs = GridSpec(2, 4, figure=fig, height_ratios=[1.32, 1.05], hspace=0.28, wspace=0.06,
                  left=0.055, right=0.975, top=0.87, bottom=0.09)

    fig.suptitle(
        "WTC 7 Phase 3: Removing Column 79 on Even 1 Storey Unzips All 47 Storeys at Near Free-Fall",
        color=FG, fontsize=13, fontweight="bold", y=0.955,
    )
    fig.text(
        0.5, 0.912,
        "50 / 50 TOTAL; D0 unzips east-to-west (~5.5 s lag) then west half plunges at ~1.0 g (sim stops at G4 + 2 s, formal §8 withheld)",
        ha="center", color=MUTED, fontsize=9.3,
    )

    seg_groups = [
        (np.asarray(kf["perim_segs"], dtype=int).reshape(-1, 2), BLUE, 0.55, 0.65),
        (np.asarray(kf["core_segs"], dtype=int).reshape(-1, 2), CYAN, 0.70, 0.75),
        (np.asarray(kf["col79_segs"], dtype=int).reshape(-1, 2), RED, 1.85, 0.98),
        (np.asarray(kf["pent_segs"], dtype=int).reshape(-1, 2), AMBER, 1.15, 0.92),
    ]

    gx = [xmin - 120, xmax + 120, xmax + 120, xmin - 120, xmin - 120]
    gy = [ymin - 120, ymin - 120, ymax + 120, ymax + 120, ymin - 120]

    for col, (t_req, subtitle) in enumerate(targets):
        ax = fig.add_subplot(gs[0, col], projection="3d", facecolor=PANEL)
        fr = closest_frame(frames, t_req)
        pts = np.asarray(fr["pts"], dtype=float).reshape(-1, 3)
        ax.plot(gx, gy, [0, 0, 0, 0, 0], color=MUTED, lw=0.8, linestyle="--", alpha=0.55)

        for segs, color, lw, alpha in seg_groups:
            if not len(segs):
                continue
            seg_pts = pts[segs].copy()
            keep = (seg_pts[:, 0, 2] >= 0.0) | (seg_pts[:, 1, 2] >= 0.0)
            seg_pts = seg_pts[keep]
            if len(seg_pts):
                seg_pts[:, :, 2] = np.maximum(seg_pts[:, :, 2], 0.0)
                lc = Line3DCollection(seg_pts, colors=color, linewidths=lw, alpha=alpha)
                ax.add_collection3d(lc)

        ax.set_xlim(xmin - pad_xy, xmax + pad_xy)
        ax.set_ylim(ymin - pad_xy, ymax + pad_xy)
        ax.set_zlim(0, zmax + 300.0)
        ax.set_box_aspect((xmax - xmin + 2 * pad_xy, ymax - ymin + 2 * pad_xy, zmax + 300.0))
        ax.view_init(elev=16, azim=-58)
        ax.set_axis_off()
        ax.set_title(f"t = {fr['t']:.2f} s — {subtitle}", color=FG, fontsize=8.8, fontweight="bold", pad=2)

    # Bottom curve: D0 East vs West roof drop + RU (UAF 3-col removal) West roof drop
    ax2 = fig.add_subplot(gs[1, :])
    style_axes(ax2)

    t_d0, east_d0, west_d0 = _roof_half_drops(kf)
    t_ru, _, west_ru = _roof_half_drops(p3["keyframes"]["RU"])

    east_clip = np.clip(east_d0, 0.0, 610.0)
    west_clip = np.clip(west_d0, 0.0, 610.0)
    ru_west_clip = np.clip(west_ru, 0.0, 610.0)

    ax2.plot(t_d0, east_clip, color=CYAN, lw=2.2,
             label="D0 East-Half Roof — detaches early (4.02 s G5)")
    ax2.plot(t_d0, west_clip, color="#f87171", lw=2.5,
             label="D0 West-Half Roof — snaps at G4 (9.93 s) → -143 ft @ 90 ft/s (~1.0 g)")
    ax2.plot(t_ru, ru_west_clip, color=AMBER, lw=2.0,
             label="RU (UAF 3-col cut) West-Half Roof — crosses in ~1.5 s, TOTAL in 3.58 s")
    ax2.axhline(610.0, color=MUTED, lw=1.0, linestyle=":", label="Ground level (610 ft roofline height)")
    ax2.axhline(10.0 / 12.0, color=RED, lw=1.2, linestyle="--",
                label="UAF linear-static arrest claim (~10 in. tilt)")

    # Callout 1: ~5.5 s east-to-west lag vs video measured cleanly at 100 ft drop
    t_gap_e = float(np.interp(100.0, east_clip, t_d0))
    t_gap_w = float(np.interp(100.0, west_clip, t_d0))
    lag_s = t_gap_w - t_gap_e
    ax2.annotate(
        "", xy=(t_gap_w, 100.0), xytext=(t_gap_e, 100.0),
        arrowprops=dict(arrowstyle="<->", color=CYAN, lw=1.5),
    )
    ax2.annotate(
        f"Model vs. Video caveat: {lag_s:.1f} s east-to-west lag\n(real video dropped full north wall nearly flat)",
        xy=(0.45 * (t_gap_e + t_gap_w), 100.0),
        xytext=(0.35, 235.0),
        color="#a5f3fc", fontsize=8.3, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.32", fc=BG, ec=CYAN, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=CYAN, lw=1.1, connectionstyle="arc3,rad=-0.08"),
    )

    # Callout 2: West half mid-air at stop time t=11.75 s
    end_w = float(west_clip[-1])
    ax2.scatter([float(t_d0[-1])], [end_w], color="#f87171", s=38, zorder=5)
    ax2.annotate(
        f"West half NOT standing — caught mid-air!\n-{end_w:.0f} ft @ 90 ft/s (~1.0 g) when G4+2s timer stops",
        xy=(float(t_d0[-1]), end_w),
        xytext=(6.05, 195.0),
        color="#fecaca", fontsize=8.4, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.34", fc=BG, ec="#f87171", lw=1.0),
        arrowprops=dict(arrowstyle="->", color="#f87171", lw=1.3, connectionstyle="arc3,rad=0.14"),
    )

    ax2.set_xlim(0.0, float(t_d0[-1]) + 0.15)
    ax2.set_ylim(-12.0, 665.0)
    ax2.set_xlabel("Time after trigger (s)   [simulation stops 2.0 s after G4]", color=FG, fontsize=9.5)
    ax2.set_ylabel("Floor 47 roof drop (ft)", color=FG, fontsize=9.5)
    ax2.legend(loc="upper left", frameon=True, facecolor=BG, edgecolor=GRID, labelcolor=FG, fontsize=8.0)

    out = ASSETS / "readme_wtc7_phase3.png"
    fig.savefig(out, dpi=125, facecolor=BG)
    plt.close(fig)
    print(f"Wrote {out} ({out.stat().st_size // 1024} KB)")


def make_wtc1_jolt(w12: dict, init_rows: list[dict], p20_rows: list[dict]) -> None:
    tr = w12["traces"]["W1_nist"]
    aa = tr["audit_A"]

    t_1k = np.asarray(aa["t_1khz_3s"], dtype=float)
    a_1k = np.asarray(aa["a110_g_1khz_3s"], dtype=float)
    t_30 = np.asarray(aa["t_30fps"], dtype=float)
    a_30 = np.asarray(aa["a110_g_30fps"], dtype=float)
    mask30 = t_30 <= 3.05

    w1_base20 = next(r for r in p20_rows if r["run_id"] == "W1_diag_20C_Baseline")
    w2_base20 = next(r for r in p20_rows if r["run_id"] == "W2_diag_20C_Baseline")
    w1_fire = next(r for r in init_rows if r["run_id"] == "W1_ImpactBase_StrippedSFRM")
    w2_fire = next(r for r in init_rows if r["run_id"] == "W2_ImpactBase_StrippedSFRM")

    fig = plt.figure(figsize=(12.8, 5.1), facecolor=BG)
    gs = GridSpec(1, 2, figure=fig, width_ratios=[1.55, 1.0], wspace=0.22,
                  left=0.06, right=0.975, top=0.82, bottom=0.14)

    fig.suptitle(
        "WTC 1 & 2: Why No \"Jolt\" Appears at 30 fps — and Crash Survival vs. Fire Initiation",
        color=FG, fontsize=12.8, fontweight="bold", y=0.94,
    )
    fig.text(
        0.5, 0.875,
        "Aircraft impact leaves both towers standing (< 1 in. sag at 20 °C); stripped fireproofing drives collapse at ~89 min (WTC 1) & ~39 min (WTC 2)",
        ha="center", color=MUTED, fontsize=9.2,
    )

    # Left: Missing Jolt
    ax1 = fig.add_subplot(gs[0, 0])
    style_axes(ax1)
    ax1.axhline(0.0, color=MUTED, lw=1.0, linestyle="--")
    ax1.plot(t_1k, a_1k, color=RED, lw=0.9, alpha=0.85, label="1,000 Hz raw physics acceleration")
    ax1.plot(t_30[mask30], a_30[mask30], color=CYAN, lw=2.3, label="Exact same trajectory at 30 fps broadcast video")

    ax1.set_ylim(-9.8, 10.6)
    idx_min = int(np.argmin(a_1k))
    t_pk, a_pk = float(t_1k[idx_min]), float(a_1k[idx_min])
    ax1.annotate(
        f"True impact spike at 1,000 Hz:\n{aa['min_1khz_accel_post_E2_g']:.2f} g upward spike",
        xy=(t_pk, a_pk), xytext=(0.15, -7.8),
        color="#fca5a5", fontsize=8.5, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", fc=BG, ec=RED, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=RED, lw=1.2, connectionstyle="arc3,rad=0.12"),
    )
    ax1.annotate(
        f"Smoothed at 30 fps: {aa['min_30fps_accel_post_E2_g']:.3f} g\n(~100× weaker — invisible on TV)",
        xy=(1.55, float(a_30[np.argmin(np.abs(t_30 - 1.55))])), xytext=(0.15, 6.2),
        color="#67e8f9", fontsize=8.5, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", fc=BG, ec=CYAN, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=CYAN, lw=1.2, connectionstyle="arc3,rad=-0.12"),
    )

    ax1.set_xlim(0.0, 3.0)
    ax1.set_xlabel("Time after initiation release (s)", color=FG, fontsize=9.5)
    ax1.set_ylabel("Roofline downward accel (g)   [< 0 = upward jolt]", color=FG, fontsize=9.0)
    ax1.set_title("WTC 1 Roofline: 1,000 Hz Impact Spike vs. 30 fps Video", color=FG, fontsize=10.2, fontweight="bold", pad=8)
    ax1.legend(loc="upper right", frameon=True, facecolor=BG, edgecolor=GRID, labelcolor=FG, fontsize=8.0)

    # Right: Fire timeline comparison + 20C survival callout
    ax2 = fig.add_subplot(gs[0, 1])
    style_axes(ax2)

    labels = ["WTC 1\n(North Tower)", "WTC 2\n(South Tower)"]
    y = np.arange(len(labels))
    h = 0.30
    sim_vals = [float(w1_fire["t_init_min"]), float(w2_fire["t_init_min"])]
    obs_vals = [102.0, 56.0]

    b1 = ax2.barh(y + h / 2, sim_vals, height=h, color=AMBER, label="Simulated (impact + stripped SFRM)")
    b2 = ax2.barh(y - h / 2, obs_vals, height=h, color=BLUE, label="Observed 9/11 NIST collapse time")

    for bar, val in zip(b1, sim_vals):
        ax2.text(val + 1.8, bar.get_y() + bar.get_height() / 2, f"{val:.1f} min",
                 va="center", color=AMBER, fontsize=8.6, fontweight="bold")
    for bar, val in zip(b2, obs_vals):
        ax2.text(val + 1.8, bar.get_y() + bar.get_height() / 2, f"{val:.0f} min",
                 va="center", color=BLUE, fontsize=8.6, fontweight="bold")

    ax2.set_yticks(y, labels=labels, color=FG, fontsize=9.2)
    ax2.set_xlim(0, 132)
    ax2.set_ylim(-0.48, 2.85)
    ax2.set_xlabel("Minutes from aircraft impact", color=FG, fontsize=9.5)
    ax2.set_title("Crash Alone Survives → Fire Triggers Collapse", color=FG, fontsize=10.2, fontweight="bold", pad=8)
    ax2.legend(loc="upper right", bbox_to_anchor=(0.99, 0.74), frameon=True, facecolor=BG, edgecolor=GRID, labelcolor=FG, fontsize=7.9)

    ax2.text(
        0.03, 0.97,
        f"20 °C crash-only sag (both STAND):\n"
        f"• WTC 1 (33 outer + 1 core cut): {w1_base20['drop_in']:.2f} in.\n"
        f"• WTC 2 (31 outer + 2–3 core cut): {w2_base20['drop_in']:.2f} in.\n"
        f"• 21 / 22 fire runs collapse (only T≤600 °C arrests)",
        transform=ax2.transAxes, va="top", color=GREEN, fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.32", fc=BG, ec=GREEN, lw=0.9),
    )

    out = ASSETS / "readme_wtc1_jolt.png"
    fig.savefig(out, dpi=125, facecolor=BG)
    plt.close(fig)
    print(f"Wrote {out} ({out.stat().st_size // 1024} KB)")


def make_wtc2_tilt(w12: dict) -> None:
    kf = w12["keyframes"]["W2_nist"]
    tr = w12["traces"]["W2_nist"]
    frames = kf["frames"]
    n_fl = len(kf["floors"])
    n_col = len(kf["cols"])  # 16: 0..11 perim ring, 12..15 core
    lim = 1243.0 + 24.0

    targets = [
        (0.0, "Intact (110 Storeys)"),
        (4.0, "East Tilt Begins"),
        (10.0, "Peak +45.6° E Tilt"),
        (14.5, "110-Floor Total Crush"),
    ]

    pts0 = np.asarray(frames[0]["pts"], dtype=float)
    zmax = float(pts0[:, 2].max())

    fig = plt.figure(figsize=(13.0, 6.8), facecolor=BG)
    gs = GridSpec(2, 4, figure=fig, height_ratios=[1.35, 1.0], hspace=0.28, wspace=0.06,
                  left=0.065, right=0.935, top=0.87, bottom=0.09)

    fig.suptitle(
        "WTC 2 (South Tower): Even a +45.6° Eastward Tilt Crushes All 110 Storeys to TOTAL Collapse",
        color=FG, fontsize=13, fontweight="bold", y=0.955,
    )
    ac = tr["audit_C"]
    ad = tr["audit_D"]
    fig.text(
        0.5, 0.912,
        f"Upper section tilts {ac['peak_east_deg']:.1f}° East and sheds {ad['final_shed_overboard_frac']*100:.1f}% mass outside footprint — remaining ~90% shears all floors in {tr['sim_end_s']:.1f} s",
        ha="center", color=MUTED, fontsize=9.5,
    )

    c_ring = [12, 13, 15, 14]
    for col, (t_req, subtitle) in enumerate(targets):
        ax = fig.add_subplot(gs[0, col], projection="3d", facecolor=PANEL)
        fr = closest_frame(frames, t_req)
        pts = np.asarray(fr["pts"], dtype=float)

        segs_int, segs_cr, segs_sh = [], [], []
        for f in range(n_fl):
            base = f * n_col
            for c in range(12):
                ia, ib = base + c, base + ((c + 1) % 12)
                for p in (ia, ib):
                    pass
                out_a = abs(pts[ia, 0]) > lim or abs(pts[ia, 1]) > lim
                out_b = abs(pts[ib, 0]) > lim or abs(pts[ib, 1]) > lim
                cr = False
                if f > 0:
                    dz0a = pts0[ia, 2] - pts0[ia - n_col, 2]
                    dza = pts[ia, 2] - pts[ia - n_col, 2]
                    cr = dza < 0.72 * dz0a
                seg = [pts[ia], pts[ib]]
                if out_a or out_b:
                    segs_sh.append(seg)
                elif cr:
                    segs_cr.append(seg)
                else:
                    segs_int.append(seg)

            for k in range(4):
                ia, ib = base + c_ring[k], base + c_ring[(k + 1) % 4]
                seg = [pts[ia], pts[ib]]
                if abs(pts[ia, 0]) > lim or abs(pts[ia, 1]) > lim or abs(pts[ib, 0]) > lim or abs(pts[ib, 1]) > lim:
                    segs_sh.append(seg)
                else:
                    segs_int.append(seg)

            if f + 1 < n_fl:
                for c in range(n_col):
                    ia, ib = base + c, (f + 1) * n_col + c
                    out = abs(pts[ia, 0]) > lim or abs(pts[ia, 1]) > lim or abs(pts[ib, 0]) > lim or abs(pts[ib, 1]) > lim
                    dz0 = pts0[ib, 2] - pts0[ia, 2]
                    dz = pts[ib, 2] - pts[ia, 2]
                    seg = [pts[ia], pts[ib]]
                    if out:
                        segs_sh.append(seg)
                    elif dz < 0.72 * dz0:
                        segs_cr.append(seg)
                    else:
                        segs_int.append(seg)

        for segs, color, lw, alpha in [
            (segs_int, BLUE, 0.55, 0.7),
            (segs_cr, AMBER, 0.85, 0.85),
            (segs_sh, RED, 0.9, 0.9),
        ]:
            if segs:
                ax.add_collection3d(Line3DCollection(np.asarray(segs), colors=color, linewidths=lw, alpha=alpha))

        # Footprint box outline at z=0
        fb = np.array([[-lim, -lim, 0], [lim, -lim, 0], [lim, lim, 0], [-lim, lim, 0], [-lim, -lim, 0]])
        ax.plot(fb[:, 0], fb[:, 1], fb[:, 2], color=MUTED, lw=0.8, alpha=0.6)

        ax.set_xlim(-3500, 6500)
        ax.set_ylim(-3500, 3500)
        ax.set_zlim(0, zmax + 500.0)
        ax.set_box_aspect((10000, 7000, zmax + 500.0))
        ax.view_init(elev=11, azim=-86)  # looking nearly from South so East (+X) tilt stands out left->right
        ax.set_axis_off()
        ax.set_title(f"t = {fr['t']:.2f} s — {subtitle}", color=FG, fontsize=9.5, fontweight="bold", pad=2)

    # Bottom dual-axis chart: East tilt (deg) & shed mass (%)
    ax2 = fig.add_subplot(gs[1, :])
    style_axes(ax2)

    tilt_e = np.asarray(ac["tilt_east_5hz"], dtype=float)
    shed_pct = np.asarray(ad["shed_5hz"], dtype=float) * 100.0
    t5 = np.arange(len(tilt_e), dtype=float) * 0.2

    l1 = ax2.plot(t5, tilt_e, color=AMBER, lw=2.3, label="Upper block East tilt (°)")
    ax2.set_xlabel("Time after initiation release (s)", color=FG, fontsize=9.5)
    ax2.set_ylabel("Eastward tilt (degrees)", color=AMBER, fontsize=9.5)
    ax2.tick_params(axis="y", colors=AMBER)
    ax2.set_xlim(0.0, float(t5[-1]))
    ax2.set_ylim(-2.0, 52.0)

    ax2r = ax2.twinx()
    ax2r.spines["top"].set_color(GRID)
    ax2r.spines["bottom"].set_color(GRID)
    ax2r.spines["left"].set_color(GRID)
    ax2r.spines["right"].set_color(GRID)
    l2 = ax2r.plot(t5, shed_pct, color=RED, lw=2.1, linestyle="--", label="Mass shed outside footprint (%)")
    ax2r.set_ylabel("Overboard shed mass (%)", color=RED, fontsize=9.5)
    ax2r.tick_params(axis="y", colors=RED, labelsize=8.5)
    ax2r.set_ylim(-1.0, 25.0)

    ax2.annotate(
        f"Peak East tilt: +{ac['peak_east_deg']:.1f}° E\n"
        f"Final shed outside: {ad['final_shed_overboard_frac']*100:.1f}%\n"
        f"Remaining {(1-ad['final_shed_overboard_frac'])*100:.1f}% still crushes all 110 floors",
        xy=(float(t5[int(np.argmax(tilt_e))]), float(np.max(tilt_e))),
        xytext=(2.5, 29.0),
        color=FG, fontsize=8.8, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", fc=BG, ec=AMBER, lw=1.0),
        arrowprops=dict(arrowstyle="->", color=AMBER, lw=1.2),
    )

    lines = l1 + l2
    labels = [l.get_label() for l in lines]
    ax2.legend(lines, labels, loc="upper left", frameon=True, facecolor=BG, edgecolor=GRID, labelcolor=FG, fontsize=8.6)

    out = ASSETS / "readme_wtc2_tilt.png"
    fig.savefig(out, dpi=125, facecolor=BG)
    plt.close(fig)
    print(f"Wrote {out} ({out.stat().st_size // 1024} KB)")


def main() -> None:
    p3 = load_bundle("reports/forensic/viewer/phase3_data/phase3_bundle.js")
    w12 = load_bundle("reports/forensic/viewer/wtc12_data/wtc12_bundle.js")
    init_rows = json.loads((ROOT / "results/impact_init/initiation_summary.json").read_text())
    p20_rows = json.loads((ROOT / "results/impact_init/post_impact_20c.json").read_text())

    make_wtc7_phase3(p3)
    make_wtc1_jolt(w12, init_rows, p20_rows)
    make_wtc2_tilt(w12)


if __name__ == "__main__":
    main()
