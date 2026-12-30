"""
Step 4A: Plot 2D quantitative sequence-to-structure figures for human FUS (N = 221).

Generates two publication-clean 300-dpi figures under figures/:
1. fus_sequence_to_structure_profile.png
   - Panel A: Per-residue Shannon entropy (221 vertebrates) with ALS6 variant hotspots.
   - Panel B: 21-aa sliding-window Kyte-Doolittle hydrophobicity (folding drive).
   - Panel C: 21-aa sliding-window disorder spacers (G/S/Q/P/E/K %) and Tyrosine (Y)
     aromatic sticker density (phase-separation recipe).
2. fus_domain_and_recipe_summary.png
   - Panel A: Mean Shannon entropy across functional domains + ALS6 mutation sites.
   - Panel B: Cross-species (N = 221) preservation of LCD recipe (% GSQP and Y count).
"""

from __future__ import annotations

import json
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd


ROOT_DIR = Path(__file__).resolve().parent.parent
ANALYSIS_DIR = ROOT_DIR / "data" / "analysis"
FIG_DIR = ROOT_DIR / "figures"

PER_RES_CSV = ANALYSIS_DIR / "fus_per_residue_scores.csv"
DOMAIN_CSV = ANALYSIS_DIR / "fus_domain_summary.csv"
VARIANTS_CSV = ANALYSIS_DIR / "fus_variants_scored.csv"
SUMMARY_JSON = ANALYSIS_DIR / "fus_step3_summary.json"

REGION_BANDS = [
    ("LCD", 1, 164, "#FDEBD0"),
    ("RGG1", 165, 284, "#FEF5E7"),
    ("RRM (Folded)", 285, 371, "#D4E6F1"),
    ("RGG2", 372, 421, "#FEF5E7"),
    ("ZnF (Folded)", 422, 453, "#D1F2EB"),
    ("RGG3", 454, 497, "#FEF5E7"),
    ("PY-NLS", 498, 526, "#FADBD8"),
]


def add_domain_background(ax: plt.Axes, show_labels: bool = False) -> None:
    """Shade folded vs. disordered domain backgrounds along the 1..526 residue axis."""
    for label, start, end, color in REGION_BANDS:
        ax.axvspan(start, end, color=color, alpha=0.65, zorder=0)
        if show_labels:
            mid = (start + end) / 2.0
            y_top = ax.get_ylim()[1]
            short = label.replace(" (Folded)", "\n(Folded)")
            ax.text(
                mid,
                y_top * 0.96,
                short,
                ha="center",
                va="top",
                fontsize=7.5,
                fontweight="bold" if "Folded" in label or label in ("LCD", "PY-NLS") else "normal",
                color="#2C3E50",
            )


def plot_profile_figure(df: pd.DataFrame, var_df: pd.DataFrame) -> Path:
    """Create 3-panel residue-level evolutionary & biophysical profile across FUS."""
    plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": "#555555", "axes.linewidth": 0.8})
    fig, axes = plt.subplots(3, 1, figsize=(11.5, 8.6), sharex=True, gridspec_kw={"hspace": 0.20})

    pos = df["position"].to_numpy()
    entropy = df["shannon_entropy_bits"].to_numpy()
    # 9-aa centered moving average highlights domain-level entropy contrast cleanly
    entropy_smooth = pd.Series(entropy).rolling(window=9, center=True, min_periods=1).mean().to_numpy()

    # Panel A: Evolutionary Conservation (Shannon Entropy) + ALS6 variants
    ax0 = axes[0]
    ax0.set_ylim(-0.08, 2.55)
    add_domain_background(ax0, show_labels=True)
    ax0.plot(pos, entropy, color="#85929E", alpha=0.45, linewidth=0.9, label="Per-residue Shannon entropy")
    ax0.plot(pos, entropy_smooth, color="#1F4E79", linewidth=2.0, label="9-aa smoothed entropy")

    als6 = var_df[var_df["phenotype"] == "ALS6"].drop_duplicates(subset=["position"])
    ax0.scatter(
        als6["position"],
        als6["shannon_entropy_bits"],
        color="#C0392B",
        edgecolor="white",
        linewidth=0.7,
        s=48,
        zorder=5,
        label=f"Human ALS6 sites (n={len(als6)} unique positions)",
    )
    # Annotate key representative ALS6 hotspots without clutter
    for p_target, text_xy in [(216, (195, 1.55)), (521, (462, 1.52)), (525, (486, 1.12))]:
        row = als6[als6["position"] == p_target]
        if not row.empty:
            y_val = float(row["shannon_entropy_bits"].iloc[0])
            lbl = "R521C/G/H" if p_target == 521 else ("P525L" if p_target == 525 else "R216C")
            ax0.annotate(
                lbl,
                xy=(p_target, y_val),
                xytext=text_xy,
                fontsize=8,
                fontweight="bold",
                color="#922B21",
                arrowprops={"arrowstyle": "->", "color": "#922B21", "lw": 0.9},
            )

    ax0.set_ylabel("Shannon Entropy (bits)\n(0 = invariant)")
    ax0.set_title(
        "Human FUS (526 aa): Evolutionary Conservation vs. Disorder Recipe Across 221 Vertebrates",
        fontsize=12,
        fontweight="bold",
        pad=12,
    )
    ax0.legend(loc="upper left", bbox_to_anchor=(0.01, 0.87), frameon=True, facecolor="white", framealpha=0.92, fontsize=8.0)
    ax0.grid(axis="y", linestyle=":", alpha=0.45)

    # Panel B: Hydrophobicity (Kyte-Doolittle 21-aa window)
    ax1 = axes[1]
    kd = df["kd_window21"].to_numpy()
    ax1.set_ylim(-3.1, 0.78)
    add_domain_background(ax1, show_labels=False)
    ax1.axhline(0.0, color="#34495E", linestyle="--", linewidth=1.0, alpha=0.7)
    ax1.plot(pos, kd, color="#117864", linewidth=2.0, label="Kyte-Doolittle hydropathy (21-aa window)")
    ax1.fill_between(pos, kd, 0, where=(kd < 0), color="#76D7C4", alpha=0.35)
    ax1.fill_between(pos, kd, 0, where=(kd >= 0), color="#2E86C1", alpha=0.45)
    ax1.text(288, 0.44, "Hydrophobic folding core (RRM)", fontsize=8.2, color="#1B4F72", fontweight="bold")
    ax1.text(14, -2.85, "Strongly hydrophilic disordered LCD & RGG tails -> stay unfolded in water", fontsize=8.2, color="#0E6251")
    ax1.set_ylabel("Hydropathy (KD)\n(21-aa window)")
    ax1.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=8.0)
    ax1.grid(axis="y", linestyle=":", alpha=0.45)

    # Panel C: Phase-separation stickers & spacers (21-aa window)
    ax2 = axes[2]
    dis_pct = df["disorder_gsqpek_window21_pct"].to_numpy()
    y_pct = df["tyrosine_window21_pct"].to_numpy()
    ax2.set_ylim(0, 102)
    add_domain_background(ax2, show_labels=False)
    ax2.plot(pos, dis_pct, color="#D35400", linewidth=2.0, label="Disorder-promoting spacers (G/S/Q/P/E/K %)")
    ax2.plot(pos, y_pct, color="#7D3C98", linewidth=2.0, label="Tyrosine (Y) aromatic stickers (%)")
    ax2.fill_between(pos, 0, y_pct, color="#BB8FCE", alpha=0.35)
    ax2.text(14, 24, "~24 evenly spaced Y stickers\n(mean spacing 7.1 aa across 221 species)", fontsize=8.0, color="#5B2C6F", fontweight="bold")
    ax2.set_ylabel("Composition (%)\n(21-aa window)")
    ax2.set_xlabel("Human FUS Residue Position (UniProt P35637, 1–526 aa)")
    ax2.set_xlim(1, 526)
    ax2.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.9, fontsize=8.2)
    ax2.grid(axis="y", linestyle=":", alpha=0.45)

    for ax in axes:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    out_path = FIG_DIR / "fus_sequence_to_structure_profile.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_summary_figure(dom_df: pd.DataFrame, summary: dict) -> Path:
    """Create 2-panel domain entropy & cross-species (N=221) recipe preservation plot."""
    plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": "#555555", "axes.linewidth": 0.8})
    fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(13.2, 5.4), gridspec_kw={"wspace": 0.34})

    short_names = [
        "N-term LCD\n(1–164)",
        "RGG1\n(165–284)",
        "RRM\n(285–371)",
        "RGG2\n(372–421)",
        "ZnF\n(422–453)",
        "RGG3\n(454–497)",
        "PY-NLS\n(498–526)",
    ]
    colors = ["#2471A3" if f else "#E67E22" for f in dom_df["is_folded"]]
    y_pos = np.arange(len(dom_df))

    # Panel A: Domain entropy vs ALS6 hotspot conservation
    ents = dom_df["mean_entropy_bits"].to_numpy()
    bars = ax_l.barh(y_pos, ents, color=colors, edgecolor="#2C3E50", linewidth=0.7, height=0.62)
    ax_l.axvline(
        summary["als6_mean_entropy_bits"],
        color="#C0392B",
        linestyle="--",
        linewidth=1.8,
        label=f"ALS6 sites mean (H={summary['als6_mean_entropy_bits']:.3f}, {summary['als6_mean_match_pct']}% ID)",
    )
    for bar, val, inv in zip(bars, ents, dom_df["invariant_sites_pct"]):
        ax_l.text(val + 0.015, bar.get_y() + bar.get_height() / 2, f"{val:.3f} ({inv:.0f}% inv.)", va="center", fontsize=8.2)

    ax_l.set_yticks(y_pos)
    ax_l.set_yticklabels(short_names)
    ax_l.invert_yaxis()
    ax_l.set_xlim(0, 1.25)
    ax_l.set_xlabel("Mean Shannon Entropy (bits; lower = more conserved)")
    ax_l.set_title("A. Folded Domains & ALS6 Anchors Stay Conserved", fontsize=10.5, fontweight="bold")
    p_fold = mpatches.Patch(color="#2471A3", label="Folded domain (RRM, ZnF)")
    p_dis = mpatches.Patch(color="#E67E22", label="Disordered region")
    handles, labels = ax_l.get_legend_handles_labels()
    ax_l.legend(handles=[p_fold, p_dis] + handles, loc="center right", bbox_to_anchor=(0.99, 0.38), fontsize=7.6, frameon=True, facecolor="white", framealpha=0.95)
    ax_l.grid(axis="x", linestyle=":", alpha=0.45)

    # Panel B: Cross-species (N=221) preservation of GSQP spacers & Y stickers (Mean +/- SD)
    x = np.arange(len(dom_df))
    width = 0.38
    gsqp_m = dom_df["homolog_gsqp_mean_pct"].to_numpy()
    gsqp_sd = dom_df["homolog_gsqp_sd_pct"].to_numpy()
    y_cnt_m = dom_df["homolog_y_count_mean"].to_numpy()
    y_cnt_sd = dom_df["homolog_y_count_sd"].to_numpy()

    ax_r2 = ax_r.twinx()
    b1 = ax_r.bar(
        x - width / 2,
        gsqp_m,
        width=width,
        yerr=gsqp_sd,
        capsize=3,
        color="#D35400",
        alpha=0.85,
        edgecolor="#6E2C00",
        linewidth=0.6,
        label="G/S/Q/P spacer % (left axis)",
    )
    b2 = ax_r2.bar(
        x + width / 2,
        y_cnt_m,
        width=width,
        yerr=y_cnt_sd,
        capsize=3,
        color="#7D3C98",
        alpha=0.85,
        edgecolor="#4A235A",
        linewidth=0.6,
        label="Tyrosine (Y) sticker count (right axis)",
    )

    ax_r.set_xticks(x)
    ax_r.set_xticklabels([n.split("\n")[0] for n in short_names], rotation=22, ha="right", fontsize=8.5)
    ax_r.set_ylabel("G/S/Q/P Spacer Content (%)", color="#A04000", fontweight="bold")
    ax_r2.set_ylabel("Tyrosine (Y) Sticker Count", color="#5B2C6F", fontweight="bold")
    ax_r.set_ylim(0, 88)
    ax_r2.set_ylim(0, 29)
    ax_r.set_title("B. Phase-Separation Recipe Preserved Across 221 Species (Mean ± SD)", fontsize=10.5, fontweight="bold")

    # Annotate key LCD vs RRM recipe contrast without overlap
    ax_r.text(0 - width / 2 - 0.04, gsqp_m[0] + gsqp_sd[0] + 2.2, f"{gsqp_m[0]:.1f}%", ha="right", fontsize=7.6, color="#A04000", fontweight="bold")
    ax_r2.text(0 + width / 2 + 0.04, y_cnt_m[0] + y_cnt_sd[0] + 0.7, f"{y_cnt_m[0]:.1f} Y", ha="left", fontsize=7.6, color="#5B2C6F", fontweight="bold")
    ax_r.grid(axis="y", linestyle=":", alpha=0.45)

    h1, l1 = ax_r.get_legend_handles_labels()
    h2, l2 = ax_r2.get_legend_handles_labels()
    ax_r.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=7.8, frameon=True, facecolor="white")

    for ax in (ax_l, ax_r):
        ax.spines["top"].set_visible(False)
    ax_r.spines["right"].set_visible(False)
    ax_r2.spines["top"].set_visible(False)

    out_path = FIG_DIR / "fus_domain_and_recipe_summary.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    per_res_df = pd.read_csv(PER_RES_CSV)
    dom_df = pd.read_csv(DOMAIN_CSV)
    var_df = pd.read_csv(VARIANTS_CSV)
    summary = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))

    p1 = plot_profile_figure(per_res_df, var_df)
    p2 = plot_summary_figure(dom_df, summary)
    print("Saved 2D figures:")
    print(" ", p1.relative_to(ROOT_DIR))
    print(" ", p2.relative_to(ROOT_DIR))


if __name__ == "__main__":
    main()
