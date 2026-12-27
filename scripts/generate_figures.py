#!/usr/bin/env python3
"""Deterministic generation of 3 publication figures (300 DPI PNG + vector PDF)
from frozen data/ snapshots only (zero live network calls).
"""
from __future__ import annotations

from decimal import Decimal, ROUND_HALF_UP
import json
import os
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("SOURCE_DATE_EPOCH", "1766707200")

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

matplotlib.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.6,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

NAVY = "#1B4F72"
TEAL = "#148F77"
AMBER = "#D68910"
CRIMSON = "#B03A2E"
SLATE = "#5D6D7E"
PURPLE = "#6C3483"


def save_fig(fig: plt.Figure, stem: str) -> None:
    fig.savefig(FIGS / f"{stem}.png", dpi=300, bbox_inches="tight", metadata={"Software": "BrightBurrow Labs"})
    fig.savefig(FIGS / f"{stem}.pdf", bbox_inches="tight", metadata={"Creator": "BrightBurrow Labs", "Title": stem})
    plt.close(fig)


def make_fig1() -> None:
    cal = pd.read_csv(DATA / "calibration_summary.tsv", sep="\t")
    sp = pd.read_csv(DATA / "spielmann_cage_vs_rna_diagnostic.tsv", sep="\t")
    ldlr = pd.read_csv(DATA / "prospective_ldlr_mpra_validation.tsv", sep="\t")

    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.7), gridspec_kw={"width_ratios": [1.24, 1.04, 1.05]})
    plt.subplots_adjust(wspace=0.34)

    # --- Panel A: Phase 1 ClinVar Deconvolution & Mechanistic Specificity (AUROC + 95% CI) ---
    ax = axes[0]
    models = [
        ("AG2_v2_RNA_SEQ_gene", "AG2 v2 RNA-seq"),
        ("AG2_v2_CAGE", "AG2 v2 CAGE"),
        ("AG2_v2_CHIP_HISTONE", "AG2 v2 ChIP-Hist"),
        ("AG2_v2_CHIP_TF", "AG2 v2 ChIP-TF"),
        ("Atlas_AVI_Phred", "Atlas AVI Phred"),
        ("Conservation_Cactus", "Cactus 241-way"),
    ]
    benches = [
        ("ClinVar_1A_Promoter_Enhancer_v2", "1A Promoter/Enh (n=61/75)", NAVY, -0.25),
        ("ClinVar_1B_3UTR_PolyA_v2", "1B 3'-UTR PolyA (n=14/75)", TEAL, 0.0),
        ("ClinVar_1C_NegCtrl_uORF_IRE_v2", "1C Neg-Ctrl uORF/IRE (n=19/75)", CRIMSON, 0.25),
    ]
    y_pos = np.arange(len(models))
    for bkey, blbl, col, off in benches:
        sub = cal[cal["benchmark"] == bkey].set_index("model")
        vals = [float(sub.loc[m, "auroc"]) for m, _ in models]
        lo = [float(sub.loc[m, "auroc"]) - float(sub.loc[m, "auroc_lo"]) for m, _ in models]
        hi = [float(sub.loc[m, "auroc_hi"]) - float(sub.loc[m, "auroc"]) for m, _ in models]
        ax.barh(y_pos + off, vals, height=0.23, color=col, alpha=0.88, label=blbl, edgecolor="white", linewidth=0.4)
        ax.errorbar(vals, y_pos + off, xerr=[lo, hi], fmt="none", ecolor="#222222", elinewidth=0.7, capsize=1.5)
    ax.axvline(0.5, color="#888888", linestyle="--", linewidth=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl in models])
    ax.invert_yaxis()
    ax.set_xlim(0.15, 1.05)
    ax.set_xlabel("AUROC (1,000x Bootstrap 95% CI)")
    ax.set_title("A. ClinVar Calibration & Negative-Control Specificity")
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=1, frameon=True, framealpha=0.95, fontsize=7.3)
    ax.grid(axis="x", alpha=0.25, linestyle=":")
    ax.spines[["top", "right"]].set_visible(False)

    # --- Panel B: Kircher et al. (2019) 4-Promoter MPRA (N=3,196) ---
    ax = axes[1]
    mpra_sub = cal[cal["benchmark"] == "Kircher2019_MPRA_4Promoters"].sort_values("spearman_abs_lfc", ascending=True)
    short_names = {
        "Atlas_fi_CAGE": "Atlas CAGE",
        "Atlas_AVI_Phred": "Atlas AVI Phred",
        "Atlas_fi_CHIP_HISTONE": "Atlas ChIP-Hist",
        "Atlas_fi_reg_tx_sum": "Atlas Reg-Tx Sum",
        "Atlas_fi_ATAC": "Atlas ATAC",
        "Atlas_fi_DNASE": "Atlas DNase",
        "Atlas_fi_PROCAP": "Atlas PRO-cap",
        "Atlas_fi_RNA_SEQ": "Atlas RNA-seq",
        "Conservation_Cactus": "Cactus 241-way",
        "Atlas_fi_SPLICING": "Atlas Splicing",
    }
    labels_b = [short_names.get(m, m) for m in mpra_sub["model"]]
    rhos = mpra_sub["spearman_abs_lfc"].values
    colors_b = [NAVY if m == "Atlas_fi_CAGE" else (CRIMSON if m == "Atlas_fi_SPLICING" else (AMBER if m == "Conservation_Cactus" else TEAL if m == "Atlas_AVI_Phred" else SLATE)) for m in mpra_sub["model"]]
    bars = ax.barh(np.arange(len(labels_b)), rhos, color=colors_b, alpha=0.9, height=0.68)
    ax.axvline(0.0, color="#333333", linewidth=0.8)
    for b, val in zip(bars, rhos):
        x_txt = val + 0.012 if val >= 0 else val - 0.012
        ha = "left" if val >= 0 else "right"
        ax.text(x_txt, b.get_y() + b.get_height() / 2, f"{val:.3f}", va="center", ha=ha, fontsize=7.2, fontweight="bold" if val > 0.30 else "normal")
    ax.set_yticks(np.arange(len(labels_b)))
    ax.set_yticklabels(labels_b)
    ax.set_xlim(-0.13, 0.44)
    ax.set_xlabel("Spearman $\\rho$ vs. |MPRA $\\log_2$FC|")
    ax.set_title("B. Kircher 2019 4-Promoter MPRA (N=3,196)")
    ax.grid(axis="x", alpha=0.25, linestyle=":")
    ax.spines[["top", "right"]].set_visible(False)

    # --- Panel C: Spielmann CAGE vs RNA-seq Uncoupling + Prospective Blind LDLR Validation ---
    ax = axes[2]
    sp_plot = sp[sp["cage_to_rna_ratio"].notna() & (sp["n"] >= 1)].copy()
    sp_plot = sp_plot[sp_plot["GeneSymbol"].isin(["RB1", "GATA2", "ANKRD26", "HBB", "LDLR", "APC", "F7", "F9", "BRCA1"])].sort_values("cage_to_rna_ratio", ascending=True)
    y_c = np.arange(len(sp_plot))
    bar_cols = [CRIMSON if g in ("RB1", "GATA2", "APC") else (PURPLE if g == "ANKRD26" else NAVY) for g in sp_plot["GeneSymbol"]]
    bars_c = ax.barh(y_c, sp_plot["cage_to_rna_ratio"].values, color=bar_cols, alpha=0.88, height=0.62)
    ax.axvline(1.0, color="#666666", linestyle="--", linewidth=0.9, label="CAGE = RNA-seq (1x)")
    for b, (_, r) in zip(bars_c, sp_plot.iterrows()):
        rat = r["cage_to_rna_ratio"]
        sign_lbl = " (+)" if r["cage_signed_med"] > 0 else ""
        ax.text(rat + 0.14, b.get_y() + b.get_height() / 2, f"{rat:.1f}x{sign_lbl} (n={int(r['n'])})", va="center", ha="left", fontsize=7.1)
    ax.set_yticks(y_c)
    ax.set_yticklabels([f"$\\it{{{g}}}$" for g in sp_plot["GeneSymbol"]])
    ax.set_xlim(0, 11.2)
    ax.set_xlabel("Median |AG2 CAGE| / |AG2 RNA-seq| Ratio")
    ax.set_title("C. Clinical CAGE vs. RNA-seq Sensitivity")
    callout = (
        f"Prospective Blind Validation:\n"
        f"5/5 LDLR VUS in Kircher MPRA\n"
        f"confirmed loss (p < 1e-5;\n"
        f"4/5 severe: -2.36 to -2.82)\n"
        f"PTEN NRF1: 15-21x (med 17.5x)"
    )
    ax.text(
        0.97, 0.06, callout, transform=ax.transAxes, fontsize=6.7, ha="right", va="bottom",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#F4F6F7", edgecolor="#ABB2B9", linewidth=0.7),
    )
    ax.grid(axis="x", alpha=0.25, linestyle=":")
    ax.spines[["top", "right"]].set_visible(False)

    save_fig(fig, "fig1_calibration_and_spielmann")


def make_fig2() -> None:
    df = pd.read_csv(DATA / "vetted_shortlist_17.tsv", sep="\t").sort_values("rank").reset_index(drop=True)

    fig, (ax_hm, ax_bar) = plt.subplots(1, 2, figsize=(12.2, 6.2), gridspec_kw={"width_ratios": [1.85, 1.0]}, sharey=True)
    plt.subplots_adjust(wspace=0.08)

    cols = [
        ("ag2_tissue_cage", "Tissue\nCAGE"),
        ("ag2_tissue_rna", "Tissue\nRNA-seq"),
        ("ag2_lcl_cage", "LCL\nCAGE"),
        ("ag2_lcl_dnase", "LCL\nDNase"),
        ("ag2_tissue_chip_tf", "Tissue\n|ChIP-TF|"),
        ("ag2_tissue_polya", "Tissue\nPolyA"),
        ("ag2_tissue_splice", "Tissue\n|Splice|"),
    ]
    mat = np.column_stack([df[c].values.astype(float) for c, _ in cols])
    # Display signed columns with RdBu_r centered at 0, magnitude columns clipped cleanly for visual legibility
    # Use a unified diverging matrix clipped to [-1.2, +1.2] with raw exact text overlays in every cell!
    disp = np.clip(mat, -1.2, 1.2)
    im = ax_hm.imshow(disp, cmap="RdBu_r", vmin=-1.2, vmax=1.2, aspect="auto")

    ylabels = [
        f"#{int(r['rank'])}  {r['gene']} {r['hgvs']}  [{'ABS' if r['gnomad_ac']==0 else 'AC='+str(int(r['gnomad_ac']))}]"
        for _, r in df.iterrows()
    ]
    ax_hm.set_yticks(np.arange(len(df)))
    ax_hm.set_yticklabels(ylabels, fontsize=8.0)
    ax_hm.set_xticks(np.arange(len(cols)))
    ax_hm.set_xticklabels([lbl for _, lbl in cols], fontsize=8.0, fontweight="bold")
    ax_hm.xaxis.tick_top()

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            txt_col = "white" if abs(disp[i, j]) > 0.65 else "#111111"
            fmt = f"{v:+.2f}" if j < 4 else f"{v:.2f}"
            ax_hm.text(j, i, fmt, ha="center", va="center", color=txt_col, fontsize=7.3, fontweight="bold" if abs(v) >= 0.45 else "normal")

    # Tier separators
    for ysep in (0.5, 13.5):
        ax_hm.axhline(ysep, color="#111111", linewidth=1.3)
    ax_hm.set_title("A. Live AlphaGenome 2 Multi-Modality Profile (17 Never-Assayed VUS)", pad=26)

    cbar = fig.colorbar(im, ax=ax_hm, orientation="horizontal", fraction=0.04, pad=0.05, aspect=35)
    cbar.set_label("Signed CAGE/RNA/DNase (Blue: Loss, Red: Gain) | Cols 5-7: Unsigned Magnitude", fontsize=7.6)

    # Panel B: Atlas AVI Phred showing blind-spot rescues below calibration threshold (21.1)
    y = np.arange(len(df))
    avi = df["avi_phred"].values
    tier_cols = [
        TEAL if t == "Tier1A_3UTR_Canonical_PolyA" else (NAVY if t == "Tier1B_Convergent_NRF1_Promoter" else AMBER)
        for t in df["tier"]
    ]
    bars = ax_bar.barh(y, avi, color=tier_cols, alpha=0.9, height=0.68, edgecolor="white", linewidth=0.5)
    ax_bar.axvline(21.09, color=CRIMSON, linestyle="--", linewidth=1.1, label="Phase 1 95%Sp AVI Thr (21.1)")
    for b, (_, r) in zip(bars, df.iterrows()):
        val = float(r["avi_phred"])
        val_str = str(Decimal(str(val)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP))
        yc = b.get_y() + b.get_height() / 2
        if val < 15.0:
            # Place blind-spot annotation cleanly outside or right of 21.1 line with no dashed-line collision
            if val < 11.0:
                ax_bar.text(val + 0.4, yc, f"{val_str}  BLIND SPOT", va="center", ha="left", fontsize=7.2, fontweight="bold", color=CRIMSON)
            else:
                ax_bar.text(val - 0.5, yc, val_str, va="center", ha="right", fontsize=7.2, fontweight="bold", color="white")
                ax_bar.text(21.6, yc, "BLIND SPOT", va="center", ha="left", fontsize=7.0, fontweight="bold", color=CRIMSON)
        elif 16.0 <= val < 21.09:
            # Right-align inside the bar in white so text never intersects the 21.1 dashed threshold line!
            ax_bar.text(val - 0.5, yc, val_str, va="center", ha="right", fontsize=7.2, fontweight="bold", color="white")
        else:
            ax_bar.text(val + 0.45, yc, val_str, va="center", ha="left", fontsize=7.2, color="#222222")
    for ysep in (0.5, 13.5):
        ax_bar.axhline(ysep, color="#111111", linewidth=1.3)
    ax_bar.set_xlim(0, 32.5)
    ax_bar.set_xlabel("Precomputed Atlas AVI Phred")
    ax_bar.set_title("B. Global AVI Blind-Spot Rescues", pad=26)
    ax_bar.legend(loc="upper center", bbox_to_anchor=(0.5, -0.11), frameon=True, framealpha=0.95, fontsize=7.5)
    ax_bar.grid(axis="x", alpha=0.25, linestyle=":")
    ax_bar.spines[["top", "right"]].set_visible(False)

    save_fig(fig, "fig2_shortlist_17_modality_heatmap")


def make_fig3() -> None:
    tracks = json.loads((DATA / "fig3_crown_jewel_tracks.json").read_text(encoding="utf-8"))

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 8.0))
    plt.subplots_adjust(hspace=0.42, wspace=0.42)

    # Panel A: BRCA1 c.*1363A>T 3'-UTR RNA-seq drop (PolyA destruction)
    ax = axes[0, 0]
    e = tracks["BRCA1_c.*1363A>T"]
    t = e["tracks"]["RNA_SEQ"]
    x = (np.array(t["x"]) - e["center"]) / 1000.0
    ref, alt = np.array(t["ref"]), np.array(t["alt"])
    ax.fill_between(x, ref, color=NAVY, alpha=0.18)
    ax.plot(x, ref, color=NAVY, linewidth=1.6, label="Reference (AATAAA)")
    ax.plot(x, alt, color=CRIMSON, linewidth=1.6, linestyle="-", label="Alternate (AATAAT)")
    ax.axvline(0.0, color="#222222", linestyle="--", linewidth=1.0)
    ax.axvline((43044295 - e["center"]) / 1000.0, color=TEAL, linestyle=":", linewidth=1.1, label="MANE TES (-20 bp)")
    ax.set_xlabel("Distance from chr17:43,044,315 (kb)")
    ax.set_ylabel("LCL (-) PolyA+ RNA-seq")
    ax.set_title("A. BRCA1 c.*1363A>T: Canonical PAS Loss")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.4)
    ax.grid(alpha=0.22, linestyle=":")
    ax.spines[["top", "right"]].set_visible(False)

    # Helper for NRF1 promoter panels (NRF1 ChIP-seq + DNase/CAGE normalized inset or dual-axis)
    panel_specs = [
        (axes[0, 1], "PTEN_c.-1122C>T", "B. PTEN c.-1122C>T (EH38E2914737): NRF1 & DNase Collapse", "NRF1_ChIP", "DNASE", "GM12878 NRF1 ChIP-seq", "GM12878 DNase-seq"),
        (axes[1, 0], "APC_c.-278C>A", "C. APC Prom1B c.-278C>A (EH38E3654283): NRF1 Loss + YY1 Gain", "NRF1_ChIP", "YY1_ChIP", "GM12878 NRF1 ChIP-seq", "GM12878 YY1 ChIP-seq"),
        (axes[1, 1], "MSH2_c.-228C>T", "D. MSH2 c.-228C>T (EH38E3342607): Palindromic NRF1 & CAGE Loss", "NRF1_ChIP", "CAGE", "GM12878 NRF1 ChIP-seq", "GM12878 (+) CAGE"),
    ]
    for ax, key, title, k1, k2, lbl1, lbl2 in panel_specs:
        e = tracks[key]
        t1 = e["tracks"][k1]
        t2 = e["tracks"][k2]
        x1 = np.array(t1["x"]) - e["center"]
        r1, a1 = np.array(t1["ref"]), np.array(t1["alt"])
        ax.fill_between(x1, r1, a1, where=(r1 >= a1), color=CRIMSON, alpha=0.14)
        l1, = ax.plot(x1, r1, color=NAVY, linewidth=1.6, label=f"{lbl1} (Ref)")
        l2, = ax.plot(x1, a1, color=CRIMSON, linewidth=1.5, linestyle="--", label=f"{lbl1} (Alt)")
        ax.axvline(0.0, color="#222222", linestyle=":", linewidth=1.0)
        ax.set_xlabel(f"Distance from {e['chrom']}:{e['center']:,} (bp)")
        ax.set_ylabel(lbl1, color=NAVY)
        ax.tick_params(axis="y", labelcolor=NAVY)
        ax.set_title(title)
        ax.grid(alpha=0.20, linestyle=":")
        ax.spines["top"].set_visible(False)

        ax2 = ax.twinx()
        x2 = np.array(t2["x"]) - e["center"]
        r2, a2 = np.array(t2["ref"]), np.array(t2["alt"])
        if k2 == "DNASE":
            # Mild 5-bin rolling smoothing purely for visual readability of dense 1-bp DNase profile
            kern = np.ones(5) / 5.0
            r2 = np.convolve(r2, kern, mode="same")
            a2 = np.convolve(a2, kern, mode="same")
        c2_ref = TEAL
        c2_alt = AMBER if k2 == "YY1_ChIP" else PURPLE
        l3, = ax2.plot(x2, r2, color=c2_ref, linewidth=1.25, alpha=0.9, label=f"{lbl2} (Ref)")
        l4, = ax2.plot(x2, a2, color=c2_alt, linewidth=1.35, linestyle="-.", alpha=0.95, label=f"{lbl2} (Alt)")
        ax2.set_ylabel(lbl2, color=c2_ref)
        ax2.tick_params(axis="y", labelcolor=c2_ref)
        ax2.spines["top"].set_visible(False)

        lines = [l1, l2, l3, l4]
        leg_loc = "upper left" if k2 in ("YY1_ChIP", "DNASE") else "upper left"
        ax.legend(lines, [ln.get_label() for ln in lines], loc=leg_loc, frameon=True, framealpha=0.94, fontsize=6.8)

    save_fig(fig, "fig3_crown_jewel_tracks")


def main() -> int:
    make_fig1()
    make_fig2()
    make_fig3()
    print("[PASS] Generated fig1_calibration_and_spielmann, fig2_shortlist_17_modality_heatmap, and fig3_crown_jewel_tracks (.png + .pdf)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
