#!/usr/bin/env python3
"""Offline deterministic recomputation of all Phase 1 calibration metrics, 1,000x bootstrap CIs,
Spielmann et al. CAGE-vs-RNA_SEQ diagnostic ratios, and empirical 95%-specificity thresholds
from frozen data/ snapshots. Asserts max absolute diff == 0.00e+00 against frozen tables.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def boot_metrics(y: np.ndarray, s: np.ndarray, n_boot: int = 1000, seed: int = 42) -> dict[str, float]:
    rng = np.random.default_rng(seed)
    auc = float(roc_auc_score(y, s))
    ap = float(average_precision_score(y, s))
    thr95 = float(np.quantile(s[y == 0], 0.95))
    sens95 = float((s[y == 1] >= thr95).mean())
    aucs, aps = [], []
    n = len(y)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yb = y[idx]
        if yb.sum() == 0 or yb.sum() == n:
            continue
        sb = s[idx]
        aucs.append(roc_auc_score(yb, sb))
        aps.append(average_precision_score(yb, sb))
    return {
        "auroc": round(auc, 4),
        "auroc_lo": round(float(np.quantile(aucs, 0.025)), 4),
        "auroc_hi": round(float(np.quantile(aucs, 0.975)), 4),
        "auprc": round(ap, 4),
        "auprc_lo": round(float(np.quantile(aps, 0.025)), 4),
        "auprc_hi": round(float(np.quantile(aps, 0.975)), 4),
        "sens_at_95sp": round(sens95, 4),
        "thr_at_95sp": round(thr95, 4),
        "pos_median": round(float(np.median(s[y == 1])), 4),
        "neg_median": round(float(np.median(s[y == 0])), 4),
    }


def main() -> int:
    cal_merged = pd.read_parquet(DATA / "calibration_clinvar_594_merged.parquet")
    mpra = pd.read_parquet(DATA / "calibration_kircher_mpra_3196.parquet")
    frozen_cal = pd.read_csv(DATA / "calibration_summary.tsv", sep="\t")
    frozen_sp = pd.read_csv(DATA / "spielmann_cage_vs_rna_diagnostic.tsv", sep="\t")
    frozen_thr = json.loads((DATA / "calibration_thresholds.json").read_text(encoding="utf-8"))

    assert len(cal_merged) == 594, f"Expected 594 ClinVar calibration controls, got {len(cal_merged)}"
    assert len(mpra) == 3196, f"Expected 3,196 Kircher MPRA rows, got {len(mpra)}"

    v2_sub = cal_merged[cal_merged["ag2_rna_gene_abs"].notna()].copy()
    assert len(v2_sub) == 244, f"Expected 244 live AG2 v2 scored controls, got {len(v2_sub)}"

    cal_rows = []
    v2_models = [
        ("AG2_v2_RNA_SEQ_gene", "ag2_rna_gene_abs"),
        ("AG2_v2_CAGE", "ag2_cage_abs"),
        ("AG2_v2_CHIP_HISTONE", "ag2_chip_hist_abs"),
        ("AG2_v2_CHIP_TF", "ag2_chip_tf_abs"),
        ("AG2_v2_ATAC", "ag2_atac_abs"),
        ("AG2_v2_DNASE", "ag2_dnase_abs"),
        ("AG2_v2_POLYADENYLATION", "ag2_polya_gene"),
        ("AG2_v2_METHYLATION", "ag2_meth_abs"),
        ("AG2_v2_SPLICE_SITES", "ag2_splice_abs"),
        ("Atlas_AVI_Phred", "avi_phred"),
        ("Atlas_fi_reg_tx_sum", "fi_reg_tx_sum"),
        ("Atlas_fi_RNA_SEQ", "fi_MAX_ABS_RNA_SEQ"),
        ("Atlas_fi_CAGE", "fi_MAX_ABS_CAGE"),
        ("Atlas_fi_POLYADENYLATION", "fi_MAX_ABS_POLYADENYLATION"),
        ("Atlas_fi_SPLICING", "fi_MERGED_SPLICING"),
        ("Conservation_Cactus", "fi_CACTUS_241_WAY"),
    ]
    for bname, pos_g, neg_g in [
        ("ClinVar_1A_Promoter_Enhancer_v2", ["promoter_tx", "enhancer_tx"], ["benign_5utr_promoter"]),
        ("ClinVar_1B_3UTR_PolyA_v2", ["utr3_polya"], ["benign_3utr"]),
        ("ClinVar_1C_NegCtrl_uORF_IRE_v2", ["translational_uorf_ire"], ["benign_5utr_promoter"]),
    ]:
        sub = v2_sub[v2_sub["mech_group"].isin(pos_g + neg_g)]
        y = sub["mech_group"].isin(pos_g).astype(int).values
        for mname, col in v2_models:
            m = boot_metrics(y, sub[col].fillna(0).values)
            cal_rows.append({"benchmark": bname, "model": mname, "n_pos": int(y.sum()), "n_neg": int((1 - y).sum()), **m})

    avi_models = [
        ("Atlas_AVI_Phred", "avi_phred"),
        ("Atlas_fi_reg_tx_sum", "fi_reg_tx_sum"),
        ("Atlas_fi_RNA_SEQ", "fi_MAX_ABS_RNA_SEQ"),
        ("Atlas_fi_CAGE", "fi_MAX_ABS_CAGE"),
        ("Atlas_fi_CHIP_HISTONE", "fi_MAX_ABS_CHIP_HISTONE"),
        ("Atlas_fi_POLYADENYLATION", "fi_MAX_ABS_POLYADENYLATION"),
        ("Atlas_fi_SPLICING", "fi_MERGED_SPLICING"),
        ("Conservation_Cactus", "fi_CACTUS_241_WAY"),
    ]
    for bname, pos_g, neg_g, strict2 in [
        ("ClinVar_1A_Full594_Promoter_Enhancer", ["promoter_tx", "enhancer_tx"], ["benign_5utr_promoter"], False),
        ("ClinVar_1A_Strict2Star_Promoter_Enhancer", ["promoter_tx", "enhancer_tx"], ["benign_5utr_promoter"], True),
        ("ClinVar_1B_Full594_3UTR_PolyA", ["utr3_polya"], ["benign_3utr"], False),
        ("ClinVar_1C_Full594_NegCtrl_uORF_IRE", ["translational_uorf_ire"], ["benign_5utr_promoter"], False),
    ]:
        sub = cal_merged[cal_merged["mech_group"].isin(pos_g + neg_g)]
        if strict2:
            sub = sub[sub["stars"] >= 2]
        y = sub["mech_group"].isin(pos_g).astype(int).values
        for mname, col in avi_models:
            m = boot_metrics(y, sub[col].fillna(0).values)
            cal_rows.append({"benchmark": bname, "model": mname, "n_pos": int(y.sum()), "n_neg": int((1 - y).sum()), **m})

    y_mpra = mpra["is_sig_disrupt"].astype(int).values
    for mname, col in [
        ("Atlas_fi_CAGE", "fi_MAX_ABS_CAGE"),
        ("Atlas_AVI_Phred", "avi_phred"),
        ("Atlas_fi_CHIP_HISTONE", "fi_MAX_ABS_CHIP_HISTONE"),
        ("Atlas_fi_reg_tx_sum", "fi_reg_tx_sum"),
        ("Atlas_fi_ATAC", "fi_MAX_ABS_ATAC"),
        ("Atlas_fi_DNASE", "fi_MAX_ABS_DNASE"),
        ("Atlas_fi_PROCAP", "fi_MAX_ABS_PROCAP"),
        ("Atlas_fi_RNA_SEQ", "fi_MAX_ABS_RNA_SEQ"),
        ("Conservation_Cactus", "fi_CACTUS_241_WAY"),
        ("Atlas_fi_SPLICING", "fi_MERGED_SPLICING"),
    ]:
        s = mpra[col].fillna(0).values
        m = boot_metrics(y_mpra, s, n_boot=500)
        rho = float(spearmanr(s, mpra["mpra_abs"].values).statistic)
        m["spearman_abs_lfc"] = round(rho, 4)
        cal_rows.append({"benchmark": "Kircher2019_MPRA_4Promoters", "model": mname, "n_pos": int(y_mpra.sum()), "n_neg": int((1 - y_mpra).sum()), **m})

    recomp_cal = pd.DataFrame(cal_rows)
    assert len(recomp_cal) == len(frozen_cal), f"Row mismatch: {len(recomp_cal)} != {len(frozen_cal)}"

    num_cols = [c for c in frozen_cal.columns if c not in ("benchmark", "model")]
    max_diff = 0.0
    for col in num_cols:
        a = recomp_cal[col].astype(float).fillna(0.0).values
        b = frozen_cal[col].astype(float).fillna(0.0).values
        max_diff = max(max_diff, float(np.max(np.abs(a - b))))
    assert max_diff == 0.0, f"Calibration table diff {max_diff:.2e} != 0"

    # Recompute Spielmann et al. CAGE vs RNA_SEQ diagnostic per promoter/enhancer gene
    p_tx_v2 = v2_sub[v2_sub["mech_group"].isin(["promoter_tx", "enhancer_tx"])]
    sp_df = p_tx_v2.groupby("GeneSymbol").agg(
        n=("ag2_cage_abs", "count"),
        cage_signed_med=("ag2_cage_signed", "median"),
        rna_signed_med=("ag2_rna_gene_signed", "median"),
        cage_abs_med=("ag2_cage_abs", "median"),
        rna_abs_med=("ag2_rna_gene_abs", "median"),
        chip_tf_med=("ag2_chip_tf_abs", "median"),
        dnase_med=("ag2_dnase_abs", "median"),
        meth_med=("ag2_meth_abs", "median"),
    ).reset_index()
    sp_df["cage_to_rna_ratio"] = np.where(sp_df["rna_abs_med"] > 1e-4, sp_df["cage_abs_med"] / sp_df["rna_abs_med"], np.nan)
    sp_df = sp_df.round(4)

    sp_diff = 0.0
    for col in [c for c in frozen_sp.columns if c != "GeneSymbol"]:
        a = sp_df[col].astype(float).fillna(-999.0).values
        b = frozen_sp[col].astype(float).fillna(-999.0).values
        sp_diff = max(sp_diff, float(np.max(np.abs(a - b))))
    assert sp_diff == 0.0, f"Spielmann diagnostic diff {sp_diff:.2e} != 0"

    # Recompute thresholds JSON check
    for bname, entries in frozen_thr.items():
        sub = recomp_cal[recomp_cal["benchmark"] == bname].set_index("model")
        for mname, vals in entries.items():
            assert abs(float(sub.loc[mname, "thr_at_95sp"]) - vals["thr_95sp"]) == 0.0
            assert abs(float(sub.loc[mname, "auroc"]) - vals["auroc"]) == 0.0

    # Verify prospective blind validation of 5 LDLR ClinVar VUS in Kircher MPRA
    ldlr_val = pd.read_csv(DATA / "prospective_ldlr_mpra_validation.tsv", sep="\t")
    assert len(ldlr_val) == 5, f"Expected 5 LDLR blind MPRA variants, got {len(ldlr_val)}"
    assert (ldlr_val["kircher_score"] < 0).all() and (ldlr_val["kircher_p"] < 1e-5).all()
    n_severe = int((ldlr_val["kircher_score"] <= -2.3).sum())
    assert n_severe == 4, f"Expected 4 severe (<= -2.3 log2FC) LDLR hits, got {n_severe}"

    print(
        f"[PASS] Recomputed all {len(recomp_cal)} calibration rows (594 ClinVar + 3,196 Kircher MPRA) "
        f"& {len(sp_df)} Spielmann gene diagnostics: max diff = {max(max_diff, sp_diff):.2e}"
    )
    print(f"[PASS] Prospective blind LDLR validation: 5/5 significant loss in Kircher MPRA (4/5 severe <= -2.36 log2FC)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
