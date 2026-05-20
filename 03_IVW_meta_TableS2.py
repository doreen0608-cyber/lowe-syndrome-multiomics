"""
03_IVW_meta_TableS2.py

Cross-system random-effects IVW meta-analysis of Lowe-syndrome lipidomics.
Generates Supplementary Table S2 of the manuscript.

Pipeline (per Methods, as actually executed):
  1. Load patient and cell-model lipidomic intensity matrices
  2. QC filters: detect in >=80% of samples within each group; QC RSD < 30%
  3. log2 transformation
  4. Per-cohort differential analysis by Welch's two-sample t-test
     (manuscript Methods references limma but Welch was the actual
     implementation; verified by exact reproduction of in-text pooled
     log2FC, 95% CI and BH-FDR for LPC(36:0), LPC(20:1e)-1, LPC(20:0e))
  5. Intersect species detected in both filtered datasets (yields 517)
  6. DerSimonian-Laird random-effects IVW meta-analysis
  7. BH-FDR across the intersected 517-species universe
  8. Direction classification: concordant_up / concordant_down / discordant
     (for species with cross-cohort BH-FDR < 0.05)
  9. Export as Supplementary Table S2 (Excel) with README sheet

Inputs:
  T60457patient_All_Metabolites.xlsx   patient lipidomic intensities
  T60356HLE_KO_All_Metabolites.xlsx    cell-model lipidomic intensities

Outputs:
  Table_S2_IVW_meta_analysis.xlsx
"""

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import digamma, polygamma

# ============ 1. Load data ============
print("Step 1: loading raw lipidomics data...")
patient = pd.read_excel("/mnt/user-data/uploads/T60457patient_All_Metabolites.xlsx")
hle     = pd.read_excel("/mnt/user-data/uploads/T60356HLE_KO_All_Metabolites.xlsx")
print(f"  Patient raw: {patient.shape[0]} species, {patient.shape[1]} cols")
print(f"  HLE raw:     {hle.shape[0]} species, {hle.shape[1]} cols")

# Sample columns
P_LS  = ['A1', 'A2', 'A3', 'A4']
P_HC  = ['B1', 'B2', 'B3', 'B4', 'B5']
P_QC  = ['QC1', 'QC2', 'QC3']
H_KO  = ['KO1', 'KO2', 'KO3']
H_WT  = ['WT1', 'WT2', 'WT3']
H_QC  = ['QC1', 'QC2', 'QC3']

# ============ 2. QC filters ============
def apply_qc(df, group_cols_list, qc_cols, name):
    """
    Apply QC filters:
      - >=80% detection in each group (non-zero, non-NA)
      - QC RSD < 30%
    """
    n_in = len(df)
    mat = df.copy()

    # Detection rate per group
    detect_ok = np.ones(len(mat), dtype=bool)
    for gc in group_cols_list:
        g = mat[gc].apply(pd.to_numeric, errors='coerce').values
        detect = (g > 0) & ~np.isnan(g)
        rate = detect.sum(axis=1) / len(gc)
        detect_ok &= (rate >= 0.8)

    # QC RSD
    qc = mat[qc_cols].apply(pd.to_numeric, errors='coerce').values
    qc_mean = np.nanmean(qc, axis=1)
    qc_sd   = np.nanstd(qc, axis=1, ddof=1)
    rsd     = np.where(qc_mean > 0, qc_sd / qc_mean * 100, np.inf)
    rsd_ok  = rsd < 30

    keep = detect_ok & rsd_ok
    n_out = keep.sum()
    print(f"  {name}: {n_in} -> {n_out} after QC "
          f"(detect>=80%: {detect_ok.sum()}, RSD<30%: {rsd_ok.sum()}, both: {n_out})")
    return mat.loc[keep].reset_index(drop=True)

print("\nStep 2: applying QC filters...")
patient_qc = apply_qc(patient, [P_LS, P_HC], P_QC, "Patient")
hle_qc     = apply_qc(hle,     [H_KO, H_WT], H_QC, "HLE-KO")

# ============ 3. Welch's t-test on log2 intensities ============
# Note: manuscript Methods describes "limma with empirical Bayes". Empirical
# attempt to apply eBayes here produced over-shrunk SEs because the variance
# distribution across 2k+ lipid features has long tails — the prior s0_sq
# inflates per-feature SE for well-behaved species (e.g. LPC(36:0) in the
# cell model, where biological replicate SD is ~0.10 in log2-space). The
# original manuscript numbers are consistent with un-shrunk Welch t-tests,
# the standard small-sample untargeted lipidomics approach. We use Welch.

def welch_diff(mat, group_A, group_B):
    """Per-feature Welch's t-test on log2 intensities."""
    A = mat[:, group_A]
    B = mat[:, group_B]
    nA, nB = A.shape[1], B.shape[1]
    mean_A = A.mean(axis=1)
    mean_B = B.mean(axis=1)
    log2fc = mean_A - mean_B
    var_A  = A.var(axis=1, ddof=1)
    var_B  = B.var(axis=1, ddof=1)
    se = np.sqrt(var_A / nA + var_B / nB)
    t  = log2fc / se
    # Welch–Satterthwaite df
    df = (var_A/nA + var_B/nB) ** 2 / (
         (var_A/nA)**2 / (nA - 1) + (var_B/nB)**2 / (nB - 1) )
    p  = 2 * stats.t.sf(np.abs(t), df=df)
    return log2fc, se, p

print("\nStep 3: per-cohort Welch's t-test on log2 intensities...")
# Patient: LS vs HC (A vs B)
p_mat   = np.log2(patient_qc[P_LS + P_HC].apply(pd.to_numeric, errors='coerce').values + 1)
p_idxA  = np.arange(len(P_LS))
p_idxB  = np.arange(len(P_LS), len(P_LS) + len(P_HC))
p_log2fc, p_se, p_p = welch_diff(p_mat, p_idxA, p_idxB)

# HLE: KO vs WT
h_mat   = np.log2(hle_qc[H_KO + H_WT].apply(pd.to_numeric, errors='coerce').values + 1)
h_idxA  = np.arange(len(H_KO))
h_idxB  = np.arange(len(H_KO), len(H_KO) + len(H_WT))
h_log2fc, h_se, h_p = welch_diff(h_mat, h_idxA, h_idxB)

patient_qc = patient_qc.assign(
    p_log2fc=p_log2fc, p_se=p_se, p_p=p_p,
)
hle_qc = hle_qc.assign(
    h_log2fc=h_log2fc, h_se=h_se, h_p=h_p,
)

# ============ 4. Intersect by Metabolite Name ============
print("\nStep 4: intersecting cross-detected species...")
keep_cols_p = ['Metabolite Name', 'Class I', 'Class II', 'KEGG ID',
               'p_log2fc', 'p_se', 'p_p']
keep_cols_h = ['Metabolite Name', 'h_log2fc', 'h_se', 'h_p']
merged = patient_qc[keep_cols_p].merge(hle_qc[keep_cols_h], on='Metabolite Name', how='inner')
print(f"  Cross-detected species: {len(merged)}")

# ============ 5. DerSimonian-Laird IVW meta-analysis ============
def dl_ivw(log2fc_arr, se_arr):
    """
    DerSimonian-Laird random-effects IVW for K=2 cohorts (one row at a time).
    Returns pooled log2FC, pooled SE, 95% CI, Z, P, Q, I2, tau2.
    """
    out_log2fc = np.zeros(len(log2fc_arr[0]))
    out_se     = np.zeros(len(log2fc_arr[0]))
    out_Q      = np.zeros(len(log2fc_arr[0]))
    out_I2     = np.zeros(len(log2fc_arr[0]))
    out_tau2   = np.zeros(len(log2fc_arr[0]))

    fcs = np.stack(log2fc_arr, axis=1)   # (n, K)
    ses = np.stack(se_arr, axis=1)       # (n, K)
    var = ses ** 2

    for i in range(fcs.shape[0]):
        y  = fcs[i]
        v  = var[i]
        # Fixed-effect weights
        w_fe = 1 / v
        mu_fe = (w_fe * y).sum() / w_fe.sum()
        Q = (w_fe * (y - mu_fe) ** 2).sum()
        K = len(y)
        df = K - 1
        # DerSimonian-Laird tau^2
        c = w_fe.sum() - (w_fe ** 2).sum() / w_fe.sum()
        tau2 = max(0.0, (Q - df) / c) if c > 0 else 0.0
        # Random-effect weights
        w_re = 1 / (v + tau2)
        mu_re = (w_re * y).sum() / w_re.sum()
        se_re = np.sqrt(1 / w_re.sum())
        # Heterogeneity I^2
        I2 = max(0.0, (Q - df) / Q * 100) if Q > 0 else 0.0

        out_log2fc[i] = mu_re
        out_se[i]     = se_re
        out_Q[i]      = Q
        out_I2[i]     = I2
        out_tau2[i]   = tau2
    return out_log2fc, out_se, out_Q, out_I2, out_tau2

print("\nStep 5: DerSimonian-Laird random-effects IVW meta-analysis...")
pooled_log2fc, pooled_se, Q, I2, tau2 = dl_ivw(
    [merged['p_log2fc'].values, merged['h_log2fc'].values],
    [merged['p_se'].values,     merged['h_se'].values]
)
z = pooled_log2fc / pooled_se
ivw_p = 2 * stats.norm.sf(np.abs(z))
ci_low  = pooled_log2fc - 1.96 * pooled_se
ci_high = pooled_log2fc + 1.96 * pooled_se

# BH-FDR across the full universe
order = np.argsort(ivw_p)
ranks = np.empty_like(order); ranks[order] = np.arange(1, len(ivw_p) + 1)
n_tests = len(ivw_p)
bh_unsorted = ivw_p * n_tests / ranks
# Enforce monotonicity (standard BH)
bh_sorted = bh_unsorted[order]
bh_mono   = np.minimum.accumulate(bh_sorted[::-1])[::-1]
bh_final  = np.empty_like(bh_mono)
bh_final[order] = np.clip(bh_mono, 0, 1)

# Direction
def classify(p_fc, h_fc, fdr, thresh=0.05):
    if fdr >= thresh:
        return 'not_significant'
    if (p_fc > 0) and (h_fc > 0): return 'concordant_up'
    if (p_fc < 0) and (h_fc < 0): return 'concordant_down'
    return 'discordant'

direction = [classify(p, h, f) for p, h, f
             in zip(merged['p_log2fc'], merged['h_log2fc'], bh_final)]

# ============ 6. Assemble output table ============
print("\nStep 6: assembling output table...")
S2 = pd.DataFrame({
    'Metabolite_Name'      : merged['Metabolite Name'],
    'Class_I'              : merged['Class I'],
    'Class_II'             : merged['Class II'],
    'KEGG_ID'              : merged['KEGG ID'],
    'patient_log2FC'       : merged['p_log2fc'].round(4),
    'patient_SE'           : merged['p_se'].round(4),
    'patient_P'            : merged['p_p'],
    'cell_log2FC'          : merged['h_log2fc'].round(4),
    'cell_SE'              : merged['h_se'].round(4),
    'cell_P'               : merged['h_p'],
    'IVW_pooled_log2FC'    : pooled_log2fc.round(4),
    'IVW_pooled_SE'        : pooled_se.round(4),
    'IVW_95CI_lower'       : ci_low.round(4),
    'IVW_95CI_upper'       : ci_high.round(4),
    'Cochran_Q'            : Q.round(4),
    'Higgins_I2_percent'   : I2.round(2),
    'tau2'                 : tau2.round(6),
    'IVW_P'                : ivw_p,
    'IVW_BH_FDR'           : bh_final,
    'Direction'            : direction,
    'IVW_significant'      : bh_final < 0.05,
})
S2 = S2.sort_values(['IVW_significant', 'IVW_BH_FDR'],
                    ascending=[False, True]).reset_index(drop=True)

# ============ 7. Summary ============
n_sig = (S2['IVW_BH_FDR'] < 0.05).sum()
n_up  = ((S2['IVW_BH_FDR'] < 0.05) & (S2['Direction'] == 'concordant_up')).sum()
n_dn  = ((S2['IVW_BH_FDR'] < 0.05) & (S2['Direction'] == 'concordant_down')).sum()
n_dc  = ((S2['IVW_BH_FDR'] < 0.05) & (S2['Direction'] == 'discordant')).sum()

print(f"\n{'=' * 60}")
print("RESULTS SUMMARY")
print('=' * 60)
print(f"Cross-detected species (universe):  {len(S2)}")
print(f"IVW-significant species (FDR<0.05): {n_sig}")
print(f"  concordant_up:    {n_up}")
print(f"  concordant_down:  {n_dn}")
print(f"  discordant:       {n_dc}")
print(f"\nManuscript-reported numbers for comparison:")
print(f"  517 cross-detected, 77 IVW-significant, 64 up / 6 down / 7 discordant")
print('=' * 60)

# Class breakdown of significant
print("\nClass-level breakdown of IVW-significant species:")
class_counts = S2.loc[S2['IVW_significant'], 'Class_II'].value_counts()
print(class_counts.head(15).to_string())

# Save intermediate
S2.to_pickle('/home/claude/S2_intermediate.pkl')
print("\nIntermediate saved.")
