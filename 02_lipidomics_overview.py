"""
02_lipidomics_overview.py

Generates Figures 1 (patient plasma) and 2 (HLE-B3 OCRL-KO cell model) of the
Lowe-syndrome multi-omics manuscript. Each figure has three panels:
  A. PCA scatter of QC-filtered species (log2-transformed, standardized).
  B. Volcano plot of per-cohort Welch's t-test (log2FC vs. -log10 P).
  C. Class-level composition of differential species (|log2FC|>0.585, P<0.05).

Inputs:
  T60457patient_All_Metabolites.xlsx   columns: Metabolite Name, ..., Class II,
                                        A1-A4 (LS), B1-B5 (HC), QC1-QC3
  T60356HLE_KO_All_Metabolites.xlsx    columns: ..., WT1-WT3, KO1-KO3, QC1-QC3

Outputs:
  Figure1_patient_overview.pdf / .png
  Figure2_cellmodel_overview.pdf / .png
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Ellipse
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

# ---------- Config ----------
PATIENT_FILE  = '/mnt/user-data/uploads/T60457patient_All_Metabolites.xlsx'
CELL_FILE     = '/mnt/user-data/uploads/T60356HLE_KO_All_Metabolites.xlsx'
OUTPUT_DIR    = '.'

PATIENT_LS = ['A1', 'A2', 'A3', 'A4']
PATIENT_HC = ['B1', 'B2', 'B3', 'B4', 'B5']
PATIENT_QC = ['QC1', 'QC2', 'QC3']
CELL_KO    = ['KO1', 'KO2', 'KO3']
CELL_WT    = ['WT1', 'WT2', 'WT3']
CELL_QC    = ['QC1', 'QC2', 'QC3']

LOG2FC_THRESH = 0.585    # 1.5-fold
P_THRESH      = 0.05

mpl.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 9,
    'axes.linewidth': 0.8, 'pdf.fonttype': 42, 'ps.fonttype': 42,
})

# ---------- QC filtering ----------
def apply_qc(df, group_cols_list, qc_cols):
    """>=80% non-zero detection per group AND QC RSD < 30%."""
    mat = df.copy()
    detect_ok = np.ones(len(mat), dtype=bool)
    for gc in group_cols_list:
        g = mat[gc].apply(pd.to_numeric, errors='coerce').values
        rate = ((g > 0) & ~np.isnan(g)).sum(axis=1) / len(gc)
        detect_ok &= (rate >= 0.8)
    qc = mat[qc_cols].apply(pd.to_numeric, errors='coerce').values
    qc_mean, qc_sd = np.nanmean(qc, axis=1), np.nanstd(qc, axis=1, ddof=1)
    rsd = np.where(qc_mean > 0, qc_sd / qc_mean * 100, np.inf)
    return mat.loc[detect_ok & (rsd < 30)].reset_index(drop=True)

# ---------- Welch per cohort ----------
def welch(mat, ia, ib):
    A, B = mat[:, ia], mat[:, ib]
    nA, nB = A.shape[1], B.shape[1]
    log2fc = A.mean(axis=1) - B.mean(axis=1)
    vA, vB = A.var(axis=1, ddof=1), B.var(axis=1, ddof=1)
    se = np.sqrt(vA/nA + vB/nB)
    t = log2fc / se
    df = (vA/nA + vB/nB)**2 / ((vA/nA)**2/(nA-1) + (vB/nB)**2/(nB-1))
    p = 2 * stats.t.sf(np.abs(t), df=df)
    return log2fc, se, p

# ---------- 95% confidence ellipse on PCA scatter ----------
def add_ellipse(ax, x, y, color, alpha=0.15):
    if len(x) < 2: return
    cov = np.cov(x, y)
    evals, evecs = np.linalg.eigh(cov)
    order = evals.argsort()[::-1]
    evals, evecs = evals[order], evecs[:, order]
    ang = np.degrees(np.arctan2(*evecs[:, 0][::-1]))
    w, h = 2 * 2.0 * np.sqrt(evals)
    ax.add_patch(Ellipse((np.mean(x), np.mean(y)), w, h, angle=ang,
                          facecolor=color, edgecolor=color, alpha=alpha, lw=1.2))

# ---------- One full figure (3 panels: PCA, volcano, class composition) ----------
def make_figure(qc_df, A_cols, B_cols, label_A, label_B, color_A, color_B,
                title_prefix, outfile):
    mat = np.log2(qc_df[A_cols + B_cols].apply(pd.to_numeric, errors='coerce').values + 1)
    iA = np.arange(len(A_cols))
    iB = np.arange(len(A_cols), len(A_cols) + len(B_cols))
    log2fc, _, p = welch(mat, iA, iB)
    diff = (np.abs(log2fc) > LOG2FC_THRESH) & (p < P_THRESH)
    up   = diff & (log2fc > 0)
    down = diff & (log2fc < 0)

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0))

    # --- A. PCA ---
    ax = axes[0]
    X = StandardScaler().fit_transform(mat.T)
    pcs = PCA(n_components=2).fit(X)
    scores = pcs.transform(X)
    xa, ya = scores[iA, 0], scores[iA, 1]
    xb, yb = scores[iB, 0], scores[iB, 1]
    add_ellipse(ax, xa, ya, color_A)
    add_ellipse(ax, xb, yb, color_B)
    ax.scatter(xa, ya, s=70, c=color_A, edgecolor='black', lw=0.8, label=label_A, zorder=3)
    ax.scatter(xb, yb, s=70, c=color_B, edgecolor='black', lw=0.8, label=label_B, zorder=3)
    ev = pcs.explained_variance_ratio_ * 100
    ax.set_xlabel(f'PC1 ({ev[0]:.1f}%)')
    ax.set_ylabel(f'PC2 ({ev[1]:.1f}%)')
    ax.set_title(f'A. PCA of QC-filtered species (n={len(qc_df)})', fontweight='bold')
    ax.legend(loc='best', frameon=True, fontsize=8)
    ax.axhline(0, color='gray', lw=0.5, alpha=0.5); ax.axvline(0, color='gray', lw=0.5, alpha=0.5)

    # --- B. Volcano ---
    ax = axes[1]
    nlp = -np.log10(np.maximum(p, 1e-300))
    ax.scatter(log2fc[~diff], nlp[~diff], s=8, c='lightgray', alpha=0.5)
    ax.scatter(log2fc[up],    nlp[up],    s=12, c=color_A, edgecolor='black', lw=0.3, alpha=0.85,
               label=f'Up in {label_A} (n={up.sum()})')
    ax.scatter(log2fc[down],  nlp[down],  s=12, c=color_B, edgecolor='black', lw=0.3, alpha=0.85,
               label=f'Down in {label_A} (n={down.sum()})')
    ax.axvline(LOG2FC_THRESH,  color='black', ls='--', lw=0.6, alpha=0.6)
    ax.axvline(-LOG2FC_THRESH, color='black', ls='--', lw=0.6, alpha=0.6)
    ax.axhline(-np.log10(P_THRESH), color='black', ls='--', lw=0.6, alpha=0.6)
    ax.set_xlabel(f'log$_2$ fold change ({label_A} / {label_B})')
    ax.set_ylabel('-log$_{10}$ P (Welch)')
    ax.set_title(f'B. Differential species ({diff.sum()} total)', fontweight='bold')
    ax.legend(loc='upper left', fontsize=7.5)

    # --- C. Class composition ---
    ax = axes[2]
    df_diff = qc_df.loc[diff].copy()
    df_diff['dir'] = np.where(log2fc[diff] > 0, 'up', 'down')
    counts = df_diff.groupby(['Class II', 'dir']).size().unstack(fill_value=0)
    if 'up' not in counts.columns:   counts['up']   = 0
    if 'down' not in counts.columns: counts['down'] = 0
    counts['total'] = counts['up'] + counts['down']
    counts = counts.sort_values('total', ascending=False).head(12)
    y = np.arange(len(counts))[::-1]
    ax.barh(y, counts['up'],   color=color_A, edgecolor='black', lw=0.4, label=f'Up in {label_A}')
    ax.barh(y, -counts['down'], color=color_B, edgecolor='black', lw=0.4, label=f'Down in {label_A}')
    ax.set_yticks(y); ax.set_yticklabels(counts.index, fontsize=8)
    ax.axvline(0, color='black', lw=0.6)
    ax.set_xlabel('Number of differential species')
    ax.set_title('C. Top lipid classes', fontweight='bold')
    ax.legend(loc='lower right', fontsize=7.5)
    # symmetric x-axis around 0
    m = max(counts['up'].max(), counts['down'].max())
    ax.set_xlim(-m*1.2, m*1.2)

    for a in axes:
        a.spines['top'].set_visible(False); a.spines['right'].set_visible(False)

    plt.suptitle(title_prefix, fontsize=11, fontweight='bold', y=1.02)
    plt.tight_layout()
    for ext in ['pdf', 'png']:
        fig.savefig(f'{OUTPUT_DIR}/{outfile}.{ext}', dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'  Wrote {outfile}.pdf/png  |  differential: {diff.sum()} ({up.sum()} up, {down.sum()} down)')

# ---------- Run both cohorts ----------
print('Patient lipidomics:')
patient_qc = apply_qc(pd.read_excel(PATIENT_FILE), [PATIENT_LS, PATIENT_HC], PATIENT_QC)
print(f'  {len(patient_qc)} species after QC')
make_figure(patient_qc, PATIENT_LS, PATIENT_HC, 'LS', 'HC',
            '#C0392B', '#2874A6',
            'Figure 1. Patient plasma lipidomic overview',
            'Figure1_patient_overview')

print('Cell-model lipidomics:')
cell_qc = apply_qc(pd.read_excel(CELL_FILE), [CELL_KO, CELL_WT], CELL_QC)
print(f'  {len(cell_qc)} species after QC')
make_figure(cell_qc, CELL_KO, CELL_WT, 'KO', 'WT',
            '#7D3C98', '#1E8449',
            'Figure 2. OCRL-knockout HLE-B3 cell-model lipidomic overview',
            'Figure2_cellmodel_overview')
