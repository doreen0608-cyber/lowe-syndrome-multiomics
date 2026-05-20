"""
05_figure_4_LPC_SM.py

Generates Figure 4 of the manuscript:
  A. Forest plot of the 7 IVW-significant LPC species (pooled log2FC, 95% CI).
  B. Bar plot of PLA2-Lands cycle transcripts (PLA2G4A, PLA2G7, CEPT1)
     showing LS vs HC log2(TPM+1).
  C. Forest plot of the 7 IVW-significant SM species (pooled log2FC, 95% CI),
     colored by direction (concordant_up / down / discordant).
  D. Bar plot of sphingolipid-pathway transcripts (SGMS2, SMPD5, SPHK1)
     showing LS vs HC log2(TPM+1).

Inputs:
  Table_S2_IVW_meta_analysis.xlsx   (sheet S2_IVW_meta_analysis)
  gene_TPM_matrix_annotation.csv     (RNA-seq TPM matrix)

Outputs:
  Figure4_LPC_SM_signatures.pdf / .png
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.gridspec import GridSpec

mpl.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 9,
    'axes.linewidth': 0.8, 'pdf.fonttype': 42, 'ps.fonttype': 42,
})

# ---------- Config ----------
TPM_FILE = '/mnt/user-data/uploads/gene_TPM_matrix_annotation.csv'

LS_RNA = ['P214', 'P258', 'P393', 'P597', 'P836']
HC_RNA = ['RNA2502017', 'RNA2502018', 'RNA2502019', 'RNA2502032', 'RNA2502035']

LS_COLOR  = '#C0392B'
HC_COLOR  = '#2874A6'
DOWN_COL  = '#2874A6'
DISC_COL  = '#E67E22'

# ---------- Load Table S2 ----------
S2 = pd.read_excel('Table_S2_IVW_meta_analysis.xlsx',
                    sheet_name='S2_IVW_meta_analysis')
for c in ['IVW_pooled_log2FC', 'IVW_95CI_lower', 'IVW_95CI_upper',
          'IVW_BH_FDR', 'Higgins_I2_percent']:
    S2[c] = pd.to_numeric(S2[c], errors='coerce')

# ---------- Forest plot helper ----------
def forest_plot(ax, species_df, title, panel_letter, color_by_direction=False):
    """species_df: rows with IVW_pooled_log2FC, IVW_95CI_lower/upper, Direction."""
    species_df = species_df.sort_values('IVW_pooled_log2FC').reset_index(drop=True)
    y = np.arange(len(species_df))
    for i, (_, r) in enumerate(species_df.iterrows()):
        if color_by_direction:
            if r['Direction'] == 'concordant_up':     col = LS_COLOR
            elif r['Direction'] == 'concordant_down': col = DOWN_COL
            elif r['Direction'] == 'discordant':      col = DISC_COL
            else:                                      col = 'gray'
        else:
            col = LS_COLOR
        ax.errorbar(r['IVW_pooled_log2FC'], i,
                    xerr=[[r['IVW_pooled_log2FC'] - r['IVW_95CI_lower']],
                          [r['IVW_95CI_upper'] - r['IVW_pooled_log2FC']]],
                    fmt='s', markersize=6, color=col, mec='black', mew=0.5,
                    ecolor=col, capsize=3, capthick=0.8, lw=1.2)
    ax.set_yticks(y); ax.set_yticklabels(species_df['Metabolite_Name'], fontsize=8)
    ax.axvline(0, color='black', lw=0.5)
    ax.set_xlabel('Pooled log$_2$ fold change (95% CI)')
    ax.set_title(title, fontweight='bold', fontsize=10)
    # Annotate I^2 and BH-FDR on the right
    xmax = ax.get_xlim()[1]
    extra_pad = (xmax - ax.get_xlim()[0]) * 0.30
    ax.set_xlim(ax.get_xlim()[0], xmax + extra_pad)
    for i, (_, r) in enumerate(species_df.iterrows()):
        fdr_text = f"{r['IVW_BH_FDR']:.1e}" if r['IVW_BH_FDR'] < 1e-3 \
                                            else f"{r['IVW_BH_FDR']:.3f}"
        ax.text(xmax + extra_pad * 0.05, i,
                f"I²={r['Higgins_I2_percent']:.0f}%, FDR={fdr_text}",
                va='center', fontsize=7)
    ax.text(-0.10, 1.05, panel_letter, transform=ax.transAxes,
            fontsize=14, fontweight='bold', va='top', ha='right')
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)

# ---------- Transcript bar plot helper ----------
def transcript_bars(ax, genes, title, panel_letter):
    tpm = pd.read_csv(TPM_FILE)
    width = 0.35
    x = np.arange(len(genes))
    ls_means, ls_sems, hc_means, hc_sems = [], [], [], []
    for g in genes:
        row = tpm[tpm['Gene name'] == g]
        if row.empty:
            ls_means.append(0); ls_sems.append(0); hc_means.append(0); hc_sems.append(0)
            continue
        row = row.iloc[0]
        ls_vals = np.log2(row[LS_RNA].astype(float).values + 1)
        hc_vals = np.log2(row[HC_RNA].astype(float).values + 1)
        ls_means.append(ls_vals.mean()); ls_sems.append(ls_vals.std(ddof=1)/np.sqrt(len(ls_vals)))
        hc_means.append(hc_vals.mean()); hc_sems.append(hc_vals.std(ddof=1)/np.sqrt(len(hc_vals)))
    ax.bar(x - width/2, ls_means, width, yerr=ls_sems,
           color=LS_COLOR, edgecolor='black', lw=0.5, alpha=0.85, label='LS',
           capsize=3, error_kw={'lw': 0.7})
    ax.bar(x + width/2, hc_means, width, yerr=hc_sems,
           color=HC_COLOR, edgecolor='black', lw=0.5, alpha=0.85, label='HC',
           capsize=3, error_kw={'lw': 0.7})
    # Overlay individual points
    rng = np.random.default_rng(42)
    tpm_lookup = {g: tpm[tpm['Gene name'] == g] for g in genes}
    for i, g in enumerate(genes):
        if tpm_lookup[g].empty: continue
        row = tpm_lookup[g].iloc[0]
        ls_vals = np.log2(row[LS_RNA].astype(float).values + 1)
        hc_vals = np.log2(row[HC_RNA].astype(float).values + 1)
        ax.scatter(rng.normal(i - width/2, 0.04, len(ls_vals)), ls_vals,
                    s=14, c='black', alpha=0.7, zorder=3, linewidth=0)
        ax.scatter(rng.normal(i + width/2, 0.04, len(hc_vals)), hc_vals,
                    s=14, c='black', alpha=0.7, zorder=3, linewidth=0)
    ax.set_xticks(x); ax.set_xticklabels(genes, fontstyle='italic', fontsize=9)
    ax.set_ylabel('log$_2$(TPM + 1)')
    ax.set_title(title, fontweight='bold', fontsize=10)
    ax.legend(loc='best', fontsize=8)
    ax.text(-0.16, 1.05, panel_letter, transform=ax.transAxes,
            fontsize=14, fontweight='bold', va='top', ha='right')
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)

# ---------- Compose 2x2 figure ----------
fig = plt.figure(figsize=(11, 8.5))
gs = GridSpec(2, 2, figure=fig, hspace=0.50, wspace=0.45,
              left=0.10, right=0.97, top=0.95, bottom=0.07)

# A. LPC forest
ax_A = fig.add_subplot(gs[0, 0])
lpc_sig = S2[(S2['Class_II'] == 'LPC') & (S2['IVW_BH_FDR'] < 0.05)]
forest_plot(ax_A, lpc_sig,
            f'IVW-significant LPC species (n={len(lpc_sig)})',
            'A', color_by_direction=True)

# B. PLA2-Lands transcripts
ax_B = fig.add_subplot(gs[0, 1])
transcript_bars(ax_B, ['PLA2G4A', 'PLA2G7', 'CEPT1'],
                'PLA₂-Lands cycle transcripts', 'B')

# C. SM forest
ax_C = fig.add_subplot(gs[1, 0])
sm_sig = S2[(S2['Class_II'] == 'SM') & (S2['IVW_BH_FDR'] < 0.05)]
forest_plot(ax_C, sm_sig,
            f'IVW-significant SM species (n={len(sm_sig)})',
            'C', color_by_direction=True)

# D. Sphingolipid-pathway transcripts
ax_D = fig.add_subplot(gs[1, 1])
transcript_bars(ax_D, ['SGMS2', 'SMPD5', 'SPHK1'],
                'Sphingolipid-pathway transcripts', 'D')

for ext in ['pdf', 'png']:
    fig.savefig(f'Figure4_LPC_SM_signatures.{ext}', dpi=300, bbox_inches='tight')
plt.close(fig)
print('Wrote Figure4_LPC_SM_signatures.pdf/png')
print(f'  LPC IVW-sig: {len(lpc_sig)}  |  SM IVW-sig: {len(sm_sig)}')
