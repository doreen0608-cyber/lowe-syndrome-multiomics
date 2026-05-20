"""
Figure 5 (v2). Cross-omics group-level co-elevation of representative
PLA2-Lands cycle / sphingolipid-pathway transcripts and downstream lipid species.

Statistical framework:
  - Transcript panels: DESeq2 BH-adjusted P (Padj) from genome-wide differential
    expression analysis (consistent with Figure 4B/4D).
  - Lipid panels:      Mann-Whitney U on log2(intensity).
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec
from scipy import stats

# ---------- Settings ----------
mpl.rcParams.update({
    'font.family': 'DejaVu Sans',
    'font.size': 10,
    'axes.linewidth': 0.8,
    'xtick.major.width': 0.8,
    'ytick.major.width': 0.8,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})
LS_COLOR = '#C0392B'
HC_COLOR = '#2874A6'

# ---------- Load data ----------
tpm    = pd.read_csv("/mnt/user-data/uploads/gene_TPM_matrix_annotation.csv")
de     = pd.read_csv("/mnt/user-data/uploads/DiffExpress_G_RSEM_DESeq2_20250320_233800.csv")
lipid  = pd.read_excel("/mnt/user-data/uploads/T60457patient_All_Metabolites.xlsx")

LS_RNA = ['P214', 'P258', 'P393', 'P597', 'P836']                       # LS (n=5)
HC_RNA = ['RNA2502017', 'RNA2502018', 'RNA2502019', 'RNA2502032', 'RNA2502035']  # HC (n=5)
LS_LIP = ['A1', 'A2', 'A3', 'A4']                                       # LS (n=4)
HC_LIP = ['B1', 'B2', 'B3', 'B4', 'B5']                                 # HC (n=5)

PAIRS = [
    ('PLA2G4A', 'LPC(36:0)',    'A'),
    ('PLA2G7',  'LPC(20:1e)-1', 'B'),
    ('SGMS2',   'SM(d42:2)-1',  'C'),
    ('SPHK1',   'Cer(d34:1)-2', 'D'),
]

# ---------- Helpers ----------
def get_gene(name):
    row = tpm[tpm['Gene name'] == name].iloc[0]
    return (np.log2(row[LS_RNA].astype(float).values + 1),
            np.log2(row[HC_RNA].astype(float).values + 1))

def get_lipid(name):
    row = lipid[lipid['Metabolite Name'] == name].iloc[0]
    return (np.log2(row[LS_LIP].astype(float).values),
            np.log2(row[HC_LIP].astype(float).values))

def get_padj(name):
    return float(de.loc[de['Gene name'] == name, 'Padjust'].iloc[0])

def fmt_p(p, prefix=''):
    if p < 1e-4:
        return f'{prefix}{p:.1e}'
    if p < 1e-3:
        return f'{prefix}{p:.1e}'
    return f'{prefix}{p:.3f}'

def panel_box(ax, ls_vals, hc_vals, ylab, title, p_text, is_gene=False):
    positions = [1, 2]
    data = [ls_vals, hc_vals]
    colors = [LS_COLOR, HC_COLOR]
    bp = ax.boxplot(
        data, positions=positions, widths=0.55,
        patch_artist=True, showfliers=False,
        medianprops=dict(color='black', linewidth=1.2),
        whiskerprops=dict(color='black', linewidth=0.8),
        capprops=dict(color='black', linewidth=0.8),
        boxprops=dict(linewidth=0.8),
    )
    for patch, col in zip(bp['boxes'], colors):
        patch.set_facecolor(col)
        patch.set_alpha(0.45)
    rng = np.random.default_rng(42)
    for pos, vals, col in zip(positions, data, colors):
        x = rng.normal(pos, 0.06, size=len(vals))
        ax.scatter(x, vals, s=24, color=col, edgecolor='black',
                   linewidth=0.5, zorder=3)
    ax.set_xticks(positions)
    ax.set_xticklabels(['LS', 'HC'])
    ax.set_ylabel(ylab, fontsize=9)
    ax.set_title(title, fontsize=10.5, fontweight='bold',
                 fontstyle='italic' if is_gene else 'normal', pad=4)
    # bracket + p
    y_max = max(np.max(ls_vals), np.max(hc_vals))
    y_min = min(np.min(ls_vals), np.min(hc_vals))
    span = y_max - y_min if y_max > y_min else 1.0
    y_bar = y_max + 0.15 * span
    y_top = y_max + 0.30 * span
    ax.plot([1, 1, 2, 2], [y_bar, y_top, y_top, y_bar], color='black', lw=0.8)
    ax.text(1.5, y_top + 0.04 * span, p_text,
            ha='center', va='bottom', fontsize=8.5)
    ax.set_ylim(y_min - 0.10 * span, y_top + 0.50 * span)
    ax.set_xlim(0.4, 2.6)

# ---------- Compute stats ----------
results = []
for gene, lip, label in PAIRS:
    g_ls, g_hc = get_gene(gene)
    l_ls, l_hc = get_lipid(lip)
    padj = get_padj(gene)
    p_lip = stats.mannwhitneyu(l_ls, l_hc, alternative='two-sided').pvalue
    results.append(dict(label=label, gene=gene, lipid=lip,
                        g_ls=g_ls, g_hc=g_hc, l_ls=l_ls, l_hc=l_hc,
                        padj=padj, p_lip=p_lip))

# ---------- Compose figure ----------
fig = plt.figure(figsize=(9.0, 9.0))
outer = GridSpec(2, 2, figure=fig, hspace=0.50, wspace=0.32,
                 left=0.08, right=0.97, top=0.97, bottom=0.05)

for idx, r in enumerate(results):
    row, col = divmod(idx, 2)
    inner = GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[row, col],
                                     wspace=0.42)
    ax_g = fig.add_subplot(inner[0, 0])
    ax_l = fig.add_subplot(inner[0, 1])
    panel_box(ax_g, r['g_ls'], r['g_hc'],
              ylab='log$_2$(TPM + 1)',
              title=r['gene'],
              p_text=fmt_p(r['padj'], prefix='P$_{adj}$ = '),
              is_gene=True)
    panel_box(ax_l, r['l_ls'], r['l_hc'],
              ylab='log$_2$(intensity)',
              title=r['lipid'],
              p_text=fmt_p(r['p_lip'], prefix='P$_{MWU}$ = '),
              is_gene=False)
    ax_g.text(-0.34, 1.12, r['label'],
              transform=ax_g.transAxes,
              fontsize=14, fontweight='bold', va='top', ha='left')

# No suptitle, no footer note — caption belongs in manuscript text

# Save
for ext in ['pdf', 'png']:
    out = f'/home/claude/figure5_output/Figure5_v2.{ext}'
    fig.savefig(out, dpi=300, bbox_inches='tight')
    print(f'wrote {out}')

# ---------- Summary table ----------
print('\n' + '=' * 78)
print(f"{'Panel':<6}{'Pair':<32}{'Transcript Padj (DESeq2)':<26}{'Lipid p (MWU)':<14}")
print('-' * 78)
for r in results:
    pair = f"{r['gene']} ↔ {r['lipid']}"
    print(f"{r['label']:<6}{pair:<32}{r['padj']:<26.3e}{r['p_lip']:<14.3g}")
print('=' * 78)
