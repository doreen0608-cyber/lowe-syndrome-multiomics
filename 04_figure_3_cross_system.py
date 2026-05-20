"""
04_figure_3_cross_system.py

Generates Figure 3 of the manuscript:
  A. Cross-system meta volcano: 517 species, pooled log2FC vs. -log10(BH-FDR),
     colored by direction class (concordant_up / down / discordant).
  B. Class-level composition of IVW-significant species.
  C. Distribution of Higgins' I^2 (cross-system heterogeneity).

Inputs (must be generated first by 03_IVW_meta_TableS2.py):
  Table_S2_IVW_meta_analysis.xlsx   sheet "S2_IVW_meta_analysis"

Outputs:
  Figure3_cross_system_meta.pdf / .png
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl

mpl.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 9,
    'axes.linewidth': 0.8, 'pdf.fonttype': 42, 'ps.fonttype': 42,
})

# ---------- Colors ----------
COLOR_UP   = '#C0392B'   # concordant_up
COLOR_DOWN = '#2874A6'   # concordant_down
COLOR_DISC = '#E67E22'   # discordant
COLOR_NS   = '#BDC3C7'   # not significant
COLOR_BAR  = '#34495E'

# ---------- Load ----------
S2 = pd.read_excel('Table_S2_IVW_meta_analysis.xlsx',
                    sheet_name='S2_IVW_meta_analysis')
# Numeric columns may have been stringified for Excel display
for c in ['IVW_P', 'IVW_BH_FDR']:
    S2[c] = pd.to_numeric(S2[c], errors='coerce')
S2['neg_log10_FDR'] = -np.log10(np.maximum(S2['IVW_BH_FDR'], 1e-300))

sig = S2['IVW_BH_FDR'] < 0.05

# ---------- Compose figure ----------
fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))

# === A. Cross-system meta volcano ===
ax = axes[0]
not_sig = ~sig
ax.scatter(S2.loc[not_sig, 'IVW_pooled_log2FC'],
           S2.loc[not_sig, 'neg_log10_FDR'],
           s=10, c=COLOR_NS, alpha=0.5, edgecolor='none')
for direction, color, label in [
    ('concordant_up',   COLOR_UP,   'Concordantly up'),
    ('concordant_down', COLOR_DOWN, 'Concordantly down'),
    ('discordant',      COLOR_DISC, 'Direction-discordant'),
]:
    mask = sig & (S2['Direction'] == direction)
    ax.scatter(S2.loc[mask, 'IVW_pooled_log2FC'],
               S2.loc[mask, 'neg_log10_FDR'],
               s=22, c=color, edgecolor='black', lw=0.4, alpha=0.9,
               label=f'{label} (n={mask.sum()})')

# Annotate top LPC anchors
labels = ['LPC(36:0)', 'LPC(20:1e)-1', 'LPC(20:0e)']
for lab in labels:
    r = S2[S2['Metabolite_Name'] == lab]
    if not r.empty:
        r = r.iloc[0]
        ax.annotate(lab,
                    xy=(r['IVW_pooled_log2FC'], r['neg_log10_FDR']),
                    xytext=(8, 8), textcoords='offset points',
                    fontsize=7.5, fontweight='bold',
                    arrowprops=dict(arrowstyle='-', color='black', lw=0.5))

ax.axhline(-np.log10(0.05), color='black', ls='--', lw=0.6, alpha=0.6)
ax.axvline(0, color='gray', ls='-', lw=0.4, alpha=0.5)
ax.set_xlabel('IVW pooled log$_2$ fold change (LS / HC)')
ax.set_ylabel('-log$_{10}$(BH-FDR)')
ax.set_title(f'A. Cross-system meta volcano (n={len(S2)})', fontweight='bold')
ax.legend(loc='upper left', fontsize=7.5, framealpha=0.9)

# === B. Class-level composition of 77 IVW-significant species ===
ax = axes[1]
sig_df = S2.loc[sig].copy()
counts = sig_df.groupby(['Class_II', 'Direction']).size().unstack(fill_value=0)
for col in ['concordant_up', 'concordant_down', 'discordant']:
    if col not in counts.columns:
        counts[col] = 0
counts['total'] = counts.sum(axis=1)
counts = counts.sort_values('total', ascending=True).tail(12)

y = np.arange(len(counts))
ax.barh(y, counts['concordant_up'],   color=COLOR_UP, edgecolor='black', lw=0.4,
        label='Concordantly up')
ax.barh(y, counts['concordant_down'], left=counts['concordant_up'],
        color=COLOR_DOWN, edgecolor='black', lw=0.4, label='Concordantly down')
ax.barh(y, counts['discordant'],
        left=counts['concordant_up'] + counts['concordant_down'],
        color=COLOR_DISC, edgecolor='black', lw=0.4, label='Discordant')
ax.set_yticks(y); ax.set_yticklabels(counts.index, fontsize=8.5)
ax.set_xlabel('Number of IVW-significant species')
ax.set_title(f'B. Class composition of {sig.sum()} significant species',
             fontweight='bold')
ax.legend(loc='lower right', fontsize=7.5)
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)

# Annotate counts at end of bars
for i, (_, row) in enumerate(counts.iterrows()):
    total = int(row['total'])
    ax.text(total + 0.3, i, f'{total}', va='center', fontsize=8)

# === C. I^2 heterogeneity distribution ===
ax = axes[2]
sig_df['Higgins_I2_percent'] = pd.to_numeric(sig_df['Higgins_I2_percent'],
                                              errors='coerce')
bins = [0, 25, 50, 75, 100]
labels_b = ['<25\n(low)', '25-50\n(moderate)', '50-75\n(substantial)',
            '>75\n(considerable)']
hist = np.histogram(sig_df['Higgins_I2_percent'].clip(0, 100), bins=bins)[0]
x = np.arange(len(hist))
ax.bar(x, hist, color=COLOR_BAR, edgecolor='black', lw=0.5, width=0.7)
for i, v in enumerate(hist):
    ax.text(i, v + 1, f'{int(v)}', ha='center', fontsize=9, fontweight='bold')
ax.set_xticks(x); ax.set_xticklabels(labels_b, fontsize=8)
ax.set_xlabel('Higgins\' $I^2$ (%)')
ax.set_ylabel('Number of IVW-significant species')
ax.set_title(f'C. Cross-system heterogeneity ($I^2$)', fontweight='bold')
ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
ax.set_ylim(0, hist.max() * 1.15)

plt.tight_layout()
for ext in ['pdf', 'png']:
    fig.savefig(f'Figure3_cross_system_meta.{ext}', dpi=300, bbox_inches='tight')
plt.close(fig)
print(f'Wrote Figure3_cross_system_meta.pdf/png')
print(f'  Significant species: {sig.sum()}')
print(f'  By direction: {sig_df["Direction"].value_counts().to_dict()}')
print(f'  Heterogeneity bins: {dict(zip(["<25", "25-50", "50-75", ">75"], hist))}')
