"""Fig. 11 (revised): increase of PM2.5 on fire-plume days relative to the plume-free days of the same month and year."""
import pandas as pd, numpy as np, matplotlib.pyplot as plt, sys
D = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV/'
VAR = sys.argv[1] if len(sys.argv) > 1 else 'pm2p5'
t = pd.read_csv(D + f'data/plume_day_increase_{VAR}.csv'); t = t[t.plumes == 'fire']
cities = ['Delhi', 'Kolkata', 'Mumbai']; seas = ['DJF', 'MAM', 'JJAS', 'ON']
# season colours as in Casallas et al. (2026): red and light salmon for the polluted, fire-affected seasons, blues for the others
col = {'DJF': 'lightsalmon', 'MAM': 'lightskyblue', 'JJAS': 'royalblue', 'ON': 'red'}
unit = 'µg m$^{-3}$' if VAR != 'co' else 'mg m$^{-3}$'
name = {'pm2p5': 'PM$_{2.5}$', 'co': 'CO', 'pm10': 'PM$_{10}$'}[VAR]
fig, axs = plt.subplots(2, 2, figsize=(10, 7.2), sharex=True)
for c, (src, srcname) in enumerate([('station', 'Stations (2017–2023)'), ('CAMS', 'CAMS at the city grid cell (2013–2023)')]):
    for r, (k, lo, hi, lab) in enumerate([('inc', 'inc_lo', 'inc_hi', f'Increase ({unit})'), ('rel', 'rel_lo', 'rel_hi', 'Increase (%)')]):
        ax = axs[r, c]
        for i, city in enumerate(cities):
            for j, se in enumerate(seas):
                q = t[(t.city == city) & (t.source == src) & (t.season == se)]
                if q.empty or q.n.iloc[0] < 5: continue
                q = q.iloc[0]; x = i + (j - 1.5) * 0.18
                ax.errorbar(x, q[k], yerr=[[q[k] - q[lo]], [q[hi] - q[k]]] if not np.isnan(q[lo]) else None,
                            fmt='o', color=col[se], mec='k', mew=0.5, ecolor=col[se], ms=7, capsize=3, lw=1.5, label=se if i == 0 else None)
                if r == 0: ax.annotate(f'{int(q.n)}', (x, q[hi] if not np.isnan(q[hi]) else q[k]), textcoords='offset points', xytext=(0, 4), ha='center', fontsize=7.5, color='0.3')
        ax.axhline(0, color='0.5', lw=0.8); ax.set_xticks(range(3)); ax.set_xticklabels(cities)
        ax.set_ylabel(lab); ax.grid(axis='y', alpha=0.3)
        ax.set_title(f'({"abcd"[2 * r + c]}) {srcname}', loc='left', fontsize=10.5)
axs[0, 0].legend(ncol=4, fontsize=9, frameon=False, loc='upper right')
for r in range(2):
    lo_ = min(axs[r, 0].get_ylim()[0], axs[r, 1].get_ylim()[0]); hi_ = max(axs[r, 0].get_ylim()[1], axs[r, 1].get_ylim()[1])
    for c in range(2): axs[r, c].set_ylim(lo_, hi_ + (0.08 * (hi_ - lo_) if r == 0 else 0))
fig.suptitle(f'{name} on fire-plume days minus plume-free days of the same month', fontsize=11.5)
fig.tight_layout()
out = D + ('figures/Fig11_plume_day_increase.jpg' if VAR == 'pm2p5' else f'figures/FigS31_plume_day_increase_{VAR}.jpg')
fig.savefig(out, dpi=300); print(out)
