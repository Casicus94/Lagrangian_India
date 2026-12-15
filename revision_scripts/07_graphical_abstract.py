"""Data-based graphical abstract (reviewer 4, comment 1). Every element is computed from the study data:
(a) VIIRS detections and fire-weighted source centroids of plumes reaching Delhi (ON), Kolkata (DJF) and Mumbai (MAM),
(b) monthly VIIRS detections vs CAMS PM2.5 at Delhi, Kolkata and Mumbai,
(c) observed PM2.5 increase on fire-plume days (stations; Fig. 11)."""
import pandas as pd, numpy as np, xarray as xr, matplotlib.pyplot as plt, cartopy.crs as ccrs, cartopy.feature as cfeature
from matplotlib.colors import LogNorm
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM'
R = f'{BASE}/Revision_ESEV'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9})
g = pd.read_csv(f'{R}/data/viirs_type0_grid0p1_season.csv').groupby(['glat', 'glon']).n.sum().reset_index()
lat = np.round(np.arange(4.95, 35.75, 0.1), 2); lon = np.round(np.arange(63.45, 98.05, 0.1), 2)
Z = np.full((lat.size, lon.size), np.nan)
ii = np.searchsorted(lat, g.glat.values - 1e-6); jj = np.searchsorted(lon, g.glon.values - 1e-6); ok = (ii < lat.size) & (jj < lon.size)
Z[ii[ok], jj[ok]] = g.n.values[ok] / 11
fp = xr.open_dataset(f'{R}/data/plume_footprint_fires_pm2p5.nc')
st = pd.read_csv(f'{R}/data/plume_fires_by_state_pm2p5.csv'); st = st[st.polluted]
def share(city, sea, states):
    s = st[(st.city == city) & (st.season == sea)].groupby('state').fires.sum(); s = s / s.sum() * 100
    return [s.get(x, 0) for x in states]
fig = plt.figure(figsize=(13.3, 5.3))
fig.text(0.012, 0.955, 'Fires, transported plumes and urban air quality in six Indian megacities (2013–2023)', fontsize=14, weight='bold')
fig.text(0.012, 0.905, 'VIIRS active fires  +  CAMS reanalysis  +  CPCB stations  +  object-based Lagrangian plume tracking', fontsize=10, color='0.3')
# (a)
ax = fig.add_axes([0.0, 0.04, 0.36, 0.82], projection=ccrs.PlateCarree()); ax.set_extent([67, 97, 7, 36])
ax.add_feature(cfeature.OCEAN, facecolor='#eef3f7'); ax.add_feature(cfeature.COASTLINE, lw=0.5); ax.add_feature(cfeature.BORDERS, lw=0.4)
ax.pcolormesh(lon, lat, Z, norm=LogNorm(0.3, 300), cmap='YlOrRd', transform=ccrs.PlateCarree(), shading='nearest')
for city, sea, col, (la0, lo0) in [('Delhi', 'ON', '#08306b', (28.61, 77.21)), ('Kolkata', 'DJF', '#3f007d', (22.57, 88.36)), ('Mumbai', 'MAM', '#00635a', (19.08, 72.88))]:
    w = fp[f'{city}_{sea}'].values; LA, LO = np.meshgrid(fp.latitude, fp.longitude, indexing='ij')
    cy, cx = (w * LA).sum() / w.sum(), (w * LO).sum() / w.sum()
    L = np.hypot(cx - lo0, cy - la0)
    if L < 2.2:  # Mumbai: fires within ~40 km; minimum arrow length, same direction (label says 'near the city')
        cx, cy = lo0 + (cx - lo0) * 2.2 / L, la0 + (cy - la0) * 2.2 / L
    ax.annotate('', xy=(lo0, la0), xytext=(cx, cy), arrowprops=dict(arrowstyle='-|>', lw=3, color=col, mutation_scale=18), transform=ccrs.PlateCarree())
    ax.plot(lo0, la0, 'o', ms=9, mfc='cyan', mec='k', transform=ccrs.PlateCarree())
for c, (la0, lo0) in {'Hyderabad': (17.39, 78.49), 'Bengaluru': (12.97, 77.59), 'Chennai': (13.08, 80.27)}.items():
    ax.plot(lo0, la0, 'o', ms=6, mfc='w', mec='k', transform=ccrs.PlateCarree())
p = share('Delhi', 'ON', ['Punjab, India', 'Haryana, India'])
ax.text(67.6, 33.9, f'Delhi, Oct–Nov:\n{p[0]:.0f}% Punjab + {p[1]:.0f}% Haryana', fontsize=9, color='#08306b', weight='bold', transform=ccrs.PlateCarree(), bbox=dict(fc='w', ec='none', alpha=0.8))
p = share('Kolkata', 'DJF', ['West Bengal, India', 'Bihar, India'])
ax.text(80.2, 17.6, f'Kolkata, Dec–Feb:\n{p[0]:.0f}% West Bengal\n+ {p[1]:.0f}% Bihar', fontsize=9, color='#3f007d', weight='bold', transform=ccrs.PlateCarree(), bbox=dict(fc='w', ec='none', alpha=0.8))
p = share('Mumbai', 'MAM', ['Maharashtra, India'])
ax.text(67.6, 15.6, f'Mumbai, Mar–May:\n{p[0]:.0f}% Maharashtra,\nnear the city', fontsize=9, color='#00635a', weight='bold', transform=ccrs.PlateCarree(), bbox=dict(fc='w', ec='none', alpha=0.8))
ax.text(67.6, 8.0, 'shares of fires under the plumes that reach\neach city on polluted days', fontsize=7.5, color='0.25', transform=ccrs.PlateCarree(), bbox=dict(fc='w', ec='none', alpha=0.8))
ax.set_title('Where do the plumes come from?', fontsize=10.5, weight='bold', loc='left')
# (b)
mon = pd.read_csv(f'{R}/data/viirs_type0_monthly_counts.csv').groupby('month').n.mean() / 1e3
ds = xr.open_dataset(f'{BASE}/Indian_fires/Data_pollutants/particulate_matter_2.5um_India.nc').pm2p5
ax2 = fig.add_axes([0.405, 0.16, 0.225, 0.64])
ax2.bar(mon.index, mon.values, color='#fdae6b', label='VIIRS fire detections')
ax2.set_ylabel('Fire detections per month (×10$^3$)'); ax2.set_xticks(range(1, 13)); ax2.set_xticklabels(['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'], rotation=90)
ax3 = ax2.twinx()
for city, (la0, lo0), col in [('Delhi', (28.61, 77.21), '#08306b'), ('Kolkata', (22.57, 88.36), '#7a0177'), ('Mumbai', (19.08, 72.88), '#00635a')]:
    s = ds.sel(latitude=la0, longitude=lo0, method='nearest').to_series() * 1e9
    m = s.groupby(s.index.month).mean()
    ax3.plot(m.index, m.values, '-o', color=col, ms=4, lw=2, label=f'PM$_{{2.5}}$ {city} (CAMS)')
ax3.set_ylabel('PM$_{2.5}$ (µg m$^{-3}$)'); ax3.set_ylim(0, 520); ax2.set_ylim(0, 400)
h1, l1 = ax2.get_legend_handles_labels(); h2, l2 = ax3.get_legend_handles_labels()
ax2.legend(h1 + h2, l1 + l2, frameon=False, fontsize=7.5, loc='upper center')
ax2.set_title('When?', fontsize=10.5, weight='bold', loc='left')
# (c) observed increase of PM2.5 on fire-plume days vs plume-free days of the same month (stations; Fig. 11)
inc = pd.read_csv(f'{R}/data/plume_day_increase_pm2p5.csv')
inc = inc[(inc.plumes == 'fire') & (inc.source == 'station')]
ax4 = fig.add_axes([0.78, 0.2, 0.205, 0.6])
x = np.arange(3); SE = ['DJF', 'MAM', 'ON']
W = 0.27
for k, (city, col) in enumerate([('Delhi', '#08306b'), ('Kolkata', '#7a0177'), ('Mumbai', '#00635a')]):
    q = inc[inc.city == city].set_index('season').reindex(SE)
    ok = q.n >= 10
    v = np.where(ok, q.rel, np.nan); lo = np.where(ok, q.rel - q.rel_lo, 0); hi = np.where(ok, q.rel_hi - q.rel, 0)
    xs = x + (k - 1) * W
    ax4.bar(xs, np.nan_to_num(v), W, color=col, label=city, yerr=[lo, hi], capsize=2, error_kw=dict(lw=0.8, ecolor='0.4'))
    for xi, vi in zip(xs, v):
        if not np.isnan(vi): ax4.text(xi, 2, f'{vi:.0f}%', ha='center', fontsize=6.3, color='w', weight='bold')
ax4.set_xticks(x); ax4.set_xticklabels(['Dec–Feb', 'Mar–May', 'Oct–Nov'])
ax4.set_ylabel('Observed PM$_{2.5}$ increase on days with a\nfire plume over the city (%)')
ax4.legend(frameon=False, fontsize=8, loc='upper left'); ax4.spines[['top', 'right']].set_visible(False)
ax4.set_title('How much?', fontsize=10.5, weight='bold', loc='left')
few = [f"{c} {dict(DJF='Dec–Feb', MAM='Mar–May', ON='Oct–Nov')[e]}" for c in ['Delhi', 'Kolkata', 'Mumbai'] for e in SE
       if inc[(inc.city == c) & (inc.season == e)].n.fillna(0).sum() < 10]
note = 'vs. plume-free days of the same month;\nstations 2017–2023; bars: 95% interval' + (f';\nnot shown (fewer than 10 days): {", ".join(few)}' if few else '')
ax4.text(-0.05, -0.2, note, transform=ax4.transAxes, fontsize=7.2, color='0.3')
fig.savefig(f'{R}/figures/Graphical_abstract_data_based.png', dpi=300)
print('ok')
