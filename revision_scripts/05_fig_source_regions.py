"""Fig. 9: source regions of the PM2.5 plumes reaching Delhi, Kolkata, and Mumbai on polluted days."""
import pandas as pd, numpy as np, xarray as xr, matplotlib.pyplot as plt, cartopy.crs as ccrs, cartopy.feature as cfeature
import cartopy.io.shapereader as shpreader
from matplotlib.colors import LogNorm
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV'
import sys
VAR = sys.argv[1] if len(sys.argv) > 1 else 'pm2p5'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8.5})
fp = xr.open_dataset(f'{BASE}/data/plume_footprint_fires_{VAR}.nc')
arr = pd.read_csv(f'{BASE}/data/plume_arrivals_{VAR}.csv'); arr = arr[arr.polluted]
st = pd.read_csv(f'{BASE}/data/plume_fires_by_state_{VAR}.csv'); st = st[st.polluted]
CIT = {'Delhi': (28.61, 77.21, '^'), 'Kolkata': (22.57, 88.36, '*'), 'Mumbai': (19.08, 72.88, 'D')}
SEAS = {'Delhi': ['DJF', 'ON'], 'Kolkata': ['DJF', 'ON'], 'Mumbai': ['DJF', 'MAM']}   # Mumbai: its plume seasons (few plumes in ON)
EXT = {'Delhi': [68, 97, 16, 35.5], 'Kolkata': [68, 97, 16, 35.5], 'Mumbai': [69.5, 78.5, 15.5, 21.55]}   # Mumbai zoomed, same aspect
shp = shpreader.Reader(shpreader.natural_earth('10m', 'cultural', 'admin_1_states_provinces_lakes'))
ind = [r.geometry for r in shp.records() if r.attributes['admin'] in ('India', 'Pakistan', 'Bangladesh', 'Nepal')]
fig = plt.figure(figsize=(11, 10.6))
letters = iter('abcdefghi')
for r, city in enumerate(['Delhi', 'Kolkata', 'Mumbai']):
    la0, lo0, mk = CIT[city]
    for c, sea in enumerate(SEAS[city]):
        ax = fig.add_axes([0.04 + c * 0.30, 0.705 - r * 0.29, 0.28, 0.238], projection=ccrs.PlateCarree())
        ax.set_extent(EXT[city])
        ax.add_feature(cfeature.OCEAN, facecolor='#eef3f7'); ax.add_feature(cfeature.COASTLINE, lw=0.5)
        ax.add_feature(cfeature.BORDERS, lw=0.5, edgecolor='0.3')
        ax.add_geometries(ind, ccrs.PlateCarree(), facecolor='none', edgecolor='0.55', lw=0.3)
        Z = fp[f'{city}_{sea}'].where(fp[f'{city}_{sea}'] > 0)
        pc = ax.contourf(fp.longitude, fp.latitude, Z, levels=np.logspace(np.log10(3), np.log10(3000), 31), norm=LogNorm(3, 3000), cmap='YlOrRd', extend='max', transform=ccrs.PlateCarree())  # smooth, as all maps
        a = arr[(arr.city == city) & (arr.season == sea)]
        ax.scatter(a.olon + np.random.default_rng(1).normal(0, 0.12, len(a)), a.olat + np.random.default_rng(2).normal(0, 0.12, len(a)),
                   s=5, c='navy', alpha=0.45, lw=0, transform=ccrs.PlateCarree(), label='Plume origin (centroid at genesis)')
        ax.plot(lo0, la0, mk, ms=11, mfc='cyan', mec='k', transform=ccrs.PlateCarree())
        ax.set_title(f'({next(letters)}) {city}, {sea}\nn = {len(a)} plumes; median origin distance {a.dist_km.median():.0f} km', loc='left', fontsize=8.5)
        gl = ax.gridlines(draw_labels=True, lw=0.2, alpha=0.4); gl.top_labels = gl.right_labels = False
        if c == 1: gl.left_labels = False
        gl.xlabel_style = gl.ylabel_style = {'size': 7}
        if r == 0 and c == 0:
            ax.legend(loc='lower left', fontsize=7, frameon=True, markerscale=3)
    # bar chart of state shares
    ax = fig.add_axes([0.74, 0.72 - r * 0.29, 0.24, 0.21])
    seasons = ['DJF', 'MAM', 'ON']
    sh = {}
    for sea in seasons:
        g = st[(st.city == city) & (st.season == sea)].groupby('state').fires.sum()
        sh[sea] = g / g.sum() * 100 if g.sum() > 0 else g
    sh = pd.DataFrame(sh).fillna(0)
    top = sh.max(axis=1).sort_values(ascending=False); top = top[top >= 0.5].head(7).index   # states with at least 0.5% of the fires
    sh = sh.loc[top]
    y = np.arange(len(top))
    cols = {'DJF': 'lightsalmon', 'MAM': 'lightskyblue', 'ON': 'red'}   # season colours as in Fig. 11
    for k, sea in enumerate(seasons):
        n = int(st[(st.city == city) & (st.season == sea)].fires.sum())
        ax.barh(y + (k - 1) * 0.27, sh[sea], height=0.27, color=cols[sea], edgecolor='0.3', lw=0.4, label=f'{sea} (fires = {n:,})')
    ax.set_yticks(y); ax.set_yticklabels([t.replace(', India', '').replace('Ocean/other', 'Ocean/other') for t in top], fontsize=7.5)
    ax.invert_yaxis(); ax.set_xlabel('Share of fires under plume footprints (%)')
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(frameon=False, fontsize=7, loc='lower right')
    if city == 'Mumbai':   # close-up of the small shares (<5%) in the empty part of the panel
        small = [t for t in top if sh.loc[t].max() < 5]
        ins = ax.inset_axes([0.45, 0.36, 0.52, 0.34])
        yy = np.arange(len(small))
        for k, sea in enumerate(seasons):
            ins.barh(yy + (k - 1) * 0.27, sh.loc[small, sea], height=0.27, color=cols[sea], edgecolor='0.3', lw=0.4)
        ins.set_yticks(yy); ins.set_yticklabels([t.replace(', India', '') for t in small], fontsize=6.5)
        ins.invert_yaxis(); ins.set_xlim(0, np.ceil(sh.loc[small].values.max() * 1.15))
        ins.tick_params(axis='x', labelsize=6.5); ins.set_title('Close-up of the small shares (%)', fontsize=6.5, loc='left', pad=2)
        ins.spines[['top', 'right']].set_visible(False); ins.patch.set_alpha(0)
    ax.set_title(f'({next(letters)}) {city}: fire share by state', loc='left', fontsize=8.5)
cax = fig.add_axes([0.06, 0.05, 0.56, 0.011])
cb = plt.colorbar(pc, cax=cax, orientation='horizontal', ticks=[3, 10, 100, 1000, 3000]); cb.set_ticklabels(['3', '10', '100', '1000', '3000']); cb.set_label('Fire detections under plumes reaching the city on polluted days (sum 2013–2023, per 0.75° cell)', fontsize=7.5)
fig.savefig(f'{BASE}/figures/' + ('Fig09_source_regions_Delhi_Kolkata.jpg' if VAR == 'pm2p5' else f'FigS29_source_regions_Delhi_Kolkata_{VAR}.jpg'), dpi=300)
print('ok')
