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
# figure drawn at print size (about 19 cm wide), so that the font sizes are the printed ones
plt.rcParams.update({'font.size': 7.5})
W, H = 7.5, 7.45
fig = plt.figure(figsize=(W, H))
MW = 0.30; MH = MW * W / 1.49 / H                  # map width and height (figure fraction; map aspect 1.49)
X0 = [0.055, 0.365]; BX, BW = 0.80, 0.185           # map and bar-chart positions
Y0 = [0.737, 0.454, 0.171]                          # bottom of each row
cols = {'DJF': 'lightsalmon', 'MAM': 'lightskyblue', 'ON': 'red'}   # season colours as in Fig. 11
seasons = ['DJF', 'MAM', 'ON']
letters = iter('abcdefghi')
for r, city in enumerate(['Delhi', 'Kolkata', 'Mumbai']):
    la0, lo0, mk = CIT[city]
    for c, sea in enumerate(SEAS[city]):
        ax = fig.add_axes([X0[c], Y0[r], MW, MH], projection=ccrs.PlateCarree())
        ax.set_extent(EXT[city], crs=ccrs.PlateCarree()); ax.set_adjustable('datalim')   # same box for all maps
        ax.add_feature(cfeature.OCEAN, facecolor='#eef3f7'); ax.add_feature(cfeature.COASTLINE, lw=0.4)
        ax.add_feature(cfeature.BORDERS, lw=0.4, edgecolor='0.3')
        ax.add_geometries(ind, ccrs.PlateCarree(), facecolor='none', edgecolor='0.55', lw=0.25)
        Z = fp[f'{city}_{sea}'].where(fp[f'{city}_{sea}'] > 0)
        pc = ax.contourf(fp.longitude, fp.latitude, Z, levels=np.logspace(np.log10(3), np.log10(3000), 31), norm=LogNorm(3, 3000), cmap='YlOrRd', extend='max', transform=ccrs.PlateCarree())  # smooth, as all maps
        a = arr[(arr.city == city) & (arr.season == sea)]
        ax.scatter(a.olon + np.random.default_rng(1).normal(0, 0.12, len(a)), a.olat + np.random.default_rng(2).normal(0, 0.12, len(a)),
                   s=2.5, c='navy', alpha=0.45, lw=0, transform=ccrs.PlateCarree(), label='Plume origin')
        ax.plot(lo0, la0, mk, ms=7, mfc='cyan', mec='k', mew=0.8, transform=ccrs.PlateCarree())
        ax.set_title(f'({next(letters)}) {city}, {sea}: n = {len(a)} plumes,\nmedian origin distance {a.dist_km.median():.0f} km', loc='left', fontsize=7.5, pad=3)
        import matplotlib.ticker as mticker
        gl = ax.gridlines(draw_labels=True, lw=0.2, alpha=0.4); gl.top_labels = gl.right_labels = False
        if city == 'Mumbai': gl.xlocator, gl.ylocator = mticker.FixedLocator(range(70, 80, 2)), mticker.FixedLocator(range(16, 22))
        else: gl.xlocator, gl.ylocator = mticker.FixedLocator(range(70, 100, 5)), mticker.FixedLocator(range(15, 40, 5))
        if c == 1: gl.left_labels = False
        gl.xlabel_style = gl.ylabel_style = {'size': 6.5}
        if r == 0 and c == 0:
            ax.legend(loc='lower left', fontsize=6.5, frameon=True, markerscale=3, borderpad=0.3, handletextpad=0.2)
    # bar chart of state shares
    ax = fig.add_axes([BX, Y0[r], BW, MH])
    sh = {}
    for sea in seasons:
        g = st[(st.city == city) & (st.season == sea)].groupby('state').fires.sum()
        sh[sea] = g / g.sum() * 100 if g.sum() > 0 else g
    sh = pd.DataFrame(sh).fillna(0)
    top = sh.max(axis=1).sort_values(ascending=False); top = top[top >= 0.5].head(7).index   # states with at least 0.5% of the fires
    sh = sh.loc[top]
    y = np.arange(len(top))
    for k, sea in enumerate(seasons):
        ax.barh(y + (k - 1) * 0.27, sh[sea], height=0.27, color=cols[sea], edgecolor='0.3', lw=0.3)
    ax.set_yticks(y); ax.set_yticklabels([t.replace(', India', '') for t in top], fontsize=6.8)
    ax.invert_yaxis(); ax.set_xlabel('Share of fires (%)', fontsize=7, labelpad=1)
    ax.tick_params(labelsize=6.5, length=2)
    ax.spines[['top', 'right']].set_visible(False)
    nf = '; '.join(f'{sea} {int(st[(st.city == city) & (st.season == sea)].fires.sum()):,}' for sea in seasons)
    if city == 'Mumbai':   # close-up of the small shares (<5%) in the empty part of the panel
        small = [t for t in top if sh.loc[t].max() < 5]
        ins = ax.inset_axes([0.58, 0.16, 0.40, 0.36])
        yy = np.arange(len(small))
        for k, sea in enumerate(seasons):
            ins.barh(yy + (k - 1) * 0.27, sh.loc[small, sea], height=0.27, color=cols[sea], edgecolor='0.3', lw=0.3)
        ins.set_yticks(yy); ins.set_yticklabels([t.replace(', India', '').replace(', Pakistan', ' (Pak.)') for t in small], fontsize=5.8); ins.invert_yaxis()
        ins.set_xlim(0, np.ceil(sh.loc[small].values.max() * 1.15))
        ins.tick_params(labelsize=6, length=2); ins.set_title('close-up (%)', fontsize=6, loc='left', pad=1)
        ins.spines[['top', 'right']].set_visible(False); ins.patch.set_alpha(0)
    ax.set_title(f'({next(letters)}) Fire share by state\nfires: {nf}', loc='left', fontsize=7.5, pad=3, x=-0.62)
cax = fig.add_axes([0.07, 0.1, 0.55, 0.013])
cb = plt.colorbar(pc, cax=cax, orientation='horizontal', ticks=[3, 10, 100, 1000, 3000]); cb.set_ticklabels(['3', '10', '100', '1000', '3000'])
cb.ax.tick_params(labelsize=6.5, length=2)
cb.set_label('Fire detections under the plumes reaching the city on polluted days\n(sum 2013–2023, per 0.75° cell)', fontsize=7)
from matplotlib.patches import Patch
fig.legend(handles=[Patch(facecolor=cols[x], edgecolor='0.3', lw=0.3, label=x) for x in seasons], loc='lower left', bbox_to_anchor=(0.70, 0.075),
           ncol=3, fontsize=7, frameon=False, title='Season (bar charts)', title_fontsize=7, handlelength=1.2, columnspacing=1)
fig.savefig(f'{BASE}/figures/' + ('Fig09_source_regions_Delhi_Kolkata.jpg' if VAR == 'pm2p5' else f'FigS29_source_regions_Delhi_Kolkata_{VAR}.jpg'), dpi=300)
print('ok')
