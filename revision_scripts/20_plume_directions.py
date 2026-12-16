"""Starting sector and distance of the plumes reaching each city on polluted days (Fig. 8; Figs. S20-S24),
for exactly the same plumes as the lead-lag composites (script 19, data/leadlag_plumes_{var}.csv), so that
the numbers of plumes in Figs. 8 and 10 agree. The plume origin is the first location of the plume on land
(centroid of its land cells at the first time step that covers land; script land_origin.py), and the sector
(8 points) is the bearing from the city to that origin.
    python 20_plume_directions.py pm2p5|pm10|co"""
import numpy as np, pandas as pd, xarray as xr, sys, pyproj
from scipy import ndimage
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, seaborn as sns
from matplotlib.gridspec import GridSpec

BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM'
OUT = f'{BASE}/Revision_ESEV'
VAR = sys.argv[1] if len(sys.argv) > 1 else 'pm2p5'
CITIES = {'Delhi': (28.61, 77.21), 'Kolkata': (22.57, 88.36), 'Mumbai': (19.08, 72.88), 'Hyderabad': (17.39, 78.49)}
CARD = ['N', 'NE', 'E', 'SE', 'S', 'SW', 'W', 'NW']
SEAS = ['DJF', 'MAM', 'JJAS', 'ON']

pl = pd.read_csv(f'{OUT}/data/leadlag_plumes_{VAR}.csv')
lab = xr.open_dataset(f'{BASE}/Indian_fires/labels_2013-01-01-2023-12-31_{VAR}_97_10_India.nc')
lats, lons = lab.latitude.values, lab.longitude.values
O = lab.Objects.values; slices = ndimage.find_objects(O)
LA, LO = np.meshgrid(lats, lons, indexing='ij')
from land_origin import cell_states, land_origin
_, LAND = cell_states(LA, LO)
geod = pyproj.Geod(ellps='WGS84')
rows = []
for _, r in pl.iterrows():
    sl = slices[int(r.object) - 1]
    la0, lo0, _ = land_origin(O[sl] == r.object, LA[sl[1], sl[2]], LO[sl[1], sl[2]], LAND[sl[1], sl[2]])
    cla, clo = CITIES[r.city]
    az, _, dist = geod.inv(clo, cla, lo0, la0)
    rows.append(dict(city=r.city, season=r.season, object=r.object, lat0=la0, lon0=lo0, dist_km=dist / 1000,
                     sector=CARD[int(((az % 360) + 22.5) % 360 // 45)]))
d = pd.DataFrame(rows); d.to_csv(f'{OUT}/data/plume_origins_stations_{VAR}.csv', index=False, float_format='%.3f')
cnt = d.groupby(['city', 'season', 'sector']).size().unstack(fill_value=0).reindex(columns=CARD, fill_value=0)
print(cnt.to_string()); print(d.groupby(['city', 'season']).dist_km.median().round(0).unstack())

# ---- Fig. 8 / S20-S21: sector heat maps (same layout as the first version)
cities = [c for c in CITIES if c in d.city.unique()]
vmax = cnt.values.max()
fig = plt.figure(figsize=(9, 2.6 * int(np.ceil(len(cities) / 2))))
gs = GridSpec(int(np.ceil(len(cities) / 2)), 4, figure=fig, hspace=0.35, wspace=0.7, left=0.06, right=0.86)
for i, c in enumerate(cities):
    row, col = divmod(i, 2)
    last_alone = (i == len(cities) - 1) and len(cities) % 2 == 1   # odd number of cities: centre the last panel
    ax = fig.add_subplot(gs[row, 1:3] if last_alone else gs[row, 2 * col:2 * col + 2])
    M = cnt.loc[c].reindex(SEAS, fill_value=0) if c in cnt.index.get_level_values(0) else pd.DataFrame(0, SEAS, CARD)
    hm = sns.heatmap(M.values, square=True, annot=True, fmt='g', linewidths=1.2, cmap='RdYlBu_r', vmin=0, vmax=vmax,
                     yticklabels=SEAS, xticklabels=CARD, cbar=False, ax=ax)
    ax.set_title(f'({chr(97 + i)}) {c} (n = {int(M.values.sum())})', loc='left'); ax.tick_params(axis='y', rotation=0)
cax = fig.add_axes([0.89, 0.18, 0.025, 0.64]); fig.colorbar(hm.collections[0], cax=cax).set_label('Number of plumes', fontsize=12)
fname = {'pm2p5': 'Fig08_plume_directions_pm2p5.jpg', 'pm10': 'FigS20_plume_directions_pm10.jpg', 'co': 'FigS21_plume_directions_co.jpg'}[VAR]
plt.savefig(f'{OUT}/figures/{fname}', dpi=300, bbox_inches='tight'); plt.close()

# ---- Figs. S22-S24: distance between plume origin and city
colors = {'Delhi': 'darkcyan', 'Kolkata': 'purple', 'Mumbai': 'lightcoral', 'Hyderabad': 'blue'}
fig = plt.figure(figsize=(9, 6.5)); gs = GridSpec(2, 2, hspace=0.5, wspace=0.25)
for i, s in enumerate(SEAS):
    ax = fig.add_subplot(gs[i]); sub = d[d.season == s]
    if sub.empty:
        ax.text(0.5, 0.5, 'No plumes', ha='center', va='center', transform=ax.transAxes)
    else:
        edges = np.histogram_bin_edges(sub.dist_km, bins=10)
        for c in cities:
            v = sub[sub.city == c].dist_km
            if len(v): ax.hist(v, bins=edges, histtype='step', lw=1.5, color=colors[c], label=f'{c} (n = {len(v)})')
        ax.legend(frameon=False, fontsize=8)
    ax.set_title(f'({chr(97 + i)}) {s}', loc='left'); ax.set_ylabel('Number of plumes'); ax.set_xlabel('Distance between plume origin and city (km)')
fname = {'pm2p5': 'FigS22_plume_distances_pm2p5.jpg', 'pm10': 'FigS23_plume_distances_pm10.jpg', 'co': 'FigS24_plume_distances_co.jpg'}[VAR]
plt.savefig(f'{OUT}/figures/{fname}', dpi=300, bbox_inches='tight')
