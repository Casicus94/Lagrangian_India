"""New Fig. 1: study area and VIIRS S-NPP 375 m active-fire detections (2013-2023)."""
import pandas as pd, numpy as np, matplotlib.pyplot as plt, cartopy.crs as ccrs, cartopy.feature as cfeature
import cartopy.io.shapereader as shpreader
from matplotlib.colors import LogNorm
from matplotlib.gridspec import GridSpec
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9})
CITIES = {'Delhi': (28.61, 77.21, '^'), 'Kolkata': (22.57, 88.36, '*'), 'Mumbai': (19.08, 72.88, 'D'),
          'Hyderabad': (17.39, 78.49, 'v'), 'Bengaluru': (12.97, 77.59, 'o'), 'Chennai': (13.08, 80.27, 's')}
g = pd.read_csv(f'{BASE}/data/viirs_type0_grid0p1_season.csv')
tot = g.groupby(['glat', 'glon']).n.sum().reset_index()
lat = np.round(np.arange(4.95, 35.75, 0.1), 2); lon = np.round(np.arange(63.45, 98.05, 0.1), 2)
Z = np.full((lat.size, lon.size), np.nan)
ii = np.searchsorted(lat, tot.glat.values - 1e-6); jj = np.searchsorted(lon, tot.glon.values - 1e-6)
ok = (ii < lat.size) & (jj < lon.size)
Z[ii[ok], jj[ok]] = tot.n.values[ok] / 11.0  # mean detections per year per 0.1 deg cell
mon = pd.read_csv(f'{BASE}/data/viirs_type0_monthly_counts.csv')
st = pd.read_csv(f'{BASE}/data/viirs_type0_by_state_season.csv')

fig = plt.figure(figsize=(10, 5.2))
gsp = GridSpec(1, 2, width_ratios=[1.25, 1], wspace=0.18, left=0.04, right=0.98, top=0.93, bottom=0.11)
ax = fig.add_subplot(gsp[0], projection=ccrs.PlateCarree())
ax.set_extent([66, 98, 6, 36.5])
ax.add_feature(cfeature.OCEAN, facecolor='#eef3f7', zorder=0)
ax.add_feature(cfeature.COASTLINE, lw=0.5)
ax.add_feature(cfeature.BORDERS, lw=0.5, edgecolor='0.3')
shp = shpreader.Reader(shpreader.natural_earth('10m', 'cultural', 'admin_1_states_provinces_lakes'))
ind = [r.geometry for r in shp.records() if r.attributes['admin'] == 'India']
ax.add_geometries(ind, ccrs.PlateCarree(), facecolor='none', edgecolor='0.6', lw=0.25)
pc = ax.pcolormesh(lon, lat, Z, norm=LogNorm(0.3, 300), cmap='YlOrRd', transform=ccrs.PlateCarree(), shading='nearest')
for c, (la, lo, mk) in CITIES.items():
    ax.plot(lo, la, mk, ms=8, mfc='k' if c in ('Delhi', 'Kolkata') else 'w', mec='k', transform=ccrs.PlateCarree())
    dx, dy = {'Delhi': (0.8, -0.9), 'Kolkata': (-5.3, -1.6), 'Mumbai': (-5.6, -0.3), 'Hyderabad': (0.7, 0.2),
              'Bengaluru': (-6.2, -0.6), 'Chennai': (0.7, -0.4)}[c]
    ax.text(lo + dx, la + dy, c, fontsize=8.5, weight='bold' if c in ('Delhi', 'Kolkata') else 'normal', transform=ccrs.PlateCarree(), bbox=dict(fc='w', ec='none', alpha=0.75, pad=0.8))
ax.text(73.6, 31.9, 'Punjab', fontsize=7.5, style='italic', transform=ccrs.PlateCarree())
ax.text(72.2, 29.4, 'Haryana', fontsize=7.5, style='italic', transform=ccrs.PlateCarree())
ax.text(80.3, 27.9, 'Indo-Gangetic Plain', fontsize=8, style='italic', rotation=-20, color='navy', transform=ccrs.PlateCarree())
gl = ax.gridlines(draw_labels=True, lw=0.2, color='0.5', alpha=0.5); gl.top_labels = gl.right_labels = False
cb = plt.colorbar(pc, ax=ax, orientation='horizontal', fraction=0.045, pad=0.07)
cb.set_label('VIIRS fire detections per year per 0.1° cell (2013–2023 mean)')
ax.set_title('(a) VIIRS S-NPP 375 m active fires (vegetation fires only)', loc='left', fontsize=9.5)

ax2 = fig.add_subplot(gsp[1])
# monthly climatology: India total vs Punjab+Haryana (from state table proportions per season is coarse, so use
# monthly counts for the full domain and seasonal state shares for annotation)
mm = mon.groupby('month').n.agg(['mean', 'min', 'max'])
ax2.bar(mm.index, mm['mean'] / 1e3, color='#d95f02', alpha=0.85, label='Mean 2013–2023')
ax2.errorbar(mm.index, mm['mean'] / 1e3, yerr=[(mm['mean'] - mm['min']) / 1e3, (mm['max'] - mm['mean']) / 1e3], fmt='none', ecolor='k', lw=0.8, capsize=2, label='Min–max of individual years')
ax2.set_xticks(range(1, 13)); ax2.set_xticklabels(['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'], rotation=90)
ax2.set_ylabel('Detections per month (×10$^3$, whole domain)')
for x0, x1, lab, col in [(0.5, 2.5, 'DJF', '#c6dbef'), (2.5, 5.5, 'MAM', '#fdd0a2'), (5.5, 9.5, 'JJAS', '#c7e9c0'), (9.5, 11.5, 'ON', '#fcbba1'), (11.5, 12.5, '', '#c6dbef')]:
    ax2.axvspan(x0, x1, color=col, alpha=0.35, zorder=0)
    if lab: ax2.text((x0 + x1) / 2, ax2.get_ylim()[1] * 0.97, lab, ha='center', va='top', fontsize=8.5)
ind_st = st[st.admin == 'India'].set_index('name')
ph_on = (ind_st.loc[['Punjab', 'Haryana'], 'ON'].sum() / ind_st['ON'].sum()) * 100
ax2.annotate(f'ON: Punjab + Haryana\n= {ph_on:.0f}% of Indian detections', xy=(10.5, mm.loc[[10, 11], 'mean'].max() / 1e3), xytext=(6.0, ax2.get_ylim()[1] * 0.62),
             fontsize=8, arrowprops=dict(arrowstyle='->', lw=0.8))
ax2.legend(frameon=False, fontsize=7.5, loc='upper right', bbox_to_anchor=(1.0, 0.88))
ax2.set_title('(b) Seasonal cycle of fire detections', loc='left', fontsize=9.5)
ax2.spines[['top', 'right']].set_visible(False)
fig.savefig(f'{BASE}/figures/Fig01_study_area_VIIRS.jpg', dpi=300)
print('saved', ph_on)
