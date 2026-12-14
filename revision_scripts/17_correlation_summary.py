"""Table S6: summary of the grid-point fire-pollution correlations of Fig. 7 and Figs. S16-S17 (Reviewer 1).
Same computation as the original notebook: at every grid point, temporal Pearson correlation between the
daily mean plume-masked CAMS concentration and the daily VIIRS hotspot count, for each season; p < 0.05.
Summarized for regions of India (land cells inside India only) and at the city grid cells."""
import xarray as xr, numpy as np, pandas as pd, geopandas as gpd
from shapely.geometry import Point
from scipy import stats
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM'
SEAS = {'DJF': [12, 1, 2], 'MAM': [3, 4, 5], 'JJAS': [6, 7, 8, 9], 'ON': [10, 11]}
REG = {'North-western IGP (Punjab, Haryana, Delhi)': (27.5, 32.5, 73.0, 78.0),
       'Central and eastern IGP': (23.5, 27.5, 78.0, 88.5),
       'North-eastern India': (22.0, 28.5, 89.0, 97.5),
       'Central India': (18.0, 23.5, 74.0, 87.0),
       'Southern India': (8.0, 18.0, 74.0, 81.0)}
CITIES = {'Delhi': (28.61, 77.21), 'Kolkata': (22.57, 88.36), 'Mumbai': (19.08, 72.88),
          'Hyderabad': (17.39, 78.49), 'Bengaluru': (12.97, 77.59), 'Chennai': (13.08, 80.27)}
fire = xr.open_dataset(f'{BASE}/Indian_fires/Hotspots_count_2013-2023_India_VIIRS_type0_regridded.nc').Hotspots.sortby('latitude').load()
shp = gpd.read_file('~/.local/share/cartopy/shapefiles/natural_earth/cultural/ne_10m_admin_0_countries.shp')
india = shp[shp.ADMIN == 'India'].geometry.unary_union
LO, LA = np.meshgrid(fire.longitude.values, fire.latitude.values)
inmask = np.array([india.contains(Point(x, y)) for x, y in zip(LO.ravel(), LA.ravel())]).reshape(LO.shape)
rows, crow = [], []
for var in ['pm2p5', 'pm10', 'co']:
    ds = xr.open_dataset(f'{BASE}/Indian_fires/labels_2013-01-01-2023-12-31_{var}_97_10_India.nc').rename({'valid_time': 'time'})
    pl = ds[var].where(ds.Objects > 0).resample(time='D').mean().sortby('latitude').load()
    f = fire.reindex(time=pl.time)
    for se, mm in SEAS.items():
        sel = pl.time.dt.month.isin(mm)
        X, Y = pl.sel(time=sel).values, f.sel(time=sel).values
        r = np.full(X.shape[1:], np.nan); p = np.full_like(r, np.nan)
        for i in range(X.shape[1]):
            for j in range(X.shape[2]):
                ok = np.isfinite(X[:, i, j]) & np.isfinite(Y[:, i, j])
                if ok.sum() > 20 and np.std(Y[ok, i, j]) > 0 and np.std(X[ok, i, j]) > 0:
                    r[i, j], p[i, j] = stats.pearsonr(X[ok, i, j], Y[ok, i, j])
        for name, (a, b, c, d) in REG.items():
            m = inmask & (LA >= a) & (LA <= b) & (LO >= c) & (LO <= d) & np.isfinite(r)
            sig = m & (p < 0.05) & (r > 0)
            rows.append(dict(var=var, season=se, region=name, cells=int(m.sum()), mean_r=np.nanmean(r[m]),
                             p90_r=np.nanpercentile(r[m], 90) if m.any() else np.nan,
                             frac_sig_pos=100 * sig.sum() / max(m.sum(), 1)))
        for city, (cla, clo) in CITIES.items():
            i = int(np.abs(pl.latitude.values - cla).argmin()); j = int(np.abs(pl.longitude.values - clo).argmin())
            crow.append(dict(var=var, season=se, city=city, r=r[i, j], p=p[i, j]))
    print(var, 'done')
out = pd.DataFrame(rows); out.to_csv(f'{BASE}/Revision_ESEV/data/Table_S6_correlation_summary.csv', index=False)
pd.DataFrame(crow).to_csv(f'{BASE}/Revision_ESEV/data/Table_S6_correlation_cities.csv', index=False)
pd.set_option('display.width', 220)
print(out.round(2).pivot_table(index=['var', 'region'], columns='season', values=['mean_r', 'frac_sig_pos']).round(2).to_string())
print(pd.DataFrame(crow).round(2).pivot_table(index=['var', 'city'], columns='season', values='r').round(2).to_string())
