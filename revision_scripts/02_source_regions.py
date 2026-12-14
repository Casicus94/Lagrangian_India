"""Source-region diagnostic (reviewer 4, comment 6).
One-point lagged anomaly correlation between daily fire counts in every grid cell (day t-1)
and daily CAMS surface concentration at the city grid cell (day t), computed per season.
Both series are de-seasonalised with a smoothed day-of-year climatology so that the common
seasonal ramp (e.g. Oct->Nov) does not produce spurious correlation. Significance uses a
two-sided t-test with an effective sample size corrected for lag-1 autocorrelation (Bretherton et al. 1999)."""
import xarray as xr, numpy as np, pandas as pd
from scipy import stats
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM'
OUT = f'{BASE}/Revision_ESEV/data'
CITIES = {'Delhi': (28.61, 77.21), 'Kolkata': (22.57, 88.36), 'Mumbai': (19.08, 72.88),
          'Bengaluru': (12.97, 77.59), 'Chennai': (13.08, 80.27), 'Hyderabad': (17.39, 78.49)}
SEAS = {'DJF': [12, 1, 2], 'MAM': [3, 4, 5], 'JJAS': [6, 7, 8, 9], 'ON': [10, 11]}
fire = xr.open_dataset(f'{BASE}/Indian_fires/Hotspots_count_2013-2023_India_VIIRS_type0_regridded.nc').Hotspots.load()
fire = fire.sortby('latitude')

def anomalies(da):
    clim = da.groupby('time.dayofyear').mean('time')
    clim = clim.pad(dayofyear=15, mode='wrap').rolling(dayofyear=31, center=True).mean().isel(dayofyear=slice(15, -15))
    return da.groupby('time.dayofyear') - clim

fire_a = anomalies(fire).drop_vars('dayofyear', errors='ignore')
out = {}
for var, fn in [('pm2p5', 'particulate_matter_2.5um_India.nc'), ('co', 'carbon_monoxide_India.nc')]:
    ds = xr.open_dataset(f'{BASE}/Indian_fires/Data_pollutants/{fn}').rename({'valid_time': 'time'})[var].squeeze(drop=True)
    for city, (la, lo) in CITIES.items():
        s = ds.sel(latitude=la, longitude=lo, method='nearest').drop_vars(['latitude', 'longitude']).resample(time='D').mean().load()
        s = s * (1e9 if var == 'pm2p5' else 1e6)  # kg m-3 -> ug m-3 ; kg kg-1 -> mg kg-1 (ppm-ish)
        sa = anomalies(s).drop_vars('dayofyear', errors='ignore')
        fl = fire_a.shift(time=1)  # fires on day t-1
        for sea, months in SEAS.items():
            sel = sa.time.dt.month.isin(months)
            y = sa.where(sel, drop=True)
            x = fl.sel(time=y.time.values)
            xm = x - x.mean('time'); ym = y - y.mean()
            r = (xm * ym).sum('time') / np.sqrt((xm ** 2).sum('time') * (ym ** 2).sum())
            # effective sample size
            def ac1(a):
                a = a - a.mean('time')
                return (a * a.shift(time=1)).sum('time') / (a ** 2).sum('time')
            n = y.sizes['time']
            neff = n * (1 - ac1(x) * float(ac1(y))) / (1 + ac1(x) * float(ac1(y)))
            neff = neff.clip(min=10)
            t = r * np.sqrt((neff - 2) / (1 - r ** 2))
            p = 2 * stats.t.sf(np.abs(t), neff - 2)
            out[f'{var}_{city}_{sea}_r'] = r.astype('float32')
            out[f'{var}_{city}_{sea}_p'] = xr.DataArray(p.astype('float32'), coords=r.coords)
            out[f'{var}_{city}_{sea}_firemean'] = fire.sel(time=fire.time.dt.month.isin(months)).mean('time').astype('float32')
        print(var, city, 'done')
xr.Dataset(out).to_netcdf(f'{OUT}/source_region_correlations.nc')

# summarise: fire-weighted share of significant positive correlation by state
import geopandas as gpd, os
states = gpd.read_file(os.path.expanduser('~/.local/share/cartopy/shapefiles/natural_earth/cultural/ne_10m_admin_1_states_provinces_lakes.shp'))[['name', 'admin', 'geometry']]
dsr = xr.open_dataset(f'{OUT}/source_region_correlations.nc')
lat, lon = np.meshgrid(dsr.latitude, dsr.longitude, indexing='ij')
pts = gpd.GeoDataFrame({'la': lat.ravel(), 'lo': lon.ravel()}, geometry=gpd.points_from_xy(lon.ravel(), lat.ravel()), crs='EPSG:4326')
j = gpd.sjoin(pts, states, how='left', predicate='within')
j = j[~j.index.duplicated()]
lab = (j['name'].fillna('-') + ' (' + j['admin'].fillna('-') + ')').values.reshape(lat.shape)
rows = []
for var in ['pm2p5', 'co']:
    for city in CITIES:
        for sea in SEAS:
            r = dsr[f'{var}_{city}_{sea}_r'].values; p = dsr[f'{var}_{city}_{sea}_p'].values
            fm = dsr[f'{var}_{city}_{sea}_firemean'].values
            sig = (p < 0.05) & (r > 0)
            w = np.where(sig, fm, 0.0)
            tot = w.sum()
            if tot <= 0:
                rows.append(dict(var=var, city=city, season=sea, n_sig_cells=int(sig.sum()), top=''))
                continue
            sh = pd.Series(w.ravel(), index=lab.ravel()).groupby(level=0).sum() / tot * 100
            sh = sh[sh > 0].sort_values(ascending=False)
            rmax = np.nanmax(np.where(sig, r, np.nan))
            rows.append(dict(var=var, city=city, season=sea, n_sig_cells=int(sig.sum()), r_max=round(float(rmax), 2),
                             top='; '.join(f'{k}: {v:.0f}%' for k, v in sh.head(5).items())))
summ = pd.DataFrame(rows)
summ.to_csv(f'{OUT}/source_region_summary.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 160)
print(summ)
