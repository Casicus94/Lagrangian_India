"""Plume-based source regions (reviewer 4, comment 6).
For every tracked CAMS plume object (labels file) that reaches the grid cell of a city we
store: arrival time, origin (centroid of the object at its first time step), distance/bearing
to the city, and the VIIRS fire detections located under the plume footprint between its
genesis and its arrival (daily union of the 3-hourly object masks). Fires are attributed to
states/countries using Natural Earth admin-1 polygons. Arrivals are flagged as 'polluted' when the
CAMS daily mean at the city exceeds the season-specific 80th percentile (mirrors the station criterion).
Selection mirrors objects_per_city() of the original notebook: object area on the arrival day > 5 cells
and lifetime > 6 three-hourly steps."""
import xarray as xr, numpy as np, pandas as pd, geopandas as gpd, os, pyproj, sys
from scipy import ndimage
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM'
OUT = f'{BASE}/Revision_ESEV/data'
VAR = sys.argv[1] if len(sys.argv) > 1 else 'pm2p5'
CITIES = {'Delhi': (28.61, 77.21), 'Kolkata': (22.57, 88.36), 'Mumbai': (19.08, 72.88),
          'Hyderabad': (17.39, 78.49), 'Bengaluru': (12.97, 77.59), 'Chennai': (13.08, 80.27)}
def season(m):
    return 'DJF' if m in (12, 1, 2) else 'MAM' if m in (3, 4, 5) else 'JJAS' if m in (6, 7, 8, 9) else 'ON'

lab = xr.open_dataset(f'{BASE}/Indian_fires/labels_2013-01-01-2023-12-31_{VAR}_97_10_India.nc')
times = pd.to_datetime(lab.valid_time.values)
lats, lons = lab.latitude.values, lab.longitude.values
O = lab.Objects.values  # (t, lat, lon)
conc = lab[VAR].values
print('loaded', O.shape)
slices = ndimage.find_objects(O)
fire = xr.open_dataset(f'{BASE}/Indian_fires/Hotspots_count_2013-2023_India_VIIRS_type0_regridded.nc').Hotspots
fire = fire.sel(latitude=lats, method='nearest').load()  # same orientation as labels
fdays = pd.to_datetime(fire.time.values)
F = fire.values
# state label per grid cell
states = gpd.read_file(os.path.expanduser('~/.local/share/cartopy/shapefiles/natural_earth/cultural/ne_10m_admin_1_states_provinces_lakes.shp'))[['name', 'admin', 'geometry']]
LA, LO = np.meshgrid(lats, lons, indexing='ij')
pts = gpd.GeoDataFrame(geometry=gpd.points_from_xy(LO.ravel(), LA.ravel()), crs='EPSG:4326')
j = gpd.sjoin(pts, states, how='left', predicate='within'); j = j[~j.index.duplicated()]
cellstate = np.where(j['admin'].isna(), 'Ocean/other', j['name'].fillna('') + ', ' + j['admin'].fillna('')).reshape(LA.shape)
geod = pyproj.Geod(ellps='WGS84')
# CAMS daily city series for polluted flag
cams_file = {'pm2p5': 'particulate_matter_2.5um_India.nc', 'co': 'carbon_monoxide_India.nc', 'pm10': 'particulate_matter_10um_India.nc'}[VAR]
camsd = xr.open_dataset(f'{BASE}/Indian_fires/Data_pollutants/{cams_file}').rename({'valid_time': 'time'})[VAR].squeeze(drop=True)
rows, foot = [], []
fpgrid = {}  # (city, season) -> fires under plume footprints (polluted arrivals)
for city, (cla, clo) in CITIES.items():
    il = int(np.abs(lats - cla).argmin()); jl = int(np.abs(lons - clo).argmin())
    s = camsd.isel(latitude=il, longitude=jl).resample(time='D').mean().to_series()
    sea = s.index.month.map(season)
    thr = s.groupby(sea).quantile(0.8)
    polluted = s > sea.map(thr).values
    ids = np.unique(O[:, il, jl]); ids = ids[ids > 0]
    for oid in ids:
        sl = slices[oid - 1]
        if sl is None: continue
        sub = (O[sl] == oid)
        t0 = sl[0].start
        alive = sub.any(axis=(1, 2))
        if alive.sum() <= 6: continue
        cityhit = (O[sl[0], il, jl] == oid)
        tA = t0 + int(np.argmax(cityhit))
        dA = times[tA].normalize()
        # area on arrival day (mimics daily window in original code)
        dmask = (times[sl[0]].normalize() == dA)
        if sub[dmask].sum() <= 5: continue
        # origin = centroid at first time step
        first = sub[int(np.argmax(alive))]
        yy, xx = np.nonzero(first)
        olat = lats[sl[1]][yy].mean(); olon = lons[sl[2]][xx].mean()
        az, _, dist = geod.inv(clo, cla, olon, olat)
        # footprint (daily union) from genesis to arrival
        tt = times[sl[0]]
        before = tt <= times[tA]
        fp_days = pd.Index(tt[before].normalize()).unique()
        nf = 0.0; byst = {}
        fpmask = np.zeros(LA.shape, bool)
        for d in fp_days:
            m = sub[before & (tt.normalize() == d)].any(axis=0)
            full = np.zeros(LA.shape, bool); full[sl[1], sl[2]] = m
            fpmask |= full
            k = fdays.get_indexer([d])[0]
            if k < 0: continue
            fv = np.where(full, F[k], 0.0)
            if bool(polluted.get(dA, False)):
                key = (city, season(times[tA].month))
                fpgrid[key] = fpgrid.get(key, np.zeros(LA.shape)) + fv
            nf += fv.sum()
            for st in np.unique(cellstate[full]):
                byst[st] = byst.get(st, 0.0) + fv[cellstate == st].sum()
        rows.append(dict(var=VAR, city=city, obj=int(oid), arrival=times[tA], season=season(times[tA].month),
                         year=times[tA].year, polluted=bool(polluted.get(dA, False)), olat=olat, olon=olon,
                         dist_km=dist / 1000, bearing=az % 360, fires_under_plume=nf,
                         lifetime_h=3 * int(alive.sum()), travel_h=3 * int((times[tA] - times[t0]) / pd.Timedelta('3h')),
                         conc_arrival=float(np.nanmean(np.where(sub[tA - t0], conc[tA][sl[1], sl[2]], np.nan))) * (1e9 if VAR != 'co' else 1e6)))
        for st, v in byst.items():
            foot.append(dict(var=VAR, city=city, obj=int(oid), season=season(times[tA].month),
                             polluted=bool(polluted.get(dA, False)), state=st, fires=v))
    print(city, len([r for r in rows if r['city'] == city]))
pd.DataFrame(rows).to_csv(f'{OUT}/plume_arrivals_{VAR}.csv', index=False)
pd.DataFrame(foot).to_csv(f'{OUT}/plume_fires_by_state_{VAR}.csv', index=False)

ds = xr.Dataset({f'{c}_{se}': (('latitude', 'longitude'), g) for (c, se), g in fpgrid.items()}, coords={'latitude': lats, 'longitude': lons})
ds.to_netcdf(f'{OUT}/plume_footprint_fires_{VAR}.nc')
