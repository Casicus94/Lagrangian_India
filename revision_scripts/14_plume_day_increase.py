"""Increase of pollution at the cities on plume days (method of the Amazon paper, Casallas et al., in review).
A day is a plume day for a city if a tracked plume (same selection as script 03: >5 cells on the arrival
day, lifetime > 6 steps) covers the city grid cell in at least one 3-hourly step of that day. A fire-plume
day uses only plumes with >= NFIRE VIIRS detections under their footprint between genesis and arrival.
For each plume day: increase = daily mean - mean of the plume-free days of the same month and year
(months with >= 5 plume-free days with data). Relative increase = sum(increase)/sum(reference).
95% intervals: bootstrap over months (5000). Done for station data (2017-2023) and CAMS (2013-2023).
    python 14_plume_day_increase.py pm2p5|pm10|co [NFIRE]"""
import xarray as xr, numpy as np, pandas as pd, os, sys
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM'
OUT = f'{BASE}/Revision_ESEV/data'
VAR = sys.argv[1] if len(sys.argv) > 1 else 'pm2p5'
NFIRE = int(sys.argv[2]) if len(sys.argv) > 2 else 10
CITIES = {'Delhi': (28.61, 77.21), 'Kolkata': (22.57, 88.36), 'Mumbai': (19.08, 72.88),
          'Hyderabad': (17.39, 78.49), 'Bengaluru': (12.97, 77.59), 'Chennai': (13.08, 80.27)}
season = lambda m: 'DJF' if m in (12, 1, 2) else 'MAM' if m in (3, 4, 5) else 'JJAS' if m in (6, 7, 8, 9) else 'ON'
STCOL = {'pm2p5': ('PM2.5', 'PM2.5 (µg/m³)'), 'pm10': ('PM10', 'PM10 (µg/m³)'), 'co': ('CO', 'CO (mg/m³)')}[VAR]
rng = np.random.default_rng(1)

lab = xr.open_dataset(f'{BASE}/Indian_fires/labels_2013-01-01-2023-12-31_{VAR}_97_10_India.nc')
times = pd.to_datetime(lab.valid_time.values); lats, lons = lab.latitude.values, lab.longitude.values
arr = pd.read_csv(f'{OUT}/plume_arrivals_{VAR}.csv')
cams_file = {'pm2p5': 'particulate_matter_2.5um_India.nc', 'co': 'carbon_monoxide_India.nc', 'pm10': 'particulate_matter_10um_India.nc'}[VAR]
camsd = xr.open_dataset(f'{BASE}/Indian_fires/Data_pollutants/{cams_file}').rename({'valid_time': 'time'})[VAR].squeeze(drop=True)
fac = 1e9 if VAR != 'co' else 1e6  # kg m-3 -> ug m-3 (PM) or mg m-3 (CO)
P = f'{BASE}/Pollutants_Data/Consolidated_Data/'
dm = pd.read_csv(P + 'Datamap.csv')

def station_city(city):
    ss = []
    for _, r in dm[dm.City == city].iterrows():
        yrs = [y for y in range(2017, 2024) if r[f'{y}-{STCOL[0]}'] == 1]
        if not yrs: continue
        df = pd.read_csv(f'{P}{city}/{city}.{r.Station}.csv', parse_dates=['Timestamp']).set_index('Timestamp')
        s = pd.to_numeric(df[STCOL[1]], errors='coerce'); s = s[(s > 0) & s.index.year.isin(yrs)]
        c = s.resample('D').count(); d = s.resample('D').mean()[c >= 2]
        ss.append(d.rename(r.Station))
    return pd.concat(ss, axis=1).mean(axis=1).dropna() if ss else pd.Series(dtype=float)

def increases(series, pdays):
    df = pd.DataFrame({'v': series}); df['plume'] = df.index.isin(pdays)
    df['ym'] = df.index.to_period('M')
    ref = df[~df.plume].groupby('ym').v.agg(['mean', 'count'])
    ref = ref[ref['count'] >= 5]['mean']
    p = df[df.plume & df.ym.isin(ref.index)].copy()
    p['ref'] = p.ym.map(ref); p['inc'] = p.v - p.ref; p['season'] = p.index.month.map(season)
    return p

def summarize(p):
    if len(p) == 0: return dict(n=0)
    g = p.groupby('ym')[['inc', 'ref']].sum(); cnt = p.groupby('ym').size()
    months = g.index.values; I, R, N = g.inc.values, g.ref.values, cnt.values
    out = dict(n=len(p), n_months=len(months), inc=I.sum() / N.sum(), rel=100 * I.sum() / R.sum())
    if len(months) > 1:
        idx = rng.integers(0, len(months), (5000, len(months)))
        bi = I[idx].sum(1) / N[idx].sum(1); br = 100 * I[idx].sum(1) / R[idx].sum(1)
        out.update(inc_lo=np.percentile(bi, 2.5), inc_hi=np.percentile(bi, 97.5), rel_lo=np.percentile(br, 2.5), rel_hi=np.percentile(br, 97.5))
    return out

rows = []
for city, (cla, clo) in CITIES.items():
    il = int(np.abs(lats - cla).argmin()); jl = int(np.abs(lons - clo).argmin())
    col = lab.Objects.isel(latitude=il, longitude=jl).values
    a = arr[arr.city == city]
    sets = {'all': set(a.obj), 'fire': set(a.obj[a.fires_under_plume >= NFIRE])}
    cam = (camsd.isel(latitude=int(np.abs(camsd.latitude.values - cla).argmin()), longitude=int(np.abs(camsd.longitude.values - clo).argmin()))
           .resample(time='D').mean().to_series() * fac)
    sta = station_city(city)
    for kind, ids in sets.items():
        hit = np.isin(col, list(ids)) if ids else np.zeros(len(col), bool)
        pdays = pd.DatetimeIndex(times[hit].normalize().unique())
        for src, ser in [('station', sta), ('CAMS', cam)]:
            if len(ser) == 0: continue
            p = increases(ser, pdays)
            for se in ['DJF', 'MAM', 'JJAS', 'ON', 'All']:
                q = p if se == 'All' else p[p.season == se]
                n_avail = int(ser.index.isin(pdays).sum()) if se == 'All' else int((ser.index.isin(pdays) & (ser.index.month.map(season) == se)).sum())
                ndays = len(ser) if se == 'All' else int((ser.index.month.map(season) == se).sum())
                rows.append(dict(var=VAR, city=city, plumes=kind, source=src, season=se, plume_days=n_avail,
                                 frac_plume_days=100 * n_avail / max(ndays, 1), **summarize(q)))
    print(city, 'done')
t = pd.DataFrame(rows)
t.to_csv(f'{OUT}/plume_day_increase_{VAR}' + ('' if NFIRE == 10 else f'_nfire{NFIRE}') + '.csv', index=False)
pd.set_option('display.width', 250)
print(t.round(1).to_string())
