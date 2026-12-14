"""Lead-lag composites of the plume-mean concentration around the arrival of the plumes at each city
(Fig. 10 for PM2.5, Figs. S25-S26 for PM10 and CO), with the method of the Amazon paper (Casallas et al., ACP,
in review; script plot_fig5_composites_R2.py and fig5_pooled_check_R2.py of that study).
Plume selection as in the notebook Diagnostics_plumes_India.ipynb (Fig. 8): polluted days = station daily
city mean above the season-specific 80th percentile (2017-2023); a plume is kept if it covers the city grid
cell on a polluted day, has more than 5 cells on that day, and lasts more than 6 time steps (18 h).
Arrival = first 3-hourly step at which the plume covers the city grid cell.
Changes with respect to the first version:
  * each plume series (spatial mean over the plume object) is smoothed with a centred 24-h running mean;
  * shading = bootstrap 95% interval of the composite mean (5000 resamples of the plumes);
  * the composite is drawn only at lags covered by at least two plumes; n of each composite in the legend;
  * pooled test of the timing of the maximum (observed number of plumes with the maximum before the arrival
    vs. the number expected if the maximum fell at a random time step).
    python 19_leadlag_composites.py pm2p5|pm10|co"""
import numpy as np, pandas as pd, xarray as xr, sys
from scipy import ndimage, stats
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM'
OUT = f'{BASE}/Revision_ESEV'
VAR = sys.argv[1] if len(sys.argv) > 1 else 'pm2p5'
CITIES = {'Delhi': (28.61, 77.21), 'Kolkata': (22.57, 88.36), 'Mumbai': (19.08, 72.88), 'Hyderabad': (17.39, 78.49),
          'Bengaluru': (12.97, 77.59), 'Chennai': (13.08, 80.27)}
STCOL = {'pm2p5': ('PM2.5', 'PM2.5 (µg/m³)'), 'pm10': ('PM10', 'PM10 (µg/m³)'), 'co': ('CO', 'CO (mg/m³)')}[VAR]
SEAS = {'DJF': (12, 1, 2), 'MAM': (3, 4, 5), 'JJAS': (6, 7, 8, 9), 'ON': (10, 11)}
L = 120                                  # +-15 days of 3-hourly steps
rng = np.random.default_rng(1)

# ---- station city daily means (same criteria as Sect. 2.2 / script 14)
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

# ---- plume objects
lab = xr.open_dataset(f'{BASE}/Indian_fires/labels_2013-01-01-2023-12-31_{VAR}_97_10_India.nc')
times = pd.to_datetime(lab.valid_time.values); lats, lons = lab.latitude.values, lab.longitude.values
O = lab.Objects.values
C = lab[VAR].values / (1000. if VAR == 'co' else 1.)   # ug m-3 (PM) or mg m-3 (CO, as in script 14)
slices = ndimage.find_objects(O)
day = times.normalize()

def plume_series(oid):
    sl = slices[oid - 1]; sub = O[sl] == oid
    vals = np.where(sub, C[sl], np.nan)
    with np.errstate(all='ignore'):
        s = np.nanmean(vals.reshape(vals.shape[0], -1), axis=1)
    t = np.arange(sl[0].start, sl[0].stop)
    ok = sub.any(axis=(1, 2))
    return t[ok], s[ok]

series, rows = {}, []
for city, (cla, clo) in CITIES.items():
    st = station_city(city)
    if st.empty: continue
    il = int(np.abs(lats - cla).argmin()); jl = int(np.abs(lons - clo).argmin())
    for sea, months in SEAS.items():
        s = st[st.index.month.isin(months)]
        pdays = s[s > s.quantile(0.8)].index
        ids = set()
        for d in pdays:
            k = np.where(day == d)[0]
            if k.size == 0: continue
            for oid in np.unique(O[k, il, jl]):
                if oid <= 0: continue
                if (O[k] == oid).sum() <= 5: continue
                if (O[slices[oid - 1]] == oid).any(axis=(1, 2)).sum() <= 6: continue
                ids.add(int(oid))
        for oid in sorted(ids):
            t, v = plume_series(oid)
            t0 = np.where(O[:, il, jl] == oid)[0][0]
            v = pd.Series(v).rolling(8, center=True, min_periods=4).mean().values   # 24-h running mean
            lag = t - t0
            grid = np.full(2 * L + 1, np.nan); ok = np.abs(lag) <= L; grid[lag[ok] + L] = v[ok]
            series.setdefault((city, sea), []).append(grid)
            i0 = int(np.where(t == t0)[0][0]); before = v[:i0]
            rows.append(dict(var=VAR, city=city, season=sea, object=oid, arrival=times[t0],
                             days_before=-lag[0] / 8, days_after=lag[-1] / 8, at_arrival=v[i0],
                             max_before=np.nanmax(before) if np.isfinite(before).any() else np.nan,
                             lag_of_max=lag[int(np.nanargmax(v))] / 8 if np.isfinite(v).any() else np.nan))
    print(city, {k[1]: len(v) for k, v in series.items() if k[0] == city})

pooled = pd.DataFrame(rows); pooled.to_csv(f'{OUT}/data/leadlag_plumes_{VAR}.csv', index=False, float_format='%.3f')

# ---- figure (same layout as the first version: one panel per season)
colors = {'Delhi': 'darkcyan', 'Kolkata': 'purple', 'Mumbai': 'lightcoral', 'Hyderabad': 'blue', 'Bengaluru': 'orange', 'Chennai': 'k'}
ylab = {'pm2p5': r'Plume-mean PM$_{2.5}$ ($\mu$g m$^{-3}$)', 'pm10': r'Plume-mean PM$_{10}$ ($\mu$g m$^{-3}$)', 'co': r'Plume-mean CO (mg m$^{-3}$)'}[VAR]
x = np.arange(-L, L + 1) / 8
stats_rows = []
fig, axs = plt.subplots(2, 2, figsize=(12, 9))
for ax, (ttl, sea) in zip(axs.ravel(), [('(a) DJF', 'DJF'), ('(b) MAM', 'MAM'), ('(c) JJAS', 'JJAS'), ('(d) ON', 'ON')]):
    for city in CITIES:
        if (city, sea) not in series: continue
        M = np.array(series[(city, sea)]); n = M.shape[0]
        cnt = np.isfinite(M).sum(0)
        with np.errstate(all='ignore'):
            show = cnt >= (2 if n > 1 else 1)
            mean = np.where(show, np.nanmean(M, 0), np.nan)
            ax.plot(x, mean, color=colors[city], lw=1.8, label=f'{city} (n = {n})')
            lo = hi = np.full_like(mean, np.nan)
            if n > 1:
                B = np.array([np.nanmean(M[rng.integers(0, n, n)], 0) for _ in range(5000)])
                lo, hi = np.nanpercentile(B, 2.5, 0), np.nanpercentile(B, 97.5, 0)
                ax.fill_between(x, np.where(show, lo, np.nan), np.where(show, hi, np.nan), color=colors[city], alpha=0.15, lw=0)
        win = lambda a, b: np.nanmean(mean[(x >= a) & (x <= b)])
        stats_rows.append(dict(var=VAR, season=sea, city=city, n=n, at_arrival=mean[L], lo_arrival=lo[L], hi_arrival=hi[L],
                               at_p1d=mean[L + 8], lo_p1d=lo[L + 8], hi_p1d=hi[L + 8], n_p1d=int(cnt[L + 8]),
                               max_before=np.nanmax(np.where(x < 0, mean, np.nan)),
                               lag_max_before=x[np.nanargmax(np.where(x < 0, mean, -np.inf))],
                               max_after=np.nanmax(np.where(x > 0, mean, np.nan)),
                               lag_max_after=x[np.nanargmax(np.where(x > 0, mean, -np.inf))],
                               mean_m3_m1=win(-3, -1), mean_p1_p3=win(1, 3), first_lag=x[show][0], last_lag=x[show][-1]))
    ax.axvline(0, color='k', ls=':')
    ax.set_title(ttl, loc='left', fontsize=13); ax.set_xlabel('Time relative to plume arrival (days)'); ax.set_ylabel(ylab)
    ax.set_xlim(-1.5, 6); ax.grid(alpha=0.3); ax.legend(frameon=False, fontsize=10)
plt.tight_layout()
fname = {'pm2p5': 'Fig10_leadlag_composites_pm2p5.jpg', 'pm10': 'FigS25_leadlag_composites_pm10.jpg', 'co': 'FigS26_leadlag_composites_co.jpg'}[VAR]
plt.savefig(f'{OUT}/figures/{fname}', dpi=300, bbox_inches='tight')
st = pd.DataFrame(stats_rows); st.to_csv(f'{OUT}/data/leadlag_composite_stats_{VAR}.csv', index=False, float_format='%.2f')
pd.set_option('display.width', 250); print(st.round(1).to_string(index=False))

# ---- pooled test of the timing of the maximum (as in fig5_pooled_check_R2.py)
d = pooled.dropna(subset=['lag_of_max']); h = pooled.dropna(subset=['max_before', 'at_arrival'])
f = d.days_before / (d.days_before + d.days_after)
n_obs = int((d.lag_of_max < 0).sum())
sims = (np.random.default_rng(1).random((10**5, len(f))) < f.values).sum(1)
ratio = h.at_arrival / h.max_before
print(f'\nPOOLED {VAR}: plumes {len(d)}; maximum before the arrival in {n_obs} ({100*n_obs/len(d):.0f}%); '
      f'expected {f.sum():.1f} (mean fraction of duration before arrival {f.mean():.2f}); Monte Carlo p = {(sims >= n_obs).mean():.2g}')
print(f'arrival / earlier maximum: median {ratio.median():.2f} (IQR {ratio.quantile(.25):.2f}-{ratio.quantile(.75):.2f}); '
      f'median lag of the maximum {d.lag_of_max.median():.1f} days')
for (c, s), g in d.groupby(['city', 'season']):
    ff = g.days_before / (g.days_before + g.days_after)
    print(f'  {c:9s} {s:4s} n={len(g):3d} max before arrival {int((g.lag_of_max < 0).sum()):3d} expected {ff.sum():5.1f} median lag {g.lag_of_max.median():5.1f} d')
