"""Figs. S1-S3: evaluation of CAMS against the station city means for 2023 (daily values).
Port of Indian_fires/Scripts/Validate_CAMS_and_baseline.ipynb (cells 1-7) with two corrections:
  - misses (for HIT) are the days with the observation above the threshold and CAMS below it
    (the notebook counted the days with both below the threshold);
  - RMSE and MB of CO are labelled in mg m-3 (the notebook used ug m-3 for all pollutants).
Usage: python 22_fig_cams_validation_2023.py [--original]   (--original reproduces the notebook metrics)"""
import sys, os, glob
import numpy as np, pandas as pd, xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import NullFormatter
from scipy import stats

ORIGINAL = '--original' in sys.argv
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM'
path_sta = f'{BASE}/Pollutants_Data/Consolidated_Data/'
path_cams = f'{BASE}/Indian_fires/Data_pollutants/'
OUT = f'{BASE}/Revision_ESEV/figures/'
cities = ['Bengaluru', 'Chennai', 'Delhi', 'Hyderabad', 'Kolkata', 'Mumbai']
city_coords = pd.read_csv(f'{path_sta}Datamap.csv').groupby('City')[['lat', 'lon']].mean()

# ---- station city means (cell 2 and 4 of the notebook)
sta_daily = {}
for city in cities:
    files = sorted(glob.glob(os.path.join(path_sta, city, f'{city}.*.csv')))
    dfs = [pd.read_csv(f, parse_dates=['Timestamp']).set_index('Timestamp') for f in files]
    comb = pd.concat(dfs, axis=1, keys=[os.path.basename(f).split('.')[1] for f in files])
    dc = pd.DataFrame(index=comb.index.unique().sort_values())
    for pol, short in [('PM2.5 (µg/m³)', 'pm2p5'), ('PM10 (µg/m³)', 'pm10'), ('CO (mg/m³)', 'co')]:
        dc[short] = comb.xs(key=pol, axis=1, level=1).mean(axis=1)
    d = dc.sort_index().resample('D').mean()
    sta_daily[city] = d.fillna(d.mean())

# ---- CAMS at the grid cell nearest to the mean station location (cell 3 and 4)
files = {'co': 'carbon_monoxide_India.nc', 'pm2p5': 'particulate_matter_2.5um_India.nc', 'pm10': 'particulate_matter_10um_India.nc'}
cams = {c: {} for c in cities}
for var, f in files.items():
    ds = xr.open_dataset(path_cams + f)[var].squeeze(drop=True)
    for city in cities:
        s = ds.sel(latitude=city_coords.loc[city, 'lat'], longitude=city_coords.loc[city, 'lon'], method='nearest').to_series()
        s.index = pd.to_datetime(s.index)
        cams[city][var] = s.resample('D').mean()

def errors(M, O, umbral):
    """NMB, RMSE, Spearman rho, FAC2, IOA, MB, HIT, FAR, POC (cell 5 of the notebook)."""
    M_nan = np.nan_to_num(M, nan=np.nanmean(M)); O_nan = np.nan_to_num(O, nan=np.nanmean(O))
    nmb = np.nansum(M - O) / np.nansum(O) * 100
    rmse = np.sqrt(np.mean((O_nan - M_nan) ** 2))
    fac2 = np.nansum((0.5 <= M / O) & (M / O <= 2)) / len(M) * 100
    ioa = 1 - np.nansum((M - O) ** 2) / np.nansum((np.abs(M - np.nanmean(O)) + np.abs(O - np.nanmean(O))) ** 2)
    mb = np.nanmean(M - O)
    rho = stats.spearmanr(M_nan, O_nan)[0]
    na = np.sum((O < umbral) & (M > umbral))          # false alarms
    nb = np.sum((O > umbral) & (M > umbral))          # hits
    nc = np.sum((O < umbral) & (M < umbral))          # correct negatives
    nd = np.sum((O < umbral) & (M < umbral)) if ORIGINAL else np.sum((O > umbral) & (M < umbral))   # misses
    hit = nb / (nb + nd) * 100 if nb + nd > 0 else 0
    far = na / (na + nb) * 100 if na + nb > 0 else 0
    poc = (nb + nc) / (na + nb + nc + nd) * 100 if na + nb + nc + nd > 0 else 0
    return [round(x, 2) for x in (nmb, rmse, rho, fac2, ioa, mb, hit, far, poc)]

thr = {'co': 1.5, 'pm2p5': 30, 'pm10': 60}
const = {'co': 1e6, 'pm2p5': 1e9, 'pm10': 1e9}
err = {}
for var in ['co', 'pm2p5', 'pm10']:
    rows = []
    for city in cities:
        M = (cams[city][var].loc['2023-01-01':'2023-12-31'] * const[var])
        O = sta_daily[city][var].loc['2023-01-01':'2023-12-31']
        M, O = M.align(O, join='inner')
        rows.append(errors(M.values, O.values, thr[var]))
    err[var] = np.array(rows)

errores = ['NMB', 'RMSE', 'Rho', 'FAC2', 'IOA', 'MB', 'HIT', 'FAR', 'POC']
bench = {'pm2p5': [30, 15, 0.5, 50, 0.5, 10, 60, 40, 50], 'pm10': [30, 70, 0.5, 30, 0.5, 15, 60, 40, 50],
         'co': [None, None, None, None, None, None, 60, 40, 50]}
for var in ['pm2p5', 'pm10', 'co']:
    conc = 'mg m$^{-3}$' if var == 'co' else 'μg m$^{-3}$'
    units = ['%', conc, '', '%', '', conc, '%', '%', '%']
    print(var); print(pd.DataFrame(err[var], index=cities, columns=errores).to_string())
    if ORIGINAL: continue
    fig = plt.figure(figsize=(18, 10))
    gs = GridSpec(3, 3, left=0.05, right=0.975, hspace=0.2, wspace=0.23, top=0.9, bottom=0.1)
    for k, e in enumerate(errores):
        ax = fig.add_subplot(gs[k])
        ax.bar(cities, err[var][:, k], edgecolor='k', color='lightsteelblue')
        ax.set_ylabel(units[k]); ax.set_title(e, fontweight='bold')
        ax.tick_params(axis='x', rotation=90); ax.grid(linestyle=':', linewidth=0.7, axis='y')
        b = bench[var][k]
        if b is not None:
            ax.axhline(b, color='red', linestyle=':')
            if var != 'co' and k in (0, 5): ax.axhline(-b, color='red', linestyle=':')
        if k < 6: ax.xaxis.set_major_formatter(NullFormatter())
    fig.savefig(f'{OUT}Validation_CAMS_{var}.jpg', bbox_inches='tight', dpi=300); plt.close(fig)
    print('saved', var)
