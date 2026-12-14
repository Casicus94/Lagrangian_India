"""Table S2 (reviewer 4, comment 4): summary statistics of PM2.5 at every CPCB station used.
    python 08_station_pm25_summary.py ../Pollutants_Data/Consolidated_Data/ data/
Station files hold 8-hourly values (00, 08, 16 h). A daily mean is kept when >= 2 of the 3 values are valid.
Only the station-years used in the study (Datamap.csv flag = 1, i.e. >= 75% valid data; Table S1) enter the statistics."""
import pandas as pd, numpy as np, os, sys
path_sta = sys.argv[1] if len(sys.argv) > 1 else '../Pollutants_Data/Consolidated_Data/'
out = sys.argv[2] if len(sys.argv) > 2 else 'data'
os.makedirs(out, exist_ok=True)
COL = 'PM2.5 (µg/m³)'
dm = pd.read_csv(os.path.join(path_sta, 'Datamap.csv'))
season = lambda m: 'DJF' if m in (12, 1, 2) else 'MAM' if m in (3, 4, 5) else 'JJAS' if m in (6, 7, 8, 9) else 'ON'
rows = []
for _, r in dm.iterrows():
    years = [y for y in range(2017, 2024) if r[f'{y}-PM2.5'] == 1]
    if not years: continue
    df = pd.read_csv(os.path.join(path_sta, r.City, f'{r.City}.{r.Station}.csv'), parse_dates=['Timestamp']).set_index('Timestamp').sort_index()
    s = pd.to_numeric(df[COL], errors='coerce')
    s = s[(s > 0) & (s < 1500) & s.index.year.isin(years)]
    cnt = s.resample('D').count(); d = s.resample('D').mean()[cnt >= 2].dropna()
    ndays = sum(366 if y % 4 == 0 else 365 for y in years)
    yrs = f'{years[0]}–{years[-1]}' if years == list(range(years[0], years[-1] + 1)) else ', '.join(str(y) for y in years)
    seas = d.groupby(d.index.month.map(season)).mean()
    rows.append(dict(City=r.City, Station=r.Station, Years=yrs, N_days=len(d), Completeness_pct=100 * len(d) / ndays,
                     Mean=d.mean(), SD=d.std(), Median=d.median(), P5=d.quantile(.05), P95=d.quantile(.95), Max=d.max(),
                     Mean_DJF=seas.get('DJF'), Mean_MAM=seas.get('MAM'), Mean_JJAS=seas.get('JJAS'), Mean_ON=seas.get('ON'),
                     Exceed_NAAQS60_pct=100 * (d > 60).mean(), Exceed_WHO15_pct=100 * (d > 15).mean()))
t = pd.DataFrame(rows)
num = t.select_dtypes('number').columns.drop('N_days')
t[num] = t[num].round(1)
t.to_csv(f'{out}/Table_S2_station_PM25_summary.csv', index=False)
cols = ['City', 'Station', 'Years', 'N_days', 'Mean', 'SD', 'Median', 'P5', 'P95', 'Max', 'Mean_DJF', 'Mean_MAM', 'Mean_JJAS', 'Mean_ON', 'Exceed_NAAQS60_pct']
with open(f'{out}/Table_S2_station_PM25_summary.tex', 'w') as fh:
    fh.write(t[cols].to_latex(index=False, float_format='%.0f', na_rep='--'))
pd.set_option('display.width', 250)
print(t[cols + ['Completeness_pct']].to_string())
# city-level summary (all station-days pooled) for the text
print(t.groupby('City')[['Mean', 'Mean_DJF', 'Mean_JJAS', 'Exceed_NAAQS60_pct']].mean().round(0))
