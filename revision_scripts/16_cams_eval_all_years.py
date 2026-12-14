"""CAMS evaluation against the station city means for 2017-2023 (all years) and for 2023 only,
to answer Reviewer 1 (was the 2023 evaluation representative?). Daily values at the nearest CAMS cell.
Metrics: N, MB, NMB, RMSE, r, IOA (Willmott), FAC2."""
import sys, importlib.util, numpy as np, pandas as pd, xarray as xr
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM'
rows = []
for VAR in ['pm2p5', 'pm10', 'co']:
    sys.argv = ['x', VAR]
    spec = importlib.util.spec_from_file_location('m14', f'{BASE}/Revision_ESEV/scripts/14_plume_day_increase.py')
    src = '\n'.join(l for l in open(spec.origin).read().split('rows = []')[0].splitlines() if 'plume_arrivals' not in l and 'labels_' not in l and 'lab.' not in l)
    ns = {}; exec(src, ns)
    camsd, fac, CITIES = ns['camsd'], ns['fac'], ns['CITIES']
    for city, (cla, clo) in CITIES.items():
        cam = (camsd.isel(latitude=int(np.abs(camsd.latitude.values - cla).argmin()), longitude=int(np.abs(camsd.longitude.values - clo).argmin()))
               .resample(time='D').mean().to_series() * fac)
        sta = ns['station_city'](city)
        df = pd.concat([sta.rename('o'), cam.rename('m')], axis=1).dropna()
        for per, d in [('2017-2023', df), ('2023', df[df.index.year == 2023])]:
            if len(d) < 30: continue
            o, m = d.o.values, d.m.values
            ioa = 1 - ((m - o) ** 2).sum() / ((np.abs(m - o.mean()) + np.abs(o - o.mean())) ** 2).sum()
            rows.append(dict(var=VAR, city=city, period=per, N=len(d), MB=(m - o).mean(), NMB=100 * (m - o).sum() / o.sum(),
                             RMSE=np.sqrt(((m - o) ** 2).mean()), r=np.corrcoef(o, m)[0, 1], IOA=ioa,
                             FAC2=100 * np.mean((m / o >= 0.5) & (m / o <= 2))))
out = pd.DataFrame(rows); out.to_csv(f'{BASE}/Revision_ESEV/data/Table_S5_CAMS_evaluation.csv', index=False)
pd.set_option('display.width', 200); print(out.round(2).to_string())
