"""Table S3: statistics of plume arrivals on polluted days (CAMS-defined) and the states with most fires under the plume footprints."""
import pandas as pd, numpy as np
R = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV'
rows = []
for var, lab in [('pm2p5', 'PM$_{2.5}$'), ('co', 'CO')]:
    a = pd.read_csv(f'{R}/data/plume_arrivals_{var}.csv'); a = a[a.polluted]
    f = pd.read_csv(f'{R}/data/plume_fires_by_state_{var}.csv'); f = f[f.polluted]
    for city in ['Delhi', 'Kolkata', 'Mumbai', 'Hyderabad']:
        for sea in ['DJF', 'MAM', 'JJAS', 'ON']:
            s = a[(a.city == city) & (a.season == sea)]
            if len(s) == 0: continue
            g = f[(f.city == city) & (f.season == sea)].groupby('state').fires.sum()
            top = ''
            if g.sum() > 0:
                g = (g / g.sum() * 100).sort_values(ascending=False); g = g[g >= 0.5].head(3)
                top = '; '.join(f"{k.replace(', India','').replace('Ocean/other','ocean/other')} {v:.0f}\\%" for k, v in g.items())
            rows.append([lab, city, sea, len(s), f"{s.dist_km.median():.0f} ({s.dist_km.quantile(.25):.0f}--{s.dist_km.quantile(.75):.0f})",
                         f"{s.fires_under_plume.sum():,.0f}", top])
t = pd.DataFrame(rows, columns=['Pollutant', 'City', 'Season', 'N', 'Origin distance, km: median (IQR)', 'Fires under plumes', 'Main fire regions (share)'])
t.to_csv(f'{R}/data/Table_S3_plume_statistics.csv', index=False)
with open(f'{R}/data/Table_S3_plume_statistics.tex', 'w') as fh:
    fh.write(t.to_latex(index=False, escape=False, column_format='lllrlrp{6.2cm}'))
print(t.to_string())
