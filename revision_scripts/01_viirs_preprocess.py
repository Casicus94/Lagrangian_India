"""Pre-process the VIIRS S-NPP 375 m active-fire archive (FIRMS, SV-C2) for the revision.
Outputs a 0.1 deg gridded count per season/year and a state-level table of detections."""
import pandas as pd, numpy as np, geopandas as gpd, os
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM'
OUT = f'{BASE}/Revision_ESEV/data'
f = f'{BASE}/Indian_fires/fire_archive_SV-C2_550706.csv'
cols = ['latitude', 'longitude', 'acq_date', 'confidence', 'frp', 'type']
chunks = []
for ch in pd.read_csv(f, usecols=cols, chunksize=2_000_000):
    ch = ch[(ch.latitude.between(4.9, 35.7)) & (ch.longitude.between(63.4, 98.0))]
    chunks.append(ch)
df = pd.concat(chunks)
df['acq_date'] = pd.to_datetime(df.acq_date)
df = df[(df.acq_date >= '2013-01-01') & (df.acq_date <= '2023-12-31')]
print('all detections', len(df), df.type.value_counts().to_dict(), df.confidence.value_counts().to_dict())
df = df[df.type == 0]  # presumed vegetation fires only (drop static/industrial and offshore sources)
m = df.acq_date.dt.month
season = np.select([m.isin([12, 1, 2]), m.isin([3, 4, 5]), m.isin([6, 7, 8, 9])], ['DJF', 'MAM', 'JJAS'], 'ON')
df['season'] = season
df['year'] = df.acq_date.dt.year
df['month'] = m
res = 0.1
df['glat'] = (np.floor(df.latitude / res) * res + res / 2).round(2)
df['glon'] = (np.floor(df.longitude / res) * res + res / 2).round(2)
grid = df.groupby(['season', 'glat', 'glon']).size().rename('n').reset_index()
grid.to_csv(f'{OUT}/viirs_type0_grid0p1_season.csv', index=False)
df.groupby(['year', 'month']).size().rename('n').reset_index().to_csv(f'{OUT}/viirs_type0_monthly_counts.csv', index=False)
# state attribution via 0.1 deg cell centres
cells = df.groupby(['glat', 'glon', 'season']).size().rename('n').reset_index()
states = gpd.read_file(os.path.expanduser('~/.local/share/cartopy/shapefiles/natural_earth/cultural/ne_10m_admin_1_states_provinces_lakes.shp'))
states = states[['name', 'admin', 'geometry']]
pts = gpd.GeoDataFrame(cells, geometry=gpd.points_from_xy(cells.glon, cells.glat), crs='EPSG:4326')
j = gpd.sjoin(pts, states.to_crs('EPSG:4326'), how='left', predicate='within')
j['name'] = j['name'].fillna('Other/ocean'); j['admin'] = j['admin'].fillna('-')
tab = j.groupby(['admin', 'name', 'season']).n.sum().unstack('season').fillna(0).astype(int)
tab['total'] = tab.sum(axis=1)
tab = tab.sort_values('total', ascending=False)
tab.to_csv(f'{OUT}/viirs_type0_by_state_season.csv')
print(tab.head(25))
print('India share per season:')
ind = tab.xs('India', level='admin')
for s in ['DJF', 'MAM', 'JJAS', 'ON']:
    print(s, int(tab[s].sum()), (ind[s] / ind[s].sum() * 100).sort_values(ascending=False).head(6).round(1).to_dict())
