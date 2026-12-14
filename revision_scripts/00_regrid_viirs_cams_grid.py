"""Re-grid the VIIRS S-NPP 375 m active-fire archive (NASA FIRMS, SV-C2) to the 0.75 deg CAMS grid.
Replaces Indian_fires/Hotspots_count_2013-2023_India_combined.nc, which had an error at the domain
edges: detections outside the domain were accumulated in the border cells (e.g. the 97.95E column
received the fires of Myanmar and Thailand east of the domain), and the interior did not match the archive.
Here every detection is assigned to the CAMS cell whose centre is nearest (cell = centre +- 0.375 deg);
detections outside the domain are discarded. Only vegetation fires (type 0) are kept. Daily counts (UTC date)."""
import numpy as np, pandas as pd, xarray as xr
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM'
ref = xr.open_dataset(f'{BASE}/Indian_fires/labels_2013-01-01-2023-12-31_pm2p5_97_10_India.nc')
lat = np.sort(ref.latitude.values); lon = np.sort(ref.longitude.values)
days = pd.date_range('2013-01-01', '2023-12-31', freq='D')
G = np.zeros((days.size, lat.size, lon.size), np.float32)
for ch in pd.read_csv(f'{BASE}/Indian_fires/fire_archive_SV-C2_550706.csv', usecols=['latitude', 'longitude', 'acq_date', 'type'], chunksize=2_000_000):
    ch = ch[ch['type'] == 0]
    i = np.rint((ch.latitude.values - lat[0]) / 0.75).astype(int)
    j = np.rint((ch.longitude.values - lon[0]) / 0.75).astype(int)
    k = days.get_indexer(pd.to_datetime(ch.acq_date))
    ok = (i >= 0) & (i < lat.size) & (j >= 0) & (j < lon.size) & (k >= 0)
    np.add.at(G, (k[ok], i[ok], j[ok]), 1)
ds = xr.Dataset({'Hotspots': (('time', 'latitude', 'longitude'), G)}, coords={'time': days, 'latitude': lat, 'longitude': lon})
ds.Hotspots.attrs = dict(long_name='VIIRS S-NPP 375 m vegetation-fire detections (type 0) per day and CAMS grid cell', units='count')
ds.to_netcdf(f'{BASE}/Indian_fires/Hotspots_count_2013-2023_India_VIIRS_type0_regridded.nc')
print('total', G.sum(), 'edges E/W/S/N', G[:, :, -1].sum(), G[:, :, 0].sum(), G[:, 0].sum(), G[:, -1].sum())
