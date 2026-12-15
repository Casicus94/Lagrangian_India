"""Helpers shared by scripts 03 and 20.
- land_mask: CAMS grid cells whose centre lies on land (Natural Earth admin-1 polygons).
- cell_states: state/country of each grid cell; coastal cells whose centre lies at sea take the nearest
  state within one grid cell (0.75 deg), so that fires detected on the coast are not labelled as ocean.
- land_origin: origin of a plume = first location of the plume on land, i.e. the centroid of its land cells
  at the first time step at which it covers land; if that centroid falls at sea (concave coastline), the
  nearest land cell of the plume is used."""
import os, warnings
import numpy as np, geopandas as gpd

SHP = os.path.expanduser('~/.local/share/cartopy/shapefiles/natural_earth/cultural/ne_10m_admin_1_states_provinces_lakes.shp')


def _states():
    return gpd.read_file(SHP)[['name', 'admin', 'geometry']]


def cell_states(LA, LO):
    st = _states()
    pts = gpd.GeoDataFrame(geometry=gpd.points_from_xy(LO.ravel(), LA.ravel()), crs='EPSG:4326')
    j = gpd.sjoin(pts, st, how='left', predicate='within'); j = j[~j.index.duplicated()]
    land = ~j['admin'].isna().values
    lab = np.where(land, j['name'].fillna('') + ', ' + j['admin'].fillna(''), 'Ocean/other').astype(object)
    sea = np.where(~land)[0]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')   # distances in degrees are fine for a one-cell search
        n = gpd.sjoin_nearest(pts.iloc[sea], st, how='left', max_distance=0.75)
    n = n[~n.index.duplicated()]
    ok = ~n['admin'].isna()
    lab[n.index[ok]] = (n['name'][ok].fillna('') + ', ' + n['admin'][ok]).values
    return lab.reshape(LA.shape), land.reshape(LA.shape)


def land_origin(sub, LAs, LOs, land_s):
    """sub: boolean (t, y, x) mask of one plume over its bounding box; LAs, LOs, land_s: grids over the same box.
    Returns (lat, lon, step) of the first location on land, or the centroid of the first step if it never covers land."""
    for k in range(sub.shape[0]):
        m = sub[k] & land_s
        if m.any():
            la, lo = LAs[m].mean(), LOs[m].mean()
            iy = int(np.abs(LAs[:, 0] - la).argmin()); ix = int(np.abs(LOs[0, :] - lo).argmin())
            if not land_s[iy, ix]:          # centroid at sea: nearest land cell of the plume
                yy, xx = np.nonzero(m)
                d = (LAs[m] - la) ** 2 + (LOs[m] - lo) ** 2
                la, lo = LAs[yy[d.argmin()], xx[d.argmin()]], LOs[yy[d.argmin()], xx[d.argmin()]]
            return la, lo, k
    first = sub[int(np.argmax(sub.any(axis=(1, 2))))]
    return LAs[first].mean(), LOs[first].mean(), -1
