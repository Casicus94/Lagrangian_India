"""All maps of the paper and the SI in one style (that of Fig. 1; fires in its yellow-red palette, concentrations and correlations
in the colours of the first version): pale ocean, Indian state borders, light grid,
the same city markers, cells drawn as they are (no interpolation or contour labels), and one clear colour bar.
Fields are computed as in the original notebook (Diagnostics_plumes_India.ipynb), with the corrected fire grid
(script 18, cells 0-4, are run first).
Fig. 5 / Figs. S14-S15: seasonal mean concentration in the plumes; Fig. 6: composites; Fig. 7 / Figs. S16-S17:
plume concentration vs hotspots; Figs. S18-S19: PM vs CO; Figs. S4-S7, S13: annual and monthly maps."""
import matplotlib
matplotlib.use('Agg')
import numpy as np, matplotlib.pyplot as plt, cartopy.crs as ccrs, cartopy.feature as cfeature, xskillscore as xs
import cartopy.io.shapereader as shpreader
import matplotlib.colors as mcolors
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm, LogNorm
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
R = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV/'
OUT = R + 'figures/maps/'
import os; os.makedirs(OUT, exist_ok=True)

# data: cells 0-4 of script 18 (fire grid, plume objects, city coordinates)
src = open(R + 'scripts/18_notebook_fire_figures_regridded.py').read()
exec(src[:src.index('# ---- cell 7')])
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9})

CITIES = {'Delhi': (28.61, 77.21, '^'), 'Kolkata': (22.57, 88.36, '*'), 'Mumbai': (19.08, 72.88, 'D'),
          'Hyderabad': (17.39, 78.49, 'v'), 'Bengaluru': (12.97, 77.59, 'o'), 'Chennai': (13.08, 80.27, 's')}
STATES = [r.geometry for r in shpreader.Reader(shpreader.natural_earth('10m', 'cultural', 'admin_1_states_provinces_lakes')).records()
          if r.attributes['admin'] == 'India']
PC = ccrs.PlateCarree()
CMAP_C = LinearSegmentedColormap.from_list('conc', ['azure', 'lightblue', 'orange', 'red', 'darkred'])      # concentrations: colours and limits of the first version
CMAP_F = plt.get_cmap('YlOrRd').copy(); CMAP_F.set_under('w')                                              # fires, as in Fig. 1
CMAP_R = LinearSegmentedColormap.from_list('corr', ['darkgoldenrod', 'white', 'darkcyan'])                 # correlations, as in the first version
UNIT = {'pm2p5': 'PM$_{2.5}$ (µg m$^{-3}$)', 'pm10': 'PM$_{10}$ (µg m$^{-3}$)', 'co': 'CO (mg kg$^{-1}$)'}
NAME = {'pm2p5': 'PM$_{2.5}$', 'pm10': 'PM$_{10}$', 'co': 'CO'}
SCALE = {'pm2p5': 1, 'pm10': 1, 'co': 1e-3}       # CO in the label files is CAMS (kg kg-1) x 1e9
# limits from the 5th to about the 99th percentile of the plume means (the 97th-percentile threshold sets the lower end)
LEV = {'pm2p5': [150, 175, 200, 225, 250, 275, 300, 325, 350], 'pm10': [200, 250, 300, 350, 400, 450, 500], 'co': [1.25, 1.5, 1.75, 2.0, 2.25, 2.5, 2.75, 3.0]}
SEAS = ['DJF', 'MAM', 'JJAS', 'ON']


def base(ax, left=True, bottom=True):
    ax.set_extent([66, 98, 6, 36.5], crs=PC)
    ax.add_feature(cfeature.OCEAN, facecolor='#eef3f7', zorder=0)
    ax.add_feature(cfeature.COASTLINE, lw=0.5, zorder=3)
    ax.add_feature(cfeature.BORDERS, lw=0.5, edgecolor='0.3', zorder=3)
    ax.add_geometries(STATES, PC, facecolor='none', edgecolor='0.55', lw=0.25, zorder=3)
    for c, (la, lo, mk) in CITIES.items():
        ax.plot(lo, la, mk, ms=6 if mk != '*' else 8, mfc='k' if c in ('Delhi', 'Kolkata') else 'w', mec='k', mew=0.8, transform=PC, zorder=5)
    gl = ax.gridlines(draw_labels=True, lw=0.2, color='0.5', alpha=0.5, xlocs=range(70, 100, 10), ylocs=range(10, 40, 10))
    gl.top_labels = gl.right_labels = False; gl.left_labels = left; gl.bottom_labels = bottom
    gl.xlabel_style = gl.ylabel_style = {'size': 7.5}


def city_legend(fig, y=0.985):
    h = [Line2D([], [], marker=mk, ls='', ms=6 if mk != '*' else 8, mfc='k' if c in ('Delhi', 'Kolkata') else 'w', mec='k', label=c)
         for c, (_, _, mk) in CITIES.items()]
    fig.legend(handles=h, ncol=6, frameon=False, loc='upper center', bbox_to_anchor=(0.5, y), fontsize=8.5, handletextpad=0.3, columnspacing=1.2)


def fire_lines(ax, f, levels):
    """Thin contour lines on a lightly smoothed copy of a fire field, to outline the hotspots (raw cell counts give jagged lines)."""
    from scipy.ndimage import gaussian_filter
    v = gaussian_filter(np.nan_to_num(np.asarray(f, dtype=float)), sigma=0.8)
    v = np.where(np.nan_to_num(np.asarray(f, dtype=float)) > 0, v, np.nan)   # no lines over cells without fires (sea)
    cs = ax.contour(f.longitude, f.latitude, v, levels=levels, colors='0.2', linewidths=[0.35, 0.6, 0.8][:len(levels)], transform=PC, zorder=2)
    return cs


def mesh(ax, f, cmap, norm, lines=None):
    """Filled contours (smooth, no visible grid cells) with many levels taken from the norm, and thin contour lines."""
    if isinstance(norm, LogNorm):
        lev, ext = np.logspace(np.log10(norm.vmin), np.log10(norm.vmax), 31), 'max'   # below the lowest level: white
    elif isinstance(norm, BoundaryNorm):
        lev = np.linspace(norm.boundaries[0], norm.boundaries[-1], 25)
        ext = 'neither' if norm.boundaries[-1] >= 1 else 'both'   # a correlation cannot exceed +-1
        norm = mcolors.Normalize(lev[0], lev[-1])
    else:
        lev, ext = np.linspace(norm.vmin, norm.vmax, 31), 'both'
    im = ax.contourf(f.longitude, f.latitude, f, levels=lev, cmap=cmap, norm=norm, extend=ext, transform=PC, zorder=1)
    if lines is not None and isinstance(norm, LogNorm):
        fire_lines(ax, f, lines)
    elif lines is not None:
        ax.contour(f.longitude, f.latitude, f, levels=lines, colors='0.3', linewidths=0.3, transform=PC, zorder=2)
    return im


def panels(fields, titles, ncol, kw, cblabel, fname, ticks=None, ticklabels=None, extend='both', stipple=None, size=(8.2, 8.6), cbh=0.045):
    nrow = int(np.ceil(len(fields) / ncol))
    fig = plt.figure(figsize=size)
    gs = GridSpec(nrow + 1, ncol, left=0.07, right=0.97, hspace=0.2, wspace=0.05, top=0.93 if nrow < 4 else 0.95, bottom=0.06,
                  height_ratios=[1] * nrow + [cbh * nrow])
    for i, (f, t) in enumerate(zip(fields, titles)):
        r, c = divmod(i, ncol)
        ax = fig.add_subplot(gs[r, c], projection=PC)
        last_in_col = (i + ncol >= len(fields))
        base(ax, left=(c == 0), bottom=last_in_col)
        im = mesh(ax, f, **kw)
        if stipple is not None:
            s = stipple[i]; la, lo = np.meshgrid(s.latitude, s.longitude, indexing='ij'); m = (s.values < 0.05) & np.isfinite(f.values)
            ax.scatter(lo[m], la[m], s=1.2, c='k', lw=0, transform=PC, zorder=4)
        ax.set_title(t, loc='left', fontsize=9.5)
    cax = fig.add_subplot(gs[nrow, :])
    cb = fig.colorbar(im, cax=cax, orientation='horizontal', extend=extend)
    if ticks is not None: cb.set_ticks(ticks)
    if ticklabels is not None: cb.set_ticklabels(ticklabels)
    cb.set_label(cblabel)
    city_legend(fig, 0.995 if nrow >= 4 else 0.985)
    fig.savefig(OUT + fname, dpi=300, bbox_inches='tight'); plt.close(fig); print('saved', fname)


def conc_kw(var):
    return dict(cmap=CMAP_C, norm=mcolors.Normalize(LEV[var][0], LEV[var][-1]), lines=LEV[var][1:-1])


TIT4 = ['(a) DJF', '(b) MAM', '(c) JJAS', '(d) ON']
for var in ['pm2p5', 'pm10', 'co']:
    # seasonal mean concentration in the plumes (Fig. 5; Figs. S14-S15)
    f = [(india_obj[f'{var}_india_{s}'].mean('time') * SCALE[var]) for s in SEAS]
    panels([x.where(x > 0) for x in f], TIT4, 2, conc_kw(var), f'Mean {UNIT[var]} in the tracked plumes (2013–2023)',
           f'plumes_india_seasons_{var}_JJAS_ON.jpg', ticks=LEV[var])
    # plume concentration vs hotspots (Fig. 7; Figs. S16-S17)
    r = [xs.pearson_r(india_obj[f'{var}_india_{s}'], fire_data[f'fires_{s}'], dim='time', skipna=True) for s in SEAS]
    p = [xs.pearson_r_p_value(india_obj[f'{var}_india_{s}'], fire_data[f'fires_{s}'], dim='time', skipna=True) for s in SEAS]
    panels(r, TIT4, 2, dict(cmap=CMAP_R, norm=BoundaryNorm(np.arange(-0.6, 0.61, 0.1), CMAP_R.N, extend='both')),
           f'Pearson correlation, daily {NAME[var]} in the plumes vs daily hotspots (dots: p < 0.05)',
           f'plumes_india_correlation_{var}_JJAS_ON.jpg', ticks=np.arange(-0.6, 0.61, 0.2).round(1), stipple=p)
    # annual maps (Figs. S4-S6)
    yrs = india_obj[f'{var}_india_year']
    panels([(yrs.isel(year=k) * SCALE[var]).where(yrs.isel(year=k) > 0) for k in range(yrs.year.size)],
           [f'({"abcdefghijk"[k]}) {int(y)}' for k, y in enumerate(yrs.year.values)], 3, conc_kw(var),
           f'Annual mean {UNIT[var]} in the tracked plumes', f'plumes_india_year_{var}.jpg', ticks=LEV[var], size=(8.2, 11.5), cbh=0.03)

# PM vs CO in the plumes (Figs. S18-S19)
for var in ['pm2p5', 'pm10']:
    r = [xs.pearson_r(india_obj[f'{var}_india_{s}'], india_obj[f'co_india_{s}'], dim='time', skipna=True) for s in SEAS]
    p = [xs.pearson_r_p_value(india_obj[f'{var}_india_{s}'], india_obj[f'co_india_{s}'], dim='time', skipna=True) for s in SEAS]
    panels(r, TIT4, 2, dict(cmap=CMAP_R, norm=BoundaryNorm(np.arange(-1, 1.01, 0.2), CMAP_R.N, extend='neither')),
           f'Pearson correlation, daily {NAME[var]} vs CO in the plumes (dots: p < 0.05)', f'plumes_india_Correlation_CO_{var}_JJAS_ON.jpg',
           ticks=np.arange(-1, 1.01, 0.2).round(1), extend='neither', stipple=p)

# fires: annual (Fig. S7) and monthly (Fig. S13) detections per 0.75° cell
fy = fire_data['year']
panels([fy.isel(year=k) for k in range(fy.year.size)], [f'({"abcdefghijk"[k]}) {int(y)}' for k, y in enumerate(fy.year.values)], 3,
       dict(cmap=CMAP_F, norm=LogNorm(50, 1e4), lines=[100, 1000, 5000]), 'VIIRS fire detections per year per 0.75° cell', 'hotspots_india_year.jpg',
       ticks=[50, 100, 1000, 10000], ticklabels=['50', '100', '1000', '10 000'], extend='max', size=(8.2, 11.5), cbh=0.03)
fm = fire_data['month']   # total per calendar month / 11 years
MON = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec']
panels([fm.isel(month=k) for k in range(12)], [f'({"abcdefghijkl"[k]}) {MON[k]}' for k in range(12)], 3,
       dict(cmap=CMAP_F, norm=LogNorm(3, 1000), lines=[10, 100, 500]), 'VIIRS fire detections per month per 0.75° cell (2013–2023 mean)', 'hotspots_india_month.jpg',
       ticks=[3, 10, 100, 1000], ticklabels=['3', '10', '100', '1000'], extend='max', size=(8.2, 11.5), cbh=0.03)

# composites (Fig. 6): mean concentration in the plumes and mean fire detections
fig = plt.figure(figsize=(8.2, 8.8))
gs = GridSpec(5, 2, left=0.07, right=0.97, hspace=0.32, wspace=0.05, top=0.93, bottom=0.05, height_ratios=[1, 0.045, 0.06, 1, 0.045])
for k, (var, t) in enumerate([('pm2p5', '(a) PM$_{2.5}$'), ('pm10', '(b) PM$_{10}$'), ('co', '(c) CO'), (None, '(d) Fire detections')]):
    r, c = divmod(k, 2)
    ax = fig.add_subplot(gs[3 * r, c], projection=PC); base(ax, left=(c == 0), bottom=True)
    if var:
        f = india_obj[f'{var}_india_composite'] * SCALE[var]
        im = mesh(ax, f.where(f > 0), **conc_kw(var)); lab, tk, ext, tl = UNIT[var], LEV[var][::2], 'both', None
    else:
        im = mesh(ax, fire_data['mean'], cmap=CMAP_F, norm=LogNorm(50, 1e4), lines=[100, 1000, 5000]); lab, ext = 'Fire detections per year per 0.75° cell', 'max'
        tk, tl = [50, 100, 1000, 10000], ['50', '100', '1000', '10 000']
    ax.set_title(t, loc='left', fontsize=9.5)
    cb = fig.colorbar(im, cax=fig.add_subplot(gs[3 * r + 1, c]), orientation='horizontal', extend=ext, ticks=tk)
    if tl: cb.set_ticklabels(tl)
    cb.set_label(lab, fontsize=8.5); cb.ax.tick_params(labelsize=7.5)
city_legend(fig)
fig.savefig(OUT + 'plumes_india_composites_hotspots.jpg', dpi=300, bbox_inches='tight'); plt.close(fig); print('saved composites')
