"""New Fig. 2: block diagram of the methodology (reviewer 3, comment 2)."""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8})
fig, ax = plt.subplots(figsize=(10, 6.4)); ax.set_xlim(0, 100); ax.set_ylim(0, 64); ax.axis('off')
# column colours: (header / border, light body)
DATA, PROC, DIAG, RES = ('#008B8B', '#E3F1F1'), ('#4682B4', '#E6EEF6'), ('#34506B', '#E9ECF1'), ('#B03A48', '#F7E6E7')
TXT, ARR = '#1F2D3A', '#4A5C70'
TH = 3.6   # height of the title band


def box(x, y, w, h, title, body, col, align='center'):
    edge, fill = col
    p = FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0,rounding_size=1.3', fc=fill, ec=edge, lw=1.2, zorder=2)
    ax.add_patch(p)
    band = Rectangle((x, y + h - TH), w, TH, fc=edge, ec='none', zorder=3); band.set_clip_path(p); ax.add_patch(band)
    ax.text(x + w / 2, y + h - TH / 2, title, ha='center', va='center', weight='bold', fontsize=8.2, color='w', zorder=4)
    xt = x + w / 2 if align == 'center' else x + 1.6
    ax.text(xt, y + h - TH - 1.1, body, ha=align, va='top', fontsize=7.1, linespacing=1.4, color=TXT, zorder=4)


def arrow(x0, y0, x1, y1, **kw):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=11, lw=1.2, color=ARR,
                                 shrinkA=0, shrinkB=0, zorder=1, **kw))


# column headers
for x, w, t, col in [(0.5, 21, 'DATA', DATA), (25.5, 23, 'PROCESSING', PROC), (56, 23.5, 'DIAGNOSTICS', DIAG), (82.5, 17, 'RESULTS', RES)]:
    ax.add_patch(FancyBboxPatch((x + 2.5, 59.6), w - 5, 3.2, boxstyle='round,pad=0,rounding_size=1.6', fc=col[1], ec=col[0], lw=1))
    ax.text(x + w / 2, 61.2, t, ha='center', va='center', weight='bold', fontsize=8.8, color=col[0])

# data
box(0.5, 45, 21, 12, 'VIIRS active fires', '375 m detections (FIRMS)\nvegetation fires, 2013–2023', DATA)
box(0.5, 24, 21, 16, 'CAMS reanalysis', 'surface PM$_{2.5}$, PM$_{10}$, CO\n3-hourly, 0.75°\n2013–2023', DATA)
box(0.5, 2, 21, 16, 'Surface stations (CPCB)', 'PM$_{2.5}$, PM$_{10}$, CO\n6 cities, 6–8 stations each\n2017–2023\nQC: ≥ 75% valid data', DATA)
# processing
box(25.5, 47, 23, 10, 'Fire gridding', 'detections → nearest CAMS cell\n→ daily hotspot counts', PROC)
box(25.5, 23.5, 23, 19.5, 'Plume tracking', '1. 97th-percentile threshold\n    → binary plume mask\n2. distance transform\n3. plume cores: local maxima\n    (10 cells × 10 time steps)\n4. watershed segmentation\n    → labelled 3-D plume objects', PROC, align='left')
box(25.5, 12, 23, 9.5, 'Evaluation of CAMS', 'daily values, 2023: RMSE, MB,\nNMB, R, IOA, FAC2, HIT, FAR, POC', PROC)
box(25.5, 2, 23, 8, 'Polluted days', 'station daily mean above the\nseason-specific 80th percentile', PROC)
# diagnostics
box(56, 45, 23.5, 12, 'Fire–pollution correlation', 'seasonal Pearson r (p < 0.05),\nhotspots vs plume concentration;\nCO–PM consistency check', DIAG)
box(56, 21, 23.5, 20, 'Plume–city matching', 'plumes over the city cell on\npolluted days (> 5 cells, > 18 h)\n→ arrival time, origin,\n    distance and direction\n→ fires under the footprint\n→ plume-mean series around\n    the arrival (lead–lag)', DIAG, align='left')
box(56, 2, 23.5, 13, 'Increase on plume days', 'fire-plume days minus\nplume-free days of the same\nmonth (stations and CAMS)', DIAG)
# results
box(82.5, 46, 17, 11, 'Where and when?', 'seasonal and spatial\nfire–pollution link\n(Figs. 3–7)', RES)
box(82.5, 31.5, 17, 11, 'From where?', 'directions, distances\nand source regions\n(Figs. 8, 9)', RES)
box(82.5, 17, 17, 11, 'How much?', 'lead–lag composites,\nincrease on plume days\n(Figs. 10, 11)', RES)
box(82.5, 2, 17, 11, 'Implications', 'monitoring, forecasting,\nmitigation, adaptation', RES)

# data -> processing
arrow(21.7, 52, 25.3, 52)            # VIIRS -> fire gridding
arrow(21.7, 33, 25.3, 33)            # CAMS -> tracking
arrow(21.7, 27, 25.3, 18.5)          # CAMS -> evaluation
arrow(21.7, 13, 25.3, 15)            # stations -> evaluation
arrow(21.7, 6, 25.3, 6)              # stations -> polluted days
arrow(37, 21.7, 37, 23.3)            # evaluation supports the use of CAMS for tracking
# hotspot counts and plume objects are both used by the correlation and by the matching
J = (52.3, 44)
for y in (52, 36):
    ax.plot([48.7, J[0]], [y, J[1]], color=ARR, lw=1.2, solid_capstyle='round', zorder=1)
ax.plot(*J, 'o', ms=4.5, color=ARR, zorder=2)
arrow(J[0], J[1], 55.8, 50)          # -> correlation
arrow(J[0], J[1], 55.8, 35)          # -> matching
arrow(48.7, 8, 55.8, 25)             # polluted days -> matching
arrow(48.7, 5, 55.8, 6)              # polluted days (station data) -> increase
arrow(67.75, 20.8, 67.75, 15.2)      # matched fire-plume days -> increase
# diagnostics -> results
arrow(79.7, 51, 82.3, 51.5)
arrow(79.7, 36, 82.3, 37)
arrow(79.7, 26, 82.3, 23.5)
arrow(79.7, 9, 82.3, 20)
arrow(91, 16.8, 91, 13.2)
fig.savefig(f'{BASE}/figures/Fig02_methodology_flowchart.jpg', dpi=300, bbox_inches='tight', facecolor='w')
print('ok')
