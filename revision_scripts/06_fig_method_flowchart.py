"""New Fig. 2: block diagram of the methodology (reviewer 3, comment 2)."""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
BASE = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8})
fig, ax = plt.subplots(figsize=(10, 6.4)); ax.set_xlim(0, 100); ax.set_ylim(0, 64); ax.axis('off')
C = {'data': '#deebf7', 'proc': '#fee6ce', 'diag': '#e5f5e0', 'out': '#efedf5'}
def box(x, y, w, h, title, body, col):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.4,rounding_size=1.2', fc=col, ec='0.25', lw=0.9))
    ax.text(x + w / 2, y + h - 1.2, title, ha='center', va='top', weight='bold', fontsize=8.3)
    ax.text(x + w / 2, y + h - 4.0, body, ha='center', va='top', fontsize=7.3, linespacing=1.35)
def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle='-|>', mutation_scale=11, lw=1.0, color='0.25'))
for x, t in [(1, 'DATA'), (27, 'PROCESSING'), (53, 'DIAGNOSTICS'), (80, 'RESULTS')]:
    ax.text(x + 9, 62.5, t, ha='center', weight='bold', fontsize=9, color='0.3')
# data
box(1, 44, 20, 14, 'Surface stations (CPCB)', 'PM$_{2.5}$, PM$_{10}$, CO\n6 cities, 6–8 stations each\n2017–2023\nQC: ≥75 % valid data', C['data'])
box(1, 24, 20, 14, 'CAMS reanalysis', 'Surface PM$_{2.5}$, PM$_{10}$, CO\n3-hourly, 0.75°\n2013–2023', C['data'])
box(1, 3, 20, 14, 'VIIRS S-NPP active fires', '375 m detections (FIRMS)\n2013–2023', C['data'])
# processing
box(27, 49, 21, 11, 'Evaluation of CAMS', 'daily values, 2023\nRMSE, MB, NMB, R, IOA,\nFAC2, HIT, FAR, POC', C['proc'])
box(27, 39, 21, 8, 'Polluted days', 'station daily means above the\nseason-specific 80th percentile', C['proc'])
box(27, 17, 21, 19, 'Plume tracking', '1. 97th-percentile threshold\n→ binary plume mask\n2. distance transform\n3. plume cores: local maxima\n(10 cells × 10 time steps)\n4. watershed segmentation\n→ labelled 3-D plume objects', C['proc'])
box(27, 3, 21, 11, 'Fire gridding', 'detections assigned to the\nnearest CAMS cell\n→ daily hotspot counts', C['proc'])
# diagnostics
box(53, 44, 22, 12, 'Fire–pollution correlation', 'seasonal Pearson r (p < 0.05),\nhotspots vs plume concentration;\nCO vs PM consistency check', C['diag'])
box(53, 23, 22, 17, 'Plume–city matching', 'plumes touching the city cell on\npolluted days (area > 5 cells,\nlifetime > 18 h) → arrival time,\norigin, distance, direction,\nfires under the plume footprint', C['diag'])
box(53, 4, 22, 14, 'Increase on plume days', 'days with a fire plume over the city\nminus plume-free days of the\nsame month (stations and CAMS)', C['diag'])
# outputs
box(80, 47, 19, 11, 'Where and when?', 'seasonal and spatial\nfire–pollution link\n(Figs. 3–7)', C['out'])
box(80, 32, 19, 11, 'From where?', 'transport directions,\ndistances and source\nregions (Figs. 8, 9)', C['out'])
box(80, 17, 19, 11, 'How much?', 'lead–lag composites and\nincrease on fire-plume days\n(Figs. 10, 11)', C['out'])
box(80, 2, 19, 11, 'Implications', 'monitoring, forecasting,\nmitigation and adaptation', C['out'])
# arrows
arrow(21.6, 54, 26.4, 54)
arrow(21.6, 47, 26.4, 43)
arrow(21.6, 35, 26.4, 51)
arrow(21.6, 30, 26.4, 28)
arrow(21.6, 10, 26.4, 9)
arrow(48.6, 43, 52.4, 37)      # polluted -> matching
arrow(48.6, 32, 52.4, 47)      # tracking -> correlation
arrow(48.6, 27, 52.4, 31)      # tracking -> matching
arrow(48.6, 20, 52.4, 12)      # tracking -> baseline
arrow(48.6, 11, 52.4, 25)      # fires -> matching (footprint)
arrow(48.6, 8, 52.4, 8)        # fires -> increase (fire plumes)
arrow(48.6, 13, 52.4, 45)      # fires -> correlation
arrow(75.6, 50, 79.4, 52)
arrow(75.6, 35, 79.4, 37)
arrow(75.6, 28, 79.4, 23)
arrow(75.6, 11, 79.4, 20)
arrow(89.5, 16.4, 89.5, 13.6)
fig.savefig(f'{BASE}/figures/Fig02_methodology_flowchart.jpg', dpi=300, bbox_inches='tight')
print('ok')
