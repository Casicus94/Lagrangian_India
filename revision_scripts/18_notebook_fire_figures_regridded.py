"""Fire-dependent figures of the original notebook (Diagnostics_plumes_India.ipynb, cells 0-4, 7-9, 15, 17-18),
re-run with the corrected VIIRS grid (script 00): Fig. 4, Fig. 6, Fig. 7, Figs. S13 (monthly), S7 (annual), S16-S17."""
import matplotlib
matplotlib.use('Agg')
# ---- cell 0
import xarray as xr
import numpy as np
import matplotlib.pyplot as plt
import xskillscore as xs
import pdb
import geopandas as gpd
import pandas as pd
import glob
import os
import datetime as dt
import pyproj
import math
import seaborn as sns

# ---- cell 1
path = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/'

fire_data = {}
ds_fire = xr.open_dataset(f'{path}Indian_fires/Hotspots_count_2013-2023_India_VIIRS_type0_regridded.nc')

# Standard aggregations
fire_data['mean'] = ds_fire.Hotspots.sum(dim='time') / 11
fire_data['season'] = ds_fire.Hotspots.groupby('time.season').sum(dim='time') / 11
fire_data['year'] = ds_fire.Hotspots.groupby('time.year').sum(dim='time')
fire_data['month'] = ds_fire.Hotspots.groupby('time.month').sum(dim='time') / 11

# Default xarray seasons (DJF, MAM, JJA, SON)
for season, data in ds_fire.Hotspots.groupby('time.season'):
    fire_data[f'fires_{season}'] = data

# === Custom Seasons ===
custom_seasons = {
    'DJF': [12, 1, 2],
    'MAM': [3, 4, 5],
    'JJAS': [6, 7, 8, 9],
    'ON': [10, 11]
}

# Assign custom season labels
month = ds_fire['time.month']
custom_labels = []

for m in month.values:
    for season_name, season_months in custom_seasons.items():
        if m in season_months:
            custom_labels.append(season_name)
            break
    else:
        custom_labels.append('Unknown')

# Assign custom season as new coordinate
ds_fire.coords['custom_season'] = ('time', custom_labels)

# Total hotspots per custom season across all years
season_total = ds_fire.Hotspots.groupby('custom_season').sum('time')

# Count how many months contributed to each custom season
season_nmonths = ds_fire.Hotspots.groupby('custom_season').count('time')

# Custom season mean (per year, then average over years)
fire_data['custom_season_total'] = ds_fire.Hotspots.groupby('custom_season').sum('time') / 11

# comparable across seasons (per-month rate, averaged over whole period)
fire_data['custom_season_rate_per_month'] = season_total / season_nmonths

# Store each seasonal time series
for season_name in custom_seasons:
    season_data = ds_fire.Hotspots.sel(time=ds_fire.custom_season == season_name)
    fire_data[f'fires_{season_name}'] = season_data

# ---- cell 2
path_sta = '/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Pollutants_Data/Consolidated_Data/'

coords = pd.read_csv(f'{path_sta}Datamap.csv')
# Calculate mean latitude and longitude for each city
city_coords = coords.groupby('City')[['lat', 'lon']].mean()

# Optional: Reset index if you want a DataFrame with "Station" as a column
city_coords = city_coords.reset_index()

# ---- cell 3
varis = ['pm2p5', 'pm10', 'co']
india_obj = {}

custom_seasons = {
    'DJF': [12, 1, 2],
    'MAM': [3, 4, 5],
    'JJAS': [6, 7, 8, 9],
    'ON': [10, 11]
}

for var in varis:
    print(f'---> Running {var}')

    # Load dataset
    ds_pm = xr.open_dataset(
        f'{path}Indian_fires/labels_2013-01-01-2023-12-31_{var}_97_10_India.nc'
    ).rename({'valid_time': 'time'})

    # Mask with objects
    da = ds_pm[var].where(ds_pm.Objects > 0)
    india_obj[f'{var}_india_objects'] = da

    # Daily mean
    resample = da.resample(time='D').mean()

    # Climatologies
    india_obj[f'{var}_india_composite'] = resample.mean('time')
    india_obj[f'{var}_india_season']    = resample.groupby('time.season').mean('time')
    india_obj[f'{var}_india_month']     = resample.groupby('time.month').mean('time')
    india_obj[f'{var}_india_year']      = resample.groupby('time.year').mean('time')

    # Default seasons (DJF, MAM, JJA, SON) time series
    for season, data in resample.groupby('time.season'):
        india_obj[f'{var}_india_{season}'] = data

    # === Custom Seasons (vectorized labels) ===
    m = resample['time'].dt.month
    custom_season = xr.full_like(m, fill_value='Unknown', dtype=object)
    for name, months in custom_seasons.items():
        custom_season = xr.where(m.isin(months), name, custom_season)

    resample = resample.assign_coords(custom_season=custom_season)

    # Custom season mean over all days (intensity climatology)
    india_obj[f'{var}_india_custom_season_mean_all_days'] = (
        resample.groupby('custom_season').mean('time')
    )

    # Custom season totals + per-day mean (burden + normalized rate)
    season_total = resample.groupby('custom_season').sum('time')
    season_ndays = resample.groupby('custom_season').count('time')

    india_obj[f'{var}_india_custom_season_total'] = season_total
    india_obj[f'{var}_india_custom_season_mean_per_day'] = season_total / season_ndays

    # Optional: equal-weight each year (often best for fair season comparison)
    # mean within each (custom_season, year), then average across years (each year equal weight)
    season_year_mean = resample.groupby(['custom_season', 'time.year']).mean('time')
    india_obj[f'{var}_india_custom_season_mean_over_years'] = season_year_mean.mean('year')

    # Store individual custom seasonal time series
    for season_name in custom_seasons:
        india_obj[f'{var}_india_{season_name}'] = resample.where(
            resample.custom_season == season_name, drop=True
        )

# ---- cell 4
import cartopy.io.shapereader as shpreader
import cartopy.crs as ccrs
from cartopy.feature import ShapelyFeature
import matplotlib.pyplot as plt
import cartopy.feature as cfeature
import matplotlib.ticker as mticker
from matplotlib.gridspec import GridSpec
from pylab import *
import matplotlib.colors as mcolors
from cartopy.io import shapereader
from matplotlib.colors import LinearSegmentedColormap

# ---- cell 7
seasons = [fire_data['custom_season_rate_per_month'][0], fire_data['custom_season_rate_per_month'][2], fire_data['custom_season_rate_per_month'][1], fire_data['custom_season_rate_per_month'][3]]
titles = ['(a) DJF','(b) MAM','(c) JJAS','(d) ON']
cmap_h = LinearSegmentedColormap.from_list('', ['w','red', 'darkred'])

# Logarithmic levels for contour and colorbar
#lev = np.logspace(np.log10(1), np.log10(3000), num=150)  # Logarithmic scale for levels
#lev_con = np.logspace(np.log10(1), np.log10(3000), num=20)  # Logarithmic contour levels

lev = np.arange(0,101,1)
lev_con = np.arange(0,101,5)

# Define marker types for each city
marker_symbols = ['o', 's', '^', 'v', '*', 'D']
city_markers = dict(zip(city_coords['City'], marker_symbols))

# Store handles for the legend (to add only once)
legend_handles = []

# Set up figure and grid spec
fig = plt.figure(figsize=(8,8))
gs = GridSpec(3, 2, left=0.09, right=0.95, hspace=0.2, wspace=0.1, top=0.9, bottom=0.08, height_ratios=[1, 1, 0.1])

for i, tmp in enumerate(seasons):
    ax = plt.subplot(gs[i], projection=ccrs.PlateCarree())
    
    # Use LogNorm for logarithmic color scaling
    norm = mcolors.LogNorm(vmin=1, vmax=3000)
    
    im = plt.contourf(tmp.longitude, tmp.latitude, tmp.where(tmp > 0), transform=ccrs.PlateCarree(),
                      cmap=cmap_h, extend='max', levels=lev)#, norm=norm)
    
    im2 = plt.contour(tmp.longitude, tmp.latitude, tmp.where(tmp > 0), transform=ccrs.PlateCarree(),
                      colors='darkred', linewidths=0.25, levels=lev_con)#, norm=norm)
    
    plt.clabel(im2, fontsize=6, inline=1, fmt='%1.0f')
    plt.title(titles[i], loc='left')
    
    gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='k', alpha = 0.5, linestyle = '--', linewidth = 0.5)
    
    if i == 0:
        gl.right_labels = False; gl.bottom_labels = False
    elif i == 1:
        gl.bottom_labels = False; gl.left_labels = False
    elif i == 2:
        gl.top_labels = False; gl.right_labels = False
    elif i == 3:
        gl.top_labels = False; gl.left_labels = False
    
    #ax.add_feature(cfeature.BORDERS, linewidth = 0.25)
    ax.add_feature(cfeature.COASTLINE, linewidth = 0.75)
    ax.add_feature(cfeature.OCEAN)
    ax.set_extent([97.95, 63.45, 4.9, 35.65]) #lons then lats

    # Plot cities
    for idx, row in city_coords.iterrows():
        ax.scatter(row['lon'], row['lat'], marker=marker_symbols[idx], facecolors='none', edgecolors='k', s=60,
                   transform=ccrs.PlateCarree(), label=row['City'] if i == 0 else "", linewidths = 2)
    if i == 0:
        plt.legend(ncol = 3, frameon = False, loc = 'upper center', bbox_to_anchor = (1.1,1.4))

# Create colorbar at the bottom
cax = plt.subplot(gs[2, 0:])
bar = plt.colorbar(im, cax=cax, extend='max', orientation='horizontal', pad=0.05)

# Label for colorbar
bar.set_label('Mean number of Hotspots', fontsize=12)
bar_ticks = np.array(np.arange(0,101,10))  # Adjust the ticks you want to display
bar.set_ticks(bar_ticks)
bar.set_ticklabels([f'{int(tick):d}' for tick in bar_ticks])
plt.savefig(f'/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV/figures/regridded/hotspots_india_seasons.jpg', bbox_inches = 'tight', dpi = 300)

# ---- cell 8
titles = ['(a) 2013','(b) 2014','(c) 2015','(d) 2016','(e) 2017','(f) 2018','(g) 2019','(h) 2020','(i) 2021','(j) 2022','(k) 2023','(l)']

fire_years = []
for year in np.arange(0,11):
    fire_years.append(fire_data['year'][year])

# Logarithmic levels for contour and colorbar
#lev = np.logspace(np.log10(1), np.log10(3000), num=150)  # Logarithmic scale for levels
#lev_con = np.logspace(np.log10(1), np.log10(3000), num=20)  # Logarithmic contour levels

lev = np.arange(0,8001,25)
lev_con = np.arange(0,8001,2000)

# Set up figure and grid spec
fig = plt.figure(figsize=(9,12))
gs = GridSpec(5, 3, left=0.09, right=0.95, hspace=0.2, wspace=0.05, top=0.9, bottom=0.08, height_ratios=[1, 1, 1, 1, 0.1])

for i, tmp in enumerate(fire_years):
    ax = plt.subplot(gs[i], projection=ccrs.PlateCarree())
    
    # Use LogNorm for logarithmic color scaling
    norm = mcolors.LogNorm(vmin=1, vmax=3000)
    
    im = plt.contourf(tmp.longitude, tmp.latitude, tmp.where(tmp > 0), transform=ccrs.PlateCarree(),
                      cmap=cmap_h, extend='max', levels=lev)#, norm=norm)
    
    im2 = plt.contour(tmp.longitude, tmp.latitude, tmp.where(tmp > 0), transform=ccrs.PlateCarree(),
                      colors='darkred', linewidths=0.25, levels=lev_con)#, norm=norm)
    
    plt.clabel(im2, fontsize=6, inline=1, fmt='%1.0f')
    plt.title(titles[i], loc='left')
    
    gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='k', alpha = 0.5, linestyle = '--', linewidth = 0.5)
    
    if i == 0:
        gl.right_labels = False; gl.bottom_labels = False
    elif i == 1:
        gl.bottom_labels = False; gl.left_labels = False; gl.right_labels = False
    elif i == 2:
        gl.left_labels = False; gl.bottom_labels = False
    elif i == 3 or i == 6:
        gl.top_labels = False; gl.right_labels = False; gl.bottom_labels = False
    elif i == 4 or i == 7:
        gl.top_labels = False; gl.right_labels = False; gl.bottom_labels = False; gl.left_labels = False
    elif i ==5:
        gl.top_labels = False; gl.bottom_labels = False; gl.left_labels = False
    elif i == 8:
        gl.top_labels = False; gl.left_labels = False
    elif i == 9:
        gl.top_labels = False; gl.right_labels = False
    elif i == 10:
        gl.top_labels = False; gl.left_labels = False
    
    #ax.add_feature(cfeature.BORDERS, linewidth = 0.25)
    ax.add_feature(cfeature.COASTLINE, linewidth = 0.75)
    ax.add_feature(cfeature.OCEAN)
    ax.set_extent([97.95, 63.45, 4.9, 35.65])

    # Plot cities
    for idx, row in city_coords.iterrows():
        ax.scatter(row['lon'], row['lat'], marker=marker_symbols[idx], facecolors='none', edgecolors='k', s=60,
                   transform=ccrs.PlateCarree(), label=row['City'] if i == 1 else "", linewidths = 2)
    if i == 1:
        plt.legend(ncol = 3, frameon = False, loc = 'upper center', bbox_to_anchor = (0.5,1.5))

# Create colorbar at the bottom
cax = plt.subplot(gs[4, 0:])
bar = plt.colorbar(im, cax=cax, extend='max', orientation='horizontal', pad=0.05)

# Label for colorbar
bar.set_label('Mean number of Hotspots', fontsize=12)
bar_ticks = np.array(np.arange(0,8001,500))  # Adjust the ticks you want to display
bar.set_ticks(bar_ticks)
bar.set_ticklabels([f'{int(tick):d}' for tick in bar_ticks])
plt.savefig(f'/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV/figures/regridded/hotspots_india_year.jpg', bbox_inches = 'tight', dpi = 300)

# ---- cell 9
titles = ['(a) Jan','(b) Feb','(c) Mar','(d) Apr','(e) May','(f) Jun','(g) Jul','(h) Aug','(i) Sep','(j) Oct','(k) Nov','(l) Dec']

fire_years = []
for mon in np.arange(0,12):
    fire_years.append(fire_data['month'][mon]/11)

# Logarithmic levels for contour and colorbar
#lev = np.logspace(np.log10(1), np.log10(3000), num=150)  # Logarithmic scale for levels
#lev_con = np.logspace(np.log10(1), np.log10(3000), num=20)  # Logarithmic contour levels

lev = np.arange(0,201,1)
lev_con = np.arange(0,201,20)

# Set up figure and grid spec
fig = plt.figure(figsize=(9,12))
gs = GridSpec(5, 3, left=0.09, right=0.95, hspace=0.2, wspace=0.05, top=0.9, bottom=0.08, height_ratios=[1, 1, 1, 1, 0.1])

for i, tmp in enumerate(fire_years):
    ax = plt.subplot(gs[i], projection=ccrs.PlateCarree())
    
    # Use LogNorm for logarithmic color scaling
    norm = mcolors.LogNorm(vmin=1, vmax=3000)
    
    im = plt.contourf(tmp.longitude, tmp.latitude, tmp.where(tmp > 0), transform=ccrs.PlateCarree(),
                      cmap=cmap_h, extend='max', levels=lev)#, norm=norm)
    
    im2 = plt.contour(tmp.longitude, tmp.latitude, tmp.where(tmp > 0), transform=ccrs.PlateCarree(),
                      colors='darkred', linewidths=0.25, levels=lev_con)#, norm=norm)
    
    plt.clabel(im2, fontsize=6, inline=1, fmt='%1.0f')
    plt.title(titles[i], loc='left')
    
    gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='k', alpha = 0.5, linestyle = '--', linewidth = 0.5)
    
    if i == 0:
        gl.right_labels = False; gl.bottom_labels = False
    elif i == 1:
        gl.bottom_labels = False; gl.left_labels = False; gl.right_labels = False
    elif i == 2:
        gl.left_labels = False; gl.bottom_labels = False
    elif i == 3 or i == 6:
        gl.top_labels = False; gl.right_labels = False; gl.bottom_labels = False
    elif i == 4 or i == 7:
        gl.top_labels = False; gl.right_labels = False; gl.bottom_labels = False; gl.left_labels = False
    elif i ==5:
        gl.top_labels = False; gl.bottom_labels = False; gl.left_labels = False
    elif i == 8:
        gl.top_labels = False; gl.left_labels = False; gl.bottom_labels = False
    elif i == 9:
        gl.top_labels = False; gl.right_labels = False
    elif i == 10:
        gl.top_labels = False; gl.right_labels = False; gl.left_labels = False
    elif i == 11:
        gl.top_labels = False; gl.left_labels = False
    
    #ax.add_feature(cfeature.BORDERS, linewidth = 0.25)
    ax.add_feature(cfeature.COASTLINE, linewidth = 0.75)
    ax.add_feature(cfeature.OCEAN)
    ax.set_extent([97.95, 63.45, 4.9, 35.65])

    # Plot cities
    for idx, row in city_coords.iterrows():
        ax.scatter(row['lon'], row['lat'], marker=marker_symbols[idx], facecolors='none', edgecolors='k', s=60,
                   transform=ccrs.PlateCarree(), label=row['City'] if i == 1 else "", linewidths = 2)
    if i == 1:
        plt.legend(ncol = 3, frameon = False, loc = 'upper center', bbox_to_anchor = (0.5,1.5))

# Create colorbar at the bottom
cax = plt.subplot(gs[4, 0:])
bar = plt.colorbar(im, cax=cax, extend='max', orientation='horizontal', pad=0.05)

# Label for colorbar
bar.set_label('Mean number of Hotspots', fontsize=12)
bar_ticks = np.array(np.arange(0,201,50))  # Adjust the ticks you want to display
bar.set_ticks(bar_ticks)
bar.set_ticklabels([f'{int(tick):d}' for tick in bar_ticks])
plt.savefig(f'/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV/figures/regridded/hotspots_india_month.jpg', bbox_inches = 'tight', dpi = 300)

# ---- cell 15
def features(ax):
    # Add Amazon shapefile (add geometries with a green outline)
    #ax.add_geometries(geoms, ccrs.PlateCarree(), edgecolor='forestgreen', facecolor='none', linewidth=2.0)
        
    #ax.add_feature(cfeature.BORDERS, linewidth = 0.25)
    ax.add_feature(cfeature.COASTLINE, linewidth = 0.75)
    #ax.add_feature(cfeature.OCEAN)
    ax.set_extent([97.95, 63.45, 4.9, 35.65])

lev = [np.arange(100,400.1,5), np.arange(150,450.1,5), np.arange(500,3000.1,10)]
lev_con = [np.arange(100,400.1,30), np.arange(150,450.1,50), np.arange(500,3000.1,500)]

cmap = LinearSegmentedColormap.from_list('', ['azure','lightblue','orange','red','darkred'])

# Set up figure and grid spec
fig = plt.figure(figsize=(8,10))
gs = GridSpec(5, 4, left=0.09, right=0.95, hspace=0.15, wspace=0.15, top=0.9, bottom=0.08, height_ratios=[1, 0.05, 0.05, 1, 0.05])

var = 'pm2p5'
ax = plt.subplot(gs[0,0:2], projection=ccrs.PlateCarree())        
im = plt.contourf(india_obj[f'{var}_india_composite'].longitude, india_obj[f'{var}_india_composite'].latitude, india_obj[f'{var}_india_composite'].where(india_obj[f'{var}_india_composite'] > 0), 
                  transform=ccrs.PlateCarree(), cmap=cmap, extend='max', levels = lev[0])
im2 = plt.contour(india_obj[f'{var}_india_composite'].longitude, india_obj[f'{var}_india_composite'].latitude, india_obj[f'{var}_india_composite'].where(india_obj[f'{var}_india_composite'] > 0), 
                  transform=ccrs.PlateCarree(), colors='k', levels = lev_con[0], linewidths = 0.25)
plt.clabel(im2, fontsize=8, inline=1, fmt='%1.0f')

features(ax)
gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='k', alpha = 0.5, linestyle = '--', linewidth = 0.5)
gl.right_labels = False; gl.bottom_labels = False
plt.title('(a) PM$_{2.5}$', loc = 'left')
cax = plt.subplot(gs[1, 0:2])
bar = plt.colorbar(im, cax=cax, extend='max', orientation='horizontal', ticks = np.arange(100,400.1,50))
bar.set_label('$\mu g \, m^{-3}$', fontsize=12)

# Plot cities
for idx, row in city_coords.iterrows():
    ax.scatter(row['lon'], row['lat'], marker=marker_symbols[idx], facecolors='none', edgecolors='darkcyan', s=60,
                       transform=ccrs.PlateCarree(), label=row['City'], linewidths = 2)
    
ax.legend(ncol = 3, frameon = False, loc = 'upper center', bbox_to_anchor = (1.1,1.35))
        
var = 'pm10'
ax = plt.subplot(gs[0,2:4], projection=ccrs.PlateCarree())        
im = plt.contourf(india_obj[f'{var}_india_composite'].longitude, india_obj[f'{var}_india_composite'].latitude, india_obj[f'{var}_india_composite'].where(india_obj[f'{var}_india_composite'] > 0), 
                  transform=ccrs.PlateCarree(), cmap=cmap, extend='max', levels = lev[1])
im2 = plt.contour(india_obj[f'{var}_india_composite'].longitude, india_obj[f'{var}_india_composite'].latitude, india_obj[f'{var}_india_composite'].where(india_obj[f'{var}_india_composite'] > 0), 
                  transform=ccrs.PlateCarree(), colors='k', levels = lev_con[1], linewidths = 0.25)
plt.clabel(im2, fontsize=8, inline=1, fmt='%1.0f')

features(ax)
gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='k', alpha = 0.5, linestyle = '--', linewidth = 0.5)
gl.bottom_labels = False; gl.left_labels = False
plt.title('(b) PM$_{10}$', loc = 'left')

# Plot cities
for idx, row in city_coords.iterrows():
    ax.scatter(row['lon'], row['lat'], marker=marker_symbols[idx], facecolors='none', edgecolors='darkcyan', s=60,
                       transform=ccrs.PlateCarree(), label=row['City'], linewidths = 2)

cax = plt.subplot(gs[1, 2:4])
bar = plt.colorbar(im, cax=cax, extend='max', orientation='horizontal', ticks = np.arange(150,450.1,50))
bar.set_label('$\mu g \, m^{-3}$', fontsize=12)

var = 'co'
ax = plt.subplot(gs[3,0:2], projection=ccrs.PlateCarree())        
im = plt.contourf(india_obj[f'{var}_india_composite'].longitude, india_obj[f'{var}_india_composite'].latitude, india_obj[f'{var}_india_composite'].where(india_obj[f'{var}_india_composite'] > 0), 
                  transform=ccrs.PlateCarree(), cmap=cmap, extend='max', levels = lev[2])
im2 = plt.contour(india_obj[f'{var}_india_composite'].longitude, india_obj[f'{var}_india_composite'].latitude, india_obj[f'{var}_india_composite'].where(india_obj[f'{var}_india_composite'] > 0), 
                  transform=ccrs.PlateCarree(), colors='k', levels = lev_con[2], linewidths = 0.25)
plt.clabel(im2, fontsize=8, inline=1, fmt='%1.0f')

features(ax)
gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='k', alpha = 0.5, linestyle = '--', linewidth = 0.5)
gl.top_labels = False; gl.right_labels = False
plt.title('(c) CO', loc = 'left')

# Plot cities
for idx, row in city_coords.iterrows():
    ax.scatter(row['lon'], row['lat'], marker=marker_symbols[idx], facecolors='none', edgecolors='k', s=60,
                       transform=ccrs.PlateCarree(), label=row['City'] if i == 0 else "", linewidths = 2)

cax = plt.subplot(gs[4, 0:2])
bar = plt.colorbar(im, cax=cax, extend='max', orientation='horizontal', ticks = np.arange(0,3000.1,500))
bar.set_label('kg kg$^{-1}$', fontsize=12)

### Hotspots
ax = plt.subplot(gs[3,2:4], projection=ccrs.PlateCarree())        
lev = np.arange(0,20001,1000)/100
lev_con = np.arange(0,25001,5000)/100
#norm = mcolors.LogNorm(vmin=1, vmax=10000)
im = plt.contourf(fire_data[f'mean'].longitude,fire_data[f'mean'].latitude, fire_data[f'mean'].where(fire_data[f'mean'] > 0)/100, 
                  transform=ccrs.PlateCarree(), cmap='Reds', extend='max', levels=lev)#, norm=norm)
im2 = plt.contour(fire_data[f'mean'].longitude,fire_data[f'mean'].latitude, fire_data[f'mean'].where(fire_data[f'mean'] > 0), 
                  transform=ccrs.PlateCarree(), colors='r', levels=lev_con, linewidths = 0.25)#, norm=norm)
plt.clabel(im2, fontsize=8, inline=1, fmt='%1.0f')

features(ax)
gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='k', alpha = 0.5, linestyle = '--', linewidth = 0.5)
gl.top_labels = False; gl.left_labels = False
plt.title('(d) Hotspots India', loc = 'left')

# Plot cities
for idx, row in city_coords.iterrows():
    ax.scatter(row['lon'], row['lat'], marker=marker_symbols[idx], facecolors='none', edgecolors='k', s=60,
                       transform=ccrs.PlateCarree(), label=row['City'] if i == 0 else "", linewidths = 2)
    
cax = plt.subplot(gs[4, 2:4])
bar = plt.colorbar(im, cax=cax, extend='max', orientation='horizontal')
bar.set_label('Mean number of Hotspots (units 10$^{-2}$)', fontsize=10)
plt.savefig(f'/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV/figures/regridded/plumes_india_composites_hotspots.jpg', bbox_inches = 'tight', dpi = 300)
#bar_ticks = np.arange(0,101,10)  # Adjust the ticks you want to display
#bar.set_ticks(bar_ticks)
#bar.set_ticklabels([f'{int(tick):d}' for tick in bar_ticks])

# ---- cell 17
varis = ['pm2p5','pm10','co']
# Compute Pearson correlation coefficient
colorbar = ['PM$_{2.5}$', 'PM$_{10}$', 'CO']


lev = [np.arange(-0.6,0.61,0.05), np.arange(-0.6,0.61,0.05), np.arange(-0.6,0.61,0.05)]
lev_con= [np.arange(-0.6,0.61,0.1), np.arange(-0.6,0.61,0.1), np.arange(-0.6,0.61,0.05)]

titles = ['(a) DJF','(b) MAM','(c) JJA','(d) SON']
cmap = LinearSegmentedColormap.from_list('', ['darkgoldenrod','w', 'darkcyan'])
seasons = ['DJF','MAM','JJA','SON']

for j,var in enumerate(varis):
    # Set up figure and grid spec
    fig = plt.figure(figsize=(8,9))
    gs = GridSpec(3, 2, left=0.09, right=0.95, hspace=0.2, wspace=0.1, top=0.9, bottom=0.08, height_ratios=[1, 1, 0.1])
    
    for i, season in enumerate(seasons):
        tmp = xs.pearson_r(india_obj[f'{var}_india_{season}'], fire_data[f'fires_{season}'], dim='time', skipna = True)
        tmp_s = xs.pearson_r_p_value(india_obj[f'{var}_india_{season}'], fire_data[f'fires_{season}'], dim='time', skipna = True)
        
        ax = plt.subplot(gs[i], projection=ccrs.PlateCarree())
        
        im = plt.contourf(tmp.longitude, tmp.latitude, tmp, transform=ccrs.PlateCarree(),
                          cmap=cmap, extend='both', levels = lev[j])
        im1 = plt.contourf(tmp.longitude, tmp.latitude, tmp_s, transform = ccrs.PlateCarree(), 
                          levels = [0,0.05,0.1],colors = 'k',hatches=['...'],
                          alpha = 0, extend = 'min')
        
        #im2 = plt.contour(tmp.longitude, tmp.latitude, tmp, transform=ccrs.PlateCarree(),
        #                  colors='k', linewidths=0.25, levels = lev_con[j])
        
        plt.clabel(im2, fontsize=6, inline=1, fmt='%1.0f')
        plt.title(titles[i], loc='left')
            
        gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='k', alpha = 0.5, linestyle = '--', linewidth = 0.5)
        
        if i == 0:
            gl.right_labels = False; gl.bottom_labels = False
        elif i == 1:
            gl.bottom_labels = False; gl.left_labels = False
        elif i == 2:
            gl.top_labels = False; gl.right_labels = False
        elif i == 3:
            gl.top_labels = False; gl.left_labels = False
        
        #ax.add_feature(cfeature.BORDERS, linewidth = 0.25)
        ax.add_feature(cfeature.COASTLINE, linewidth = 0.75)
        #ax.add_feature(cfeature.OCEAN)
        ax.set_extent([97.95, 63.45, 4.9, 35.65])

        # Plot cities
        for idx, row in city_coords.iterrows():
            ax.scatter(row['lon'], row['lat'], marker=marker_symbols[idx], facecolors='none', edgecolors='k', s=60,
                       transform=ccrs.PlateCarree(), label=row['City'] if i == 0 else "", linewidths = 2)
        if i == 0:
            plt.legend(ncol = 3, frameon = False, loc = 'upper center', bbox_to_anchor = (1.1,1.35))
    
    # Create colorbar at the bottom
    cax = plt.subplot(gs[2, 0:])
    bar = plt.colorbar(im, cax=cax, orientation='horizontal', pad=0.05)
    
    # Label for colorbar
    bar.set_label(f'{colorbar[j]} - Hotspots (Pearson Correlation)', fontsize=12)
    plt.savefig(f'/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV/figures/regridded/plumes_india_correlation_{var}.jpg', bbox_inches = 'tight', dpi = 300)
    plt.close('all')

# ---- cell 18
# --- Settings ---
varis = ['pm2p5', 'pm10', 'co']
colorbar = ['PM$_{2.5}$', 'PM$_{10}$', 'CO']

# Pearson levels
lev = [np.arange(-0.6, 0.61, 0.05)] * 3
lev_con = [np.arange(-0.6, 0.61, 0.1)] * 3
titles = ['(a) DJF', '(b) MAM', '(c) JJAS', '(d) ON']
seasons = ['DJF', 'MAM', 'JJAS', 'ON']

# Colormap
cmap = LinearSegmentedColormap.from_list('', ['darkgoldenrod', 'white', 'darkcyan'])

# --- Loop over pollutants ---
for j, var in enumerate(varis):
    print(f"Plotting correlation for {var.upper()}...")

    # Create figure
    fig = plt.figure(figsize=(8, 9))
    gs = GridSpec(3, 2, left=0.09, right=0.95, hspace=0.2, wspace=0.1, top=0.9, bottom=0.08, height_ratios=[1, 1, 0.1])
    
    for i, season in enumerate(seasons):
        pollutant = india_obj[f'{var}_india_{season}']
        fires = fire_data[f'fires_{season}']

        # Pearson correlation + significance
        tmp = xs.pearson_r(pollutant, fires, dim='time', skipna=True)
        tmp_s = xs.pearson_r_p_value(pollutant, fires, dim='time', skipna=True)

        # Plotting
        ax = plt.subplot(gs[i], projection=ccrs.PlateCarree())
        im = plt.contourf(tmp.longitude, tmp.latitude, tmp, transform=ccrs.PlateCarree(),
                          cmap=cmap, extend='both', levels=lev[j])

        im1 = plt.contourf(tmp.longitude, tmp.latitude, tmp_s, transform=ccrs.PlateCarree(), 
                           levels=[0, 0.05, 0.1], colors='k', hatches=['...'], alpha=0)

        plt.title(titles[i], loc='left')

        # Gridlines
        gl = ax.gridlines(crs = ccrs.PlateCarree(), draw_labels = True, color='k', alpha = 0.5, linestyle = '--', linewidth = 0.5)
        
        if i == 0:
            gl.right_labels = False; gl.bottom_labels = False
        elif i == 1:
            gl.bottom_labels = False; gl.left_labels = False
        elif i == 2:
            gl.top_labels = False; gl.right_labels = False
        elif i == 3:
            gl.top_labels = False; gl.left_labels = False
        

        # Coastlines
        #ax.add_feature(cfeature.BORDERS, linewidth=0.25)
        ax.add_feature(cfeature.COASTLINE, linewidth=0.75)
        ax.set_extent([97.95, 63.45, 4.9, 35.65])

        # City markers
        for idx, row in city_coords.iterrows():
            ax.scatter(row['lon'], row['lat'], marker=marker_symbols[idx], facecolors='none', edgecolors='k',
                       s=60, transform=ccrs.PlateCarree(), label=row['City'] if i == 0 else "", linewidths=2)
        if i == 0:
            plt.legend(ncol=3, frameon=False, loc='upper center', bbox_to_anchor=(1.1, 1.35))

    # --- Colorbar ---
    cax = plt.subplot(gs[2, 0:])
    bar = plt.colorbar(im, cax=cax, orientation='horizontal', pad=0.05)
    bar.set_label(f'{colorbar[j]} - Hotspots (Pearson Correlation)', fontsize=12)
    plt.savefig(f'/Users/acasalla/Documents/Postdoc_MSCA-Bridge/India_Lagrangian_PM/Revision_ESEV/figures/regridded/plumes_india_correlation_{var}_JJAS_ON.jpg', bbox_inches = 'tight', dpi = 300)
    plt.close('all')