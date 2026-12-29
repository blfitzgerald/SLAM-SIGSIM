# Title:   Annual Maxima Calculation (AMC)
# Author:  Benjamin FitzGerald
# Purpose: Stage 2 of the SLAM pipeline. For one calendar year, finds the
#          maximum D-hour accumulation of the watershed-average precipitation
#          (WAP) series at every anchor cell, along with the timesteps and
#          source files of each maximum window.
#
# Inputs (sys.argv): 1) storm duration D (hours), 2) year, 3) season start
#   (MMDD), 4) season end (MMDD), 5) output variable key prefix, 6) output
#   filename key. Expects the year's WAP files (*.nc4) on the working
#   directory; arguments are supplied by 2.AMC.sh / 2.AMC.sub.
# Outputs: <amkey>Maximum.<year>.<outkey>.nc4 with the annual maximum (WAP),
#   the window timestamps (WAM_start/WAM_end, both inclusive), and the
#   calendar days whose files cover the window (file_days).

import xarray as xr
import sys
import numpy as np
import math
import pandas as pd
from datetime import datetime, timedelta

def get_file_date_str(timestamp: np.datetime64) -> str:
    """
    Given a datetime64[ns] timestamp, return the date (YYYYMMDD string)
    of the file the hour belongs to. Each file includes 01:00 to 00:00.
    """
    ts = pd.to_datetime(timestamp)
    if ts.hour == 0:
        file_date = ts.normalize() - pd.Timedelta(days=1)
    else:
        file_date = ts.normalize()
    return file_date.strftime("%Y%m%d")

def date_range_strings(start_date_str: str, end_date_str: str) -> list:
    """
    Given two dates in 'YYYYMMDD' format, return a list of all dates
    between them (inclusive) as 'YYYYMMDD' strings.
    """
    start_date = datetime.strptime(start_date_str, "%Y%m%d")
    end_date = datetime.strptime(end_date_str, "%Y%m%d")

    if end_date < start_date:
        raise ValueError("End date must be on or after start date.")

    date_list = []
    current_date = start_date
    while current_date <= end_date:
        date_list.append(current_date.strftime("%Y%m%d"))
        current_date += timedelta(days=1)

    return date_list

stormDuration=int(sys.argv[1])
year=sys.argv[2]
RAINVAR='WAP'
start_date = year+sys.argv[3] 
end_date = year+sys.argv[4]     

amkey=sys.argv[5]
outkey=sys.argv[6]

RAINFILE = xr.open_mfdataset('*.nc4')


# Restrict to the requested season (full year by default).
start_dt = pd.to_datetime(start_date)
end_dt = pd.to_datetime(end_date) + pd.Timedelta(hours=23)  # inclusive of the end date
RAINFILE = RAINFILE.sel(time=slice(start_dt, end_dt))

if int(stormDuration)<=25:
    nDays=2
else:
    nDays=math.ceil(int(stormDuration)/24)+1

TList=RAINFILE["time"].values

# The windows below are formed over timestep positions, so the season must be
# an unbroken hourly series; a missing day would join hours a day apart.
if np.size(TList) < stormDuration:
    sys.exit(f"ERROR: season has {np.size(TList)} timesteps, fewer than D={stormDuration}")
_steps = np.diff(TList)
if np.size(_steps) > 0 and not np.all(_steps == _steps[0]):
    sys.exit("ERROR: WAP timesteps are not evenly spaced (missing hours or days in the season)")

# Running D-hour accumulation via cumulative sums: the difference between the
# cumulative series and a copy shifted by D timesteps equals the rainfall in
# the D-hour window ending at each timestep. The annual maximum is the
# largest such windowed total.
#
#  - The shift fills with 0, so the window of timesteps 0..D-1 is formed.
#  - A missing (NaN) timestep counts 0 in the running sum and voids only the
#    windows that contain it.
#  - Windows that end before timestep D-1 are partial and are voided.
_wap = RAINFILE.fillna(0)
cumulative = _wap.cumsum(dim='time')
SCC = cumulative.shift(time=stormDuration, fill_value=0)
_nmiss = RAINFILE.isnull().cumsum(dim='time')
_nmiss_window = _nmiss - _nmiss.shift(time=stormDuration, fill_value=0)
_full = xr.DataArray(np.arange(np.size(TList)) >= stormDuration - 1,
                     coords={'time': RAINFILE.time}, dims='time')
Diff = (cumulative - SCC).where((_nmiss_window == 0) & _full)
WSMax=Diff.max(dim='time').compute()

# Timestep index of the LAST hour of the maximum window, from the same array
# as WSMax so the two always name the same window. All-missing anchors give
# index 0 here and are masked out below.
WIMax=Diff.fillna(-np.inf).argmax(dim='time').compute()
WIMax=WIMax.where(WSMax.WAP.notnull())

WIMax=WIMax.rename({"WAP":"timeIndex"})

TIs=WIMax.timeIndex.values
indices = np.where(np.isnan(TIs[:,:])==False)
dates_array = np.full((nDays,TIs.shape[0],TIs.shape[1]), np.nan)
am_start_array=np.full((TIs.shape[0],TIs.shape[1]), np.nan)
am_end_array=np.full((TIs.shape[0],TIs.shape[1]), np.nan)

for aa in range(np.shape(indices)[1]):

    # TI = timestep index of the first hour of the maximum window.
    TI= int(TIs[indices[0][aa], indices[1][aa]]) - stormDuration + 1

    am_start_array[indices[0][aa], indices[1][aa]]=TList[int(TI)]
    am_end_array[indices[0][aa], indices[1][aa]]=TList[int(TI)+stormDuration-1]

    # file_days run from the file of the stamp before the window to the file
    # of its last stamp. A window starting at the first timestep has no stamp
    # before it in this season; use the window's own first stamp, so LMC is
    # never sent a file outside the record (e.g. 1979-01-31).
    if TI >= 1:
        start=get_file_date_str(TList[int(TI)-1])
    else:
        start=get_file_date_str(TList[0])
    end=get_file_date_str(TList[int(TI)-1+stormDuration])

    dates = date_range_strings(start, end)
    if np.size(dates)==nDays:    
        dates_array[:,indices[0][aa], indices[1][aa]]=dates
    else:
        dates_array[0:np.size(dates),indices[0][aa], indices[1][aa]]=dates

AM=WSMax        
AM['file_days']=(['nDays','latitude','longitude'],dates_array)
AM['WAM_start']=(['latitude','longitude'], am_start_array)
AM['WAM_end']=(['latitude','longitude'], am_end_array)

AM=AM.expand_dims(dim={"year":[int(year)]})
AM.to_netcdf(amkey+"Maximum."+str(year)+"."+outkey+".nc4",encoding={RAINVAR:{"zlib": True, "complevel": 9}, 'file_days':{"zlib": True, "complevel": 9}, 'WAM_start':{"zlib": True, "complevel": 9}, 'WAM_end':{"zlib": True, "complevel": 9}},format='NETCDF4')