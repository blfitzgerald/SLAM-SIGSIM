import xarray as xr
import sys

LMLoc=sys.argv[1]
AMKEY=sys.argv[2]
FILEKEY1=sys.argv[3]
FILEKEY2=sys.argv[4]
DUR=sys.argv[5]

AM=xr.open_dataset(LMLoc+"/AMs//"+DUR+"//"+AMKEY+"Maxima."+FILEKEY1+".nc4")

LM=xr.open_mfdataset(LMLoc+"/LMs//"+DUR+"/LMCol.*."+FILEKEY1+'.'+AMKEY+'.'+FILEKEY2+'.nc')

LM=LM.reindex(longitude=AM.longitude)
    
LM.to_netcdf(LMLoc+"/LMs//"+DUR+"//LMs."+FILEKEY1+'.'+AMKEY+'.'+FILEKEY2+".nc")