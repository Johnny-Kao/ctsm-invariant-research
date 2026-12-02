from pathlib import Path
import sys
import numpy as np
import xarray as xr
root=Path(sys.argv[1])
def load(v):
    files=sorted((root/v).glob("*.nc"))
    assert files, v
    datasets=[xr.open_dataset(p) for p in files]
    return xr.concat(datasets,dim="time",data_vars="minimal",coords="minimal",compat="override")
a,b=xr.align(load("baseline"),load("candidate"),join="exact")
assert len(a.time)>=360, len(a.time)
f=a["FSNO"].values
print("days with fractional snow",np.sum(np.any(((f>0)&(f<1)).reshape(len(a.time),-1),axis=1)))
for key in ["H2OSNO","SNOW_DEPTH","FSNO","TSOI","QSNOMELT","FSH","FSA"]:
    x,y=a[key].values,b[key].values
    assert np.array_equal(np.isfinite(x),np.isfinite(y)), key
    z=y-x
    print(key,"mean_delta",np.nanmean(z),"max_abs_delta",np.nanmax(np.abs(z)),"rmse_delta",np.sqrt(np.nanmean(z*z)))
for label,ds in [("baseline",a),("candidate",b)]:
    swe=ds.H2OSNO.values.reshape(len(ds.time),-1)
    days=np.flatnonzero(np.nanmax(swe,axis=1)>1)
    print(label,"snow_days",len(days),"last_snow_day_first_half",max([d for d in days if d<183],default=-1))
