"""Exploratory observational check of the completed NIWO A/B run.

No model calibration or rerunning. The LTER Saddle grid is a nearby alpine
spatial sample, not the exact NEON footprint. Do not interpret as proof
of improved predictive skill. Original cold-start effects remain.
"""
from pathlib import Path
import io, re, zipfile, json
import numpy as np
import pandas as pd
import xarray as xr
import requests

out = Path("results")
out.mkdir(exist_ok=True)
root = Path("native-evidence")
def load(v):
    paths = sorted((root/v).glob("*.nc"))
    if not paths:
        raise RuntimeError(f"Missing history files for {v}")
    ds = xr.concat([xr.open_dataset(p, decode_times=True) for p in paths],
                   dim="time", data_vars="minimal", coords="minimal", compat="override")
    # Time bounds are the start/end of the daily average, not point samples.
    bound = next((k for k in ("time_bounds","time_bnds") if k in ds), None)
    if not bound:
        raise RuntimeError("No time bounds; do not guess dates.")
    dates = pd.to_datetime([str(x)[:10] for x in ds[bound].values[:,0]])
    frame = pd.DataFrame(index=dates)
    for k in ("SNOW_DEPTH","FSNO","H2OSNO"):
        arr = ds[k]
        vals = np.asarray(arr).reshape(len(dates),-1)
        if vals.shape[1]!=1:
            raise RuntimeError(f"Unexpected spatial dimensions {k}: {arr.shape}")
        frame[k] = vals[:,0]
        print(v,k,dict(arr.attrs),flush=True)
    frame["depth_area_approx"] = frame.SNOW_DEPTH*frame.FSNO
    assert frame.index.is_unique and len(frame)>=360
    return frame
a,b = load("baseline"),load("candidate")
assert a.index.equals(b.index)
a.to_csv(out/"baseline_daily.csv")
b.to_csv(out/"candidate_daily.csv")
print("DATES",a.index.min(),a.index.max(),len(a))
def get(url):
    r=requests.get(url,timeout=(15,60))
    r.raise_for_status()
    return r.content

def saddle():
    # Dataset and schema published by LTER:
    # https://doi.org/10.6073/pasta/373278a850606e58d0cee389fbbad88b
    # https://github.com/NWTlter/data_dashboard/blob/main/sdl_snow/saddle_snow_figures_data_dashboard.R
    base="https://pasta.lternet.edu/package"
    ident="knb-lter-nwt/31/22"
    data=None
    try:
        z=zipfile.ZipFile(io.BytesIO(get(f"{base}/download/eml/{ident}")))
        files=[k for k in z.namelist() if k.endswith("saddsnow.dw.data.csv")]
        if len(files)!=1: raise RuntimeError(f"Archive CSV matches: {files}")
        data=z.read(files[0])
    except Exception as exc:
        print("EDI archive fallback",str(exc))
        # EDI returns newline-separated entity IDs.
        names=get(f"{base}/name/eml/{ident}").decode().splitlines()
        ids=[line.split(",",1)[0].strip() for line in names if "saddsnow.dw.data.csv" in line]
        for entity in ids:
            if not re.fullmatch(r"[0-9a-fA-F]{32}",entity): continue
            payload=get(f"{base}/data/eml/{ident}/{entity}")
            head=payload[:4096].decode(errors="replace")
            if all(k in head for k in ("point_ID","date","mean_depth")):
                data=payload
                break
    if data is None: raise RuntimeError("No matching EDI data entity")
    (out/"saddle_raw.csv").write_bytes(data)
    df=pd.read_csv(io.BytesIO(data),dtype={"mean_depth":str})
    assert {"point_ID","date","mean_depth"}<=set(df)
    df["date"]=pd.to_datetime(df.date,errors="coerce").dt.normalize()
    df=df[df.date.dt.year==2018].copy()
    # Do not impute missing points or treat truncated pole readings as exact.
    df["censored"]=df.mean_depth.str.contains(r"\+",na=False)
    df["depth_cm"]=pd.to_numeric(df.mean_depth,errors="coerce")
    df.loc[df.depth_cm<0,"depth_cm"]=np.nan
    rows=[]
    for date,g in df.groupby("date"):
        if g.point_ID.duplicated().any():
            print("Exclude duplicate-point day",date); continue
        good=g.depth_cm.dropna()
        if len(good)<70 or g.censored.any():
            print("Exclude incomplete/censored survey",date,len(good),int(g.censored.sum()))
            continue
        covered=good[good>0]
        rows.append({"date":date,"n":len(good),"obs_fsno":len(covered)/len(good),
                     "obs_area_depth":good.mean()/100,
                     "obs_local_depth":covered.mean()/100 if len(covered) else np.nan})
    obs=pd.DataFrame(rows).set_index("date")
    obs.to_csv(out/"saddle_2018_survey_means.csv")
    return obs

def scores(df, obscol, modelcol, label):
    t=df[[obscol,"base_"+modelcol,"fix_"+modelcol]].dropna()
    if len(t)<3: print("INSUFFICIENT",label,len(t)); return
    print("SCORES",label,"n",len(t))
    for variant in ("base","fix"):
        e=t[variant+"_"+modelcol]-t[obscol]
        print(variant,"bias",float(e.mean()),"MAE",float(e.abs().mean()),"RMSE",float(np.sqrt((e**2).mean())))
try:
    obs=saddle()
    df=obs.join(a.add_prefix("base_"),how="inner").join(b.add_prefix("fix_"),how="inner")
    df.to_csv(out/"saddle_matched.csv")
    print("SADDLE_MATCHED",len(df))
    print(df[["n","obs_fsno","base_FSNO","fix_FSNO","obs_local_depth","base_SNOW_DEPTH","fix_SNOW_DEPTH"]].to_string())
    scores(df,"obs_fsno","FSNO","Saddle coverage proxy")
    scores(df,"obs_local_depth","SNOW_DEPTH","Saddle conditional snow depth proxy")
    scores(df,"obs_area_depth","depth_area_approx","Saddle area depth approximate (product of daily means)")
    # Primary subgroup based on observations, identical dates for both variants.
    partial=df[(df.obs_fsno>0)&(df.obs_fsno<1)]
    print("SADDLE_PARTIAL_OBS",len(partial))
    scores(partial,"obs_fsno","FSNO","Saddle observed partial snow coverage")
    scores(partial,"obs_local_depth","SNOW_DEPTH","Saddle observed partial local depth")
    scores(partial,"obs_area_depth","depth_area_approx","Saddle observed partial area depth proxy")
except Exception as e:
    print("SADDLE_UNAVAILABLE",repr(e))
    (out/"saddle_error.txt").write_text(repr(e))
# Lower-elevation forest-gap point comparison is deliberately secondary;
# compare local depth only, not point SWE versus column-mean SWE.
try:
    url="https://wcc.sc.egov.usda.gov/reportGenerator/view_csv/customSingleStationReport/daily/663:CO:SNTL/2018-01-01,2018-12-30/WTEQ::value,SNWD::value"
    payload=get(url)
    (out/"snotel_663_raw.csv").write_bytes(payload)
    df=pd.read_csv(io.BytesIO(payload),comment="#")
    assert len(df.columns)==3, df.columns
    df.columns=["date","swe_in","depth_in"]
    df["date"]=pd.to_datetime(df.date,errors="coerce")
    df["obs_local_depth"]=pd.to_numeric(df.depth_in,errors="coerce")*.0254
    df.loc[df.obs_local_depth<0,"obs_local_depth"]=np.nan
    df=df.dropna(subset=["date"]).set_index("date")
    df=df.join(a.add_prefix("base_"),how="inner").join(b.add_prefix("fix_"),how="inner")
    df.to_csv(out/"snotel_663_matched.csv")
    print("SNOTEL_MATCHED",len(df))
    scores(df,"obs_local_depth","SNOW_DEPTH","SNOTEL 663 nearby forest-gap point depth (not co-located)")
    # Baseline-defined strata are fixed across both model variants.
    partial=df[(df.base_FSNO>0)&(df.base_FSNO<1)]
    print("SNOTEL_BASELINE_PARTIAL",len(partial))
    scores(partial,"obs_local_depth","SNOW_DEPTH","SNOTEL baseline partial cover days")
    scores(partial[partial.obs_local_depth>0],"obs_local_depth","SNOW_DEPTH","SNOTEL baseline partial and observed snow")
    scores(df[df.base_FSNO>=1],"obs_local_depth","SNOW_DEPTH","SNOTEL baseline full cover days")
except Exception as e:
    print("SNOTEL_UNAVAILABLE",repr(e))
    (out/"snotel_error.txt").write_text(repr(e))
if not (out/"saddle_matched.csv").exists() and not (out/"snotel_663_matched.csv").exists():
    raise SystemExit("No independent observations matched.")
