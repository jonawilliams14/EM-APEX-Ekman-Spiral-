"""Match Open-Meteo ERA5 hourly winds at float monthly median positions.

Network access sends float coordinates and dates to Open-Meteo. Exploratory only.
"""
from pathlib import Path
import argparse, json, time
from urllib.parse import urlencode
from urllib.request import Request, urlopen
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--profiles',type=Path,default=ROOT/'output'/'emapex_wind_inputs.csv')
    p.add_argument('--output',type=Path,default=ROOT/'output'/'emapex_era5_wind_matched.csv')
    args=p.parse_args(); profiles=pd.read_csv(args.profiles)
    profiles['when']=pd.to_datetime(profiles.timeUTC,utc=True); profiles['month']=profiles.when.dt.strftime('%Y-%m')
    rows=[]
    for (fid,month), group in profiles.groupby(['floatId','month'],sort=False):
        # Upper median matches the established exploratory convention.
        lat=np.sort(group.latitude.to_numpy())[len(group)//2]; lon=np.sort(group.longitude.to_numpy())[len(group)//2]
        if not np.isfinite(lat) or not np.isfinite(lon): raise ValueError(f'{fid} {month}: invalid median location')
        first=pd.Timestamp(month+'-01',tz='UTC'); start=first-pd.Timedelta(days=2); end=first+pd.offsets.MonthBegin(1)
        query=urlencode(dict(latitude=lat,longitude=lon,start_date=start.strftime('%Y-%m-%d'),end_date=end.strftime('%Y-%m-%d'),hourly='wind_speed_10m,wind_direction_10m',wind_speed_unit='ms',timezone='GMT',models='era5',cell_selection='sea'))
        url='https://archive-api.open-meteo.com/v1/archive?'+query
        for attempt in range(4):
            try:
                with urlopen(Request(url,headers={'User-Agent':'EMAPEX-research/1.0'}),timeout=90) as response: data=json.load(response)
                break
            except Exception:
                if attempt==3: raise
                time.sleep(3*(attempt+1))
        h=pd.DataFrame(data['hourly']); h['when']=pd.to_datetime(h.time,utc=True)
        speed=pd.to_numeric(h.wind_speed_10m,errors='coerce'); angle=np.radians(pd.to_numeric(h.wind_direction_10m,errors='coerce')+180)
        h['u']=speed*np.sin(angle); h['v']=speed*np.cos(angle); h['tx']=1.225*.0013*speed*h.u; h['ty']=1.225*.0013*speed*h.v
        h=h[np.isfinite(h.tx)&np.isfinite(h.ty)]
        if h.empty: raise ValueError(f'{fid} {month}: no valid wind')
        for q in group.itertuples(index=False):
            nearest=h.iloc[(h.when-q.when).abs().argmin()]; means=[]
            for hours in (24,48):
                window=h[(h.when<=q.when)&(h.when>q.when-pd.Timedelta(hours=hours))]
                # Incomplete histories are not silently treated as a complete mean.
                means.extend([window.tx.mean(),window.ty.mean()] if len(window)>=hours else [np.nan,np.nan])
            rows.append(dict(floatId=q.floatId,profileIndex=q.profileIndex,timeUTC=q.timeUTC,windLatitude=lat,windLongitude=lon,windU=nearest.u,windV=nearest.v,tauEast=nearest.tx,tauNorth=nearest.ty,tauEast24h=means[0],tauNorth24h=means[1],tauEast48h=means[2],tauNorth48h=means[3],du10=q.du10,dv10=q.dv10,du50=q.du50,dv50=q.dv50))
        print(f'{fid} {month}: {len(group)} profiles',flush=True); time.sleep(.25)
    result=pd.DataFrame(rows); result=profiles[['floatId','profileIndex']].merge(result,on=['floatId','profileIndex'],how='left',validate='one_to_one')
    args.output.parent.mkdir(parents=True,exist_ok=True); result.to_csv(args.output,index=False); print('Wrote',args.output)
if __name__=='__main__': main()
