"""Import EM-APEX observations and analyze optional matched wind forcing."""
from pathlib import Path
import argparse
import warnings
import numpy as np
import pandas as pd
import xarray as xr

DEFAULT_DATA = Path('data/raw')

def process(path, threshold=0.15, reference=(700., 900.)):
    with xr.open_dataset(path) as source:
        d = source.load()
    d = d.rename({'time': 'profile', 'z': 'depth'})
    d = d.assign_coords(depth=-d.depth, time=('profile', d.profile.values))
    d = d.assign_coords(profile=np.arange(1, d.sizes['profile'] + 1))
    for n in ('u1','u2','v1','v2','T','S','rho0','n2','eps1','eps2','chi1','chi2'):
        if n in d and set(d[n].dims) == {'profile','depth'}:
            d[n] = d[n].transpose('profile','depth')
    for axis in ('u','v'):
        a, b = d[axis+'1'], d[axis+'2']
        d[axis] = xr.concat([a,b],dim='pair').mean('pair',skipna=True)
        d[axis+'PairHalfDifference'] = abs(a-b)/2
    bad = ((d.uPairHalfDifference > threshold) | (d.vPairHalfDifference > threshold) |
           (d.depth < 0) | (d.depth > 1000))
    d['qcRejected'] = bad
    for axis in ('u','v'):
        d[axis+'QC'] = d[axis].where(~bad)
        offset = d[axis+'QC'].where((d.depth >= reference[0]) & (d.depth <= reference[1]),drop=True).mean('depth',skipna=True)
        d[axis+'ReferenceOffset'] = offset
        d[axis+'DeepReferenced'] = d[axis+'QC'] - offset
    d['speed'] = np.hypot(d.uDeepReferenced,d.vDeepReferenced)
    for axis in ('u','v'):
        d['d'+axis+'Dz'] = d[axis+'DeepReferenced'].differentiate('depth')
    d['shearSquared'] = d.duDz**2 + d.dvDz**2
    d['coriolis'] = 2*7.2921159e-5*np.sin(np.deg2rad(d.lat))
    if 'T' in d:
        z = d.depth.values
        index = np.flatnonzero(z >= 10)[0]
        mask = d.T.values <= d.T.values[:,index,None] - .2
        d['mldTemperature'] = ('profile',np.where(mask.any(axis=1),z[mask.argmax(axis=1)],np.nan))
    d.attrs.update(floatId=path.stem, source_file=str(path), reference_m=str(reference), pair_half_difference_threshold_ms=threshold)
    return d

def wind_rows(d):
    z=d.depth.values
    i10,i50,i100=[np.abs(z-v).argmin() for v in (10,50,100)]
    u,v=d.uQC.values,d.vQC.values
    return pd.DataFrame(dict(floatId=d.attrs['floatId'],profileIndex=d.profile.values,
        timeUTC=pd.to_datetime(d.time.values,utc=True).strftime('%Y-%m-%dT%H:%M:%SZ'),
        latitude=d.lat.values,longitude=d.lon.values,du10=u[:,i10]-u[:,i100],dv10=v[:,i10]-v[:,i100],
        du50=u[:,i50]-u[:,i100],dv50=v[:,i50]-v[:,i100]))

def wind_analysis(match, positions, output):
    t=pd.read_csv(match); p=positions
    if len(t)!=len(p) or not ((t.floatId.to_numpy()==p.floatId.to_numpy()) & (t.profileIndex.to_numpy()==p.profileIndex.to_numpy())).all():
        raise ValueError('Matched wind rows do not align with the imported float profiles.')
    if not (pd.to_datetime(t.timeUTC,utc=True).sub(pd.to_datetime(p.timeUTC,utc=True)).abs() <= pd.Timedelta(seconds=1)).all():
        raise ValueError('Matched wind timestamps do not align with profile timestamps.')
    for name in ['du10','dv10','du50','dv50']:
        if not np.allclose(t[name],p[name],equal_nan=True,rtol=1e-6,atol=1e-8):
            raise ValueError(f'Matched wind input {name} does not match current profiles.')
    a,b=np.radians(p.latitude),np.radians(t.windLatitude)
    hav=np.sin((b-a)/2)**2+np.cos(a)*np.cos(b)*np.sin(np.radians(t.windLongitude-p.longitude)/2)**2
    t['windPointDistanceKm']=12742*np.arctan2(np.sqrt(hav),np.sqrt(1-hav))
    tau=np.hypot(t.tauEast24h,t.tauNorth24h); x=t.tauEast24h/tau; y=t.tauNorth24h/tau
    for depth in (10,50):
        t[f'along{depth}']=t[f'du{depth}']*x+t[f'dv{depth}']*y
        t[f'right{depth}']=t[f'du{depth}']*y-t[f'dv{depth}']*x
    t['stress24h']=tau; t['windDirectionTowardDeg']=np.degrees(np.arctan2(t.tauEast24h,t.tauNorth24h))%360
    t['speed10']=np.hypot(t.windU,t.windV)
    t['turn10to50Deg']=np.degrees(np.arctan2(t.du10*t.dv50-t.dv10*t.du50,t.du10*t.du50+t.dv10*t.dv50))
    t['strongWind']=(tau>=.1)&np.isfinite(t.right10)&np.isfinite(t.right50)&(t.windPointDistanceKm<=100)
    t.to_csv(output/'emapex_wind_relative_first_pass.csv',index=False)
    s=t.loc[t.strongWind].sort_values(['floatId','timeUTC']).copy()
    s['when']=pd.to_datetime(s.timeUTC,utc=True)
    s['event']=((s.floatId!=s.floatId.shift()) | (s.when.diff()>pd.Timedelta(hours=36))).cumsum()
    rows=[]
    for _,e in s.groupby('event'):
        if len(e)>=3:
            rows.append(dict(floatId=e.floatId.iloc[0],startUTC=e.timeUTC.iloc[0],endUTC=e.timeUTC.iloc[-1],profiles=len(e),medianStress24h=e.stress24h.median(),medianRight10=e.right10.median(),clockwiseFraction=(e.turn10to50Deg<0).mean()))
    pd.DataFrame(rows,columns=['floatId','startUTC','endUTC','profiles','medianStress24h','medianRight10','clockwiseFraction']).to_csv(output/'emapex_wind_events_first_pass.csv',index=False)
    print(f'Matched profiles: {len(t)}; usable strong-wind profiles: {t.strongWind.sum()}; candidate events: {len(rows)}')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,default=DEFAULT_DATA); parser.add_argument('--output',type=Path,default=Path(__file__).parent/'output')
    parser.add_argument('--wind-match',type=Path,help='Profile-matched wind CSV generated by match_wind.py'); args=parser.parse_args()
    files=sorted(args.data.glob('xr_*.nc'))
    if not files: raise FileNotFoundError(f'No xr_*.nc files in {args.data}')
    args.output.mkdir(parents=True,exist_ok=True); parts=[]
    for path in files:
        print('Processing',path.name,flush=True)
        d=process(path); parts.append(wind_rows(d)); d.to_netcdf(args.output/(path.stem+'_processed.nc'))
    positions=pd.concat(parts,ignore_index=True); positions.to_csv(args.output/'emapex_wind_inputs.csv',index=False)
    if args.wind_match is not None:
        if not args.wind_match.is_file(): raise FileNotFoundError(args.wind_match)
        wind_analysis(args.wind_match,positions,args.output)
    else: print('No matched wind provided; preprocessing complete. See README for wind matching.')

if __name__=='__main__': main()
