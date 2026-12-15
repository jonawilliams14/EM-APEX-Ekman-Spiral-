"""Bootstrap contemporaneous candidate events as temporal clusters, not profiles."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent

def mean_finite(x,axis=0):
    good=np.isfinite(x); n=good.sum(axis=axis)
    return np.divide(np.where(good,x,0).sum(axis=axis),n,out=np.full(n.shape,np.nan,dtype=float),where=n>0)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,default=ROOT/'output'); p.add_argument('--output',type=Path,default=ROOT/'bootstrap_output')
    p.add_argument('--iterations',type=int,default=2000); p.add_argument('--seed',type=int,default=12345)
    p.add_argument('--max-depth',type=float,default=500); p.add_argument('--min-profiles',type=int,default=2)
    p.add_argument('--min-clusters',type=int,default=5)
    p.add_argument('--reference',type=float,default=100,help='Reference depth in meters')
    p.add_argument('--common-references',type=float,nargs='*',default=[],help='Require valid velocity at all these reference depths for paired comparison')
    p.add_argument('--float-ids',nargs='+',default=None,help='Analyze only these floats from a shared input directory')
    a=p.parse_args()
    if a.iterations<100 or a.min_profiles<1 or a.min_clusters<2: p.error('Use at least 100 iterations, 1 profile and 2 clusters.')
    a.output.mkdir(parents=True,exist_ok=True)
    events=pd.read_csv(a.input/'emapex_wind_events_first_pass.csv')
    if a.float_ids is not None:
        events=events[events.floatId.isin(a.float_ids)].copy()
    if events.empty: raise ValueError('No candidate events for the selected floats.')
    events['start']=pd.to_datetime(events.startUTC,utc=True); events['end']=pd.to_datetime(events.endUTC,utc=True)
    events=events.sort_values(['start','end']).reset_index(drop=True)
    # Overlapping intervals across all platforms form one conservative temporal cluster.
    labels=[]; cluster=-1; latest=None
    for row in events.itertuples():
        if latest is None or row.start>latest: cluster+=1; latest=row.end
        else: latest=max(latest,row.end)
        labels.append(cluster+1)
    events['cluster']=labels
    profiles=pd.read_csv(a.input/'emapex_wind_relative_first_pass.csv')
    if a.float_ids is not None:
        profiles=profiles[profiles.floatId.isin(a.float_ids)].copy()
    profiles['when']=pd.to_datetime(profiles.timeUTC,utc=True)
    profiles['strongWind']=profiles.strongWind.astype(str).str.lower().eq('true')
    pairs=[]; event_meta=[]; depth=np.arange(0,a.max_depth+1,2.0)
    for fid,ev in events.groupby('floatId',sort=False):
        with xr.open_dataset(a.input/(fid+'_processed.nc')) as src:
            d=src[['uQC','vQC']].load()
        z=d.depth.values
        # Map to 2 m target depths only when an original bin lies within 1.01 m.
        # Missing data stay missing; do not bridge gaps by interpolating velocity.
        nearest=np.abs(z[:,None]-depth[None,:]).argmin(axis=0)
        close=np.abs(z[nearest]-depth)<=1.01
        t=profiles[(profiles.floatId==fid)&profiles.strongWind].copy().set_index('profileIndex')
        ref=np.abs(z-a.reference).argmin()
        if abs(z[ref]-a.reference)>2: raise ValueError(f'{fid}: no reference bin within 2 m of {a.reference}')
        common=[np.abs(z-v).argmin() for v in a.common_references]
        if any(abs(z[i]-v)>2 for i,v in zip(common,a.common_references)): raise ValueError(f'{fid}: missing common reference depth')
        for row in ev.itertuples():
            q=t[(t.when>=row.start)&(t.when<=row.end)]
            ix=q.index.to_numpy(dtype=int)-1
            norm=np.hypot(q.tauEast24h.to_numpy(),q.tauNorth24h.to_numpy())
            valid=np.isfinite(norm)&(norm>0)&(ix>=0)&(ix<d.sizes['profile'])
            if common:
                in_bounds=np.clip(ix,0,d.sizes['profile']-1)
                valid &= np.isfinite(d.uQC.values[in_bounds][:,common]).all(axis=1)&np.isfinite(d.vQC.values[in_bounds][:,common]).all(axis=1)
            q=q.iloc[np.flatnonzero(valid)]; ix=ix[valid]; norm=norm[valid]
            if not len(ix): continue
            u=d.uQC.values[ix,:]-d.uQC.values[ix,ref,None]; v=d.vQC.values[ix,:]-d.vQC.values[ix,ref,None]
            x=q.tauEast24h.to_numpy()[:,None]/norm[:,None]; y=q.tauNorth24h.to_numpy()[:,None]/norm[:,None]
            along=u*x+v*y; right=u*y-v*x  # right = east*sin(theta) - north*cos(theta)
            ok=np.isfinite(along)&np.isfinite(right); count=ok.sum(axis=0)
            aa=mean_finite(np.where(ok,along,np.nan)); rr=mean_finite(np.where(ok,right,np.nan))
            aa[count<a.min_profiles]=np.nan; rr[count<a.min_profiles]=np.nan
            aa=aa[nearest]; rr=rr[nearest]; count=count[nearest]
            aa[~close]=np.nan; rr[~close]=np.nan; count[~close]=0
            pairs.append((row.cluster,aa,rr,count)); event_meta.append(dict(floatId=fid,startUTC=row.startUTC,endUTC=row.endUTC,cluster=row.cluster,selected_profiles=len(ix),maximum_profiles_at_depth=int(count.max())))
    if not pairs: raise ValueError('No usable candidate profiles found.')
    ids=sorted(set(x[0] for x in pairs)); ca=[]; cr=[]
    for cid in ids:
        members=[x for x in pairs if x[0]==cid]
        ca.append(mean_finite(np.stack([x[1] for x in members])))
        cr.append(mean_finite(np.stack([x[2] for x in members])))
    ca=np.stack(ca); cr=np.stack(cr); n=np.isfinite(ca).sum(axis=0)
    rng=np.random.default_rng(a.seed); draws=rng.integers(0,len(ids),size=(a.iterations,len(ids)))
    # Percentile intervals are pointwise and use paired cluster draws at all depths.
    ba=np.stack([mean_finite(ca[index]) for index in draws]); br=np.stack([mean_finite(cr[index]) for index in draws])
    np.savez_compressed(a.output/'bootstrap_replicates.npz',depth=depth,along=ba,right=br,cluster_ids=np.array(ids),seed=a.seed,reference=a.reference)
    with np.errstate(all='ignore'):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            alo,ahi=np.nanpercentile(ba,[2.5,97.5],axis=0); rlo,rhi=np.nanpercentile(br,[2.5,97.5],axis=0)
    ma=mean_finite(ca); mr=mean_finite(cr); insufficient=n<a.min_clusters
    for x in (ma,mr,alo,ahi,rlo,rhi): x[insufficient]=np.nan
    out=pd.DataFrame(dict(depth_m=depth,clusters=n,mean_along=ma,along_lo=alo,along_hi=ahi,mean_right=mr,right_lo=rlo,right_hi=rhi))
    out.to_csv(a.output/'bootstrap_depth_summary.csv',index=False)
    pd.DataFrame(event_meta).to_csv(a.output/'candidate_cluster_membership.csv',index=False)
    display=out[(out.depth_m>=0)&(out.depth_m<=a.max_depth)]
    fig,ax=plt.subplots(1,3,figsize=(12,6),sharey=True,layout='constrained')
    for j,(name,color) in enumerate([('along','#166a8f'),('right','#d37b30')]):
        ax[j].fill_betweenx(display.depth_m,display[name+'_lo'],display[name+'_hi'],alpha=.23,color=color,label='95% pointwise interval')
        ax[j].plot(display['mean_'+name],display.depth_m,color=color,lw=2,label='Equal-cluster mean')
        ax[j].axvline(0,color='.5',lw=.7); ax[j].set_xlabel(name.capitalize()+' wind (m s⁻¹)'); ax[j].grid(alpha=.2)
    ax[0].set_ylabel('Depth (m)'); ax[0].set_ylim(a.max_depth,0); ax[0].legend(frameon=False,fontsize=8)
    ax[2].plot(display.clusters,display.depth_m,color='#347d68'); ax[2].axvline(a.min_clusters,color='.5',ls='--'); ax[2].set_xlabel('Contributing temporal clusters'); ax[2].grid(alpha=.2)
    fig.suptitle('Wind-relative velocity differences: temporal-cluster bootstrap\n'
                 f'{len(ids)} clusters; {a.iterations} resamples; seed {a.seed}; {a.reference:g} m reference; exploratory, not isolated Ekman flow',fontsize=11)
    fig.savefig(a.output/'bootstrap_profiles.png',dpi=200,bbox_inches='tight'); fig.savefig(a.output/'bootstrap_profiles.pdf',bbox_inches='tight'); plt.close(fig)
    print(f'{len(pairs)} float events; {len(ids)} overlapping-time clusters; {len(profiles)} profile records. Output: {a.output}')

if __name__=='__main__': main()
