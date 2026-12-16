import json, csv, argparse
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('inspection',type=Path);p.add_argument('--out',type=Path,default=Path('BH-001-J04-C5B'));a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
records=json.loads(a.inspection.read_text())['results']
expt=dict(zip(['f6q','f7q','fbq','fcq','fdq','feq','ffq','fgq','fkq'],[75,75,75,75,75,75,60,60,120]))
frames=[]
for r in records:
    peaks=sorted(r['candidate_stellar_peaks'],key=lambda s:s['distance_from_wcs_px'])
    if not peaks or peaks[0]['distance_from_wcs_px']>1: raise ValueError('Target association failed: '+r['file'])
    xy=np.array([[s['x'],s['y']] for s in peaks]); frames.append((r,peaks,xy-xy[0]))
# Seed from the exposure with the most detections; then add unmatched candidates.
seed=max(range(len(frames)),key=lambda i:len(frames[i][1])); centers=[v.copy() for v in frames[seed][2]]
for r,peaks,xy in frames:
    for v in xy:
        if min(np.linalg.norm(v-c) for c in centers)>0.8: centers.append(v.copy())
centers=np.array(centers); neighbor=1+np.argmin(np.linalg.norm(centers[1:]-[4.3,8.5],axis=1)); ids=['T00' if i==0 else 'N01' if i==neighbor else f'R{i:02d}' for i in range(len(centers))]
rows=[]
for r,peaks,xy in frames:
    cost=np.linalg.norm(xy[:,None,:]-centers[None,:,:],axis=2)
    # Dummy columns permit unmatched detections without forcing bad matches.
    cost=np.concatenate([np.where(cost<=.8,cost,1e6),np.full((len(xy),len(xy)),.801)],axis=1)
    ii,jj=linear_sum_assignment(cost)
    for i,j in zip(ii,jj):
        s=peaks[i]; key=r['file'].split('_')[0][-3:]; seconds=expt[key]
        rows.append(dict(file=r['file'],filter=r['filter'],source=ids[j] if j<len(ids) else 'UNMATCHED',x=s['x'],y=s['y'],dx=float(xy[i,0]),dy=float(xy[i,1]),flux_estimate=s['flux_estimate'],exposure_s=seconds,flux_per_s=s['flux_estimate']/seconds,match_distance_px=float(cost[i,j]) if j<len(ids) else None))
summary=[]
for name in ids:
    for filt in ['F606W','F814W','ALL']:
        rr=[r for r in rows if r['source']==name and (filt=='ALL' or r['filter']==filt)]
        if not rr: continue
        v=np.array([[r['dx'],r['dy']] for r in rr]); f=np.array([r['flux_per_s'] for r in rr]); med=np.median(v,axis=0)
        summary.append(dict(source=name,filter=filt,n=len(rr),median_dx=float(med[0]),median_dy=float(med[1]),median_separation_px=float(np.median(np.linalg.norm(v,axis=1))),radial_rms_about_median_px=float(np.sqrt(np.mean(np.sum((v-med)**2,axis=1)))) if len(rr)>1 else None,median_flux_per_s=float(np.median(f)) if filt!='ALL' else None,flux_fractional_sample_std=float(np.std(f,ddof=1)/np.mean(f)) if len(rr)>1 and filt!='ALL' else None))
for filename,data in [('stellar_catalog.csv',rows),('source_summary.csv',summary)]:
    with (a.out/filename).open('w',newline='') as f: w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
(a.out/'catalog_results.json').write_text(json.dumps(dict(experiment='BH-001-J04-C5-B',seed=frames[seed][0]['file'],match_radius_px=.8,exposures=len(frames),summary=summary,detections=rows,limitations=['Target-relative translation only; no distortion or rotation correction','T00 is a positional candidate, not independently confirmed','T00 relative scatter is zero by construction','Exposure durations from prior acquisition record, not reread from FITS','DAOStarFinder flux is preliminary','Single epoch; no temporal lensing inference']),indent=2,allow_nan=False))
fig,ax=plt.subplots(figsize=(8,8))
for filt,marker in [('F606W','o'),('F814W','x')]:
    rr=[r for r in rows if r['filter']==filt];ax.scatter([r['dx'] for r in rr],[r['dy'] for r in rr],marker=marker,label=filt,alpha=.7)
for name,c in zip(ids,centers): ax.annotate(name,c,xytext=(5,5),textcoords='offset points')
ax.set(xlabel='Detector x relative to T00 (px)',ylabel='Detector y relative to T00 (px)',title='BH-001: preliminary cross-exposure source associations');ax.set_aspect('equal');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(a.out/'stellar_catalog.png',dpi=160);plt.close(fig)
print('Exposures:',len(frames),'Detections:',len(rows),'Unmatched:',sum(r['source']=='UNMATCHED' for r in rows))
for s in summary:
    if s['filter']=='ALL': print(s['source'],s['n'],'/',len(frames),'separation:',round(s['median_separation_px'],3))
print('Results:',a.out.resolve())
