#!/usr/bin/env python3
"""Focus-state selection from independent field stars, then two-star target fit.
Requires fit_bh001_J04C6C.py alongside this script.
"""
import argparse, json, csv, sys
from pathlib import Path
import numpy as np
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree
from scipy.optimize import least_squares
from fit_bh001_J04C6C import Grid, sha, fit

def fit_star(stamp, grid, ltv):
    x,y,z,e,cx,cy,bg=stamp
    central=grid.evaluate(np.array([cx]),np.array([cy]),cx,cy,ltv)[0]
    flux=max(1.,(z.max()-bg)/max(.01,central))
    def residual(p):
        return (p[0]+p[1]*grid.evaluate(x,y,p[2],p[3],ltv)-z)/e
    opt=least_squares(residual,[bg,flux,cx,cy],
        bounds=([-np.inf,0,cx-1.5,cy-1.5],[np.inf,np.inf,cx+1.5,cy+1.5]),
        x_scale='jac',max_nfev=100,ftol=1e-7,xtol=1e-7,gtol=1e-7)
    if not opt.success or np.any(opt.active_mask):
        raise RuntimeError('Reference fit failed or reached bound')
    return float(2*opt.cost),opt.x.tolist()

def find_reference_stamps(s,e,q,t,n,maximum=24):
    valid=np.isfinite(s)&np.isfinite(e)&(e>0)&(q==0)
    bg=np.empty(s.shape,np.float32)
    for y in range(0,s.shape[0],128):
        for x in range(0,s.shape[1],128):
            sl=np.s_[y:y+128,x:x+128]
            a=s[sl][valid[sl]]
            bg[sl]=np.median(a) if a.size else 0
    signal=np.where(valid,s-bg,-np.inf)
    snr=np.divide(signal,e,out=np.full(s.shape,-np.inf),where=valid)
    peaks=(snr>5)&(signal==maximum_filter(signal,size=5,mode='constant',cval=-np.inf))
    yy,xx=np.nonzero(peaks)
    if len(xx)<2: return []
    pts=np.column_stack((xx,yy)); tree=cKDTree(pts)
    dist,_=tree.query(pts,k=2)
    options=[]
    for i in np.argsort(snr[yy,xx])[::-1]:
        cx,cy=map(int,pts[i])
        if snr[cy,cx]<30: break
        if dist[i,1]<10 or min(np.hypot(cx-t[0],cy-t[1]),np.hypot(cx-n[0],cy-n[1]))<50: continue
        if cx<12 or cy<12 or cx+12>=s.shape[1] or cy+12>=s.shape[0]: continue
        sl=np.s_[cy-10:cy+11,cx-10:cx+11]
        y,x=np.indices((21,21),dtype=float); x+=cx-10;y+=cy-10
        rr=np.hypot(x-cx,y-cy)
        v=valid[sl]; data=s[sl]; err=e[sl]
        # Reject any flagged central pixels, including saturation; require good annulus.
        if not v[rr<=2].all(): continue
        m=(rr<=5)&v; a=(rr>=7)&(rr<=10)&v
        if m.sum()<60 or a.sum()<50: continue
        sky=float(np.median(data[a]))
        if (data[10,10]-sky)/err[10,10]<30: continue
        options.append((x[m],y[m],data[m],err[m],float(cx),float(cy),sky))
        if len(options)>=maximum: break
    return options

def choose_focus(stamps,standard,grids,ltv):
    records=[]; accepted=[]
    for stamp in stamps:
        try:
            std,_=fit_star(stamp,standard,ltv)
            scores=[fit_star(stamp,g,ltv)[0] for g in grids]
            if not np.all(np.isfinite(scores)) or std<=0: continue
            records.append(dict(x=stamp[4],y=stamp[5],n_pixels=len(stamp[0]),standard_chi2=std,
                                focus_chi2=scores,best_plane=int(np.argmin(scores))+1))
            accepted.append(stamp)
        except (RuntimeError,ValueError): continue
    if len(records)<6: raise RuntimeError(f'Only {len(records)} qualified reference stars; need >=6')
    # Fixed split based on brightness order; held-out stars never select the plane.
    train=[i for i in range(len(records)) if i%3!=2]
    hold=[i for i in range(len(records)) if i%3==2]
    ratio=np.array([np.array(r['focus_chi2'])/r['standard_chi2'] for r in records])
    score=np.median(ratio[train],axis=0)
    best=int(np.argmin(score))
    for i,r in enumerate(records): r['role']='training' if i in train else 'holdout'
    loo=[int(np.argmin(np.median(ratio[[j for j in train if j!=i]],axis=0)))+1 for i in train]
    return best,dict(reference_stars=records,n_training=len(train),n_holdout=len(hold),
                     training_median_normalized_chi2=score.tolist(),
                     holdout_median_normalized_chi2=np.median(ratio[hold],axis=0).tolist(),
                     selected_plane=best+1,at_grid_edge=best in (0,len(grids)-1),
                     holdout_median_ratio_at_selected=float(np.median(ratio[hold,best])),
                     holdout_improved_count=int(np.sum(ratio[hold,best]<1)),
                     leave_one_training_star_out_planes=loo)

def self_test():
    gx=[0,682,1365,2048,2731,3413,4096];gy=[0,682,1365,2048,2049,2731,3413,4096]
    yy,xx=np.indices((101,101));rr=((xx-50)**2+(yy-50)**2)/16
    grids=[]
    for w in (.75,.95,1.15):
        p=np.exp(-rr/(2*w*w))/(2*np.pi*w*w)
        grids.append(Grid(np.broadcast_to(p,(56,101,101)),gx,gy))
    rng=np.random.default_rng(462);stamps=[]
    for i in range(9):
        y,x=np.indices((11,11),dtype=float);x+=200+i*20;y+=100
        cx=205+i*20;cy=105;e=np.full(x.shape,3.)
        z=20+20000*grids[1].evaluate(x,y,cx+.2,cy-.2,(0,-1))+rng.normal(0,e)
        m=np.hypot(x-cx,y-cy)<=5
        stamps.append((x[m],y[m],z[m],e[m],float(cx),float(cy),20.))
    best,info=choose_focus(stamps,grids[0],grids,(0,-1))
    assert best==1 and info['n_holdout']==3 and info['holdout_median_ratio_at_selected']<1
    print('SELF-TEST PASS | correct synthetic focus plane, independent holdout')

def run(root):
    from astropy.io import fits
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    priorpath=root/'BH-001-J04-C6C/epsf_results.json'
    catpath=root/'BH-001-J04-C5B/catalog_results.json'
    prior=json.loads(priorpath.read_text());cat=json.loads(catpath.read_text())
    if sha(catpath)!=prior['input_sha256'][catpath.name]: raise ValueError('Catalog hash differs from C6C')
    out=root/'BH-001-J04-C6D';out.mkdir(exist_ok=True)
    calibrations={}; models={};standard={}
    for filt in ('F606W','F814W'):
        p=out/f'STDPBF_WFC3UV_{filt}.fits'
        digest=sha(p)
        if filt=='F814W' and digest!='43e7c858d52e87b5250983daecdd343807ef9287038d00cd5c1a556b03fd9d7d':
            raise ValueError('F814W focus cube hash differs from uploaded terminal output')
        with fits.open(p) as h:
            hdr=h[0].header;cube=h[0].data
            gx=[hdr[f'IPSFX{i:02d}'] for i in range(1,8)];gy=[hdr[f'JPSFY{i:02d}'] for i in range(1,9)]
            if cube.ndim!=4 or cube.shape[1:]!=(56,101,101) or not np.isfinite(cube).all():
                raise ValueError('Unexpected focus cube structure')
            models[filt]=[Grid(c.astype(float),gx,gy) for c in cube]
            calibrations[filt]=dict(file=p.name,sha256=digest,shape=list(cube.shape),focus_planes=cube.shape[0])
        p0=root/'BH-001-J04-C6A'/f'STDPSF_WFC3UV_{filt}.fits'
        if sha(p0)!=prior['calibration_sha256'][filt]:raise ValueError('Standard PSF checksum mismatch')
        with fits.open(p0) as h:
            hdr=h[0].header
            standard[filt]=Grid(h[0].data.astype(float),[hdr[f'IPSFX{i:02d}'] for i in range(1,8)],[hdr[f'JPSFY{i:02d}'] for i in range(1,9)])
        print(f"{filt}: {calibrations[filt]['focus_planes']} discrete focus planes, SHA256 {digest}",flush=True)
    results=[];rows=[];failures=[]
    for prev in prior['results']:
        name=prev['file'];filt=prev['filter']
        print('Selecting independent reference stars:',name,flush=True)
        try:
            p=root/'BH-001-J04-C2'/name
            if sha(p)!=prev['sha256']:raise ValueError('FLC checksum mismatch')
            dd=[d for d in cat['detections'] if d['file']==name]
            found={d['source']:d for d in dd}
            t=tuple(float(found['T00'][k]) for k in ('x','y'))
            n=tuple(float(found['N01'][k]) for k in ('x','y'))
            others=[(float(d['x']),float(d['y'])) for d in dd if d['source'] not in ('T00','N01')]
            with fits.open(p,memmap=False) as h:
                hdr=h['SCI',1].header
                if hdr['CCDCHIP']!=2 or h[0].header['FILTER']!=filt:raise ValueError('Unexpected detector/filter')
                ltv=(float(hdr['LTV1']),float(hdr['LTV2']))
                if list(ltv)!=prev['ltv']:raise ValueError('Detector offsets changed')
                s=h['SCI',1].data.astype(float);e=h['ERR',1].data.astype(float);q=h['DQ',1].data
                stamps=find_reference_stamps(s,e,q,t,n)
                best,info=choose_focus(stamps,standard[filt],models[filt],ltv)
                x0=max(0,int(np.floor(min(t[0],n[0])))-9);x1=min(s.shape[1],int(np.ceil(max(t[0],n[0])))+10)
                y0=max(0,int(np.floor(min(t[1],n[1])))-9);y1=min(s.shape[0],int(np.ceil(max(t[1],n[1])))+10)
                s=s[y0:y1,x0:x1];e=e[y0:y1,x0:x1];q=q[y0:y1,x0:x1]
                y,x=np.indices(s.shape,dtype=float);x+=x0;y+=y0
                valid=np.isfinite(s)&np.isfinite(e)&(e>0)&(q==0)
            f,pred,mask=fit(s,e,valid,x,y,t,n,others,models[filt][best],ltv)
            old=prev['empirical']
            if any(f[k]!=old[k] for k in ('n_pixels','core_n')):raise ValueError('Mismatch with C6C masks')
            shift=float(np.hypot(f['target_x']-old['target_x'],f['target_y']-old['target_y']))
            rec=dict(file=name,filter=filt,sha256=prev['sha256'],focus=info,standard=old,focused=f,
                     centroid_shift_px=shift,approximate_shift_mas=40*shift,
                     supported_by_holdout=info['holdout_median_ratio_at_selected']<1)
            results.append(rec)
            rows.append(dict(file=name,filter=filt,plane=best+1,n_training=info['n_training'],n_holdout=info['n_holdout'],
                       edge=info['at_grid_edge'],holdout_ratio=info['holdout_median_ratio_at_selected'],
                       standard_reduced_chi2=old['reduced_chi2'],focused_reduced_chi2=f['reduced_chi2'],
                       centroid_shift_px=shift,approximate_shift_mas=40*shift,
                       target_active_bounds=any(f['active_bounds'])))
            print(f"  plane {best+1}/{len(models[filt])} | refs {info['n_training']}+{info['n_holdout']} | holdout ratio {info['holdout_median_ratio_at_selected']:.3f} | target chi2/dof {old['reduced_chi2']:.2f} -> {f['reduced_chi2']:.2f}",flush=True)
        except Exception as exc:
            failures.append(dict(file=name,error=f'{type(exc).__name__}: {exc}'));print('FAILED',name,exc,flush=True)
    report=dict(experiment='BH-001-J04-C6D',expected_exposures=len(prior['results']),processed=len(results),
                calibrations=calibrations,input_hashes={p.name:sha(p) for p in (priorpath,catpath)},
                failures=failures,results=results,
                limitations=['Discrete focus plane indices are filter-specific; not physical focus in microns.',
                 'Target and neighbor excluded from focus estimation by 50 px; other field stars detected automatically, provisional isolation.',
                 'Reference selection uses local maxima and conservative DQ screening; unrecognized blends possible.',
                 'Selected plane minimizes median training chi2 ratio relative to standard ePSF. Holdout independent of choice; a ratio >=1 is not supportive.',
                 'No continuous focus interpolation; edge selections and inconsistent leave-one-out selections require scrutiny.',
                 'Target fits exploratory even when holdout fails; no astrometric precision or physical mass inferred.'])
    (out/'focus_results.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    if rows:
        with (out/'focus_summary.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
        fig,ax=plt.subplots(2,1,figsize=(12,8),layout='constrained')
        x=np.arange(len(rows));lbl=[r['file'].split('_')[0]+'\n'+r['filter'] for r in rows]
        ax[0].bar(x-.18,[r['standard_reduced_chi2'] for r in rows],.36,label='Standard')
        ax[0].bar(x+.18,[r['focused_reduced_chi2'] for r in rows],.36,label='Focus selected on references')
        ax[0].set_ylabel('Target reduced chi-square');ax[0].legend()
        ax[1].bar(x,[r['holdout_ratio'] for r in rows]);ax[1].axhline(1,color='black',ls='--')
        ax[1].set_ylabel('Holdout focused / standard chi-square')
        for a in ax:a.set_xticks(x,lbl)
        fig.suptitle('BH-001 — reference-selected focus comparison')
        fig.savefig(out/'focus_comparison.png',dpi=160);plt.close(fig)
    print(f'Processed {len(results)}/{len(prior["results"])}; failures {len(failures)}; results {out}')
    return int(bool(failures))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path.home()/'Downloads');p.add_argument('--self-test',action='store_true')
    a=p.parse_args();self_test()
    if not a.self_test:sys.exit(run(a.root.expanduser().resolve()))
