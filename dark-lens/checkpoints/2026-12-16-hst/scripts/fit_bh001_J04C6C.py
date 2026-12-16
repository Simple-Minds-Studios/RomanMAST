#!/usr/bin/env python3
"""BH-001 J04-C6C: standard empirical UVIS2 ePSF, two-source fit."""
import argparse, hashlib, json, csv, sys
from pathlib import Path
import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import least_squares

def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

class Grid:
    def __init__(self,cube,gx,gy):
        self.gx=np.asarray(gx,float); self.gy=np.asarray(gy,float)
        if cube.shape!=(56,101,101) or not np.isfinite(cube).all():
            raise ValueError('Bad STDPSF cube')
        if not(np.all(np.diff(self.gx)>0) and np.all(np.diff(self.gy)>0)):
            raise ValueError('Invalid grid')
        # UVIS2 is the first four rows, seven planes per row.
        off=np.arange(101)/4-12.5
        self.splines=[RectBivariateSpline(off,off,p) for p in cube[:28]]
    def weights(self,px,py):
        gx,gy=self.gx,self.gy[:4]
        if not(gx[0]<=px<=gx[-1] and gy[0]<=py<=gy[-1]):
            raise ValueError('Physical point outside UVIS2 grid')
        i=int(np.clip(np.searchsorted(gx,px)-1,0,len(gx)-2))
        j=int(np.clip(np.searchsorted(gy,py)-1,0,len(gy)-2))
        a=(px-gx[i])/(gx[i+1]-gx[i]); b=(py-gy[j])/(gy[j+1]-gy[j])
        return [(7*j+i,(1-a)*(1-b)),(7*j+i+1,a*(1-b)),
                (7*(j+1)+i,(1-a)*b),(7*(j+1)+i+1,a*b)]
    def evaluate(self,x,y,cx,cy,ltv):
        # STDPSF fiducials use 1-based detector coordinates; local indices are 0-based.
        px=cx+1-ltv[0]; py=cy+1-ltv[1]
        dx=x-cx; dy=y-cy
        inside=(np.abs(dx)<=12.5)&(np.abs(dy)<=12.5)
        val=np.zeros_like(dx,dtype=float)
        for k,w in self.weights(px,py):
            if w:
                val[inside]+=w*self.splines[k].ev(dy[inside],dx[inside])
        return val

def model(p,x,y,g,ltv):
    bg,ft,tx,ty,fn,nx,ny=p
    return bg+ft*g.evaluate(x,y,tx,ty,ltv)+fn*g.evaluate(x,y,nx,ny,ltv)

def fit(s,e,valid,x,y,t,n,others,g,ltv):
    rt=np.hypot(x-t[0],y-t[1]); rn=np.hypot(x-n[0],y-n[1])
    clean=valid.copy()
    for cx,cy in others: clean &= np.hypot(x-cx,y-cy)>4
    core=clean&(rt<=4)
    joint=clean&((rt<=7)|(rn<=7))
    if core.sum()<20 or joint.sum()<65 or (joint&(rn<=3)).sum()<12:
        raise ValueError('Insufficient valid pixels')
    bgmask=joint&(rt>4)&(rn>4)
    bg=float(np.median(s[bgmask] if bgmask.any() else s[joint]))
    def flux_guess(c,r):
        peak=max(1.,float(np.max(s[clean&(r<=2)])-bg))
        q=g.evaluate(np.array([c[0]]),np.array([c[1]]),*c,ltv)[0]
        return peak/max(q,0.01)
    p0=[bg,flux_guess(t,rt),*t,flux_guess(n,rn),*n]
    lo=[-np.inf,0,t[0]-1.8,t[1]-1.8,0,n[0]-1.8,n[1]-1.8]
    hi=[np.inf,np.inf,t[0]+1.8,t[1]+1.8,np.inf,n[0]+1.8,n[1]+1.8]
    xx,yy,z,err=x[joint],y[joint],s[joint],e[joint]
    candidates=[]
    for offset in (0.,0.25,-0.25):
        p=p0.copy()
        for i in (2,3,5,6): p[i]+=offset
        r=least_squares(lambda v:(model(v,xx,yy,g,ltv)-z)/err,
                        p,bounds=(lo,hi),x_scale='jac',max_nfev=300,
                        ftol=1e-9,xtol=1e-9,gtol=1e-9)
        candidates.append(r)
    ok=[r for r in candidates if r.success]
    if not ok: raise RuntimeError('All starts failed')
    r=min(ok,key=lambda v:v.cost)
    p=r.x; pred=model(p,x,y,g,ltv)
    chi=float(2*r.cost); nc=int(core.sum()); nj=int(joint.sum())
    return dict(target_x=float(p[2]),target_y=float(p[3]),
                neighbor_x=float(p[5]),neighbor_y=float(p[6]),
                target_flux=float(p[1]),neighbor_flux=float(p[4]),background=float(p[0]),
                target_detector_xy=[float(p[2]+1-ltv[0]),float(p[3]+1-ltv[1])],
                target_grid_weights=g.weights(p[2]+1-ltv[0],p[3]+1-ltv[1]),
                n_pixels=nj,n_parameters=7,chi2=chi,reduced_chi2=chi/(nj-7),
                aic_proxy=chi+14,core_n=nc,
                core_weighted_rms=float(np.sqrt(np.mean(((s[core]-pred[core])/e[core])**2))),
                active_bounds=r.active_mask.tolist(),
                start_chi2=[float(2*v.cost) for v in candidates],
                start_converged=[bool(v.success) for v in candidates]),pred,joint

def self_test():
    gx=np.array([0,682,1365,2048,2731,3413,4096])
    gy=np.array([0,682,1365,2048,2049,2731,3413,4096])
    yy,xx=np.indices((101,101)); rr=((xx-50)**2+(yy-50)**2)/16
    cube=np.stack([np.exp(-rr/(2*(0.75+0.01*i)**2))/(2*np.pi*(0.75+0.01*i)**2) for i in range(56)])
    g=Grid(cube,gx,gy)
    assert abs(sum(w for _,w in g.weights(800,900))-1)<1e-12
    assert g.weights(682,682)[-1]==(8,1.0)
    y,x=np.indices((32,32),dtype=float); x+=700; y+=800
    t=(711.3,809.7); n=(715.65,818.23); ltv=(0.,-1.)
    p=[20,18000,*t,25000,*n]; e=np.full(x.shape,3.)
    s=model(p,x,y,g,ltv)+np.random.default_rng(462).normal(0,e)
    f,_,_=fit(s,e,np.ones(x.shape,bool),x,y,t,n,[],g,ltv)
    err=np.hypot(f['target_x']-t[0],f['target_y']-t[1])
    assert err<.02, err
    print(f'SELF-TEST PASS | synthetic target error {err:.6f} px (not HST accuracy)')

def run(root):
    from astropy.io import fits
    import astropy, scipy, matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    auditpath=root/'BH-001-J04-C6B/detector_audit.json'
    priorpath=root/'BH-001-J04-C5C/psf_results.json'
    catpath=root/'BH-001-J04-C5B/catalog_results.json'
    audit=json.loads(auditpath.read_text()); prior=json.loads(priorpath.read_text())
    catalog=json.loads(catpath.read_text())
    catkey='BH-001-J04-C5B/catalog_results.json'
    if sha(catpath)!=prior['input_hashes'][catkey]:
        raise ValueError('Catalog differs from C5C; cannot compare same masks')
    grids={}; hashes={}
    for rec in audit['calibration']:
        path=root/'BH-001-J04-C6A'/rec['file']
        if sha(path)!=rec['sha256']: raise ValueError('Calibration SHA256 mismatch: '+path.name)
        with fits.open(path) as h:
            hdr=h[0].header
            gx=[hdr[f'IPSFX{i:02d}'] for i in range(1,8)]
            gy=[hdr[f'JPSFY{i:02d}'] for i in range(1,9)]
            filt=path.stem.split('_')[-1]
            grids[filt]=Grid(h[0].data.astype(float),gx,gy)
            hashes[filt]=rec['sha256']
    if set(grids)!={'F606W','F814W'}: raise ValueError('Both calibration filters needed')
    audits={(r['file'],r['science_extension']):r for r in audit['exposures']}
    out=root/'BH-001-J04-C6C'; out.mkdir(exist_ok=True)
    results=[]; rows=[]; failures=[]
    for prev in prior['results']:
        name=prev['file']
        try:
            path=root/'BH-001-J04-C2'/name
            if sha(path)!=prev['sha256']: raise ValueError('FLC hash differs from C5C')
            ext=prev['science_extension']; a=audits[(name,ext)]
            filt=prev['filter']
            detections=[d for d in catalog['detections'] if d['file']==name]
            found={d['source']:d for d in detections}
            t=tuple(float(found['T00'][k]) for k in ('x','y'))
            n=tuple(float(found['N01'][k]) for k in ('x','y'))
            if list(t)!=prev['target_catalog_xy'] or list(n)!=prev['neighbor_catalog_xy']:
                raise ValueError('Catalog seeds differ from C5C')
            others=[(float(d['x']),float(d['y'])) for d in detections if d['source'] not in ('T00','N01')]
            with fits.open(path,memmap=False) as h:
                hdr=h['SCI',ext].header
                if hdr['CCDCHIP']!=2 or a['ccdchip']!=2 or h[0].header['FILTER']!=filt:
                    raise ValueError('Unexpected chip or filter')
                if any(float(hdr.get(k,0))!=v for k,v in [('LTM1_1',1),('LTM2_2',1),('LTM1_2',0),('LTM2_1',0)]):
                    raise ValueError('Non-unit LTM')
                ltv=(float(hdr['LTV1']),float(hdr['LTV2']))
                if ltv!=(a['LTV1'],a['LTV2']): raise ValueError('LTV differs from audit')
                sci=h['SCI',ext].data; err=h['ERR',ext].data; dq=h['DQ',ext].data
                x0=max(0,int(np.floor(min(t[0],n[0])))-9); x1=min(sci.shape[1],int(np.ceil(max(t[0],n[0])))+10)
                y0=max(0,int(np.floor(min(t[1],n[1])))-9); y1=min(sci.shape[0],int(np.ceil(max(t[1],n[1])))+10)
                s=sci[y0:y1,x0:x1].astype(float); e=err[y0:y1,x0:x1].astype(float); q=dq[y0:y1,x0:x1]
            y,x=np.indices(s.shape,dtype=float); x+=x0;y+=y0
            valid=np.isfinite(s)&np.isfinite(e)&(e>0)&(q==0)
            f,pred,mask=fit(s,e,valid,x,y,t,n,others,grids[filt],ltv)
            m=prev['models']['double_moffat']; g=prev['models']['double_gaussian']
            if any(f[k]!=m[k] or f[k]!=g[k] for k in ('n_pixels','core_n')):
                raise ValueError('Pixel mask cardinality differs from C5C')
            shift=float(np.hypot(f['target_x']-m['target_x'],f['target_y']-m['target_y']))
            rec=dict(file=name,filter=filt,sha256=prev['sha256'],calibration_sha256=hashes[filt],ltv=ltv,
                     empirical=f,moffat=m,gaussian=g,moffat_to_empirical_px=shift,
                     approximate_moffat_to_empirical_mas=shift*40,
                     delta_aic_proxy=f['aic_proxy']-m['aic_proxy'])
            results.append(rec)
            rows.append(dict(file=name,filter=filt,
                moffat_reduced_chi2=m['reduced_chi2'],empirical_reduced_chi2=f['reduced_chi2'],
                moffat_core_rms=m['core_weighted_rms'],empirical_core_rms=f['core_weighted_rms'],
                moffat_to_empirical_px=shift,approximate_shift_mas=shift*40,
                delta_aic_proxy=rec['delta_aic_proxy'],active_bounds=any(f['active_bounds'])))
            fig,ax=plt.subplots(1,3,figsize=(12,4),layout='constrained')
            extent=[x.min()-.5,x.max()+.5,y.min()-.5,y.max()+.5]
            scale=max(float(np.median(e[valid])),1e-9); bg=f['background']
            ax[0].imshow(np.where(valid,np.arcsinh((s-bg)/scale),np.nan),origin='lower',extent=extent,cmap='gray')
            ax[1].imshow(np.arcsinh((pred-bg)/scale),origin='lower',extent=extent,cmap='gray')
            im=ax[2].imshow(np.where(mask,(s-pred)/e,np.nan),origin='lower',extent=extent,cmap='RdBu_r',vmin=-8,vmax=8)
            for a0,lab in zip(ax,['SCI','Empirical two-star model','Residual / ERR']):
                a0.set_title(lab); a0.plot(f['target_x'],f['target_y'],'+',color='orange')
            fig.colorbar(im,ax=ax[2]);fig.suptitle(name+' '+filt)
            fig.savefig(out/(path.stem+'_epsf.png'),dpi=140);plt.close(fig)
            print(f"{name} {filt} | chi2/dof {m['reduced_chi2']:.2f} → {f['reduced_chi2']:.2f} | shift {shift:.5f} px",flush=True)
        except Exception as exc:
            failures.append(dict(file=name,error=f'{type(exc).__name__}: {exc}'))
            print('FAILED',name,exc,flush=True)
    report=dict(experiment='BH-001-J04-C6C',expected_exposures=len(prior['results']),processed=len(results),failures=failures,
        input_sha256={p.name:sha(p) for p in (auditpath,priorpath,catpath)},calibration_sha256=hashes,
        versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,astropy=astropy.__version__),
        limitations=['Standard library ePSF, not exposure-specific focus model.',
          'Physical grid convention: FITS 1-based coordinates minus LTV for unit LTM. UVIS2 only.',
          'Bilinear spatial and bicubic offset interpolation; ePSF already encodes pixel response, not integrated again.',
          'Masks reconstructed from identical catalog and science hashes; counts checked against C5C.',
          'Same-epoch detector positions, not astrometric microlensing. Approximate angular conversion only.',
          'Other stars, focus, residual distortion and ERR correlations may affect measurements. No calibrated uncertainties.'],
        results=results)
    (out/'epsf_results.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    if rows:
        with (out/'epsf_summary.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
        fig,ax=plt.subplots(2,1,figsize=(11,8),layout='constrained')
        xx=np.arange(len(rows))
        ax[0].bar(xx-.18,[r['moffat_reduced_chi2'] for r in rows],.36,label='Double Moffat')
        ax[0].bar(xx+.18,[r['empirical_reduced_chi2'] for r in rows],.36,label='Empirical ePSF')
        ax[0].set_ylabel('Reduced chi-square');ax[0].legend()
        ax[1].bar(xx,[r['moffat_to_empirical_px'] for r in rows]);ax[1].set_ylabel('Centroid difference (px)')
        for a0 in ax:a0.set_xticks(xx,[r['file'].split('_')[0]+'\n'+r['filter'] for r in rows])
        fig.suptitle('BH-001 — matched-mask empirical PSF comparison')
        fig.savefig(out/'epsf_comparison.png',dpi=160);plt.close(fig)
    print(f'Processed {len(results)}/{len(prior["results"])}; failures {len(failures)}. Results: {out}')
    return int(bool(failures))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path.home()/'Downloads')
    p.add_argument('--self-test',action='store_true')
    a=p.parse_args(); self_test()
    if not a.self_test: sys.exit(run(a.root.expanduser().resolve()))
