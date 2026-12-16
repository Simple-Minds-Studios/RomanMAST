#!/usr/bin/env python3
"""BH-001 J04-C7B: UVIS2 STDGDC forward/inverse correction and field-star catalog."""
import argparse, csv, json, sys
from pathlib import Path
import numpy as np
from fit_bh001_J04C6C import Grid, sha
from fit_bh001_J04C6D import find_reference_stamps, fit_star

def bilinear(image,x,y):
    """Zero-based NumPy index coordinates, no extrapolation."""
    if not (np.isfinite(x) and np.isfinite(y) and 0<=x<image.shape[1]-1 and 0<=y<image.shape[0]-1):
        raise ValueError('Outside valid interpolation grid')
    i,j=int(np.floor(x)),int(np.floor(y))
    a,b=x-i,y-j
    z=np.asarray(image[j:j+2,i:i+2],float)
    if not np.isfinite(z).all():raise ValueError('Nonfinite map values')
    return float((1-b)*((1-a)*z[0,0]+a*z[0,1])+b*((1-a)*z[1,0]+a*z[1,1]))

def correct(maps,x,y,ltv):
    # Logical image, zero-based -> physical detector, 1-based -> map array index.
    rx=x+1-ltv[0];ry=y+1-ltv[1]
    if not(1<=rx<=4096 and 1<=ry<=2048):
        raise ValueError('Point outside UVIS2 abutted physical frame')
    fx,fy,ix,iy,invltv=maps
    cx=bilinear(fx,rx-1,ry-1);cy=bilinear(fy,rx-1,ry-1)
    # Appendix G, ISR 2022-05: inverse zero-based index = corrected + LTV - 1.
    bx=bilinear(ix,cx+invltv[0]-1,cy+invltv[1]-1)
    by=bilinear(iy,cx+invltv[0]-1,cy+invltv[1]-1)
    err=float(np.hypot(bx-rx,by-ry))
    return dict(raw_x=float(x),raw_y=float(y),detector_x=float(rx),detector_y=float(ry),
                corrected_x=cx,corrected_y=cy,roundtrip_px=err,
                roundtrip_pass=err<=0.05)

def self_test():
    y,x=np.indices((80,80),dtype=float)
    # Analytic translation and inverse; includes science and inverse-map LTV.
    fx=x+1+2;fy=y+1+3;ix=x+1-5-2;iy=y+1-6-3
    r=correct((fx,fy,ix,iy,(5,6)),20.25,30.75,(0,-1))
    assert r['roundtrip_px']<1e-10 and abs(r['corrected_x']-23.25)<1e-10
    print('SELF-TEST PASS | bilinear mapping and offset-aware roundtrip')

def run(root,limit):
    from astropy.io import fits
    from astropy.wcs import WCS
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    priorpath=root/'BH-001-J04-C6D/focus_results.json'
    auditpath=root/'BH-001-J04-C6B/detector_audit.json'
    prior=json.loads(priorpath.read_text());aud=json.loads(auditpath.read_text())
    audits={r['file']:r for r in aud['exposures']}
    out=root/'BH-001-J04-C7B';out.mkdir(exist_ok=True)
    source=root/'BH-001-J04-C7A'
    handles={};maps={};calibration={};grids={}
    results=[];rows=[];failures=[]
    try:
        for filt in ('F606W','F814W'):
            p=source/f'STDGDC_WFC3UV_{filt}.fits'
            if not p.exists():raise FileNotFoundError(f'{p}: complete C7A downloads first')
            checksum=sha(p); h=fits.open(p,memmap=True);handles[filt]=h
            if len(h)!=6 or any(h[i].data is None for i in range(1,6)):
                raise ValueError(f'{p.name}: expected primary and five map extensions')
            fx,fy,area,ix,iy=[h[i].data for i in range(1,6)]
            if fx.shape!=(4096,4096) or fy.shape!=fx.shape or area.shape!=fx.shape or ix.shape!=iy.shape:
                raise ValueError(f'{p.name}: unexpected STDGDC shapes')
            invltv=tuple(float(h[4].header[k]) for k in ('LTV1','LTV2'))
            if invltv!=tuple(float(h[5].header[k]) for k in ('LTV1','LTV2')):
                raise ValueError('Inverse headers differ')
            maps[filt]=(fx,fy,ix,iy,invltv)
            calibration[filt]=dict(file=p.name,sha256=checksum,bytes=p.stat().st_size,
                extensions=[dict(index=i,name=h[i].name,shape=list(h[i].data.shape),
                           ltv=[h[i].header.get('LTV1'),h[i].header.get('LTV2')]) for i in range(1,6)])
            pf=root/'BH-001-J04-C6D'/f'STDPBF_WFC3UV_{filt}.fits'
            if sha(pf)!=prior['calibrations'][filt]['sha256']:raise ValueError('Focus cube hash mismatch')
            with fits.open(pf,memmap=True) as fh:
                hdr=fh[0].header;gx=[hdr[f'IPSFX{i:02d}'] for i in range(1,8)];gy=[hdr[f'JPSFY{i:02d}'] for i in range(1,9)]
                planes=sorted({r['focus']['selected_plane'] for r in prior['results'] if r['filter']==filt})
                for plane in planes:
                    grids[(filt,plane)]=Grid(fh[0].data[plane-1].astype(float),gx,gy)
            print(f'{filt}: map verified structurally; inverse LTV {invltv}; SHA256 {checksum}',flush=True)
        (out/'distortion_calibration_audit.json').write_text(json.dumps(calibration,indent=2))
        for prev in prior['results']:
            name=prev['file'];filt=prev['filter']
            try:
                p=root/'BH-001-J04-C2'/name
                if sha(p)!=prev['sha256']:raise ValueError('Science hash mismatch')
                a=audits[name];ltv=(a['LTV1'],a['LTV2'])
                plane=prev['focus']['selected_plane'];g=grids[(filt,plane)]
                f=prev['focused'];t=(f['target_x'],f['target_y']);n=(f['neighbor_x'],f['neighbor_y'])
                with fits.open(p,memmap=False) as h:
                    hdr=h['SCI',1].header
                    if hdr['CCDCHIP']!=2 or h[0].header['FILTER']!=filt:raise ValueError('Unexpected chip/filter')
                    if tuple(float(hdr[k]) for k in ('LTV1','LTV2'))!=ltv:raise ValueError('LTV mismatch')
                    if any(float(hdr.get(k,0))!=v for k,v in [('LTM1_1',1),('LTM2_2',1),('LTM1_2',0),('LTM2_1',0)]):raise ValueError('Non-unit LTM')
                    s=h['SCI',1].data.astype(float);e=h['ERR',1].data.astype(float);q=h['DQ',1].data
                    wcs=WCS(hdr,fobj=h)
                    stamps=find_reference_stamps(s,e,q,t,n,maximum=limit)
                    def row(kind,x,y,flux,chi2,n_pixels,seed=None):
                        rr=correct(maps[filt],x,y,ltv)
                        # Approximate WCS only used for future catalog matching, NOT for distortion correction.
                        ra,dec=wcs.all_pix2world([[x,y]],0)[0]
                        if not np.isfinite([ra,dec]).all():raise ValueError('Bad WCS coordinate')
                        rr.update(file=name,filter=filt,source=kind,focus_plane=plane,
                                  flux=float(flux),chi2=float(chi2),n_pixels=int(n_pixels),
                                  wcs_ra_deg=float(ra),wcs_dec_deg=float(dec))
                        if seed is not None:rr.update(seed_x=seed[0],seed_y=seed[1])
                        return rr
                    field=[];rejected=[]
                    target=row('T00',*t,f['target_flux'],f['chi2'],f['n_pixels'])
                    neighbor=row('N01',*n,f['neighbor_flux'],f['chi2'],f['n_pixels'])
                    for i,stamp in enumerate(stamps):
                        try:
                            chi,pars=fit_star(stamp,g,ltv)
                            field.append(row(f'F{i+1:03d}',pars[2],pars[3],pars[1],chi,len(stamp[0]),(stamp[4],stamp[5])))
                        except Exception as ex:rejected.append(dict(seed_x=stamp[4],seed_y=stamp[5],error=str(ex)))
                allrows=[target,neighbor]+field
                errors=[r['roundtrip_px'] for r in allrows]
                rec=dict(file=name,filter=filt,focus_plane=plane,
                         holdout_focus_supported=prev['supported_by_holdout'],
                         target=target,neighbor=neighbor,field=field,rejected=rejected,
                         roundtrip_median_px=float(np.median(errors)),
                         roundtrip_max_px=float(max(errors)),roundtrip_n_pass=sum(r['roundtrip_pass'] for r in allrows))
                rows.extend(allrows);results.append(rec)
                print(f"{name} | {len(field)} field stars | roundtrip median {rec['roundtrip_median_px']:.5f} px, max {rec['roundtrip_max_px']:.5f} px",flush=True)
            except Exception as ex:
                failures.append(dict(file=name,error=f'{type(ex).__name__}: {ex}'));print('FAILED',name,ex,flush=True)
    finally:
        for h in handles.values():h.close()
    report=dict(experiment='BH-001-J04-C7B',processed=len(results),expected_exposures=len(prior['results']),
        failures=failures,calibration=calibration,input_hashes={p.name:sha(p) for p in (priorpath,auditpath)},
        results=results,limitations=[
         'UVIS2 only; STDGDC extension 1/2 forward and 4/5 inverse, bilinear interpolation.',
         'Roundtrip <=0.05 px is an internal numerical consistency screen, not astrometric accuracy.',
         'Calibration files structurally inspected and hashed locally; no publisher checksum available.',
         'Field-source IDs are per-image only; not yet cross-matched. WCS is approximate matching aid, not a second distortion correction.',
         'Automatic isolated bright stellar candidates may include unresolved blends; no proper motions or cross-frame registration.',
         'Target and neighbor chi2 refer to the same simultaneous fit, not independent goodness of fit.'])
    (out/'distortion_results.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    if rows:
        keys=list(dict.fromkeys(k for r in rows for k in r))
        with (out/'corrected_stellar_catalog.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
        fig,ax=plt.subplots(1,2,figsize=(12,5),layout='constrained')
        for r in results:
            x=r['field']
            if x:ax[0].scatter([v['corrected_x'] for v in x],[v['corrected_y'] for v in x],s=5,alpha=.4,label=r['file'][:9])
            ax[1].plot(r['file'][:9],r['roundtrip_max_px'],'o')
        ax[0].set_xlabel('Corrected x (px)');ax[0].set_ylabel('Corrected y (px)');ax[0].set_title('Unregistered field catalogs')
        ax[1].axhline(.05,color='red',ls='--',label='Internal numerical screen');ax[1].set_ylabel('Maximum roundtrip difference (px)')
        ax[1].tick_params(axis='x',rotation=45);ax[1].legend()
        fig.savefig(out/'distortion_diagnostics.png',dpi=150);plt.close(fig)
    print(f"Processed {len(results)}/{len(prior['results'])}; failures {len(failures)}. Results: {out}")
    return int(bool(failures))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path.home()/'Downloads')
    p.add_argument('--max-stars',type=int,default=120);p.add_argument('--self-test',action='store_true')
    a=p.parse_args();self_test()
    if not a.self_test:sys.exit(run(a.root.expanduser().resolve(),a.max_stars))
