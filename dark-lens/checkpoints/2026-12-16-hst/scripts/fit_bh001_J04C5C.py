#!/usr/bin/env python3
"""Dark Lens BH-001-J04-C5-C: exploratory detector-space PSF sensitivity.
Run in bartOS; no downloads required. --self-test uses synthetic pixels only.
"""
import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from numpy.polynomial.legendre import leggauss

NODES, WEIGHTS = leggauss(5)
QX, QY = np.meshgrid(NODES/2, NODES/2)
QW = np.outer(WEIGHTS, WEIGHTS).ravel()/4
QX, QY = QX.ravel(), QY.ravel()
MODELS = ("single_gaussian", "double_gaussian", "double_moffat")


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def predict(p, x, y, model):
    # Pixel-integrated circular profiles using 5x5 Gauss-Legendre quadrature.
    bg, width = p[:2]
    moffat = model == "double_moffat"
    start = 3 if moffat else 2
    val = np.full(x.shape, bg, dtype=float)
    for a, cx, cy in np.array(p[start:]).reshape(-1, 3):
        r2 = ((x[..., None]+QX-cx)**2 + (y[..., None]+QY-cy)**2)/width**2
        profile = (1+r2)**(-p[2]) if moffat else np.exp(-r2/2)
        val += a * (profile @ QW)
    return val


def fit_models(s, e, valid, x, y, t, n, others):
    rt = np.hypot(x-t[0], y-t[1])
    rn = np.hypot(x-n[0], y-n[1])
    # Fixed masks, selected before fitting; exclude unrelated catalog cores.
    clean = valid.copy()
    for cx, cy in others:
        clean &= np.hypot(x-cx, y-cy)>4
    core = clean & (rt<=4)
    joint = clean & ((rt<=7)|(rn<=7))
    isolated = clean & (rt<=5) & (rn>4)
    if core.sum()<20 or joint.sum()<65 or isolated.sum()<30 or (joint & (rn<=3)).sum()<12:
        raise ValueError("Insufficient valid target/neighbor pixels")
    bgmask = joint & (rt>4) & (rn>4)
    bg = float(np.median(s[bgmask])) if bgmask.any() else float(np.median(s[joint]))
    fits = {}
    for name in MODELS:
        double = name != "single_gaussian"
        moffat = name == "double_moffat"
        mask = joint if double else isolated
        px, py, z, err = x[mask], y[mask], s[mask], e[mask]
        p0 = [bg, 1.5 if moffat else 0.9]
        lo = [-np.inf, 0.35]
        hi = [np.inf, 6 if moffat else 3]
        if moffat:
            p0 += [2.5]; lo += [1.2]; hi += [8]
        for cx, cy in [t, n] if double else [t]:
            circle = clean & (np.hypot(x-cx,y-cy)<=2)
            amp = max(1e-3, float(np.max(s[circle])-bg)*1.3)
            p0 += [amp,cx,cy]
            lo += [0,cx-1.8,cy-1.8]
            hi += [np.inf,cx+1.8,cy+1.8]
        # Width starts are varied to expose starting-point sensitivity.
        candidates = []
        for w in ([0.8,1.5,2.5] if moffat else [0.65,1.1,1.7]):
            p = p0.copy(); p[1] = w
            result = least_squares(lambda v:(predict(v,px,py,name)-z)/err,
                                   p, bounds=(lo,hi), x_scale="jac",
                                   max_nfev=400, ftol=1e-9, xtol=1e-9, gtol=1e-9)
            candidates.append(result)
        result = min(candidates, key=lambda r:r.cost if r.success else np.inf)
        if not result.success:
            raise RuntimeError(f"{name}: all starts failed")
        p = result.x
        i = 3 if moffat else 2
        k = len(p)
        chi = float(2*result.cost)
        rc = (s[core]-predict(p,x[core],y[core],name))/e[core]
        allpred = predict(p,x,y,name)
        fwhm = 2*p[1]*np.sqrt(2**(1/p[2])-1) if moffat else 2*np.sqrt(2*np.log(2))*p[1]
        entry = dict(target_x=float(p[i+1]), target_y=float(p[i+2]),
                     target_amplitude=float(p[i]), fwhm_px=float(fwhm),
                     background=float(p[0]), parameters=p.tolist(),
                     width_parameter_px=float(p[1]),
                     beta=float(p[2]) if moffat else None,
                     n_pixels=int(mask.sum()), n_parameters=k,
                     chi2=chi, reduced_chi2=chi/(mask.sum()-k),
                     aic_proxy=chi+2*k,
                     core_n=int(core.sum()), core_chi2=float(rc@rc),
                     core_weighted_rms=float(np.sqrt(np.mean(rc**2))),
                     active_bounds=result.active_mask.tolist(),
                     start_costs=[float(2*r.cost) for r in candidates],
                     start_converged=[bool(r.success) for r in candidates])
        if double:
            entry.update(neighbor_x=float(p[i+4]), neighbor_y=float(p[i+5]),
                         neighbor_amplitude=float(p[i+3]))
        fits[name] = (entry, allpred, mask)
    return fits, core, joint


def self_test():
    y,x = np.indices((32,32), dtype=float)
    t,n = (11.3,9.7),(15.65,18.23)
    truth = [20,1.45,2.5,2500,*t,3500,*n]
    noiseless = predict(truth,x,y,"double_moffat")
    e = np.full(x.shape,3.)
    s = noiseless + np.random.default_rng(462).normal(0,e)
    valid = np.ones(x.shape, bool); valid[8,10] = False
    fits,_,_ = fit_models(s,e,valid,x,y,t,n,[])
    f = fits["double_moffat"][0]
    shift = np.hypot(f["target_x"]-t[0], f["target_y"]-t[1])
    assert shift<0.03, f"synthetic centroid error: {shift}"
    assert f["aic_proxy"] < fits["double_gaussian"][0]["aic_proxy"]
    print(f"SELF-TEST PASS | synthetic Moffat target error {shift:.5f} px")
    print("Numerical sanity check only; not an HST accuracy claim.")


def delta(a,b):
    dx=b["target_x"]-a["target_x"]; dy=b["target_y"]-a["target_y"]
    return dict(dx_px=dx,dy_px=dy,radial_px=float(np.hypot(dx,dy)),
                approximate_mas=float(40*np.hypot(dx,dy)))


def plot(path, s, e, valid, x, y, fits, t, n):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2,3,figsize=(13,8),layout="constrained")
    extent=[x.min()-.5,x.max()+.5,y.min()-.5,y.max()+.5]
    bg=np.median(s[valid]); scale=max(np.median(e[valid]),1e-9)
    im=ax[0,0].imshow(np.where(valid,np.arcsinh((s-bg)/scale),np.nan),origin="lower",extent=extent,cmap="gray")
    ax[0,0].set_title("SCI (asinh); T00 / N01"); fig.colorbar(im,ax=ax[0,0])
    for cx,cy in (t,n): ax[0,0].plot(cx,cy,"+",color="cyan")
    for j,name in enumerate(MODELS):
        f,pred,mask=fits[name]
        a=ax[1,j]
        im=a.imshow(np.where(mask,(s-pred)/e,np.nan),origin="lower",extent=extent,cmap="RdBu_r",vmin=-8,vmax=8)
        a.plot(f["target_x"],f["target_y"],"+",color="black")
        a.set_title(name.replace("_"," ")+" — residual / ERR")
        fig.colorbar(im,ax=a)
    for j,name in enumerate(MODELS[1:],1):
        f,pred,mask=fits[name]
        ax[0,j].imshow(np.arcsinh((pred-f["background"])/scale),origin="lower",extent=extent,cmap="gray")
        ax[0,j].set_title(name.replace("_"," ")+" — model")
    fig.suptitle(path.stem+" | exploratory circular PSF profiles")
    fig.savefig(path,dpi=140); plt.close(fig)


def run(root):
    import astropy
    from astropy.io import fits
    import scipy
    import matplotlib
    catpath=root/"BH-001-J04-C5B/catalog_results.json"
    locpath=root/"BH-001-J04-C4/localization_results.json"
    source=root/"BH-001-J04-C2"
    mp=source/"acquisition_manifest.json"
    cat=json.loads(catpath.read_text())
    loc=json.loads(locpath.read_text())
    manifests={r["file"]:r for r in json.loads(mp.read_text())}
    # The updated manifest may be exported with a suffix; only add missing rows.
    extra=source/"acquisition_manifest(1).json"
    if extra.exists():
        for r in json.loads(extra.read_text()):
            if r["file"] in manifests and r["sha256"]!=manifests[r["file"]]["sha256"]:
                raise ValueError(f"Conflicting manifest hash: {r['file']}")
            manifests[r["file"]]=r
    out=root/"BH-001-J04-C5C"
    out.mkdir(exist_ok=True)
    results=[]; failures=[]; rows=[]
    for record in loc["results"]:
        name=record["file"]
        try:
            path=source/name
            if not record.get("checksum_verified") or name not in manifests:
                raise ValueError("No verified localization/manifest")
            checksum=sha(path)
            if checksum!=manifests[name]["sha256"]:
                raise ValueError("SHA256 mismatch")
            detections=[d for d in cat["detections"] if d["file"]==name]
            found={d["source"]:d for d in detections}
            t=tuple(float(found["T00"][k]) for k in ("x","y"))
            n=tuple(float(found["N01"][k]) for k in ("x","y"))
            others=[(float(d["x"]),float(d["y"])) for d in detections if d["source"] not in ("T00","N01")]
            if len(record["target_locations"])!=1:
                raise ValueError("Ambiguous detector extension")
            ext=record["target_locations"][0]["science_extension"]
            with fits.open(path,memmap=False) as h:
                sci=h["SCI",ext].data; err=h["ERR",ext].data; dq=h["DQ",ext].data
                x0=max(0,int(np.floor(min(t[0],n[0])))-9)
                x1=min(sci.shape[1],int(np.ceil(max(t[0],n[0])))+10)
                y0=max(0,int(np.floor(min(t[1],n[1])))-9)
                y1=min(sci.shape[0],int(np.ceil(max(t[1],n[1])))+10)
                s=np.asarray(sci[y0:y1,x0:x1],float)
                e=np.asarray(err[y0:y1,x0:x1],float)
                q=dq[y0:y1,x0:x1]
                y,x=np.indices(s.shape,dtype=float); x+=x0; y+=y0
                valid=np.isfinite(s)&np.isfinite(e)&(e>0)&(q==0)
            fs,core,joint=fit_models(s,e,valid,x,y,t,n,others)
            models={k:v[0] for k,v in fs.items()}
            a,b,c=(models[k] for k in MODELS)
            ab,bc,ac=delta(a,b),delta(b,c),delta(a,c)
            rec=dict(file=name,filter=record["FILTER"],science_extension=ext,
                     sha256=checksum,checksum_verified=True,target_catalog_xy=t,
                     neighbor_catalog_xy=n,excluded_catalog_sources=[d["source"] for d in detections if d["source"] not in ("T00","N01")],
                     models=models, single_to_double_gaussian=ab,
                     double_gaussian_to_double_moffat=bc,single_gaussian_to_double_moffat=ac,
                     joint_delta_aic_proxy_moffat_minus_gaussian=c["aic_proxy"]-b["aic_proxy"])
            plot(out/(path.stem+"_psf.png"),s,e,valid,x,y,fs,t,n)
            results.append(rec)
            rows.append(dict(file=name,filter=record["FILTER"],
                        single_to_double_gaussian_px=ab["radial_px"],
                        double_gaussian_to_moffat_px=bc["radial_px"],
                        single_to_double_moffat_px=ac["radial_px"],
                        approximate_single_to_double_moffat_mas=ac["approximate_mas"],
                        single_core_weighted_rms=a["core_weighted_rms"],
                        double_gaussian_core_weighted_rms=b["core_weighted_rms"],
                        double_moffat_core_weighted_rms=c["core_weighted_rms"],
                        joint_delta_aic_proxy=rec["joint_delta_aic_proxy_moffat_minus_gaussian"],
                        any_active_bounds=any(any(m["active_bounds"]) for m in models.values())))
            print(f"{name} {record['FILTER']} | G→2G {ab['radial_px']:.4f} px | 2G→2M {bc['radial_px']:.4f} px | G→2M {ac['radial_px']:.4f} px",flush=True)
        except Exception as exc:
            failures.append(dict(file=name,error=f"{type(exc).__name__}: {exc}"))
            print("FAILED",name,exc,flush=True)
    summary={}
    for filt in sorted({r["filter"] for r in rows}):
        subset=[r for r in rows if r["filter"]==filt]
        summary[filt]={"n":len(subset)}
        for key in ("single_to_double_gaussian_px","double_gaussian_to_moffat_px","single_to_double_moffat_px"):
            values=[r[key] for r in subset]
            summary[filt][key]={"median":float(np.median(values)),"max":float(max(values))}
    report=dict(experiment="BH-001-J04-C5-C",versions=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,astropy=astropy.__version__,matplotlib=matplotlib.__version__),
                input_hashes={str(p.relative_to(root)):sha(p) for p in [catpath,locpath,mp]+([extra] if extra.exists() else [])},
                expected_exposures=len(loc["results"]),processed=len(results),failures=failures,
                per_filter_summary=summary,results=results,
                limitations=["All exposures from one epoch; no astrometric microlensing measurement.",
                "Detector coordinates only; 40 mas/pixel is an approximate scale, not a distortion correction.",
                "T00 is a provisional WCS candidate; N01 is a cataloged neighbor.",
                "Circular pixel-integrated analytic profiles, shared shape within each pair; not calibrated HST ePSFs.",
                "Single fit uses target-only region; double fits use joint region. Centroid differences include fit-region/background/model effects; not isolated neighbor bias.",
                "Joint AIC proxy compares only double models on identical masks, assuming independent Gaussian ERR values; not calibrated model probabilities.",
                "Other detected source cores masked, but undetected stars and wings may remain.",
                "DQ must equal zero; no precision uncertainty or physical mass inferred."])
    (out/"psf_results.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    if rows:
        with (out/"psf_summary.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(11,5),layout="constrained")
        xx=np.arange(len(rows))
        for k,label,offset in [("single_to_double_gaussian_px","single G → double G",-.24),("double_gaussian_to_moffat_px","double G → double M",0),("single_to_double_moffat_px","single G → double M",.24)]:
            ax.bar(xx+offset,[r[k] for r in rows],width=.23,label=label)
        ax.set_xticks(xx,[r["file"].split("_")[0]+"\n"+r["filter"] for r in rows],rotation=30,ha="right")
        ax.set_ylabel("Radial centroid difference (pixels)")
        ax.set_title("BH-001 — model sensitivity, first HST epoch")
        ax.legend();fig.savefig(out/"psf_sensitivity.png",dpi=160);plt.close(fig)
    print(f"Processed: {len(results)}/{len(loc['results'])}; failures: {len(failures)}")
    print("Results:",out)
    return 1 if failures else 0


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,default=Path.home()/"Downloads")
    parser.add_argument("--self-test",action="store_true")
    args=parser.parse_args()
    self_test()
    if not args.self_test:
        sys.exit(run(args.root.expanduser().resolve()))
