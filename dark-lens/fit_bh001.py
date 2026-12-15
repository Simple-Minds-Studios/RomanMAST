import numpy as np
from scipy.optimize import least_squares
import matplotlib.pyplot as plt
from pathlib import Path
import json, hashlib
p=Path(__file__).parent
raw=p/'phot.dat'; d=np.loadtxt(raw); t,m,e,seeing,sky=d.T; t=t-2455000
assert np.isfinite(d).all() and (e>0).all()
def model(q):
 t0,lt,lu,base,lf=q; u=np.hypot(np.exp(lu),(t-t0)/np.exp(lt)); A=(u*u+2)/(u*np.sqrt(u*u+4)); return base-2.5*np.log10(1+np.exp(lf)*(A-1))
def res(q):return (model(q)-m)/e
bounds=([t.min(),np.log(1),np.log(1e-5),10,np.log(1e-5)],[t.max(),np.log(5000),np.log(5),25,np.log(10)])
fits=[least_squares(res,[t[np.argmin(m)],np.log(te),np.log(u),np.median(m[:100]),np.log(f)],bounds=bounds,max_nfev=3000) for te in [100,300,600] for u in [.005,.05] for f in [.3,1]]
r=min(fits,key=lambda r:np.sum(r.fun**2)); q=r.x; null=np.average(m,weights=1/e**2); chi0=np.sum(((m-null)/e)**2); chi=np.sum(r.fun**2)
out=dict(rows=len(d),duplicates=len(d)-len(np.unique(d,axis=0)),sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),hjd_peak_observed=float(t[np.argmin(m)]+2455000),brightest=float(m.min()),faintest=float(m.max()),median_error=float(np.median(e)),t0=float(q[0]+2455000),tE=float(np.exp(q[1])),u0=float(np.exp(q[2])),baseline=float(q[3]),source_fraction=float(np.exp(q[4])),chi2=float(chi),null_chi2=float(chi0),reduced_chi2=float(chi/(len(d)-5)),success=bool(r.success))
print(json.dumps(out,indent=2)); (p/'bh001_fit.json').write_text(json.dumps(out,indent=2))
fig,ax=plt.subplots(2,1,figsize=(10,7),sharex=True,gridspec_kw={'height_ratios':[3,1]}); order=np.argsort(t); ax[0].errorbar(t,m,yerr=e,fmt='.',ms=2,alpha=.4,label='OGLE observations'); ax[0].plot(t[order],model(q)[order],label='Point lens, no parallax'); ax[0].invert_yaxis(); ax[0].set_ylabel('I magnitude'); ax[0].legend(); ax[1].scatter(t,m-model(q),s=3,alpha=.5); ax[1].axhline(0); ax[1].set_ylabel('Residual (mag)'); ax[1].set_xlabel('HJD − 2455000'); fig.tight_layout(); fig.savefig(p/'bh001_lightcurve.png',dpi=160)
