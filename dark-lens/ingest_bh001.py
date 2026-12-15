"""Acquire and validate original OGLE photometry; no model fitting."""
import argparse, hashlib, json, pathlib, urllib.request, datetime, io
import numpy as np
URL='https://www.astrouw.edu.pl/ogle/ogle4/ews/2011/blg-0462/phot.dat'
p=argparse.ArgumentParser(); p.add_argument('--input',type=pathlib.Path); p.add_argument('--out',type=pathlib.Path,default=pathlib.Path('BH-001')); a=p.parse_args()
raw=a.input.read_bytes() if a.input else urllib.request.urlopen(URL,timeout=60).read()
x=np.loadtxt(io.BytesIO(raw),ndmin=2)
if x.shape[1]!=5 or not np.isfinite(x).all() or (x[:,2]<=0).any() or (x[:,0]<2400000).any(): raise ValueError('Unexpected photometry format')
a.out.mkdir(parents=True,exist_ok=True)
(a.out/'phot.dat').write_bytes(raw)
np.savetxt(a.out/'photometry.csv',x,delimiter=',',header='hjd,i_mag,i_mag_error,seeing_pixels,sky_level',comments='',fmt='%.10g')
m={'event':'OGLE-2011-BLG-0462','source_url':URL,'acquisition':'local input; origin not independently verified' if a.input else 'direct download','utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'sha256':hashlib.sha256(raw).hexdigest(),'rows':len(x),'hjd_min':float(x[:,0].min()),'hjd_max':float(x[:,0].max()),'duplicate_rows':int(len(x)-len(np.unique(x,axis=0))),'fit_performed':False}
(a.out/'manifest.json').write_text(json.dumps(m,indent=2)+'\n'); print(json.dumps(m,indent=2))
