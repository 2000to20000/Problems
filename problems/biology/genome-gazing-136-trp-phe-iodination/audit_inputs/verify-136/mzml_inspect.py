import gzip, sys
from pyteomics import mzml
import numpy as np
fn=sys.argv[1]
n1=n2=0; charges={}; frag={}; peaks=[]
with gzip.open(fn,'rb') as fh:
    r=mzml.MzML(fh)
    for s in r:
        lvl=s.get('ms level')
        if lvl==1: n1+=1; continue
        n2+=1
        p=s['precursorList']['precursor'][0]['selectedIonList']['selectedIon'][0]
        z=p.get('charge state'); charges[z]=charges.get(z,0)+1
        peaks.append(len(s['m/z array']))
        if n2<=2:
            print({k:(v if not isinstance(v,np.ndarray) else v[:5]) for k,v in s.items() if k not in ('m/z array','intensity array')})
            print(p)
print('MS1',n1,'MS2',n2,'charges',charges,'median peaks',np.median(peaks))
