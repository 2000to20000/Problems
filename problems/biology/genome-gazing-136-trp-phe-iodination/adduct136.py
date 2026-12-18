"""Exploratory test for an overlooked Ni-containing component, not an assignment of the whole cluster."""
from ions136 import *
import numpy as np
import pandas as pd

def read(s):return pd.read_csv(base/(s+'.tsv'),sep='\t')
ms1=read('check3_ms1_envelopes')
ms2=read('identify284/target_peaks')
scans=read('identify284/target_scans')
ni=57.93534241-2*1.007825032
gap=59.93078588-57.93534241
theory=ions(sus,3)
pred=(mz(sus)+I+ni)/3+H
print('Ni candidate',ni,pred,gap,.26223/.68077)
print('Ni -water',[(k,theory[k]+ni-water) for k in ['b3','b4']])
rows=[]
for r in scans.itertuples():
    if r.target!=1444.362:continue
    a=ms1[ms1.run==r.run]
    main=a[a.target.eq('1I_z2')].set_index('scan')
    x=a[a.target.eq('X1444_z3')].set_index('scan')
    t=main.rt[main.i0.idxmax()]
    ok=(x.rt-t).abs()<.55
    corr=np.corrcoef(main.i0[ok],x['i-1'][ok])[0,1]
    i=x.loc[x.i0.idxmax()]
    p=ms2[(ms2.run==r.run)&(ms2.scan==r.scan)].sort_values('mz')
    pk=p.mz.tolist()
    data=dict(run=r.run,scan=r.scan,main_apex=t,x_apex=i.rt,lower_peak=i['mz-1'],
              lower_ppm=round(1e6*(i['mz-1']/pred-1),2),corr=round(corr,3),central_over_lower=round(i.i0/i['i-1'],3))
    for label in ['b3','b4']:
        theo=theory[label]+ni-water
        j=match(pk,theo)
        k=match(pk,theo+gap)
        assert min(j,k)>=0
        data[label]=pk[j]
        data[label+'_ppm']=round((pk[j]/theo-1)*1e6,3)
        data[label+'_heavy']=pk[k]
        data[label+'_ratio']=round(p.intensity.iloc[k]/p.intensity.iloc[j],3)
    data['step']=round(data['b4']-data['b3'],5)
    rows.append(data)
save('adduct.tsv',rows)
print(pd.DataFrame(rows).to_string(index=False))
print('median',pd.DataFrame(rows).median(numeric_only=True).to_dict())
for tag in [1387.444,1388.427,1444.362]:
    d=ms2.merge(scans[scans.target==tag],on=['run','scan'])
    print(tag,sum(all(match(sorted(p.mz),theory[k]+ni-water+g)>=0 for k in ['b3','b4'] for g in [0,gap])
                  for _,p in d.groupby(['run','scan'])))
