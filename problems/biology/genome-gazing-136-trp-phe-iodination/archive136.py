"""Recompute the archived evidence from its least processed tables."""
from ions136 import *
import pandas as pd
import numpy as np
from collections import Counter
import hashlib,zipfile,re

with zipfile.ZipFile('conjecture-136-artifacts.zip') as z:
    assert z.testzip() is None
    print(len(z.namelist()),'members, CRC OK')
    for p in z.namelist():
        assert (base.parent/p).read_bytes()==z.read(p)
    print('input SHA256',hashlib.sha256(Path(z.filename).read_bytes()).hexdigest())
hashes=re.findall(r'^([a-f0-9]{64})  ([\w.]+)$',(base/'report.md').read_text(encoding='utf8'),re.M)
for sha,name in hashes:
    assert hashlib.sha256((base/name).read_bytes()).hexdigest()==sha,name
print('script/table hashes verified:',len(hashes))

# Residue formulas (i.e. minus water); restore the two termini and replace one H.
formula=np.array([0,1,0,1,1])
res={'G':[2,3,1,1,0],'T':[4,7,1,2,0],'D':[4,5,1,3,0],'W':[11,10,2,1,0],
     'N':[4,6,2,2,0],'V':[5,9,1,1,0],'R':[6,12,4,1,0]}
for a in sus:formula+=res[a]
masses=[12,1.007825032,14.003074004,15.994914620,126.9044719]
envelope=[1.]
for atoms,abundance in zip(formula,[[.9893,.0107],[.999885,.000115],[.99636,.00364],[.99757,.00038,.00205],[1.]]):
    for _ in range(atoms):envelope=np.convolve(envelope,abundance)[:4]
print('CHNOI',formula,formula@masses,'old',[56,77,17,18,1]@np.array(masses),'ratios',envelope/envelope[0])
assert abs(formula@masses-mz(sus)-I)<.00001
def read(name):return pd.read_csv(base/(name+'.tsv'),sep='\t',low_memory=False)
scans=read('identify284/target_scans')
data=read('identify284/target_peaks')
rows=[]
for r in scans.itertuples():
    if min(abs(r.M-mz(sus)-I-d) for d in (0,deam))>.01:continue
    p=data[(data.run==r.run)&(data.scan==r.scan)].sort_values('mz')
    pk=p.mz.tolist()
    d=deam if r.M>1388 else 0
    extra=(6,d)
    score=localize(sus,pk,3,extra=extra)
    diffs={}
    for a,b in [('y8','y7'),('b4','b3')]:
        matches=hits(pk,ions(sus,3,extra=extra))
        diffs[a+'-'+b]=round(pk[matches[a]]-pk[matches[b]],6) if a in matches and b in matches else ''
    rows.append(dict(run=r.run,scan=r.scan,form='I+deam' if d else 'I',rt=r.rt,
                     ppm=round((r.M-mz(sus)-I-d)*1e6/r.M,3),**score,**diffs,
                     imm=pk[match(pk,imm['W'])],pct=r.imm284_pct))
save("archive_psms.tsv",rows)
print(pd.DataFrame(rows).drop(columns=['ions','vs_same']).to_string(index=False))
env=read('check3_ms1_envelopes').query('i1>0')
apex=env.loc[env.groupby(['run','target']).i0.idxmax()].copy()
for k in range(1,4):apex[f'ratio{k}']=apex['i'+str(k)]/apex.i0
a=apex[apex.target=='1I_z2'].set_index('run')
print('mean ratios',a[['ratio1','ratio2','ratio3']].mean().values)
old=read('check3_apex_envelopes').set_index(['run','target']).sort_index()
print('apex abs errors requiring M+1',np.max(abs(old.M0.values-apex.i0.values)))
sto=read('stoichiometry_all6')
print('counts',sto.groupby('state').ms2_hits_ge6.sum())
f=read('scored_hits_all6')
strict=(f.ppm.abs()<=10)&((f.b_matched+f.y_matched)>=6)&((f.b_matched+f.y_matched)>=.8*f.b_possible)
print('strict flag differences',sum(f.strict!=strict),'target rows',sum(f.peptide==sus))
c=f[f.kind.eq('cys')&f.strict]
print('Cys',c.groupby(['peptide','mod','msgf_peptide']).size())
print('MS2',read('audit_summary_all6').MS2.sum())
c.to_csv(out/'cys_archive.tsv',index=False,sep='\t')
