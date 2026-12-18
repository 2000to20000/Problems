"""Check a centered window in each early FAIMS run with vendor centroiding."""
import json, sys, subprocess, random
from pathlib import Path
import numpy as np
from audit163 import seq, mass, aa, iso, water, mod, repeat, spd, O, mz, ppm, closest
from fetch163 import cache

def read(key):
    p=cache/f'Ecoli_FAIMS_AC_bio{key[0]}_tech{key[1]}.raw'
    data=subprocess.check_output([cache/'parser/ThermoRawFileParser.exe','query','-i',p,'-n','580-870','-s'])
    rows=json.loads(data)
    assert len(rows)==291
    out=[]
    traces=[]
    for r in rows:
        a={b['name']:b.get('value') for b in r['attributes']}
        x,y=np.array(r['mzs']),np.array(r['intensities'])
        assert len(x)==len(y) and np.all(np.diff(x)>=0)
        if a['ms level']=='1':
            for n,d in enumerate([*mod,0.]):
                for q in range(4,13):
                    targets=mz(mass(seq[-38:])+d+iso*np.arange(6),q)
                    indices=[closest(x,t,6) for t in targets]
                    if None in indices[:4]:continue
                    peaks=[[float(x[j]),float(y[j])] if j is not None else None for j in indices]
                    traces.append(dict(n=n if n<5 else 'unmodified',z=q,scan=a['scan number'],
                                   filter=a['filter string'],peaks=peaks,total=sum(v[1] for v in peaks if v)))
        if a['ms level']=='2':
            for l in [38,44]:
                z=int(a.get('charge state',0))
                v=float(a['selected ion m/z'])
                if not z:continue
                u=mass(seq[-l:])+mod[4]
                offset=round((v-mz(u,z))*z/iso)
                if -1<=offset<=5 and abs(ppm(v,mz(u+offset*iso,z)))<10:
                    print('candidate',l,offset,a)
                    out.append(dict(peptide=seq[-l:],attributes=a,mzs=x.tolist(),intensities=y.tolist()))
    print(key,rows[0]['attributes'][:2],rows[-1]['attributes'][:2])
    Path('results').mkdir(exist_ok=True)
    Path('results',key+'.top.json').write_text(json.dumps(out))
    Path('results',key+'.ms1.json').write_text(json.dumps(traces))
    for n in [0,1,2,3,4,'unmodified']:
        selected=[r for r in traces if r['n']==n]
        print('MS1',n,len(selected),max(((round(r['total']),r['z'],r['scan']) for r in selected),default=None))
    return out

def score(row):
    x,y=np.array(row['mzs']),np.array(row['intensities'])
    pep=row['peptide']
    z=int(row['attributes']['charge state'])
    print('npeaks',len(x))
    def series(p,delta=mod[4],details=False):
        b=np.cumsum([aa[c] for c in p])[:-1]
        t=np.stack([b,mass(p)+delta-b])
        v=mz(t[:,:,None],np.arange(1,z+1))
        good=[]
        for k in range(2):
            a=v+k*iso/np.arange(1,z+1)
            j=np.searchsorted(x,a*(1-6e-6))
            good.append((j<len(x)) & (x[np.minimum(j,len(x)-1)]<=a*(1+6e-6)))
        if details:
            for i in [0,1]:
                print("by"[i],[(int(h+1 if i==0 else len(p)-h-1),int(q+1),bool(good[1][i,h,q])) for h,q in zip(*np.where(good[0][i]))])
        return np.stack([g.any(axis=-1).sum(axis=-1) for g in (good[0],good[0]&good[1])])
    obs=series(pep,details=True)
    print('mono,paired b y',obs.tolist(),'unmod',series(pep,0).tolist())
    rng=random.Random(163)
    dec=np.stack([series(pep[:2]+''.join(rng.sample(pep[2:-4],len(pep)-6))+pep[-4:]) for _ in range(2000)])
    print('perm median/max b+y',np.median(dec.sum(axis=2),axis=0),dec.sum(axis=2).max(axis=0))
    def env(u,q):
        entries=[]
        for k in range(6):
            t=mz(u+k*iso,q)
            j=closest(x,t,6)
            if j is None:break
            entries.append((round(float(x[j]),6),round(float(y[j])),round(float(ppm(x[j],t)),2)))
        return entries
    for n in range(4,-1,-1):
        m=mass(pep)+mod[n]
        for label,d in [('intact',0),('-SPD',-spd),('-OHSPD',-spd-O)]:
            for w in range(5):
                for q in range(3,z+1):
                    s=env(m+d-w*water,q)
                    if len(s)>=3:
                        print(n,label,'-water',w,'z',q,len(s),sum(e[1] for e in s),s[0])
        for d in (0,O):
            for q in range(1,4):
                s=env(n*repeat+spd+d,q)
                if s:print('chain',n,d,q,s)

if __name__=='__main__':
    for key in sys.argv[1:]:
        for row in (read(key) if key.isdigit() else json.loads(Path(key).read_text())):
            print(row['attributes']['scan number'])
            score(row)
