"""Independent arithmetic, archive audit and targeted tryptic spectra checks."""
import csv, hashlib, io, itertools, json, re, sys
from collections import Counter
from pathlib import Path
import numpy as np
from fetch163 import archive, cache, saved

H,N,O,S,P = 1.00782503223,14.00307400443,15.99491461957,31.9720711744,30.97376199842
proton, iso = 1.00727646662, 1.00335483507
water = 2*H+O
spd = 84+19*H+3*N
acid = 48+6*H+5*O
repeat = acid+spd-2*water
cap = spd-water
mod = [cap+i*repeat for i in range(5)]
aa = dict(zip("ACDEFGHIKLMNPQRSTVWY",
    [71.037113805,103.009184505,115.026943065,129.042593135,147.068413945,
     57.021463735,137.058911875,113.084063975,128.094963015,113.084063975,
     131.040484645,114.04292747,97.052763875,128.05857754,156.10111105,
     87.032028435,101.047678505,99.068413945,186.07931298,163.063328575]))
def mass(s):
    return sum(aa[c] for c in s)+water

def mz(m,z):
    return proton+m/z

def ppm(obs,theory):
    return (obs/theory-1)*1e6

def fasta(name):
    for rec in archive.read("verify-163/"+name).decode().split(">")[1:]:
        header,*s=rec.splitlines()
        yield header.split()[0],''.join(s)

seq = next(fasta("P0ADT2.fasta"))[1]
def formulas(m,tol):
    for c,n,o,s,p in itertools.product(range(1,21),range(11),range(11),range(3),range(3)):
        rest=12*c+n*N+o*O+s*S+p*P
        h=round((m-rest)/H)
        dbe2=2*c+2+n+p-h
        if h>=0 and dbe2>=0 and not dbe2%2 and abs(m-rest-h*H)<=tol:
            yield (c,h,n,o,s,p,round(rest+h*H,7))

def closest(x,t,tol=10):
    k=np.searchsorted(x,t)
    if not len(x): return None
    i=min({max(0,k-1),min(k,len(x)-1)},key=lambda j: abs(x[j]-t))
    return i if abs(ppm(x[i],t))<=tol else None

def original():
    print("ZIP",hashlib.sha256(Path(archive.filename).read_bytes()).hexdigest(),len(archive.namelist()),archive.testzip())
    print("spd acid repeat cap shifts",spd,acid,repeat,cap,mod)
    print("CHNOSP",list(formulas(243.158,.0005)),list(formulas(243.158,.002)))
    for l in [4,38,44]:
        pep=seq[-l:]
        print(pep,Counter(pep),mass(pep),mass(pep)+mod[4])
    print("y1/2",*[mz(mass(p)+mod[4],3) for p in ['G','GG']])
    for n,a in saved('tails_096603.json').items():
        rec=list(fasta(a['fasta']))
        assert any(s==a['sequence'] and a['accession'] in k for k,s in rec)
        if len(rec)==1: continue
        # Search *all* database tryptic positions, not just protein termini.
        hits=[]
        for k,s in rec:
            for p in re.split('(?<=[KR])(?!P)',s):
                if len(p)<=6 and set(p)<=aa.keys() and abs(ppm(mass(p)+mod[4],mass('SMGG')+mod[4]))<10:
                    hits.append((k,p,s.endswith(p)))
        print(n,len(rec),hits)
    rows=list(csv.DictReader(io.StringIO(archive.read('verify-163/ac1_precursor_hits.csv').decode())))
    print('noFAIMS',Counter(r['level'] for r in rows),sum(r['reported_z']==r['target_z'] for r in rows if r['level']=='2'))
    for s in ['ec009','ferg073','se042','kp004']:
        for a in saved(s+'_inspect.json'):
            if a['pep']!='SMGG' or a['ox'] or a['mod'] not in ['+856.6222','+1099.7805'] or a['rt']>2.5: continue
            m=mod[4 if a['mod']=='+1099.7805' else 3]
            assert a['n_peaks']==len(a['top_peaks'])
            z=a['reported_z']
            x=np.array(a['top_peaks'])[:,0]
            print(s,a['scan'],z,round(ppm(a['prec_mz'],mz(mass('SMGG')+m+a['iso']*iso,z)),2),
                  [(p,round(x[i],5)) for p in ['G','GG','MGG'] if (i:=closest(x,mz(mass(p)+m,3))) is not None])

def analyze(key):
    from bottom163 import load,names
    labels=['267','363','y1','y2','y2iso','y3','y2short','spd','spd-NH3','malyl','R','GHWGG-y3','GHWGG-y4']
    t=np.array([267.113,363.180,*[mz(mass(p)+mod[4],3) for p in ['G','GG']],mz(mass('GG')+mod[4]+iso,3),
                mz(mass('MGG')+mod[4],3),mz(mass('GG')+mod[3],3),spd+proton,spd+proton-N-3*H,acid-water+proton,repeat+proton,
                mz(mass('WGG')+mod[4],3),mz(mass('HWGG')+mod[4],3)])
    tol=np.array([15,15]+[10]*(len(t)-2))
    counts=Counter()
    candidates=[]
    envs=[]
    targets=[(p,n,mass(p)+m) for p in ['SMGG','GHWGG'] for n,m in enumerate(mod)]
    for scan,rt,l,prec,z,x,y in load(key):
        x,y=np.asarray(x),np.asarray(y)
        if not len(x):continue
        if l==1:
            if rt<=3:
                for p,n,m in targets:
                    for q in [2,3,4,5]:
                        a=mz(m,q)
                        j=closest(x,a,5)
                        if j is None: continue
                        k=closest(x,a+iso/q,5)
                        if k is None or not .25<y[k]/y[j]<1.6: continue
                        if closest(x,a-iso/q,5) is not None:continue
                        envs.append((p,n,q,scan,round(rt,4),round(y[j]),round(ppm(x[j],a),2)))
            continue
        counts['MS2']+=1
        if not z:counts['noZ']+=1
        j=np.searchsorted(x,t*(1-tol*1e-6))
        ok=(j<len(x)) & (x[np.minimum(j,len(x)-1)]<=t*(1+tol*1e-6))
        hits={labels[i]:[round(float(x[j[i]]),6),round(float(y[j[i]]))] for i in np.where(ok)[0]}
        counts.update(hits.keys())
        if ok[3] and ok[4]: counts['y2pair']+=1
        for p,n,m in targets:
            if not z: continue
            off=round(((prec-proton)*z-m)/iso)
            err=ppm(prec,mz(m+off*iso,z))
            if off not in (0,1) or abs(err)>10:continue
            if ok[3]: counts['y2_target']+=1
            if ok[2]: counts['y1_target']+=1
            candidates.append(dict(scan=scan,rt=round(rt,4),prec=prec,z=z,pep=p,n=n,offset=off,ppm=round(err,3),
                                   hits=hits,base=round(float(x[y.argmax()]),6),peaks=list(zip(x,y))))
    return dict(run=names[key],counts=counts,ms1=envs,ms2=candidates)

if __name__=='__main__':
    if len(sys.argv)==1:
        original()
    for key in sys.argv[1:]:
        d=analyze(key)
        Path('results').mkdir(exist_ok=True)
        Path('results',key+'.json').write_text(json.dumps(d,separators=(',',':')))
        print(key,d['counts'],Counter(s[:3] for s in d['ms1']))
        for a in d['ms2']:
            print(a['scan'],a['rt'],a['pep'],a['n'],a['z'],a['ppm'],a['hits'])
