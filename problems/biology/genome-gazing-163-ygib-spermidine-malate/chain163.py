"""Mass-conserving cleavage tests for the 2+ SMGG series. No loss/isotope rescue."""
import sys, json, csv
from pathlib import Path
import numpy as np
from audit163 import mass, mod, spd, O, proton, ppm, closest, mz

def fragments(n,plain=None,shift=0.):
    # A_i ends after an amine, B_i after a diacid. For the succinate
    # alternative, plain is the position of the sole non-oxygenated amine.
    parent=mass('SMGG')+mod[n]
    for i in range(n):
        a=mass('SMGG')+mod[i]
        b=mass('SMGG')+mod[i+1]-spd
        if plain is not None:
            a+=O*(plain>i)
            b-=O*(plain<=i)
        for lab,left in [('A'+str(i),a),('B'+str(i+1),b-shift)]:
            yield lab,left,parent-left

def annotate(d,tol=10,plain=None):
    x=np.array([p[0] for p in d['peaks']])
    hits=[]
    for lab,left,right in fragments(d['n'],plain):
        for side,m in [('tail',left),('chain',right)]:
            for q in (1,2):
                t=mz(m,q)
                if t<100:continue
                k=closest(x,t,tol)
                if k is not None:
                    hits.append((lab,side,q,round(t,6),round(x[k],6),round(ppm(x[k],t),3),round(d['peaks'][k][1])))
    return hits

def score(hits):
    nodes={(a,b) for a,b,*_ in hits}
    pairs={lab for lab,side,q,*_ in hits if q==1 and side=='chain' and
           any(r[:3]==(lab,'tail',1) for r in hits)}
    return len(nodes),len(pairs)

def shift_test(d,tol):
    # Perturb only the split inside R; keep all repeats, parent, cap and
    # A_i fragments unchanged. Score each side of each B cut at most once.
    shifts=np.r_[0.,np.linspace(-35,-.05,10000),np.linspace(.05,35,10000)]
    x=np.array([p[0] for p in d['peaks']])
    scores=np.zeros(len(shifts),dtype=int)
    for lab,left,right in fragments(d['n']):
        if not lab.startswith('B'): continue
        for v in [left-shifts,right+shifts]:
            ok=np.zeros(len(v),dtype=bool)
            for q in [1,2]:
                t=mz(v,q)
                k=np.searchsorted(x,t*(1-tol*1e-6))
                ok|=(t>=100)&(k<len(x))&(x[np.minimum(k,len(x)-1)]<=t*(1+tol*1e-6))
            scores+=ok
    return scores[0],scores[1:].max(),sum(scores[1:]>=scores[0])

def run(keys):
    with open('results/chain.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow(['key','scan','n','cut','side','z','theory','observed','ppm','intensity'])
        for key in keys:
            for d in json.loads(Path('results',key+'.json').read_text())['ms2']:
                if d['pep']!='SMGG' or d['z']!=2 or d['n']<2 or d['offset']:continue
                h=annotate(d)
                for r in h:w.writerow([key,d['scan'],d['n'],*r])
                print(key,d['scan'],d['n'],'paired scores @5/10',score(annotate(d,5)),score(h),
                      'succinate', [score(annotate(d,10,j)) for j in range(d['n']+1)],
                      'internal split score/decoy max/#as-good',*map(int,shift_test(d,10)))
                if h:print(' '.join(f'{lab}{"+" if s=="tail" else "-"}{q}:{obs:.5f}({err:+.1f})' for lab,s,q,t,obs,err,y in h))

if __name__=='__main__':
    run(sys.argv[1:])
