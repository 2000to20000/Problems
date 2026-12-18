"""Further challenges to CLIO assignments: non-iodine competitors, extra mass states,
charge/isotope duplicates, diagnostic fragments, unselected modified candidates."""
from sea136 import *
from concurrent.futures import ProcessPoolExecutor
import pandas as pd

def reference():
    seen=set()
    for row in csv.DictReader(open(out/'predicted.tsv'),delimiter='\t'):
        seq=row['seq']
        ix=[0]+[x.end() for x in re.finditer('[RK](?!P)',seq)]
        for i in range(len(ix)-1):
            for right in ix[i+1:i+3]:
                s=seq[ix[i]:right]
                if 6<=len(s)<=38 and all(a in aa for a in s):seen.add(s)
    return sorted((mz(s,CAM),s) for s in seen)

def score(s,j,d,pk,z):
    # Matched b/y positions, counting each once, even if also detected doubly charged
    theory=ions(s,j,d,CAM)
    h=hits(pk,theory)
    if z>=3:
        h.update(hits(pk,{key:(v+H)/2 for key,v in theory.items() if key not in h}))
    return h

def work(files):
    db=reference()
    masses=[m for m,s in db]
    focus=set(pd.read_csv(out/'sea_pairs.tsv',sep='\t').query('n>=6').title)
    assign=[]; diagnostics=[]; counts=[]; controls=[]
    for file in files:
        c=Counter(); unique=defaultdict(set)
        for title,rt,z,m,pk,y in parse(file):
            if len(pk)<9:continue
            scan=title.split('_')[-1]
            c['spectra']+=1
            unique['spectra'].add(scan)
            markers=[]
            for key,mm in imm.items():
                if match(pk,mm)>=0:
                    markers.append(key)
                    c[key]+=1
                    unique[key].add(scan)
            investigate=title in focus or any(a in markers for a in 'WF')
            if investigate:
                row=dict(title=title,z=z,neutral=round(m,5),rt=round(rt,3),markers=''.join(markers))
                for name,x in [('iF',imm['F']),('iW',imm['W']),('GF_b2',aa['G']+aa['F']+I+H),
                               ('GF_a2',imm['F']+aa['G']),('F_y1',aa['F']+I+water+H)]:
                    pos=match(pk,x)
                    row[name]=pk[pos] if pos>=0 else ''
                    row[name+'_pct']=round(100*y[pos]/max(y),2) if pos>=0 else 0
                diagnostics.append(row)
            states=[('I',I),('I_CH2',I+14.01565),('I_HNCO',I+43.005814),('di',2*I)]
            if investigate:states.extend([('native',0),('oxidation',15.994915),('deam',deam)])
            for label,d in states:
                for iso in ([0,1,2] if investigate else [0,1]):
                    v=m-d-iso*1.003355
                    for mass,s in db[bisect_left(masses,v-m*5e-6):bisect_left(masses,v+m*5e-6)]:
                        sites={'native':'','oxidation':'M','deam':'NQ'}.get(label,'FW')
                        if not any(a in s for a in sites) and sites:continue
                        if not investigate and label=='I' and iso==0 and z==2:continue
                        for j in ([-1] if not sites else [i for i,a in enumerate(s) if a in sites]):
                            h=score(s,j,d,pk,z)
                            if len(h)<(4 if investigate else max(8,.30*(2*len(s)-2))):continue
                            assign.append(dict(title=title,rt=round(rt,3),z=z,label=label,seq=s,
                                site=s[j]+str(j+1) if j>=0 else '-',n=len(h),iso=iso,
                                ppm=round((v-mass)*1e6/m,3),markers=''.join(markers),ions=','.join(h)))
            # empirical CAM control, only spectra for which an exact match is possible
            for label,d in [('CAM',0),('free',CAM)]:
                v=m+d
                for mass,s in db[bisect_left(masses,v-m*5e-6):bisect_left(masses,v+m*5e-6)]:
                    if s.count('C')!=1:continue
                    h=hits(pk,ions(s,cam=CAM-d))
                    if len(h)>=max(8,.35*(2*len(s)-2)):
                        controls.append(dict(title=title,seq=s,n=len(h),label=label,ions=','.join(h)))
        counts.append(dict(run=file.name.split('.')[0],**{a:c[a] for a in ['spectra',*imm]},
                        **{'unique_'+a:len(unique[a]) for a in ['spectra',*imm]}))
        print(counts[-1],flush=True)
    return assign,diagnostics,counts,controls

if __name__=='__main__':
    files=sorted(pub.glob('*.MGF'))
    assert len(files)==10
    with ProcessPoolExecutor(3) as pool:
        results=list(pool.map(work,[files[i::3] for i in range(3)]))
    for k,name in enumerate(['challenges','markers','denominators','sea_cys']):
        merged=[r for res in results for r in res[k]]
        if k==0:merged.sort(key=lambda r:-r['n'])
        save(name+'.tsv',merged)
