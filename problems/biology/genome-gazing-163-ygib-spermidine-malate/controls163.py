"""Full early-run controls and charge-conserving backbone products."""
import csv, json
from collections import Counter
from pathlib import Path
import numpy as np
from bottom163 import load
from audit163 import aa, mass, water, spd, mod, repeat, iso, O, H, S, proton, ppm, mz

b2=mass('SM')-water+proton
t={'b2':b2,'b3':b2+aa['G'],'a2':b2-12-O,'a2loss':b2-24-O-4*H-S,
   'amine':spd+proton,'OHamine':spd+O+proton,'S1':spd+repeat+proton,
   'S2':spd+2*repeat+proton,'S3':mz(spd+3*repeat,2),'short2':mz(mass('GG')+mod[3],2)}
for i,p in enumerate(['G','GG','MGG'],1):
    t['y'+str(i)]=mz(mass(p)+mod[4],3)
    t['y'+str(i)+'i']=mz(mass(p)+mod[4]+iso,3)

def test(key,w):
    counts=Counter()
    xx=np.array(list(t.values()))
    for sn,rt,l,a,z,x,y in load(key):
        if l!=2: continue
        counts['MS2']+=1
        if not x:continue
        x=np.array(x)
        indices=np.searchsorted(x,xx*(1-1e-5))
        hit={name:idx for name,idx in zip(t,indices) if idx<len(x) and x[idx]<=t[name]*(1+1e-5)}
        n=next((i for i in (4,3,2) if z and any(abs(ppm(a,mz(mass('SMGG')+mod[i]+j*iso,z)))<=10 for j in [0,1])),0)
        if n: counts[f'n{n}']+=1
        flags={'full':{'b2','b3','y1','y2','y3'}<=hit.keys(),
               'two':{'b2','y2'}<=hit.keys(),'short':{'b2','short2'}<=hit.keys(),
               'amine':'amine' in hit,'OHamine':'OHamine' in hit,
               'three':{'y1','y2','y3'}<=hit.keys()}
        for lab,flag in flags.items():
            if flag:
                counts[lab]+=1
                if n:counts[lab+str(n)]+=1
        if not (n or flags['full'] or flags['short']):continue
        for label,j in hit.items():
            w.writerow([key,sn,round(a,7),z,n,label,round(t[label],7),round(x[j],7),round(ppm(x[j],t[label]),3),round(y[j])])
    return counts

if __name__=='__main__':
    total=Counter()
    with open('results/product_ions.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow('key scan prec z n fragment theory observed ppm intensity'.split())
        for key in ['ec14','kp14','se14','ferg14']:
            c=test(key,w)
            print(key,c)
            total+=c
        print('14-SPD',total)
        for key in ['ec38','kp38','se38','ferg38','ec80','49']:
            print(key,test(key,w))
