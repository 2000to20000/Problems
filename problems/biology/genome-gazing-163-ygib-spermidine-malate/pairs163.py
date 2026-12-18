"""Exploratory test: can two coexisting ligases be paired with their adjacent tails?"""
import csv
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from families163 import obtain

def kmers(s,k=3):
    return set(s[i:i+k] for i in range(len(s)-k+1))

def jaccard(a,b):
    return len(a&b)/max(1,len(a|b))

def pairing(a,b):
    # Signed difference between the two possible pairings.
    aligned=jaccard(a[0],b[0])+jaccard(a[1],b[1])
    crossed=jaccard(a[0],b[1])+jaccard(a[1],b[0])
    return max(aligned,crossed),aligned-crossed

def predict():
    seqs={r[0]:r[-1] for r in obtain()}
    pairs=defaultdict(list)
    for r in csv.DictReader(open('results/families.csv')):
        if r['category']=='near':pairs[r['proteome']].append(r)
    data={}
    for up,group in pairs.items():
        if len(group)!=2 or len({x['ligase'] for x in group})!=2: continue
        lig=[kmers(seqs[x['ligase']],4) for x in group]
        tails=[seqs[x['entry']] for x in group]
        parts=[[kmers(s) for s in a] for a in [[s[-12:] for s in tails],[s[-60:] for s in tails],[s[:-60] for s in tails]]]
        data[up]=(group[0]['genus'],lig,parts)
    with open('results/pairs.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['proteome','genus','reference','reference_genus','ligase_margin','last12','last60','core'])
        for up,(genus,lig,parts) in data.items():
            # Choose comparator solely by enzyme similarity; no tail features.
            _,ref=max((pairing(lig,a)[0],k) for k,(g,a,b) in data.items() if g!=genus)
            g,a,b=data[ref]
            margin=pairing(lig,a)[1]
            w.writerow([up,genus,ref,g,round(margin,6),*[int(np.sign(margin*pairing(p,q)[1])) for p,q in zip(parts,b)]])

def report():
    rows=list(csv.reader(open('results/pairs.csv')))[1:]
    print(len(rows),len(set(r[1] for r in rows)))
    for i in [5,6,7]:
        bygenus=defaultdict(list)
        for r in rows:bygenus[r[1]].append(int(r[i]))
        print(i,Counter(r[i] for r in rows),np.mean([np.mean(v) for v in bygenus.values()])/2+.5)

if __name__=='__main__':
    predict()
    report()
