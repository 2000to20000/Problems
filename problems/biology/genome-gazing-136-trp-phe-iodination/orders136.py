"""Exact sequence-scrambling stress test: every distinct ordering with the same terminal residue.
The matched b/y count for a cut depends only on the prefix composition, so dynamic
programming can count even millions of orderings without sampling or storing them."""
from sea136 import *
from functools import lru_cache
from math import factorial,prod
import pandas as pd

def test(s,j,shift,scans):
    mass={**aa,'*':aa[s[j]]+shift}
    tagged=s[:j]+'*'+s[j+1:]
    bins=Counter(tagged[:-1])
    keys=sorted(bins)
    full=tuple(bins[k] for k in keys)
    norders=factorial(len(s)-1)//prod(factorial(q) for q in full)
    total=mz(s)+shift
    def cut(t):
        if not any(t):return 0
        b=sum(mass[k]*n for k,n in zip(keys,t))
        return sum((match(p,b+H)>=0)+(match(p,total-b+H)>=0) for p in scans)
    @lru_cache(None)
    def hist(t):
        if not any(t):return Counter({0:1}),['']
        dist=Counter()
        best=-1
        examples=[]
        points=cut(t)
        for i,num in enumerate(t):
            if not num:continue
            prev=t[:i]+(num-1,)+t[i+1:]
            spectrum,words=hist(prev)
            for score,count in spectrum.items():
                dist[score+points]+=count
            top=max(spectrum)
            if top>best:
                best=top
                examples=[]
            if top==best:
                examples.extend(w+keys[i] for w in words[:max(0,5-len(examples))])
        return dist,examples
    distribution,words=hist(full)
    assert sum(distribution.values())==norders
    score=sum(len(hits(p,ions(s,j,shift))) for p in scans)
    result=dict(seq=s,site=j+1,shift=round(shift,6),spectra=len(scans),orders=norders,score=score,
                best=max(distribution),tied=distribution[score],better=sum(c for n,c in distribution.items() if n>score),
                top_examples=','.join(w+s[-1] for w in words))
    print(result)
    hist.cache_clear()
    return result

arch=pd.read_csv(out/'archive_psms.tsv',sep='\t')
peaks=pd.read_csv(base/'identify284/target_peaks.tsv',sep='\t')
groups=peaks.merge(arch[arch.form=='I'],on=['run','scan']).groupby(['run','scan'])
rows=[test(sus,3,I,[sorted(p.mz) for _,p in groups])]
sea=pd.read_csv(out/'sea_pairs.tsv',sep='\t')
vs=pd.read_csv(out/'variants.tsv',sep='\t')
titles={(s,j,I):set(sea[(sea.seq==s)&(sea.site==j+1)&(sea.form=='iodine')&(sea.n>=6)].title)
        for s,j in [('GFVGNDNFLTTGR',1),('FAEDLLFRLR',6),('STDGWGGLQSVR',4)]}
for s in ['AFHTLSGQAATWR','AFHTLTGQAATWR']:
    titles[s,11,I+43.005814]=set(vs[(vs.seq==s)&(vs.form=='combined')&(vs.n>=6)].title)
keep=set.union(*titles.values())
observed={t:p for file in sorted(pub.glob('*.MGF')) for t,rt,z,m,p,y in parse(file) if t in keep}
for (s,j,d),ids in titles.items():
    rows.append(test(s,j,d,[observed[t] for t in sorted(ids)]))
save('order_test.tsv',rows)
