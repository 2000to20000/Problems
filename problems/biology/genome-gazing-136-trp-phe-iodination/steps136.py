"""Sequence-independent search for residue mass steps and for recurrent markers."""
from sea136 import *
import pandas as pd
from collections import Counter

steps={'F':aa['F']+I,'W':aa['W']+I,'W+CH2':aa['W']+I+14.01565,
       'W+HNCO':aa['W']+I+43.005814,'F_low':aa['F']+I-.037,'F_high':aa['F']+I+.037}
diagnostics={**imm,'W+CH2':imm['W']+14.01565,'W+HNCO':imm['W']+43.005814}
rows=[]
for f in sorted(pub.glob('*.MGF')):
    for title,rt,z,m,pk,y in parse(f):
        if len(pk)<9:continue
        for typ,v in steps.items():
            j=match(pk,diagnostics[typ]) if typ in diagnostics else -1
            delta=[]
            for x in pk:
                if x+v>pk[-1]+.01:break
                pos=bisect_left(pk,x+v-.0035)
                if pos<len(pk) and abs(pk[pos]-x-v)<.0035:
                    delta.append((x,pk[pos]))
            if delta or j>=0:
                rows.append(dict(title=title,run=title.split('-')[0],z=z,m=round(m,5),rt=round(rt,3),kind=typ,
                                 marker=round(100*y[j]/max(y),2) if j>=0 else 0,
                                 steps=len(delta),pairs=';'.join(f'{x}:{a}' for x,a in delta)))
save('steps.tsv',rows)
df=pd.DataFrame(rows)
df['mass']=df.m.round(1)
print(df.groupby('kind').agg({'steps':['size','sum','max']}))
for kind in steps:
    print(kind,df[df.kind==kind].groupby('mass').agg({'steps':'sum','title':'size','run':'nunique','marker':'max'}).sort_values(['run','title'],ascending=False).head(5))
