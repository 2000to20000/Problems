"""Report counts, de-duplicate spectra and check protein-specific evidence."""
from ions136 import *
import pandas as pd
from Bio import SeqIO
import re, numpy as np

def read(p):
    return pd.read_csv(out/(p+'.tsv'),sep='\t')
def norm(s):return s.replace('I','L')
def count(f):
    print('rows, unique spectra, unique sequences (L/I merged)',len(f),len(f.drop_duplicates(['run','scan'])),f.seq.map(norm).nunique())

sea=read('sea_pairs')
markers=read('markers')
f=sea[(sea.form=='iodine')&(sea.n>=10)].merge(markers,on=['title','z','rt'])
f.to_csv(out/'sea_strong.tsv',sep='\t',index=False)
print('monoiodine, >=10',f.groupby('seq').agg({'title':'size','iso':'sum','n':'max'}))
for a in 'WF':
    x=markers[(markers['i'+a]/imm[a]-1).abs()<1e-5]
    print(a,'10ppm, blocks',len(x),'unique',len(set((t.split('-')[0],t.split('_')[-1]) for t in x.title)))
c=read('sea_cys')
for state,group in c.groupby('label'):
    print(state,len(group),group.title.nunique(),group.seq.map(norm).nunique())
v=read('variants')
v=v[(v.form=='combined')&v.seq.isin(['AFHTLSGQAATWR','AFHTLTGQAATWR'])&(v.n>=6)]
print('combined forms',len(v),v.imm.notna().sum(),'y2/y1',sum('y2' in x and 'y1' in x for x in v.ions))
print('controls',read('denominators').sum(numeric_only=True).to_dict())
print('comparison',read('sixframe').query('marker==1').groupby('seq').n.max().sort_values(ascending=False).head(4))

db={r.id:norm(str(r.seq)) for r in SeqIO.parse(next((base/'identify284').glob('GCF*2_ASM*.faa')),'fasta')}
f=pd.concat([read(p.stem) for p in sorted(out.glob('R?_*.tsv')) if p.stem.endswith('_ms2')],ignore_index=True)
assert f.run.nunique()==6 or '--partial' in sys.argv
t=f[(f.pass_filter==1)]
print('target hits')
print(t[t.seq==sus][['run','scan','prec','ppm','state','site','n','marker_pct']].to_string(index=False))
print('native max',f[f.seq.eq(sus)&f.state.eq('native')].n.max())
print('W97 max',f[f.seq.eq(sus)&f.site.eq(10)&f.state.eq('I')].n.max())
controls=t[t.seq.str.contains('C')&t.state.isin(['native','CAM'])]
for state,group in controls.groupby('state'):
    print(state)
    count(group)
    print(group.groupby('run').seq.nunique())
    count(group[group.n>=10])
print('CAM leads',controls[controls.state.eq('CAM')].nlargest(6,'n').to_string(index=False))
print('W and F hits with iodine')
iod=t[t.state.isin(['I','I_deam'])]
print(iod.groupby(['state','seq']).agg({'n':'max','marker_pct':'max','run':'size'}).sort_values('n',ascending=False).head(15))
iod.to_csv(out/'culture_I.tsv',index=False,sep='\t')
print('native W controls')
for subset in (t,t[t.run.str.endswith('_C')]):
    ww=subset[subset.seq.str.contains('W')&subset.state.eq('native')]
    count(ww)
    print('strict n>=10')
    count(ww[ww.n>=10])
rows=[]
for pid in ['WP_029444996.1','WP_029444997.1','WP_029444998.1','WP_029444999.1','WP_029445000.1']:
    for seq in t.seq.unique():
        s=norm(seq)
        if s not in db[pid] or sum(s in protein for protein in db.values())!=1:continue
        for row in t[(t.seq==seq)&(t.n>=10)].itertuples():
            rows.append(dict(protein=pid,seq=seq,run=row.run,scan=row.scan,state=row.state,n=row.n,ppm=row.ppm,ions=row.ions))
save('expression.tsv',rows)
e=pd.DataFrame(rows)
print('protein-unique evidence',e.groupby(['protein','run']).seq.nunique().unstack(fill_value=0))
print(e[e.protein=='WP_029444998.1'].groupby('seq').agg({'run':'nunique','n':'max'}))
summary=[]
for run,group in f.groupby('run'):
    p=read(run+'_trace')
    apex=p.loc[p.groupby('state').intensity.idxmax()].set_index('state')
    x=p[p.state.eq('native')&p.rt.between(40,63)]
    top=x.intensity.max()
    raw=group[group.seq==sus]
    native=raw[raw.state=='native']
    m=raw[(raw.state=='I')&(raw.site==4)].nlargest(1,'n').iloc[0]
    summary.append(dict(run=run,scan=m.scan,hits=m.n,ppm=m.ppm,marker_pct=m.marker_pct,I_apex=apex.loc['I','intensity'],
                        rt=apex.loc['I','rt'],native_max_ions=native.n.max(),native_window_apex=top,
                        native_all_apex=apex.loc['native','intensity'],native_rt=apex.loc['native','rt']))
save('culture_summary.tsv',summary)
print(pd.DataFrame(summary).to_string(index=False))

windows=pd.concat([read(run+'_windows') for run in sorted(f.run.unique())])
windows['bracket']=windows.ions.fillna('').apply(lambda v:{'y7','y8'}<=set(v.split(',')))
windows=windows.sort_values('n',ascending=False).drop_duplicates(['run','scan','state'])
print('isolation window coverage',windows.groupby('state').n.agg(['size','max']))
for cutoff in (8,9,10,11):
    w=windows[windows.bracket & (windows.n>=cutoff)].drop_duplicates(['run','scan'])
    print('y7,y8 and threshold',cutoff,w.groupby('state').scan.size().to_dict(),'with marker',sum(w.marker_pct>0))
windows[windows.bracket & (windows.n>=8)].to_csv(out/'brackets.tsv',sep='\t',index=False)
dd=pd.concat([read(x.stem) for x in out.glob('*_decoys.tsv') if x.stat().st_size])
print('reverse checks',dd.groupby('state').n.agg(['size','max']))
early=[]
for run in sorted(f.run.unique()):
    p=read(run+'_early')
    near=p[(p.rt-p.loc[p.parent.idxmax(),'rt']).abs()<.28]
    best=t[(t.run==run)&(t.seq=='FSEITSSGDYR')].nlargest(1,'n')
    early.append(dict(run=run,rt=near.loc[near.parent.idxmax(),'rt'],
                     corr=near.parent.corr(near.next_peak),n=len(near),
                     scan=best.scan.iloc[0] if len(best) else '',ions=best.n.iloc[0] if len(best) else '',
                     scan_rt=best.rt.iloc[0] if len(best) else ''))
save('early.tsv',early)
print(pd.DataFrame(early).to_string(index=False))
