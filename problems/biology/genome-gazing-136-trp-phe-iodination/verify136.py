"""Independent integrity and consistency assertions for the reported tables."""
from ions136 import *
import pandas as pd
import gzip, hashlib, json, re
from itertools import product

def table(file):
    return pd.read_csv(file,sep='\t')

def digest(path):
    with path.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()

def formulas():
    # Solve for H by rounding, rather than iterating as in the archived script.
    atoms=dict(C=12.,N=14.00307400443,O=15.99491461957,P=30.97376199842,S=31.9720711744,
               F=18.99840322,Cl=34.968852682,Br=78.9183376,I=126.9044719)
    metals={'':0,'Na':22.989769282,'K':38.9637064864,'Fe':55.93493633,'Ca':39.962590863,
            'Mg':23.985041697,'Zn':63.92914201,'Cu':62.92959772}
    target=125.89664687
    matches={}
    for ns in product(*(range(i+1) for i in (10,5,8,2,3,2,2,1,1))):
        hal=sum(ns[-4:])
        if hal>2:continue
        m=sum(x*y for x,y in zip(atoms.values(),ns))
        if m>target+3.1:continue
        for name,metal in metals.items():
            h=round((target-m-metal)/1.00782503223)
            if not ((-3<=h<=0) if name else (-2<=h<=20)):continue
            if not -.5<=ns[0]+(ns[1]-h-hal)/2<=8:continue
            mass=m+metal+h*1.00782503223
            ppm=(mass-target)/1387.44425*1e6
            if abs(ppm)>5:continue
            comp={'C':ns[0],'H':h,**dict(zip(atoms,ns))}
            key=''.join(f'{k}{v}' for k,v in comp.items() if v)+(name+'1' if name else '')
            matches[key]=ppm
    old=json.loads((base/'check3_formula_candidates.json').read_text())
    assert len(matches)==len(old) and all(abs(matches[r['formula']]-r['ppm'])<1e-6 for r in old)
    print('Formula candidates, at 5 and 2 ppm:',len(matches),sum(abs(x)<=2 for x in matches.values()))

formulas()
for name in ['sea','genomes','strains','culture']:
    frame=table(pub/(name+'.tsv'))
    for row in frame.itertuples():
        f=pub/row.url.split('/')[-1]
        assert f.stat().st_size==row.bytes and digest(f)==row.sha256,f
    print('Verified',name,len(frame))
for r in table(out/'profiles.tsv').itertuples():assert digest(pub/(r.id+'.hmm'))==r.sha256
for ext,folder in [('faa','identify284'),('gff','seq4')]:
    f=next(pub.glob('GCF_000468615.2*.'+ext+'.gz'))
    with gzip.open(f) as h: assert h.read()==next((base/folder).glob('GCF_000468615.2*.'+ext)).read_bytes()

arc=table(out/'archive_psms.tsv')
assert len(arc)==12 and (arc.margin>0).all() and (arc['y8-y7']-(aa['W']+I)).abs().max()<.0035
assert table(out/'culture_counts.tsv').ms2.sum()==274231
t=table(out/'culture_I.tsv')
for r in arc.itertuples():
    a=t[(t.run==r.run)&(t.scan==r.scan)&(t.seq==sus)&(t.site==4)]
    assert len(a)==1 and abs(a.marker_pct.iloc[0]-r.pct)<.02
    assert set(r.ions.split(','))<=set(a.ions.iloc[0].split(','))
windows=table(out/'brackets.tsv')
assert (windows.marker_pct>0).all()
keys=lambda d:set(zip(d.run,d.scan))
assert keys(arc)<=keys(windows[windows.n>=9])
assert [len(keys(windows[windows.n>=i])) for i in range(8,12)]==[39,28,23,19]
assert t[t.seq!=sus].marker_pct.max()==0
full=pd.concat([table(p) for p in out.glob('R*_ms2.tsv')],ignore_index=True)
passing=full[full.pass_filter==1]
control=passing[passing.run.str.endswith('_C')&passing.seq.str.contains('W')]
for states,expected in [(['native'],1538),(['native','ox'],1553)]:
    seqs=control[control.state.isin(states)].seq.str.replace('I','L').drop_duplicates()
    assert seqs.str.count('W').sum()==expected
cys=passing[passing.seq.str.contains('C')&(passing.n>=10)]
assert [len(keys(cys[cys.state==s])) for s in ('native','CAM')]==[149,1]
vhpo=table(out/'expression.tsv').query("protein=='WP_029444998.1'")
assert vhpo.seq.nunique()==9 and vhpo[vhpo.seq=='FTVDTDDATR'].run.nunique()==6
from culture136 import spectra,arrays
sp=next(sp for sp in spectra(next(pub.glob('Biodiv*R3_C*.gz'))) if b'scan=23803"' in sp)
p,y=arrays(sp)
weak='LFLGNIGKLWLNK'
assert localize(weak,p.tolist(),9)['margin']==-2
assert sum(y[i]<.01*max(y) for i in hits(p.tolist(),ions(weak,9)).values())==9
assert table(out/'denominators.tsv').spectra.sum()==162674
f=table(out/'sea_strong.tsv').query("seq=='GFVGNDNFLTTGR'")
assert len(f)==8 and set(f.site)=={2} and f.iso.sum()==4 and f.n.sum()==90
assert f[['iF','GF_b2','GF_a2']].notna().all().all()
assert table(out/'open.tsv').groupby('group',sort=False).hits.max().tolist()==[69,90]
assert len(table(out/'strains.tsv').query('exact==1'))==6
assert (table(out/'fits.tsv')[['W91_A','W97_A']]<6).all().all()
for report in ['REPORT.md','REPRODUCE-136.md']:
    for link in re.findall(r'\]\(([^)]+)\)',Path(report).read_text(encoding='utf8')):
        if not link.startswith('https://'):assert Path(link).exists(),link
print('Checks passed: scan identities, ion subsets, denominators, carrier genomes, distances and local links.')
