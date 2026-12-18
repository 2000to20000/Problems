"""Repeat locus and ligand checks, comparing the original proxy to TM-align."""
import sys, csv, re
from pathlib import Path
sys.path.insert(0,'.analysis_deps')
from Bio import SeqIO
from Bio.SeqUtils import seq1
from Bio.PDB import PDBParser, ShrakeRupley
from tmtools import tm_align
import numpy as np
from scipy.spatial.distance import cdist

base=Path('audit_inputs/verify-136')
out=Path('results136')
out.mkdir(exist_ok=True)
folder=base/'seq4'
fasta={r.id:str(r.seq) for r in SeqIO.parse(next((base/'identify284').glob('GCF*2_ASM*.faa')),'fasta')}
genes=[]
for line in next(folder.glob('*.gff')).read_text().splitlines():
    cols=line.split('\t')
    if len(cols)!=9 or cols[2]!='CDS': continue
    d=dict(i.split('=',1) for i in cols[8].split(';') if '=' in i)
    genes.append((d.get('protein_id',''),cols[3],cols[4],cols[6],d.get('product','')))
sus=[i for i,r in enumerate(genes) if 'susd' in r[-1].lower()]
print(len(fasta),len(sus),[(k,s.index('GTDWGDNGVWR')+1) for k,s in fasta.items() if 'GTDWGDNGVWR' in s])
for i,r in enumerate(genes):
    if re.search("haloperoxidase|crtac",r[-1],re.I):
        print(r,[(i-j,genes[j]) for j in sus if abs(i-j)<=5])
model=PDBParser(QUIET=True).get_structure('af',folder/'A0A1G7GZQ1_v6.pdb')[0]['A']
def chain(c):
    return [r for r in c if r.id[0]==' ' and 'CA' in r]
def aa(rs):
    return ''.join(seq1(r.resname) for r in rs)
def xyz(rs):
    return np.array([r['CA'].coord for r in rs],float)
def side(r):
    return np.array([a.coord for a in r if a.name not in ('CA','C','N','O','CB')])
assert aa(chain(model))==fasta['WP_029444996.1']
ShrakeRupley(n_points=960).compute(model,level='R')
print('CA distance',model[91]['CA']-model[97]['CA'])
print('SASA (whole, ring)',[(r.id[1],round(r.sasa,2),round(sum(a.sasa for a in r if a.name not in ('CA','C','N','O','CB')),2)) for r in model if r.resname=='TRP'])
with (out/'fits.tsv').open('w',newline='') as h:
    wr=csv.writer(h,delimiter='\t')
    wr.writerow('ref chain ligand range n rmsd TMquery TMref W91_nearest W97_nearest W91_A W97_A Trp_within_6A'.split())
    for name in ['3CK8','3EJN']:
        pdb=PDBParser(QUIET=True).get_structure(name,folder/(name+'.pdb'))[0]
        print(name,set(r.resname for r in pdb.get_residues() if r.id[0].startswith('H_')))
        for c in pdb:
            rs=chain(c)
            if len(rs)<300:continue
            coords=xyz(rs)
            sugars={k.id:np.array([a.coord for r in k if r.resname in ('GLC','BGC','G6D') for a in r]) for k in pdb}
            sugars={k:v for k,v in sugars.items() if len(v)}
            if not sugars:continue
            key=min(sugars,key=lambda k:cdist(coords,sugars[k]).min())
            lig=sugars[key]
            if name=='3CK8' and c.id=='A':
                for n in [131,137]:
                    s=[a.coord for a in c[n] if a.name not in ('N','C','O','CA')]
                    print(n,c[n].resname,'closest het',min((cdist(s,[a.coord]).min(),str(a.parent)) for a in pdb.get_atoms() if a.parent.id[0].startswith('H_')),'sugar',cdist(s,lig).min())
            for start,end in [(1,529),(30,529),(40,350)]:
                q=[r for r in chain(model) if start<=r.id[1]<=end]
                fit=tm_align(xyz(q),coords,aa(q),aa(rs))
                def move(x):return x@fit.u.T+fit.t
                a,b=np.array([list(fit.seqxA),list(fit.seqyA)])!='-'
                idx,jdx=np.where(b[a])[0],np.where(a[b])[0]
                rms=np.sqrt(np.mean(np.sum((move(xyz(q)[idx])-coords[jdx])**2,axis=1)))
                assert abs(rms-fit.rmsd)<.05
                near=[rs[cdist(move(xyz([model[n]])),coords).argmin()] for n in (91,97)]
                ds={r.id[1]:round(cdist(move(side(r)),lig).min(),2) for r in model if r.resname=='TRP'}
                row=[name,c.id,key,f'{start}-{end}',len(idx),round(rms,2),round(fit.tm_norm_chain1,3),round(fit.tm_norm_chain2,3),*[r.resname+str(r.id[1]) for r in near],ds[91],ds[97],','.join(str(k) for k,v in ds.items() if v<=6)]
                print(row)
                wr.writerow(row)
