# Enumerate tryptic peptides (0-1 missed cleavages, Trypsin/P-style cut after K/R not before P) of the 13 C. baltica 18 SusD/RagB proteins
# and compute neutral monoisotopic masses for unmodified and +I forms.
import glob, re
from pyteomics import mass
I = 125.8966481  # I - H
rows=[]
for fn in sorted(glob.glob('seq/A0A0A7*.fa')):
    L=open(fn).read().split('\n'); acc=L[0][1:].split()[0]; name=L[0].split(' ',1)[1].strip(); seq=''.join(L[1:]).strip()
    cuts=[0]+[m.end() for m in re.finditer(r'[KR](?!P)',seq)]
    if cuts[-1]!=len(seq): cuts.append(len(seq))
    for i in range(len(cuts)-1):
        for mc in (0,1):
            if i+1+mc>len(cuts)-1: continue
            pep=seq[cuts[i]:cuts[i+1+mc]]
            if 'W' in pep and 6<=len(pep)<=40:
                m=mass.calculate_mass(sequence=pep)
                rows.append((acc,name,cuts[i]+1,pep,pep.count('W'),round(m,4),round(m+I,4)))
with open('susd_trp_peptides.tsv','w') as o:
    o.write('protein\tname\tstart\tpeptide\tnW\tM_unmod\tM_plusI\n')
    for r in rows: o.write('\t'.join(map(str,r))+'\n')
print(len(rows),'Trp-containing candidate peptides')
for r in rows:
    if r[3] in ('GWYGLYGDLDTTTDER','WGDDGLDQLTTTTNWDENNK','ITEMQAGTDFTQQENYQVWR','WEDIDIDNLDYR','AWAYDVFGGEGFNNLPK'): print(r)
