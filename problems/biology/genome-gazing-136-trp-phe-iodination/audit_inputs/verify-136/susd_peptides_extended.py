# Extended SusD/RagB Trp peptide list for #136 blind-spot check.
# Includes: fully tryptic with 0, 1 or 2 missed cleavages; semi-tryptic peptides (one end tryptic or protein terminus,
# the other end non-tryptic) with 0-2 missed internal cleavages; length 6-40; must contain W.
# Met oxidation is handled at scoring time (mass offsets), not by listing.
import glob, re
AA={'G':57.02146372,'A':71.03711378,'S':87.03202840,'P':97.05276385,'V':99.06841391,'T':101.04767847,
 'C':103.00918478,'L':113.08406398,'I':113.08406398,'N':114.04292744,'D':115.02694302,'Q':128.05857751,
 'K':128.09496301,'E':129.04259309,'M':131.04048491,'H':137.05891186,'F':147.06841391,'R':156.10111102,
 'Y':163.06332853,'W':186.07931295}
H2O=18.01056468; I=125.89664
def mass(p): return H2O+sum(AA[a] for a in p)
def is_tryp_site(seq, i):
    # cleavage after residue i (0-based) by trypsin: K/R not followed by P
    return seq[i] in 'KR' and not (i+1 < len(seq) and seq[i+1]=='P')
rows={}
for fn in sorted(glob.glob('seq/A0A0A7*.fa')):
    L=open(fn).read().split('\n'); acc=L[0][1:].split()[0]; name=L[0].split(' ',1)[1].strip(); seq=''.join(L[1:]).strip()
    n=len(seq)
    bounds=sorted(set([0,n]+[i+1 for i in range(n) if is_tryp_site(seq,i)]))
    bset=set(bounds)
    for s in range(n):
        for e in range(s+6, min(n, s+40)+1):
            pep=seq[s:e]
            if 'W' not in pep: continue
            left_ok = s in bset; right_ok = e in bset
            internal = sum(1 for b in bounds if s < b < e)
            if internal > 2: continue
            if left_ok and right_ok: kind='tryptic_mc%d'%internal
            elif left_ok or right_ok: kind='semitryptic_mc%d'%internal
            else: continue
            key=(acc,s+1,pep)
            if key not in rows: rows[key]=(acc,name,s+1,pep,pep.count('W'),pep.count('M'),kind,round(mass(pep),4),round(mass(pep)+I,4))
with open('susd_trp_peptides_extended.tsv','w') as o:
    o.write('protein\tname\tstart\tpeptide\tnW\tnM\tkind\tM_unmod\tM_plusI\n')
    for k in sorted(rows): o.write('\t'.join(map(str,rows[k]))+'\n')
import collections
c=collections.Counter(v[6] for v in rows.values())
print(len(rows),'extended peptides', dict(sorted(c.items())))
old=set(l.split('\t')[3] for l in open('susd_trp_peptides.tsv').read().splitlines()[1:])
new_tryp=set(v[3] for v in rows.values() if v[6].startswith('tryptic'))
print('old list', len(old), 'tryptic 0-2mc', len(new_tryp), 'old subset of new:', old <= new_tryp)
