# Usage: python3 annotate_run.py RUN
# Adds deposited MS-GF+ rank-1 peptide, mods, Q-value for each scan to runs/scored_A_RUN.tsv, scored_B_RUN.tsv, immonium_RUN.tsv
import gzip, sys
import pandas as pd
from lxml import etree
B='/workspace/genome-gazing/verify-136/'
run=sys.argv[1]
fn=B+'data/Biodiversity_C_Baltica_T240_%s_27Jan16_Arwen_15-07-13_msgfplus.mzid.gz' % run
pep={}; ident={}; db={}; ev={}
with gzip.open(fn,'rb') as fh:
    for _,el in etree.iterparse(fh, events=('end',)):
        t=etree.QName(el).localname
        if t=='DBSequence': db[el.get('id')]=(el.get('accession'), el.findtext('{*}Seq') or '')
        elif t=='PeptideEvidence': ev.setdefault(el.get('peptide_ref'), el.get('dBSequence_ref'))
        elif t=='Peptide':
            mods=[(m.get('location'), round(float(m.get('monoisotopicMassDelta')),3)) for m in el.findall('{*}Modification')]
            pep[el.get('id')]=(el.findtext('{*}PeptideSequence'), mods); el.clear()
        elif t=='SpectrumIdentificationResult':
            sc=int(el.get('spectrumID').split('scan=')[-1])
            for sii in el.findall('{*}SpectrumIdentificationItem'):
                if sii.get('rank')=='1':
                    cvs={c.get('name'):c.get('value') for c in sii.iter('{*}cvParam')}
                    s,mods=pep.get(sii.get('peptide_ref'),('?',[]))
                    acc=db.get(ev.get(sii.get('peptide_ref')),('?',))[0]
                    ident[sc]=(s, ';'.join('%s:%s'%m for m in mods), float(cvs.get('MS-GF:QValue','nan')), acc, sii.get('passThreshold'))
            el.clear()
for f in ['scored_A_%s.tsv'%run, 'scored_B_%s.tsv'%run, 'immonium_%s.tsv'%run]:
    d=pd.read_csv(B+'runs/'+f, sep='\t')
    d['msgf_peptide']=[ident.get(s,(None,))[0] for s in d.scan]
    d['msgf_mods']=[ident.get(s,(None,None))[1] for s in d.scan]
    d['msgf_q']=[ident.get(s,(None,None,None))[2] for s in d.scan]
    d['msgf_protein']=[ident.get(s,(None,None,None,None))[3] for s in d.scan]
    d.to_csv(B+'runs/'+f, sep='\t', index=False)
print(run, 'annotated; mzid rank-1 results:', len(ident))
