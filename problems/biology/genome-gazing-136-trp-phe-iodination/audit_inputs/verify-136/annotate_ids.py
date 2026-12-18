# Annotate every precursor-matched MS2 scan with the deposited MS-GF+ rank-1 identification (R1_C mzid only), and list confident hits.
import gzip, collections
import pandas as pd
from lxml import etree
B='/workspace/genome-gazing/verify-136/'
d=pd.read_csv(B+'scored_hits.tsv', sep='\t')
pep={}; ident={}
with gzip.open(B+'data/Biodiversity_C_Baltica_T240_R1_C_27Jan16_Arwen_15-07-13_msgfplus.mzid.gz','rb') as fh:
    for _,el in etree.iterparse(fh, events=('end',)):
        t=etree.QName(el).localname
        if t=='Peptide':
            mods=el.findall('{*}Modification'); pep[el.get('id')]=(el.findtext('{*}PeptideSequence'), len(mods)); el.clear()
        elif t=='SpectrumIdentificationResult':
            sc=int(el.get('spectrumID').split('scan=')[-1])
            for sii in el.findall('{*}SpectrumIdentificationItem'):
                if sii.get('rank')=='1':
                    cvs={c.get('name'):c.get('value') for c in sii.iter('{*}cvParam')}
                    s,nm=pep.get(sii.get('peptide_ref'),('?',0))
                    ident[sc]=(s, nm, float(cvs.get('MS-GF:QValue','nan')), sii.get('passThreshold'))
            el.clear()
rc=d.run=='R1_C'
d['msgf_peptide']=[ident.get(s,(None,))[0] if r else None for s,r in zip(d.scan, rc)]
d['msgf_q']=[ident.get(s,(None,None,None))[2] if r else None for s,r in zip(d.scan, rc)]
d.to_csv(B+'scored_hits.tsv', sep='\t', index=False)
d['conf']=(d.iso_offset==0)&(d.b_matched+d.y_matched>=4)&(d.by_frac>=0.25)
# stricter
d['strict']=(d.iso_offset==0)&(d.b_matched+d.y_matched>=6)&(d.by_frac>=0.4)&(d.ppm.abs()<=10)
cols=['run','scan','protein','peptide','mod','precursor_mz','charge','ppm','b_matched','y_matched','by_frac','localizes_to','mod_sites','diag_Trp_imm_pct','diag_ITrp_imm_pct','msgf_peptide','msgf_q']
pd.set_option('display.width',300); pd.set_option('display.max_rows',300); pd.set_option('display.max_colwidth',32)
print('strict counts:'); print(d[d.strict].groupby(['kind','mod','run']).size().to_string())
print('\nSusD confident modified:'); print(d[d.conf&(d.kind=='SusD')&(d['mod']!='unmod')][cols].to_string())
print('\nControl confident modified:'); print(d[d.conf&(d.kind=='control')&(d['mod']!='unmod')][cols].to_string())
print('\nSusD confident unmod, fraction whose MS-GF+ id equals the SusD peptide (R1_C):')
u=d[d.conf&(d.kind=='SusD')&(d['mod']=='unmod')&rc]
print(len(u), 'agree', int((u.msgf_peptide==u.peptide).sum()))
print(u[['scan','peptide','ppm','b_matched','y_matched','by_frac','msgf_peptide','msgf_q']].to_string())
u2=d[d.conf&(d.kind=='control')&(d['mod']=='unmod')&rc]
print('control unmod confident R1_C', len(u2), 'agree', int((u2.msgf_peptide==u2.peptide).sum()))
# SusD I rows: how many scans, best by_frac
i=d[(d.kind=='SusD')&(d['mod']=='I')]
print('\nSusD +I rows', len(i), 'best by_frac', i.by_frac.max(), 'rows with by_frac>=0.2:', int((i.by_frac>=0.2).sum()))
print('SusD +I rows with ITrp immonium >1%:', int((i.diag_ITrp_imm_pct>1).sum()))
allI=d[(d['mod'].isin(['I','I2','I+CH2','I+HNCO']))]
print('all modified-target rows', len(allI), 'with ITrp immonium >1%:', int((allI.diag_ITrp_imm_pct>1).sum()), ' >5%:', int((allI.diag_ITrp_imm_pct>5).sum()))
