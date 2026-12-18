# Builds scored_hits_all6.tsv and audit_summary tables from runs/*.tsv
import pandas as pd, numpy as np
B='/workspace/genome-gazing/verify-136/'
RUNS=['R1_C','R1_Inf','R2_C','R2_Inf','R3_C','R3_Inf']
A=pd.concat([pd.read_csv(B+'runs/scored_A_%s.tsv'%r,sep='\t') for r in RUNS])
Bx=pd.concat([pd.read_csv(B+'runs/scored_B_%s.tsv'%r,sep='\t') for r in RUNS])
IM=pd.concat([pd.read_csv(B+'runs/immonium_%s.tsv'%r,sep='\t') for r in RUNS])
for d in (A,Bx):
    d['strict']=(d.b_matched+d.y_matched>=6)&(d.by_frac>=0.4)&(d.ppm.abs()<=10)
    d['loose']=(d.iso_offset==0)&(d.b_matched+d.y_matched>=4)&(d.by_frac>=0.25)
    d['msgf_agree']=(d.msgf_peptide==d.peptide)&(d.msgf_q<=0.01)
A.insert(0,'pass','A_original195'); Bx.insert(0,'pass','B_extended')
ALL=pd.concat([A,Bx]); ALL.to_csv(B+'scored_hits_all6.tsv',sep='\t',index=False)
IM.to_csv(B+'immonium_all6.tsv',sep='\t',index=False)
mods=['unmod','I','I2','I+CH2','I+HNCO']
rows=[]
for r in RUNS:
    c=dict(run=r)
    cnt=dict(l.split('\t') for l in open(B+'runs/counts_%s.txt'%r).read().split('\n') if l)
    c['file']=cnt['file']; c['size_bytes']=int(cnt['size_bytes']); c['MS2']=int(cnt['ms2'])
    a=A[A.run==r]
    for kind in ['SusD','control']:
        for m in mods:
            x=a[(a.kind==kind)&(a['mod']==m)]
            c['%s_%s_strict'%(kind,m)]=x[x.strict].scan.nunique()
    for m in ['unmod','CAM','propionamide']:
        x=a[(a.kind=='cys')&(a['mod']==m)]
        c['cys_%s_strict'%m]=x[x.strict].scan.nunique()
    su=a[(a.kind=='SusD')&(a['mod']=='unmod')&a.strict]
    c['SusD_unmod_strict_msgf_confirmed']=su[su.msgf_agree].scan.nunique()
    b=Bx[Bx.run==r]
    for m in ['unmod','Ox','I','I+Ox','I2','I+CH2','I+HNCO']:
        x=b[(b['mod']==m)]
        c['ext_%s_strict'%m]=x[x.strict].scan.nunique()
        if m not in ('unmod','Ox'):
            c['ext_%s_strict_msgf_confirmed'%m]=x[x.strict & x.msgf_agree].scan.nunique()
    im=IM[IM.run==r]
    c['MS2_with_IW_immonium_15ppm']=len(im)
    c['IW_immonium_ge5pct']=int((im.iw_imm_pct>=5).sum())
    c['IW_immonium_ge20pct']=int((im.iw_imm_pct>=20).sum())
    rows.append(c)
S=pd.DataFrame(rows); S.to_csv(B+'audit_summary_all6.tsv',sep='\t',index=False)
pd.set_option('display.width',400); pd.set_option('display.max_columns',100); pd.set_option('display.max_rows',400); pd.set_option('display.max_colwidth',36)
print(S.T.to_string())
cols=['run','scan','kind','protein','peptide','mod','iso_offset','precursor_mz','charge','ppm','b_matched','y_matched','by_frac','localizes_to','iw_imm_pct','msgf_peptide','msgf_q','msgf_protein']
print('\n== Pass A SusD modified strict'); print(A[A.strict&(A.kind=='SusD')&(A['mod']!='unmod')][cols].to_string())
print('\n== Pass A SusD +I top loose/by_frac (top 3 per run)')
for r in RUNS:
    x=A[(A.run==r)&(A.kind=='SusD')&(A['mod']=='I')].sort_values(['by_frac','b_matched'],ascending=False).head(3)
    print(x[cols].to_string(header=(r=='R1_C')))
print('\n== Pass A SusD unmodified strict'); print(A[A.strict&(A.kind=='SusD')&(A['mod']=='unmod')][cols+['msgf_agree']].sort_values(['peptide','run']).to_string())
print('\n== Pass A Cys strict'); print(A[A.strict&(A.kind=='cys')][cols].to_string())
print('\n== Pass B extended modified strict'); print(Bx[Bx.strict&Bx['mod'].isin(['I','I+Ox','I2','I+CH2','I+HNCO'])][cols].sort_values(['run','scan']).to_string())
print('\n== Pass B extended Ox strict'); print(Bx[Bx.strict&(Bx['mod']=='Ox')][cols].to_string())
print('\n== Pass B extended unmodified strict by kind'); print(Bx[Bx.strict&(Bx['mod']=='unmod')].groupby(['kind','run']).scan.nunique().unstack(fill_value=0).to_string())
print('\n== Immonium >=5%'); print(IM[IM.iw_imm_pct>=5].sort_values(['run','iw_imm_pct'],ascending=[True,False])[['run','scan','precursor_mz','charge','precursor_mass','iw_imm_ppm','iw_imm_pct','w_imm_pct','msgf_peptide','msgf_q','msgf_protein']].to_string())
