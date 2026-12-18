#!/usr/bin/env python3
"""Targeted precursor + b/y scoring of PXD010000 C. baltica mzML for iodination (+125.89664 Da).
Streaming gzip + lxml.etree.iterparse; binary arrays decoded only for precursor matches."""
import gzip, time, base64, zlib, re, collections, csv
import numpy as np
from lxml import etree

BASE = '/workspace/genome-gazing/verify-136/'
FILES = {
 'R1_C': BASE+'data/Biodiversity_C_Baltica_T240_R1_C_27Jan16_Arwen_15-07-13.mzML.gz',
 'R1_Inf': BASE+'data/Biodiversity_C_Baltica_T240_R1_Inf_27Jan16_Arwen_15-07-13.mzML.gz',
}
MZID = BASE+'data/Biodiversity_C_Baltica_T240_R1_C_27Jan16_Arwen_15-07-13_msgfplus.mzid.gz'
PROTON = 1.00727646677
AA = {'G':57.02146372,'A':71.03711378,'S':87.03202840,'P':97.05276385,'V':99.06841391,'T':101.04767847,
 'C':103.00918478,'L':113.08406398,'I':113.08406398,'N':114.04292744,'D':115.02694302,'Q':128.05857751,
 'K':128.09496301,'E':129.04259309,'M':131.04048491,'H':137.05891186,'F':147.06841391,'R':156.10111102,
 'Y':163.06332853,'W':186.07931295}
H2O = 18.01056468
I1 = 125.89664
MODS = {'unmod':0.0, 'I':I1, 'I2':2*I1, 'I+CH2':I1+14.01565, 'I+HNCO':I1+43.00581}
PPM_PRE = 15.0
PPM_FRAG = 20.0
NS = '{http://psi.hupo.org/ms/mzml}'

def pepmass(seq):
    return H2O + sum(AA[a] for a in seq)

targets = []
susd = list(csv.DictReader(open(BASE+'susd_trp_peptides.tsv'), delimiter='\t'))
for r in susd:
    for mn, d in MODS.items():
        targets.append(dict(kind='SusD', protein=r['protein'], peptide=r['peptide'], mod=mn, delta=d))

def read_mzid(fn):
    peps, ev, ids, db = {}, collections.defaultdict(set), collections.Counter(), {}
    with gzip.open(fn,'rb') as fh:
        for evn, el in etree.iterparse(fh, events=('end',)):
            tag = etree.QName(el).localname
            if tag == 'DBSequence':
                db[el.get('id')] = el.get('accession')
            elif tag == 'Peptide':
                seq = el.findtext('{*}PeptideSequence')
                mods = el.findall('{*}Modification')
                peps[el.get('id')] = (seq, len(mods))
                el.clear()
            elif tag == 'PeptideEvidence':
                ev[el.get('peptide_ref')].add(db.get(el.get('dBSequence_ref'), el.get('dBSequence_ref')))
            elif tag == 'SpectrumIdentificationResult':
                for sii in el.findall('{*}SpectrumIdentificationItem'):
                    if sii.get('rank') == '1' and sii.get('passThreshold') == 'true':
                        ids[sii.get('peptide_ref')] += 1
                el.clear()
    return peps, ev, ids

t0 = time.time()
peps, ev, ids = read_mzid(MZID)
susd_set = set(r['peptide'] for r in susd)
ctrl, cys = [], []
for pid, n in ids.most_common():
    seq, nmods = peps.get(pid, ('', 1))
    if nmods or seq in susd_set: continue
    prots = ev.get(pid, set())
    if any(p.startswith('XXX') or 'DECOY' in p.upper() for p in prots): continue
    if not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+', seq): continue
    if len(ctrl) < 30 and any(a in seq for a in 'WYFH') and 7 <= len(seq) <= 30:
        ctrl.append((seq, n, ';'.join(sorted(prots))[:60]))
    if len(cys) < 15 and 'C' in seq and 7 <= len(seq) <= 30:
        cys.append((seq, n, ';'.join(sorted(prots))[:60]))
    if len(ctrl) >= 30 and len(cys) >= 15: break
for seq, n, prots in ctrl:
    for mn, d in MODS.items():
        targets.append(dict(kind='control', protein=prots, peptide=seq, mod=mn, delta=d))
for seq, n, prots in cys:
    for mn, d in (('unmod', 0.0), ('CAM', 57.02146*seq.count('C')), ('propionamide', 71.03711*seq.count('C'))):
        targets.append(dict(kind='cys', protein=prots, peptide=seq, mod=mn, delta=d))

mz_list, z_list, t_idx = [], [], []
for i, t in enumerate(targets):
    M = pepmass(t['peptide']) + t['delta']
    t['M'] = M
    for z in (2, 3, 4):
        mz_list.append((M + z*PROTON)/z); z_list.append(z); t_idx.append(i)
mz_arr = np.array(mz_list); z_arr = np.array(z_list); t_arr = np.array(t_idx)
o = np.argsort(mz_arr); mz_arr, z_arr, t_arr = mz_arr[o], z_arr[o], t_arr[o]
print('targets: %d SusD Trp peptides, %d controls, %d Cys peptides; %d peptide-mod combos; mzid read %.1fs' % (len(susd), len(ctrl), len(cys), len(targets), time.time()-t0), flush=True)

def decode(bda):
    raw = base64.b64decode(''.join((bda.findtext('{*}binary') or '').split()))
    accs = [c.get('accession') for c in bda.findall('{*}cvParam')]
    if 'MS:1000574' in accs: raw = zlib.decompress(raw)
    dt = '<f8' if 'MS:1000523' in accs else '<f4'
    kind = 'mz' if 'MS:1000514' in accs else ('int' if 'MS:1000515' in accs else 'other')
    return kind, np.frombuffer(raw, dtype=dt)

def theo_ions(seq, shifts):
    """shifts: dict pos->delta mass added on that residue"""
    res = [AA[a] + shifts.get(i, 0.0) for i, a in enumerate(seq)]
    n = len(seq); out = []; cum = 0.0
    for k in range(1, n):
        cum += res[k-1]
        out.append(('b', k, 1, cum+PROTON)); out.append(('b', k, 2, (cum+2*PROTON)/2))
    cum = H2O
    for k in range(1, n):
        cum += res[n-k]
        out.append(('y', k, 1, cum+PROTON)); out.append(('y', k, 2, (cum+2*PROTON)/2))
    return out

def placements(seq, mod, delta, kind):
    """candidate placements of the delta mass: list of shift dicts"""
    if delta == 0.0: return [{}]
    if kind == 'cys':
        per = 57.02146 if mod == 'CAM' else 71.03711
        return [{i: per for i, a in enumerate(seq) if a == 'C'}]
    cand = [i for i, a in enumerate(seq) if a == 'W'] if kind == 'SusD' else [i for i, a in enumerate(seq) if a in 'WYFH']
    if not cand: return [{}]
    if mod == 'I2':
        if len(cand) == 1: return [{cand[0]: delta}]
        out = [{c: delta} for c in cand]  # both I on one residue
        for x in range(len(cand)):
            for y in range(x+1, len(cand)):
                out.append({cand[x]: I1, cand[y]: I1})
        return out
    return [{c: delta} for c in cand]

def match_frags(mz, inten, ions):
    hits = []
    for typ, k, z, m in ions:
        tol = m*PPM_FRAG*1e-6
        j = np.searchsorted(mz, m); best = None
        for jj in (j-1, j):
            if 0 <= jj < len(mz) and abs(mz[jj]-m) <= tol:
                if best is None or inten[jj] > inten[best]: best = jj
        if best is not None: hits.append((typ, k, z))
    return hits

def localize(seq, hits, shifts, delta):
    if delta == 0.0: return ''
    if len(shifts) != 1: return 'multi-site'
    s = list(shifts)[0]; n = len(seq)
    bset = set(k for t, k, z in hits if t == 'b'); yset = set(k for t, k, z in hits if t == 'y')
    left_b = (s in bset) or s == 0
    right_b = (s+1) in bset
    left_y = (n-s) in yset
    right_y = ((n-s-1) in yset) or s == n-1
    contain = any(k >= s+1 for k in bset) or any(k >= n-s for k in yset)
    if (left_b and right_b) or (left_y and right_y): return 'yes-bracketed'
    if contain: return 'contains-site-only'
    return 'no-site-ion'

DIAG = {'Trp_imm':159.0917, 'ITrp_imm':159.0917+I1, 'Tyr_imm':136.0757, 'ITyr_imm':136.0757+I1,
        'Phe_imm':120.0808, 'IPhe_imm':120.0808+I1, 'His_imm':110.0713, 'IHis_imm':110.0713+I1}

def lookup(q, zs):
    tol = q*PPM_PRE*1e-6
    lo = np.searchsorted(mz_arr, q-tol); hi = np.searchsorted(mz_arr, q+tol)
    return [(int(t_arr[j]), int(z_arr[j])) for j in range(lo, hi) if int(z_arr[j]) in zs]

rows = []
stats = dict(ms2={}, matched={}, charges=collections.Counter())
for run, fn in FILES.items():
    t1 = time.time(); n_ms2 = 0; n_match = 0
    with gzip.open(fn, 'rb') as fh:
        for evn, el in etree.iterparse(fh, events=('end',), tag=NS+'spectrum'):
            lvl = None
            for cp in el.iter(NS+'cvParam'):
                if cp.get('accession') == 'MS:1000511': lvl = cp.get('value'); break
            if lvl != '2':
                el.clear(); continue
            n_ms2 += 1
            pmz = None; pz = None
            for cp in el.iter(NS+'cvParam'):
                a = cp.get('accession')
                if a == 'MS:1000744': pmz = float(cp.get('value'))
                elif a == 'MS:1000041': pz = int(float(cp.get('value')))
            if pmz is None:
                el.clear(); continue
            stats['charges'][pz] += 1
            zs = [pz] if pz in (2, 3, 4) else [2, 3, 4]
            cands = lookup(pmz, zs)
            iso = []
            for z in zs:
                iso += [(t, zz) for t, zz in lookup(pmz - 1.003355/z, [z])]
            iso = [c for c in iso if c not in cands]
            if not cands and not iso:
                el.clear(); continue
            n_match += 1
            mz = inten = None
            for bda in el.iter(NS+'binaryDataArray'):
                kind, arr = decode(bda)
                if kind == 'mz': mz = arr.astype(float)
                elif kind == 'int': inten = arr.astype(float)
            oo = np.argsort(mz); mz, inten = mz[oo], inten[oo]
            scan = el.get('id').split('scan=')[-1]
            base = inten.max() if len(inten) else 1.0
            diag = {}
            for dn, dm in DIAG.items():
                tol2 = dm*PPM_FRAG*1e-6; j = np.searchsorted(mz, dm); best = 0.0
                for jj in (j-1, j):
                    if 0 <= jj < len(mz) and abs(mz[jj]-dm) <= tol2: best = max(best, inten[jj])
                diag[dn] = best/base*100 if base else 0.0
            for isoflag, lst in ((0, cands), (1, iso)):
                for ti, z in sorted(set(lst)):
                    t = targets[ti]; seq = t['peptide']; delta = t['delta']
                    theo_mz = (t['M'] + z*PROTON)/z
                    obs = pmz - (1.003355/z if isoflag else 0.0)
                    err = (obs-theo_mz)/theo_mz*1e6
                    best = None
                    for shifts in placements(seq, t['mod'], delta, t['kind']):
                        hits = match_frags(mz, inten, theo_ions(seq, shifts))
                        nb = len(set(k for tp, k, zz in hits if tp == 'b'))
                        ny = len(set(k for tp, k, zz in hits if tp == 'y'))
                        loc = localize(seq, hits, shifts, delta)
                        if best is None or nb+ny > best[0]:
                            best = (nb+ny, nb, ny, loc, ','.join('%s%d' % (seq[s], s+1) for s in sorted(shifts)))
                    _, nb, ny, loc, sites = best
                    npos = len(seq)-1
                    rows.append(dict(run=run, scan=scan, kind=t['kind'], protein=t['protein'], peptide=seq, mod=t['mod'],
                        iso_offset=isoflag, precursor_mz=round(pmz,5), charge=z, reported_charge=pz, ppm=round(err,2),
                        n_peaks=len(mz), b_matched=nb, y_matched=ny, b_possible=npos, by_frac=round((nb+ny)/(2*npos),3),
                        localizes_to=loc, mod_sites=sites,
                        **{'diag_%s_pct' % k: round(v,1) for k, v in diag.items()}))
            el.clear()
    stats['ms2'][run] = n_ms2; stats['matched'][run] = n_match
    print('%s: MS2 %d, precursor-matched spectra %d, %.1fs' % (run, n_ms2, n_match, time.time()-t1), flush=True)

cols = list(rows[0].keys()) if rows else ['run']
with open(BASE+'scored_hits.tsv','w') as fo:
    fo.write('\t'.join(cols)+'\n')
    for r in sorted(rows, key=lambda r: (r['kind'], r['peptide'], r['mod'], r['run'], int(r['scan']))):
        fo.write('\t'.join(str(r[c]) for c in cols)+'\n')

def conf(r): return r['iso_offset'] == 0 and (r['b_matched']+r['y_matched']) >= 4 and r['by_frac'] >= 0.25
print('reported charges:', dict(stats['charges']))
print('\ncontrols (seq, R1_C PSMs):', '; '.join('%s(%d)' % (s, n) for s, n, _ in ctrl))
print('Cys peptides (seq, R1_C PSMs):', '; '.join('%s(%d)' % (s, n) for s, n, _ in cys))
summ = collections.defaultdict(collections.Counter)
for r in rows:
    key = (r['kind'], r['mod'])
    summ[key]['pm'] += 1
    if r['iso_offset']: summ[key]['iso'] += 1
    if conf(r): summ[key]['conf'] += 1
    if conf(r) and r['localizes_to'] == 'yes-bracketed': summ[key]['loc'] += 1
print('\nkind\tmod\tprecursor_matches\tiso_offset_matches\tconfident\tconfident_bracketed')
for k in sorted(summ): print(k[0], k[1], summ[k]['pm'], summ[k]['iso'], summ[k]['conf'], summ[k]['loc'], sep='\t')

F = ['run','scan','protein','peptide','mod','iso_offset','precursor_mz','charge','ppm','b_matched','y_matched','b_possible','by_frac','localizes_to','mod_sites','diag_Trp_imm_pct','diag_ITrp_imm_pct']
print('\nAll SusD precursor matches:')
print('\t'.join(F))
for r in sorted([r for r in rows if r['kind']=='SusD'], key=lambda r: (r['peptide'], r['mod'], r['run'], int(r['scan']))):
    print('\t'.join(str(r[c]) for c in F))
print('\nControl rows for modified states:')
for r in sorted([r for r in rows if r['kind']=='control' and r['mod']!='unmod'], key=lambda r: (r['peptide'], r['mod'])):
    print('\t'.join(str(r[c]) for c in F))
print('\nCys rows:')
for r in sorted([r for r in rows if r['kind']=='cys'], key=lambda r: (r['peptide'], r['mod'])):
    print('\t'.join(str(r[c]) for c in F[:14]))
print('total %.1fs' % (time.time()-t0))
