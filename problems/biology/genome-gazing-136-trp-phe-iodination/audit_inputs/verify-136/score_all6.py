#!/usr/bin/env python3
"""Six-run #136 audit for PXD010000 C. baltica.
Pass A (per run): identical logic/parameters to score_mzml_lxml.py (195 SusD Trp peptides, 0-1 missed cleavages,
  same 30 control and 15 Cys peptides from the R1_C mzid), plus decoding of EVERY MS2 spectrum to look for the
  iodotryptophan immonium ion m/z 284.9883 (159.0917 + 125.89664) within +/-15 ppm.
Pass B (per run): extended SusD Trp peptide list (tryptic 0-2 missed cleavages + semi-tryptic, 6-40 aa),
  states unmod, unmod+Ox(M), +I, +I+Ox(M), +2I, +I+CH2, +I+HNCO.
Usage: python3 score_all6.py RUN [RUN ...]
"""
import gzip, time, base64, zlib, re, collections, csv, sys, os
import numpy as np
from lxml import etree

BASE = '/workspace/genome-gazing/verify-136/'
RUNS_ALL = ['R1_C','R1_Inf','R2_C','R2_Inf','R3_C','R3_Inf']
def mzml_path(run): return BASE+'data/Biodiversity_C_Baltica_T240_%s_27Jan16_Arwen_15-07-13.mzML.gz' % run
MZID = BASE+'data/Biodiversity_C_Baltica_T240_R1_C_27Jan16_Arwen_15-07-13_msgfplus.mzid.gz'
PROTON = 1.00727646677
AA = {'G':57.02146372,'A':71.03711378,'S':87.03202840,'P':97.05276385,'V':99.06841391,'T':101.04767847,
 'C':103.00918478,'L':113.08406398,'I':113.08406398,'N':114.04292744,'D':115.02694302,'Q':128.05857751,
 'K':128.09496301,'E':129.04259309,'M':131.04048491,'H':137.05891186,'F':147.06841391,'R':156.10111102,
 'Y':163.06332853,'W':186.07931295}
H2O = 18.01056468
I1 = 125.89664
OX = 15.994915
MODS = {'unmod':0.0, 'I':I1, 'I2':2*I1, 'I+CH2':I1+14.01565, 'I+HNCO':I1+43.00581}
PPM_PRE = 15.0
PPM_FRAG = 20.0
IMM_IW = 159.0917 + I1   # 284.98834
IMM_W = 159.0917
PPM_IMM = 15.0
NS = '{http://psi.hupo.org/ms/mzml}'

def pepmass(seq): return H2O + sum(AA[a] for a in seq)

# ---------- controls/Cys exactly as in score_mzml_lxml.py ----------
def read_mzid(fn):
    peps, ev, ids, db = {}, collections.defaultdict(set), collections.Counter(), {}
    with gzip.open(fn,'rb') as fh:
        for evn, el in etree.iterparse(fh, events=('end',)):
            tag = etree.QName(el).localname
            if tag == 'DBSequence': db[el.get('id')] = el.get('accession')
            elif tag == 'Peptide':
                peps[el.get('id')] = (el.findtext('{*}PeptideSequence'), len(el.findall('{*}Modification'))); el.clear()
            elif tag == 'PeptideEvidence': ev[el.get('peptide_ref')].add(db.get(el.get('dBSequence_ref'), el.get('dBSequence_ref')))
            elif tag == 'SpectrumIdentificationResult':
                for sii in el.findall('{*}SpectrumIdentificationItem'):
                    if sii.get('rank') == '1' and sii.get('passThreshold') == 'true': ids[sii.get('peptide_ref')] += 1
                el.clear()
    return peps, ev, ids
peps, ev, ids = read_mzid(MZID)
susd = list(csv.DictReader(open(BASE+'susd_trp_peptides.tsv'), delimiter='\t'))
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

A = []
for r in susd:
    for mn, d in MODS.items(): A.append(dict(kind='SusD', protein=r['protein'], peptide=r['peptide'], mod=mn, delta=d))
for seq, n, prots in ctrl:
    for mn, d in MODS.items(): A.append(dict(kind='control', protein=prots, peptide=seq, mod=mn, delta=d))
for seq, n, prots in cys:
    for mn, d in (('unmod', 0.0), ('CAM', 57.02146*seq.count('C')), ('propionamide', 71.03711*seq.count('C'))):
        A.append(dict(kind='cys', protein=prots, peptide=seq, mod=mn, delta=d))

ext = list(csv.DictReader(open(BASE+'susd_trp_peptides_extended.tsv'), delimiter='\t'))
B = []
for r in ext:
    states = [('unmod',0.0), ('I',I1), ('I2',2*I1), ('I+CH2',I1+14.01565), ('I+HNCO',I1+43.00581)]
    if int(r['nM']) > 0: states += [('Ox', OX), ('I+Ox', I1+OX)]
    for mn, d in states:
        B.append(dict(kind='SusDext:'+r['kind'], protein=r['protein'], peptide=r['peptide'], mod=mn, delta=d))

def build_index(T):
    mz_list, z_list, t_idx = [], [], []
    for i, t in enumerate(T):
        t['M'] = pepmass(t['peptide']) + t['delta']
        for z in (2, 3, 4):
            mz_list.append((t['M'] + z*PROTON)/z); z_list.append(z); t_idx.append(i)
    mz_arr = np.array(mz_list); z_arr = np.array(z_list); t_arr = np.array(t_idx)
    o = np.argsort(mz_arr)
    return mz_arr[o], z_arr[o], t_arr[o]
IDX_A = build_index(A); IDX_B = build_index(B)

def decode(bda):
    raw = base64.b64decode(''.join((bda.findtext('{*}binary') or '').split()))
    accs = [c.get('accession') for c in bda.findall('{*}cvParam')]
    if 'MS:1000574' in accs: raw = zlib.decompress(raw)
    dt = '<f8' if 'MS:1000523' in accs else '<f4'
    kind = 'mz' if 'MS:1000514' in accs else ('int' if 'MS:1000515' in accs else 'other')
    return kind, np.frombuffer(raw, dtype=dt)

def theo_ions(seq, shifts):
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
    if mod == 'Ox': return [{i: OX} for i, a in enumerate(seq) if a == 'M']
    if delta == 0.0: return [{}]
    if kind == 'cys':
        per = 57.02146 if mod == 'CAM' else 71.03711
        return [{i: per for i, a in enumerate(seq) if a == 'C'}]
    cand = [i for i, a in enumerate(seq) if a == 'W'] if kind.startswith('SusD') else [i for i, a in enumerate(seq) if a in 'WYFH']
    mets = [i for i, a in enumerate(seq) if a == 'M']
    if not cand: return [{}]
    if mod == 'I2':
        if len(cand) == 1: return [{cand[0]: delta}]
        out = [{c: delta} for c in cand]
        for x in range(len(cand)):
            for y in range(x+1, len(cand)):
                out.append({cand[x]: I1, cand[y]: I1})
        return out
    out = []
    for c in cand:
        if mod == 'I+Ox':
            for m in mets:
                out.append({c: I1, m: OX} if m != c else {c: I1+OX})
        else:
            out.append({c: delta})
    return out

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

def localize(seq, hits, shifts, mod):
    if mod in ('unmod', 'Ox'): return ''
    iod = [s for s, d in shifts.items() if abs(d - I1) < 0.01 or d > 100]
    if len(shifts) != 1 or len(iod) != 1: return 'multi-site'
    s = iod[0]; n = len(seq)
    bset = set(k for t, k, z in hits if t == 'b'); yset = set(k for t, k, z in hits if t == 'y')
    left_b = (s in bset) or s == 0
    right_b = (s+1) in bset
    left_y = (n-s) in yset
    right_y = ((n-s-1) in yset) or s == n-1
    contain = any(k >= s+1 for k in bset) or any(k >= n-s for k in yset)
    if (left_b and right_b) or (left_y and right_y): return 'yes-bracketed'
    if contain: return 'contains-site-only'
    return 'no-site-ion'

def lookup(IDX, q, zs):
    mz_arr, z_arr, t_arr = IDX
    tol = q*PPM_PRE*1e-6
    lo = np.searchsorted(mz_arr, q-tol); hi = np.searchsorted(mz_arr, q+tol)
    return [(int(t_arr[j]), int(z_arr[j])) for j in range(lo, hi) if int(z_arr[j]) in zs]

def peak_near(mz, inten, m, ppm):
    tol = m*ppm*1e-6; j = np.searchsorted(mz, m); best = 0.0; bm = None
    for jj in (j-1, j):
        if 0 <= jj < len(mz) and abs(mz[jj]-m) <= tol and inten[jj] > best:
            best = inten[jj]; bm = mz[jj]
    return best, bm

def score_candidate(T, ti, z, pmz, isoflag, mz, inten, run, scan, pz, imm):
    t = T[ti]; seq = t['peptide']; delta = t['delta']
    theo_mz = (t['M'] + z*PROTON)/z
    obs = pmz - (1.003355/z if isoflag else 0.0)
    err = (obs-theo_mz)/theo_mz*1e6
    best = None
    for shifts in placements(seq, t['mod'], delta, t['kind']):
        hits = match_frags(mz, inten, theo_ions(seq, shifts))
        nb = len(set(k for tp, k, zz in hits if tp == 'b'))
        ny = len(set(k for tp, k, zz in hits if tp == 'y'))
        loc = localize(seq, hits, shifts, t['mod'])
        if best is None or nb+ny > best[0]:
            best = (nb+ny, nb, ny, loc, ','.join('%s%d' % (seq[s], s+1) for s in sorted(shifts)))
    _, nb, ny, loc, sites = best
    npos = len(seq)-1
    return dict(run=run, scan=scan, kind=t['kind'], protein=t['protein'], peptide=seq, mod=t['mod'], iso_offset=isoflag,
        precursor_mz=round(pmz,5), charge=z, reported_charge=pz, ppm=round(err,2), n_peaks=len(mz),
        b_matched=nb, y_matched=ny, b_possible=npos, by_frac=round((nb+ny)/(2*npos),3), localizes_to=loc, mod_sites=sites,
        iw_imm_pct=round(imm[0],2), w_imm_pct=round(imm[1],2))

def run_file(run):
    fn = mzml_path(run); t1 = time.time()
    rowsA, rowsB, immrows = [], [], []
    n_ms2 = 0; n_ms1 = 0
    with gzip.open(fn, 'rb') as fh:
        for evn, el in etree.iterparse(fh, events=('end',), tag=NS+'spectrum'):
            lvl = None
            for cp in el.iter(NS+'cvParam'):
                if cp.get('accession') == 'MS:1000511': lvl = cp.get('value'); break
            if lvl != '2':
                n_ms1 += 1; el.clear(); continue
            n_ms2 += 1
            pmz = None; pz = None
            for cp in el.iter(NS+'cvParam'):
                a = cp.get('accession')
                if a == 'MS:1000744': pmz = float(cp.get('value'))
                elif a == 'MS:1000041': pz = int(float(cp.get('value')))
            mz = inten = None
            for bda in el.iter(NS+'binaryDataArray'):
                kind, arr = decode(bda)
                if kind == 'mz': mz = arr.astype(float)
                elif kind == 'int': inten = arr.astype(float)
            oo = np.argsort(mz); mz, inten = mz[oo], inten[oo]
            scan = int(el.get('id').split('scan=')[-1])
            el.clear()
            base = inten.max() if len(inten) else 1.0
            iw, iwm = peak_near(mz, inten, IMM_IW, PPM_IMM)
            wi, _ = peak_near(mz, inten, IMM_W, PPM_IMM)
            imm = (iw/base*100 if base else 0.0, wi/base*100 if base else 0.0)
            if iw > 0:
                pmass = (pmz*pz - pz*PROTON) if (pmz and pz) else None
                immrows.append(dict(run=run, scan=scan, precursor_mz=pmz, charge=pz, precursor_mass=round(pmass,4) if pmass else '',
                    iw_imm_mz=round(iwm,5), iw_imm_ppm=round((iwm-IMM_IW)/IMM_IW*1e6,2), iw_imm_pct=round(imm[0],2),
                    w_imm_pct=round(imm[1],2), n_peaks=len(mz)))
            if pmz is None: continue
            zs = [pz] if pz in (2, 3, 4) else [2, 3, 4]
            for T, IDX, rows in ((A, IDX_A, rowsA), (B, IDX_B, rowsB)):
                cands = lookup(IDX, pmz, zs)
                iso = []
                for z in zs: iso += [(t, zz) for t, zz in lookup(IDX, pmz - 1.003355/z, [z])]
                iso = [c for c in iso if c not in cands]
                for isoflag, lst in ((0, cands), (1, iso)):
                    for ti, z in sorted(set(lst)):
                        rows.append(score_candidate(T, ti, z, pmz, isoflag, mz, inten, run, scan, pz, imm))
    for name, rows in (('A', rowsA), ('B', rowsB)):
        cols = ['run','scan','kind','protein','peptide','mod','iso_offset','precursor_mz','charge','reported_charge','ppm','n_peaks','b_matched','y_matched','b_possible','by_frac','localizes_to','mod_sites','iw_imm_pct','w_imm_pct']
        with open(BASE+'runs/scored_%s_%s.tsv' % (name, run), 'w') as fo:
            fo.write('\t'.join(cols)+'\n')
            for r in rows: fo.write('\t'.join(str(r[c]) for c in cols)+'\n')
    cols = ['run','scan','precursor_mz','charge','precursor_mass','iw_imm_mz','iw_imm_ppm','iw_imm_pct','w_imm_pct','n_peaks']
    with open(BASE+'runs/immonium_%s.tsv' % run, 'w') as fo:
        fo.write('\t'.join(cols)+'\n')
        for r in immrows: fo.write('\t'.join(str(r[c]) for c in cols)+'\n')
    print('%s: MS1 %d, MS2 %d, passA rows %d, passB rows %d, MS2 with IW-imm within 15ppm: %d (%.1fs)' % (run, n_ms1, n_ms2, len(rowsA), len(rowsB), len(immrows), time.time()-t1), flush=True)
    with open(BASE+'runs/counts_%s.txt' % run, 'w') as fo:
        fo.write('run\t%s\nfile\t%s\nsize_bytes\t%d\nms1\t%d\nms2\t%d\n' % (run, os.path.basename(fn), os.path.getsize(fn), n_ms1, n_ms2))

os.makedirs(BASE+'runs', exist_ok=True)
print('pass A targets: %d SusD peptides, %d controls, %d Cys; %d combos. pass B: %d extended peptides, %d combos' % (len(susd), len(ctrl), len(cys), len(A), len(ext), len(B)), flush=True)
for run in sys.argv[1:]:
    run_file(run)
