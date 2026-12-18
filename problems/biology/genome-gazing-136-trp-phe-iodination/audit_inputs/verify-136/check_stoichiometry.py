import os, glob, gzip, base64, zlib
import numpy as np
from lxml import etree

os.chdir("/workspace/genome-gazing/verify-136")
mzmls = sorted(glob.glob("**/*.mzML.gz", recursive=True))
print("Found mzML.gz files:", mzmls)

H = 1.00782503223
PROTON = 1.007276466621
N = 14.00307400443
O = 15.99491461957
I = 126.9044719
H2O = 2*H + O

AA = {
    'G': 57.021463735, 'T': 101.047678485, 'D': 115.026943031,
    'W': 186.079312953, 'N': 114.042927446, 'V': 99.068413915,
    'R': 156.101111026
}
SEQ = "GTDWGDNGVWR"
BASE_NEUTRAL = sum(AA[a] for a in SEQ) + H2O
MOD_I = I - H                 # +125.89664687
MOD_DEAM = O - N - H          # +0.98401558

STATES = {
    "unmod":       BASE_NEUTRAL,
    "unmod_deam":  BASE_NEUTRAL + MOD_DEAM,
    "1I":          BASE_NEUTRAL + MOD_I,
    "1I_deam":     BASE_NEUTRAL + MOD_I + MOD_DEAM,
    "2I":          BASE_NEUTRAL + 2*MOD_I,
}

def theo_by(state):
    masses = [AA[a] for a in SEQ]
    if state in ("1I", "1I_deam", "2I"):
        masses[3] += MOD_I
    if state == "2I":
        masses[9] += MOD_I
    if state in ("unmod_deam", "1I_deam"):
        masses[6] += MOD_DEAM
    b_ions, y_ions = [], []
    cum = 0.0
    for i in range(len(SEQ)-1):
        cum += masses[i]
        b_ions.append((i+1, cum + PROTON))
    cum = H2O
    for i in range(len(SEQ)-1, 0, -1):
        cum += masses[i]
        y_ions.append((len(SEQ)-i, cum + PROTON))
    return b_ions, y_ions

THEO = {k: theo_by(k) for k in STATES}
TARGETS = [(k, z, (m + z*PROTON)/z) for k, m in STATES.items() for z in (2, 3)]

def decode_bin(elem):
    mzs = ints = None
    for bda in elem.iter("{*}binaryDataArray"):
        is_mz = is_int = is_64 = is_zlib = False
        btext = None
        for ch in bda:
            tag = ch.tag.split("}")[-1]
            if tag == "cvParam":
                acc = ch.attrib.get("accession")
                if acc == "MS:1000514": is_mz = True
                elif acc == "MS:1000515": is_int = True
                elif acc == "MS:1000523": is_64 = True
                elif acc == "MS:1000574": is_zlib = True
            elif tag == "binary":
                btext = ch.text
        if not btext:
            continue
        raw = base64.b64decode(btext)
        if is_zlib:
            raw = zlib.decompress(raw)
        arr = np.frombuffer(raw, dtype=np.float64 if is_64 else np.float32)
        if is_mz: mzs = arr
        elif is_int: ints = arr
    return mzs, ints

def score_ms2(mzs, ints, state):
    if mzs is None or len(mzs) == 0:
        return 0, 0, 0.0
    b_ions, y_ions = THEO[state]
    nb = ny = 0
    for _, tmz in b_ions:
        tol = tmz * 20e-6
        idx = np.searchsorted(mzs, tmz - tol)
        if idx < len(mzs) and abs(mzs[idx] - tmz) <= tol:
            nb += 1
    for _, tmz in y_ions:
        tol = tmz * 20e-6
        idx = np.searchsorted(mzs, tmz - tol)
        if idx < len(mzs) and abs(mzs[idx] - tmz) <= tol:
            ny += 1
    tol = 284.988 * 15e-6
    idx = np.searchsorted(mzs, 284.988 - tol)
    imm_rel = 0.0
    base_pk = float(ints.max()) if len(ints) else 1.0
    if idx < len(mzs) and abs(mzs[idx] - 284.988) <= tol and base_pk > 0:
        imm_rel = float(ints[idx]) / base_pk
    return nb, ny, imm_rel

print("\n--- Checking MS-GF+ mzid.gz for GTDWGDNGVWR ---")
for mf in sorted(glob.glob("**/*.mzid.gz", recursive=True)):
    with gzip.open(mf, "rt", errors="ignore") as f:
        txt = f.read()
    cnt = txt.count("GTDWGDNGVWR")
    print(f"  {mf}: {cnt} occurrences")

rows = []
for fn in mzmls:
    short = fn.split("_T240_")[1].split("_27Jan")[0] if "_T240_" in fn else os.path.basename(fn)
    # Track MS1 peak height, sum within +-1.5 min of peak (XIC area proxy), RT of max, total MS1 hits
    ms1_traces = {(k, z): [] for k, z, _ in TARGETS}
    ms2_hits = {k: [] for k in STATES}
    with gzip.open(fn, "rb") as f:
        ctx = etree.iterparse(f, events=("end",), tag="{*}spectrum")
        for _, elem in ctx:
            ms_level = None
            rt = 0.0
            prec_mz = None
            prec_z = None
            for cv in elem.findall("{*}cvParam"):
                if cv.attrib.get("accession") == "MS:1000511":
                    ms_level = int(cv.attrib.get("value"))
            for cv in elem.findall("{*}scanList/{*}scan/{*}cvParam"):
                if cv.attrib.get("accession") == "MS:1000016":
                    rt = float(cv.attrib.get("value"))
            if ms_level == 1:
                mzs, ints = decode_bin(elem)
                if mzs is not None and len(mzs) > 0:
                    for k, z, tmz in TARGETS:
                        tol = tmz * 10e-6
                        lo = np.searchsorted(mzs, tmz - tol)
                        hi = np.searchsorted(mzs, tmz + tol)
                        if hi > lo:
                            pk = float(ints[lo:hi].max())
                            # Also check M+1 isotope presence in same MS1 scan for specificity!
                            tmz1 = tmz + 1.003355 / z
                            tol1 = tmz1 * 10e-6
                            lo1 = np.searchsorted(mzs, tmz1 - tol1)
                            hi1 = np.searchsorted(mzs, tmz1 + tol1)
                            pk1 = float(ints[lo1:hi1].max()) if hi1 > lo1 else 0.0
                            ms1_traces[(k, z)].append((rt, pk, pk1))
            elif ms_level == 2:
                for si in elem.findall("{*}precursorList/{*}precursor/{*}selectedIonList/{*}selectedIon/{*}cvParam"):
                    acc = si.attrib.get("accession")
                    if acc == "MS:1000744":
                        prec_mz = float(si.attrib.get("value"))
                    elif acc == "MS:1000041":
                        prec_z = int(si.attrib.get("value"))
                if prec_mz is not None:
                    matched = []
                    for k, z, tmz in TARGETS:
                        if prec_z is not None and prec_z != z:
                            continue
                        for iso in (0, 1):
                            tmz_i = tmz + iso * 1.003355 / z
                            ppm = (prec_mz - tmz_i) / tmz_i * 1e6
                            if abs(ppm) <= 10.0:
                                matched.append((k, z, iso, ppm))
                                break
                    if matched:
                        mzs, ints = decode_bin(elem)
                        sid = elem.attrib.get("id", "")
                        for k, z, iso, ppm in matched:
                            nb, ny, imm_rel = score_ms2(mzs, ints, k)
                            if nb + ny >= 6:
                                ms2_hits[k].append((sid, rt, z, iso, ppm, nb, ny, imm_rel))
            elem.clear()
            while elem.getprevious() is not None:
                del elem.getparent()[0]

    print(f"\n=== {short} ===")
    for k in STATES:
        h = ms2_hits[k]
        tr2 = ms1_traces[(k, 2)]
        # Filter to scans with M+1 isotope also present (pk1 > 0) for clean peptide peak
        tr2_iso = [x for x in tr2 if x[2] > 0]
        if tr2_iso:
            best = max(tr2_iso, key=lambda x: x[1])
            apex_rt, apex_int = best[0], best[1]
            win_sum = sum(x[1] for x in tr2_iso if abs(x[0] - apex_rt) <= 1.0)
            n_win = sum(1 for x in tr2_iso if abs(x[0] - apex_rt) <= 1.0)
        else:
            apex_rt, apex_int, win_sum, n_win = 0.0, 0.0, 0.0, 0
        print(f"  {k:10s} | MS2(>=6 b/y): {len(h):2d} | MS1 2+ (w/ M+1) apex={apex_int:11.1f} winSum={win_sum:12.1f} @RT={apex_rt:5.2f} (n={n_win:2d})")
        for x in h[:2]:
            print(f"      MS2: {x[0]} RT={x[1]:.2f} z={x[2]}+ iso={x[3]} err={x[4]:+.2f}ppm b={x[5]} y={x[6]} imm284={x[7]*100:.1f}%")
        rows.append((short, k, len(h), apex_int, win_sum, apex_rt, n_win))

with open("stoichiometry_all6.tsv", "w") as out:
    out.write("run\tstate\tms2_hits_ge6\tms1_z2_apex\tms1_z2_winsum\tms1_z2_rt\tms1_z2_nwin\n")
    for r in rows:
        out.write("\t".join(str(x) for x in r) + "\n")
print("\nSaved stoichiometry_all6.tsv")
