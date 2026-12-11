"""In silico PCR helpers: IUPAC-aware primer matching with 3'-end weighting.

A template base matches a primer base when their 4-bit masks overlap (A=1, C=2, G=4, T=8;
IUPAC codes = union). Ambiguous template bases count as mismatches.

Site classes (defaults, see SOP step 4):
  clean = <= max_tot mismatches and none in the k3 bases at the 3' end
  weak  = <= max_tot + 1 mismatches and <= 2 in the 3' zone
  fail  = otherwise
"""
import numpy as np

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT",
         "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT", "I": "ACGT"}
_BIT = {"A": 1, "C": 2, "G": 4, "T": 8}
_LUT = np.zeros(256, dtype=np.uint8)
for _c, _v in _BIT.items():
    _LUT[ord(_c)] = _v
    _LUT[ord(_c.lower())] = _v
_COMP = str.maketrans("ACGTRYKMBVDHNI", "TGCAYRMKVBHDNN")


def rc(s):
    return s.upper().translate(_COMP)[::-1]


def mask(primer):
    """Primer string -> uint8 mask array (inosine I is treated as N)."""
    return np.array([sum(_BIT[b] for b in IUPAC.get(c, "ACGT")) for c in primer.upper()], dtype=np.uint8)


def seqmask(seq):
    return _LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]


def site_scores(sm, pm, three_prime_right=True, k3=4):
    """Return (total mismatches, 3'-zone mismatches, score) for every window, or None if too short."""
    L = len(pm)
    if len(sm) < L:
        return None
    mm = (np.lib.stride_tricks.sliding_window_view(sm, L) & pm) == 0
    tot = mm.sum(1)
    t3 = mm[:, -k3:].sum(1) if three_prime_right else mm[:, :k3].sum(1)
    return tot, t3, tot + 3 * t3


def classify(tot, t3, max_tot=3):
    if tot <= max_tot and t3 == 0:
        return "clean"
    if tot <= max_tot + 1 and t3 <= 2:
        return "weak"
    return "fail"


ORDER = {"clean": 0, "weak": 1, "fail": 2, "no_site": 3}


def pcr(seq, fwd, rev, insert_range, max_tot=3, k3=4, top=5):
    """In silico PCR on one oriented template.
    fwd, rev: primers 5'->3'. The forward primer binds the template as written (3' end on the right);
    the reverse primer binds as its reverse complement (its 3' end on the left of the site).
    insert_range: (min, max) insert length between the primers.
    Returns a dict with status (clean/weak/fail/no_site), per-site mismatches, insert and amplicon."""
    sm = seqmask(seq)
    F = site_scores(sm, mask(fwd), True, k3)
    R = site_scores(sm, mask(rc(rev)), False, k3)
    if F is None or R is None:
        return {"status": "no_site"}
    Lf = len(fwd)
    best = None
    for i in np.argsort(F[2])[:top]:
        for j in np.argsort(R[2])[:top]:
            ins = j - (i + Lf)
            if insert_range[0] <= ins <= insert_range[1]:
                s = F[2][i] + R[2][j]
                if best is None or s < best[0]:
                    best = (s, i, j, ins)
    if best is None:
        return {"status": "no_site", "f_tot": int(F[0].min()), "r_tot": int(R[0].min())}
    _, i, j, ins = best
    cf = classify(F[0][i], F[1][i], max_tot)
    cr = classify(R[0][j], R[1][j], max_tot)
    status = max(cf, cr, key=lambda x: ORDER[x])
    return {"status": status, "f_tot": int(F[0][i]), "f_3p": int(F[1][i]), "r_tot": int(R[0][j]),
            "r_3p": int(R[1][j]), "insert": int(ins), "amplicon": seq[i + Lf:j]}


def pcr_both_strands(seq, fwd, rev, insert_range, **kw):
    """For unannotated molecules: try both strands, keep the better result."""
    a, b = pcr(seq, fwd, rev, insert_range, **kw), pcr(rc(seq), fwd, rev, insert_range, **kw)
    key = lambda r: (ORDER[r["status"]], r.get("f_tot", 99) + r.get("r_tot", 99))
    return min(a, b, key=key)


def best_forward_site(seq, primer, k3=4):
    """Best site of one forward primer: (position, total mismatches, 3' mismatches) or None."""
    r = site_scores(seqmask(seq), mask(primer), True, k3)
    if r is None:
        return None
    i = int(np.argmin(r[2]))
    return i, int(r[0][i]), int(r[1][i])


def show_alignment(seq, primer, pos):
    """Primer over template with mismatches marked X (for spot checks, SOP step 10)."""
    site = seq[pos:pos + len(primer)]
    marks = "".join("." if b in IUPAC.get(p, "ACGT") else "X" for p, b in zip(primer.upper(), site))
    return f"{primer}\n{site}\n{marks}"
