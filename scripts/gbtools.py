"""Minimal GenBank flat-file parser and target-region extractor (no Biopython needed).

parse_gb(fh)            -> yields dicts: acc, org, lin (NCBI lineage string), title, seq, feats
extract(rec, regex, flank) -> the annotated target region (+ flanks), oriented 5'->3', or None
"""
import re

_COMP = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn")


def rc(s):
    return s.translate(_COMP)[::-1]


def parse_gb(fh, gene_regex=r"COX1|COI|CO1|cytochrome c oxidase subunit (I|1)"):
    """Stream records from a GenBank file. Keeps the CDS/gene/rRNA locations whose
    /gene or /product qualifier matches gene_regex (case-insensitive)."""
    pat = re.compile(r'/(gene|product)="(' + gene_regex + r')"', re.I)
    rec, seq, inseq, feat, inlin, lin = {}, [], False, None, False, []
    for line in fh:
        if line.startswith("LOCUS"):
            rec = {"acc": None, "org": None, "lin": "", "feats": [], "title": ""}
            seq, inseq, lin = [], False, []
        elif line.startswith("ACCESSION"):
            rec["acc"] = line.split()[1]
        elif line.startswith("DEFINITION"):
            rec["title"] = line[12:].strip()
        elif line.startswith("  ORGANISM"):
            rec["org"] = line[12:].strip()
            inlin = True
            continue
        elif inlin:
            if line.startswith("            "):
                lin.append(line.strip())
                continue
            inlin = False
            rec["lin"] = " ".join(lin)
        if line[5:21].strip() in ("CDS", "gene", "rRNA") and line.startswith("     ") and not line.startswith("      "):
            feat = {"loc": line[21:].strip(), "type": line[5:21].strip()}
        elif feat is not None and line.startswith("                     "):
            s = line.strip()
            if s.startswith("/"):
                if pat.match(s):
                    rec["feats"].append((feat["type"], feat["loc"]))
            elif "loc" in feat:
                feat["loc"] += s
        elif not line.startswith(" "):
            feat = None
        if line.startswith("ORIGIN"):
            inseq = True
            continue
        if line.startswith("//"):
            rec["seq"] = "".join(seq).upper()
            yield rec
            inseq = False
        elif inseq:
            seq.append("".join(line.split()[1:]))


def extract(rec, flank=150, max_len=5000):
    """Cut the first matching feature (CDS preferred) with flanks; reverse-complement if on the minus strand.
    Features spanning more than max_len (e.g. joins across the origin) are skipped."""
    s = rec["seq"]
    for typ, loc in sorted(rec["feats"], key=lambda x: x[0] != "CDS"):
        nums = [int(x) for x in re.findall(r"\d+", loc)]
        if not nums:
            continue
        a, b = min(nums), max(nums)
        if b - a > max_len:
            continue
        sub = s[max(0, a - 1 - flank): b + flank]
        return rc(sub) if "complement" in loc else sub
    return None
