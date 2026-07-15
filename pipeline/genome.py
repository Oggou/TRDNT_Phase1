"""Thin UCSC genome-sequence helper (hg19 / hg38), transcript-oriented."""
import requests
from concurrent.futures import ThreadPoolExecutor
from config import UCSC

_COMP = str.maketrans("ACGTacgt", "TGCAtgca")
_sess = requests.Session()


def rc(s):
    return s.translate(_COMP)[::-1]


def fetch(build, chrom, start, end, strand="+"):
    """0-based half-open [start, end); reverse-complemented on the minus strand."""
    for _ in range(4):
        try:
            dna = _sess.get(UCSC, params={"genome": build, "chrom": chrom,
                                          "start": start, "end": end},
                            timeout=30).json()["dna"].upper()
            return rc(dna) if strand == "-" else dna
        except Exception:
            pass
    return None


def fetch_many(jobs, workers=12):
    """jobs: list of (build, chrom, start, end, strand) tuples."""
    with ThreadPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(lambda a: fetch(*a), jobs))
