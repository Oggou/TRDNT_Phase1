"""
REJECTED HYPOTHESIS 1 -- "tight vs loose junction" crystal-geometry rule.

An earlier version of this project claimed that a loop-length signature (1,4,7)
produces deterministic junction geometry across "18 independent crystal structures
from different organisms." We checked what those 18 PDB entries actually are, and
rejected the claim: they are homologous copies of a single conserved large-subunit
ribosomal RNA junction (mostly one Chaetomium thermophilum pre-60S cryo-EM series),
so the low angular variance reflects cryo-EM reproducibility on one molecule, not a
topological rule. Effective sample size ~ 1, not 18.

This script queries RCSB for the 18 PDB IDs and shows they are all ribosomal.
(The full tight/loose analysis used private prior-competition data and is not part
of this repository; this check needs only public PDB metadata.)
"""
import requests

PDB_147 = ["7OLC", "7R81", "8EUG", "8I9R", "8I9T", "8I9V", "8I9W", "8I9X", "8I9Z",
           "8IA0", "8PV1", "8PV2", "8PV3", "8PV4", "8PV5", "8PV6", "8PV8", "8PVK"]


def main():
    print("PDB entries behind the (1,4,7) 'tight junction' signature:\n")
    ribosomal = 0
    for pdb in PDB_147:
        try:
            title = requests.get(
                f"https://data.rcsb.org/rest/v1/core/entry/{pdb.lower()}",
                timeout=20).json()["struct"]["title"]
        except Exception as e:
            title = f"<lookup failed: {e}>"
        is_ribo = any(w in title.lower() for w in ("ribosom", "60s", "40s", "80s", "pre-60s"))
        ribosomal += is_ribo
        print(f"  {pdb}  {'[ribosomal]' if is_ribo else ''} {title[:70]}")
    print(f"\n  {ribosomal}/{len(PDB_147)} are ribosomal RNA -> homologous copies of one "
          f"junction, not 18 independent realizations. Claim rejected.")


if __name__ == "__main__":
    main()
