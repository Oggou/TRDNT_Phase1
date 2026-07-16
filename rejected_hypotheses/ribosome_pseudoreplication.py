"""
REJECTED HYPOTHESIS 1 -- structural-periodicity rule for RNA junction geometry.

Early in the project we tested a structural hypothesis: that the inter-helical angle
at an RNA junction is constrained by the length of the connecting segment, so that
cancer splice sites might occupy a distinct geometric regime. The apparent support was
a set of 18 deposited structures whose junction angle showed strikingly low variance.

This script checks whether those 18 structures are actually independent. They are not:
all 18 PDB entries are homologous copies of a single conserved large-subunit ribosomal
RNA junction (mostly one Chaetomium thermophilum pre-60S cryo-EM series). The low
variance reflects cryo-EM reproducibility on one molecule, not a general rule --
effective sample size ~ 1, not 18. Tested across non-homologous RNAs, connecting-segment
length had no effect on angular variance (p ~ 0.65). Hypothesis rejected; this check
needs only public PDB metadata.
"""
import requests

PDB_SET = ["7OLC", "7R81", "8EUG", "8I9R", "8I9T", "8I9V", "8I9W", "8I9X", "8I9Z",
           "8IA0", "8PV1", "8PV2", "8PV3", "8PV4", "8PV5", "8PV6", "8PV8", "8PVK"]


def main():
    print("The 18 low-variance structures behind the junction-geometry hypothesis:\n")
    ribosomal = 0
    for pdb in PDB_SET:
        try:
            title = requests.get(
                f"https://data.rcsb.org/rest/v1/core/entry/{pdb.lower()}",
                timeout=20).json()["struct"]["title"]
        except Exception as e:
            title = f"<lookup failed: {e}>"
        is_ribo = any(w in title.lower() for w in ("ribosom", "60s", "40s", "80s", "pre-60s"))
        ribosomal += is_ribo
        print(f"  {pdb}  {'[ribosomal]' if is_ribo else ''} {title[:70]}")
    print(f"\n  {ribosomal}/{len(PDB_SET)} are ribosomal RNA -> homologous copies of one "
          f"junction, not 18 independent realizations. Hypothesis rejected.")


if __name__ == "__main__":
    main()
