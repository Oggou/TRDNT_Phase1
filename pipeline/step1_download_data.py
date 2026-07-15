"""
Step 1 -- Download all public data used by the pipeline.

Sources (all open access):
  * DeBoever et al. 2015 (PLoS Comput Biol) intermediate data -- Figshare 1120663
  * 2025 precursor-structure study -- EuropePMC PMC11870503 supplement (media-1.xlsx)
  * Alsafadi et al. 2016 (Nat Commun) -- EuropePMC PMC4743009 supplement (ncomms10615-s2.xlsx)
Genome sequence is fetched on demand from the UCSC API in later steps (hg19/hg38).
"""
import io
import os
import zipfile
import requests

from config import DATA

FIGSHARE_ARTICLE = 1120663
FIGSHARE_FILES = {                       # file_id : local name
    1625559: "proximal_to_annot.tsv",
    1845050: "brca_cll_um_psi.tsv",
    1625563: "proximal_all_bp.tsv",
    1625537: "annot_all_bp.tsv",
    1625543: "control_all_bp.tsv",
    1625542: "annot_intron_seq.fa",
    1625532: "control_intron_seq.fa",
}
FILE_S01_ID = None  # file_s01 is fetched by name below (sample SF3B1 status)

EUROPEPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/{}/supplementaryFiles"
UA = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) TRDNT-pipeline"}


def figshare():
    for fid, name in FIGSHARE_FILES.items():
        out = os.path.join(DATA, name)
        if os.path.exists(out):
            continue
        meta = requests.get(
            f"https://api.figshare.com/v2/articles/{FIGSHARE_ARTICLE}/files/{fid}",
            timeout=60).json()
        r = requests.get(meta["download_url"], timeout=180)
        open(out, "wb").write(r.content)
        print("  figshare:", name)
    # file_s01 (sample mutation status) -- resolve by name from the article listing
    s01 = os.path.join(DATA, "file_s01.tsv")
    if not os.path.exists(s01):
        files = []
        for pg in range(1, 10):
            batch = requests.get(
                f"https://api.figshare.com/v2/articles/{FIGSHARE_ARTICLE}/files",
                params={"page": pg, "page_size": 100}, timeout=60).json()
            if not batch:
                break
            files += batch
        fid = next(f["id"] for f in files if f["name"] == "file_s01.tsv")
        meta = requests.get(
            f"https://api.figshare.com/v2/articles/{FIGSHARE_ARTICLE}/files/{fid}",
            timeout=60).json()
        open(s01, "wb").write(requests.get(meta["download_url"], timeout=120).content)
        print("  figshare: file_s01.tsv")


def europepmc(pmcid, want, save_as=None):
    """Download `want` (a filename) from a PMC supplementary zip."""
    out = os.path.join(DATA, save_as or want)
    if os.path.exists(out):
        return
    r = requests.get(EUROPEPMC.format(pmcid), headers=UA, timeout=180)
    z = zipfile.ZipFile(io.BytesIO(r.content))
    with z.open(want) as fh:
        open(out, "wb").write(fh.read())
    print(f"  {pmcid}: {save_as or want}")


def europepmc_nested(pmcid, inner_zip, want):
    """Download `want` from a zip nested inside a PMC supplementary zip."""
    out = os.path.join(DATA, want)
    if os.path.exists(out):
        return
    r = requests.get(EUROPEPMC.format(pmcid), headers=UA, timeout=300)
    outer = zipfile.ZipFile(io.BytesIO(r.content))
    inner = zipfile.ZipFile(io.BytesIO(outer.read(inner_zip)))
    with inner.open(want) as fh:
        open(out, "wb").write(fh.read())
    print(f"  {pmcid}: {want}")


def main():
    print("Downloading public data into", DATA)
    figshare()
    europepmc("PMC11870503", "media-1.xlsx")                    # 2025 cohort (rMATS A3SS)
    europepmc("PMC4743009", "ncomms10615-s2.xlsx")             # Alsafadi 2016 cohort
    europepmc("PMC12434867", "NIHMS2107270-supplement-13.xlsx",
              save_as="sugp1_table_s5.xlsx")                    # SUGP1 2025 cohort
    europepmc_nested("PMC13134632", "sciadv.adz8289_tables_s1_to_s8.zip",
                     "adz8289_table_s2.xlsx")                   # pan-cancer 2026 cohort
    print("done.")


if __name__ == "__main__":
    main()
