"""Build the Vancouver-style reference list for docs/Manuscript_R01.md from PubMed (E-utilities).

The order of ENTRIES = order of first citation in the manuscript text. Each entry is either
  ("pmid", "<PMID>")  -> formatted from the PubMed record (first 6 authors + "et al.", NLM journal abbreviation)
  ("manual", "<text>") -> hand-written entry (items not indexed in PubMed)
Output: docs/_refs_vancouver.md (a scratch file; the list is pasted into the manuscript).
"""
import json
import re
import time
import urllib.request

from common import ROOT

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id="

ENTRIES = [
    ("manual", "Csiszar A, Ungvari Z, Patai R, Gautam T, Kiss T. Accelerated cerebromicrovascular senescence contributes to cognitive decline in a mouse model of paclitaxel (Taxol)-induced chemobrain [Spatial Transcriptomics] [Internet]. Bethesda (MD): NCBI Gene Expression Omnibus; 2026 [cited 2026 Dec 3]. Accession No.: GSE325554. Available from: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325554"),  # 1
    ("pmid", "37243381"),  # 2  Ahire 2023
    ("pmid", "25499914"),  # 3  Demaria 2014 (p16-3MR)
    ("pmid", "27365449"),  # 4  Stahl 2016 (spatial transcriptomics)
    ("pmid", "32386544"),  # 5  Wang 2020 (Allen CCFv3)
    ("pmid", "30382198"),  # 6  Tasic 2018
    ("pmid", "34584091"),  # 7  Squair 2021
    ("pmid", "33531494"),  # 8  Zimmerman 2021
    ("pmid", "16646809"),  # 9  Smyth 2004
    ("manual", "Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol. 1995;57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x"),  # 10
    ("manual", "Seabold S, Perktold J. Statsmodels: econometric and statistical modeling with Python. In: Proceedings of the 9th Python in Science Conference; 2010. p. 92-6. doi:10.25080/Majora-92bf1922-011"),  # 11
    ("pmid", "32939066"),  # 12 NumPy
    ("pmid", "32015543"),  # 13 SciPy
    ("manual", "Hunter JD. Matplotlib: a 2D graphics environment. Comput Sci Eng. 2007;9(3):90-5. doi:10.1109/MCSE.2007.55"),  # 14
    ("pmid", "25483452"),  # 15 Wefel 2015
    ("pmid", "31008843"),  # 16 Colvin 2019
    ("pmid", "36309050"),  # 17 Cao 2022
    ("pmid", "18815592"),  # 18 Lin 2008
    ("pmid", "24855953"),  # 19 Spiegel 2014
    ("pmid", "20729843"),  # 20 Chang 2010
    ("pmid", "25754824"),  # 21 Pelkey 2015
    ("pmid", "30528430"),  # 22 Gibson 2019
    ("pmid", "20196867"),  # 23 Robinson 2010 (TMM)
    ("pmid", "33603203"),  # 24 Cable 2022 (RCTD)
    ("pmid", "35027729"),  # 25 Kleshchevnikov 2022 (cell2location)
]


def short_pages(p):
    """NLM style end-page abbreviation: 123-138 -> 123-38, S1-S10 -> S1-10, 936-953.e20 -> 936-53.e20."""
    m = re.match(r"^([A-Za-z]*)(\d+)-[A-Za-z]*(\d+)(\.e\d+)?$", p)
    if not m:
        return p
    pre, a, b, tail = m.group(1), m.group(2), m.group(3), m.group(4) or ""
    if len(b) == len(a):
        i = 0
        while i < len(a) - 1 and a[i] == b[i]:
            i += 1
        b = b[i:]
    return f"{pre}{a}-{b}{tail}"


def fmt(rec):
    names = [a["name"] for a in rec["authors"] if a.get("authtype", "Author") == "Author"]
    au = ", ".join(names[:6]) + (", et al" if len(names) > 6 else "")
    title = rec["title"].rstrip(".")
    title += "" if title.endswith("?") else "."
    year = re.match(r"\d{4}", rec["pubdate"]).group(0)
    vol, iss, pages = rec["volume"], rec["issue"], rec["pages"]
    loc = f"{year};{vol}"
    if iss.startswith("Suppl"):
        if "Suppl" not in vol:  # PubMed sometimes already puts the supplement into the volume field
            loc += " " + iss.split("(")[0]
    elif iss:
        loc += f"({iss})"
    if pages:
        loc += ":" + short_pages(pages)
    doi = [x["value"] for x in rec["articleids"] if x["idtype"] == "doi"]
    s = f"{au}. {title} {rec['source']}. {loc}."
    return s + (f" doi:{doi[0]}" if doi else "")


def main():
    pmids = [v for k, v in ENTRIES if k == "pmid"]
    with urllib.request.urlopen(EUTILS + ",".join(pmids), timeout=40) as r:
        res = json.load(r)["result"]
    lines = []
    for n, (kind, v) in enumerate(ENTRIES, 1):
        text = v if kind == "manual" else fmt(res[v])
        lines.append(f"{n}. {text}" + (f" PMID: {v}." if kind == "pmid" else ""))
    out = ROOT / "docs" / "_refs_vancouver.md"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
