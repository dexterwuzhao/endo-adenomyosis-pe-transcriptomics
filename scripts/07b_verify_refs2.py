import os
import urllib.request, urllib.parse, json, re

# 1. Pull exact official PubMed IDs directly from GEO Series pages!
gses = ["GSE203507", "GSE172381", "GSE185392", "GSE190580", "GSE193928", "GSE244236", "GSE130435", "GSE94643", "GSE60438", "GSE75010", "GSE51981", "GSE6364", "GSE78851"]
geo_pmids = {}
for acc in gses:
    try:
        txt = urllib.request.urlopen(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=quick", timeout=15).read().decode("utf-8", errors="ignore")
        pmids = re.findall(r"!Series_pubmed_id = (\d+)", txt)
        geo_pmids[acc] = pmids
        print(f"GEO {acc}: PMIDs = {pmids}")
    except Exception as e:
        print(f"GEO {acc}: ERR {e}")

# 2. Fetch PubMed summaries for all GEO PMIDs + extra methodology/mechanistic papers
extra_qs = [
    ("Squair_2021", 'Squair[Author] AND "false discoveries" AND single-cell'),
    ("Brosens_2011", 'Brosens[Author] AND "great obstetrical syndromes" AND 2011[DP]'),
    ("Ritchie_2015", 'Ritchie[Author] AND "limma powers differential expression"'),
    ("Winkler_2014", 'Winkler[Author] AND "Permutation inference for the general linear model"'),
    ("vonVersen_2019", '"von Versen-Hoynck"[Author] AND "corpus luteum" AND "preeclampsia" AND 2019[DP]'),
    ("Conrad_2019", 'Conrad[Author] AND "corpus luteum" AND "relaxin" AND "preeclampsia"'),
    ("NOSTRIN_PE_Xiang", '"NOSTRIN"[Title/Abstract] AND ("preeclampsia" OR "pre-eclampsia" OR "placenta")'),
    ("MR_Endo_PE", 'endometriosis AND "preeclampsia" AND "Mendelian randomization" AND 2024:2026[DP]'),
    ("CXCL14_decidua", '"CXCL14"[Title/Abstract] AND ("decidua" OR "trophoblast" OR "preeclampsia")')
]

all_pids = {}
for acc, pids in geo_pmids.items():
    for p in pids:
        all_pids[p] = acc

for tag, q in extra_qs:
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({"db":"pubmed","term":q,"retmax":2,"retmode":"json"})
    ids = json.loads(urllib.request.urlopen(url, timeout=15).read())["esearchresult"]["idlist"]
    for p in ids[:2]:
        all_pids[p] = tag

pid_list = list(all_pids.keys())
print(f"\nFetching summaries for {len(pid_list)} verified PMIDs...")
u2 = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({"db":"pubmed","id":",".join(pid_list),"retmode":"json"})
res = json.loads(urllib.request.urlopen(u2, timeout=20).read())["result"]
lines = []
for pid in pid_list:
    if pid in res:
        d = res[pid]
        aus = ", ".join([a["name"] for a in d.get("authors", [])[:6]])
        if len(d.get("authors", [])) > 6:
            aus += " et al."
        t = d.get("title", "")
        src = d.get("source", "")
        yr = d.get("pubdate", "")[:4]
        vol = d.get("volume", "")
        pgs = d.get("pages", "")
        lines.append(f"{all_pids[pid]:18s} | PMID:{pid:9s} | {aus}. {t} {src} {yr};{vol}:{pgs}.")

os.makedirs("logs", exist_ok=True)
with open("logs/verified_geo_and_extra_refs.txt", "w") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))
