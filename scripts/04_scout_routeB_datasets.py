import urllib.request, urllib.parse, json

def search_geo(term, retmax=50):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({
        "db": "gds", "term": term, "retmax": retmax, "retmode": "json"
    })
    with urllib.request.urlopen(url, timeout=20) as r:
        ids = json.loads(r.read())["esearchresult"]["idlist"]
    if not ids:
        return []
    url2 = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({
        "db": "gds", "id": ",".join(ids), "retmode": "json"
    })
    with urllib.request.urlopen(url2, timeout=20) as r:
        res = json.loads(r.read())["result"]
    out = []
    for i in ids:
        if i in res and res[i].get("entrytype") == "GSE":
            d = res[i]
            out.append({
                "acc": d.get("accession", ""),
                "n": int(d.get("n_samples", 0)),
                "date": d.get("pdat", ""),
                "title": d.get("title", ""),
                "supp": d.get("suppfile", ""),
                "summary": d.get("summary", "").replace("\n", " ")[:240]
            })
    out.sort(key=lambda x: x["n"], reverse=True)
    return out

queries = {
    "B1_Adenomyosis_RNAseq_scRNA": 'adenomyosis[All Fields] AND "Homo sapiens"[Organism] AND "Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Entry Type]',
    "B2_JunctionalZone_Myometrium": '("junctional zone" OR "inner myometrium") AND "Homo sapiens"[Organism] AND "Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Entry Type]',
    "B3_DIE_Peritoneal_RNAseq_scRNA": '("deep infiltrating endometriosis" OR "peritoneal fluid" OR "peritoneal macrophage" OR "rectovaginal") AND endometriosis AND "Homo sapiens"[Organism] AND "Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Entry Type]',
    "B4_Endo_Ectopic_LargeRNAseq": 'endometriosis[Title] AND ("ectopic" OR "lesion" OR "endometrioma") AND "Homo sapiens"[Organism] AND "Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Entry Type]'
}

for name, q in queries.items():
    print(f"\n==================== {name} ====================")
    rows = search_geo(q, retmax=60)
    print(f"Total GSE hits: {len(rows)}")
    for r in rows[:20]:
        acc, n, dt, supp, title = r["acc"], r["n"], r["date"], r["supp"], r["title"]
        print(f"{acc:10s} | N={n:3d} | {dt:10s} | supp={supp:14s} | {title[:100]}")

# Also check BioStudies / ArrayExpress for adenomyosis
print("\n==================== BioStudies / ArrayExpress Adenomyosis ====================")
try:
    bs_url = "https://www.ebi.ac.uk/biostudies/api/v1/search?" + urllib.parse.urlencode({"query": "adenomyosis RNA-seq OR single-cell", "pageSize": 15})
    with urllib.request.urlopen(bs_url, timeout=20) as r:
        hits = json.loads(r.read()).get("hits", [])
    for h in hits:
        print(f"{h.get('accession',''):14s} | {h.get('release_date',''):10s} | {h.get('title','')[:100]}")
except Exception as e:
    print("BioStudies error:", e)
