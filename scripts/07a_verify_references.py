import os
import urllib.request, urllib.parse, json

queries = [
    ("Busnelli_2024_HRU", "Busnelli[Author] AND adenomyosis AND preeclampsia AND 2024[DP]"),
    ("Rees_2026_EJOG", "Rees[Author] AND endometriosis AND adenomyosis AND preeclampsia"),
    ("Zu_2025_IJWH", "Zu[Author] AND adenomyosis AND preeclampsia AND 2025[DP]"),
    ("Mareckova_2024_NG", "Mareckova[Author] AND endometrium AND single-cell AND 2024[DP]"),
    ("GarridoGomez_2017_PNAS", "Garrido-Gomez[Author] AND decidualization AND preeclampsia AND 2017[DP]"),
    ("GarridoGomez_2022_AJOG", "Garrido-Gomez[Author] AND severe preeclampsia AND endometrium AND 2022[DP]"),
    ("Yang_2023_FrontImm", "Yang[Author] AND preeclampsia AND decidua AND single-cell AND 2023[DP]"),
    ("Leavey_2016_Hypertens", "Leavey[Author] AND preeclampsia AND placenta AND 2016[DP]"),
    ("Tamaresis_2014_Endo", "Tamaresis[Author] AND endometriosis AND 2014[DP]"),
    ("Burney_2007_Endo", "Burney[Author] AND endometriosis AND secretory AND 2007[DP]"),
    ("Phipson_2022_propeller", "Phipson[Author] AND propeller AND 2022[DP]"),
    ("Germain_2021_scDblFinder", "Germain[Author] AND scDblFinder"),
    ("Squair_2021_NatComm", "Squair[Author] AND pseudoreplication AND single-cell AND 2021[DP]"),
    ("Conrad_2019_CL", "Conrad[Author] AND corpus luteum AND preeclampsia AND 2019[DP]"),
    ("vonVersenHoynck_2019", "von Versen-Hoynck[Author] AND corpus luteum AND preeclampsia AND 2019[DP]"),
    ("Brosens_2011_AJOG", "Brosens[Author] AND junctional zone AND preeclampsia AND 2011[DP]"),
    ("Praetorius_2022_GSE185392", "Praetorius[Author] AND adenomyosis AND endometrium"),
    ("Kobylianskii_2023_GSE190580", "diffuse adenomyosis AND myometrium AND RNA sequencing AND proliferative"),
    ("JuarezBarber_2024_GSE244236", "organoids AND adenomyosis AND gestational AND 2024[DP]"),
    ("VallveJuanico_2019_GSE130435", "Vallve-Juanico[Author] AND macrophages AND endometriosis"),
    ("Yong_2015_GSE60438", "Yong[Author] AND decidua basalis AND preeclampsia AND 2015[DP]"),
    ("MR_Endo_PE_1", "endometriosis[Title] AND preeclampsia[Title] AND Mendelian randomization"),
    ("MR_Endo_PE_2", "endometriosis[Title] AND hypertensive disorders[Title] AND Mendelian randomization"),
    ("NOSTRIN_PE", "NOSTRIN AND preeclampsia"),
    ("ENPP2_LPA_PE", "autotaxin[Title] AND preeclampsia[Title]"),
    ("GSE203507_paper", "early-onset preeclampsia AND fetal growth restriction AND placental transcriptome AND preterm"),
    ("GSE78851_paper", "Herndon[Author] AND adenomyosis AND endometrium"),
    ("GSE193928_paper", "endometrial samples AND classifiers AND adenomyosis AND deep infiltrating endometriosis"),
    ("Korsunsky_2019_Harmony", "Korsunsky[Author] AND Harmony AND 2019[DP]"),
    ("Robinson_2010_edgeR", "Robinson[Author] AND edgeR AND 2010[DP]"),
    ("Ritchie_2015_limma", "Ritchie[Author] AND limma AND 2015[DP]"),
    ("Korotkevich_fgsea", "Korotkevich[Author] AND fgsea"),
    ("FreedmanLane_1983", "Winkler[Author] AND Freedman-Lane AND permutation AND 2014[DP]")
]

out_lines = []
for tag, q in queries:
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?" + urllib.parse.urlencode({"db":"pubmed","term":q,"retmax":2,"retmode":"json"})
    try:
        ids = json.loads(urllib.request.urlopen(url, timeout=15).read())["esearchresult"]["idlist"]
        if not ids:
            out_lines.append(f"MISS {tag}")
            continue
        u2 = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode({"db":"pubmed","id":",".join(ids[:2]),"retmode":"json"})
        res = json.loads(urllib.request.urlopen(u2, timeout=15).read())["result"]
        for pid in ids[:1]:
            d = res[pid]
            aus = ", ".join([a["name"] for a in d.get("authors", [])[:6]])
            if len(d.get("authors", [])) > 6:
                aus += " et al."
            yr = d.get("pubdate", "")[:4]
            src = d.get("source", "")
            vol = d.get("volume", "")
            pgs = d.get("pages", "")
            ttl = d.get("title", "")
            out_lines.append(f"OK | {tag} | PMID:{pid} | {aus}. {ttl} {src} {yr};{vol}:{pgs}.")
    except Exception as e:
        out_lines.append(f"ERR {tag}: {e}")

os.makedirs("logs", exist_ok=True)
with open("logs/verified_pubmed_references.txt", "w") as f:
    f.write("\n".join(out_lines) + "\n")
print("\n".join(out_lines))
