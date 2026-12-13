"""Incidence and severity check of the published recovery lead loci (Supplementary Table S8).

For each lead variant of a published recovery GWAS, and for the two candidate genes discussed in Section 5.2, the
script retrieves from the Cerebrovascular Disease Knowledge Portal (CDKP, bioindex.hugeamp.org; GRCh37):
  * its association with stroke incidence in GIGASTROKE (Mishra et al. 2022, multi-ancestry: any stroke, any ischemic
    stroke, large-artery, cardioembolic and small-vessel stroke), and
  * its association with 3-month mRS in GISCOME with and without adjustment for baseline severity (NIHSS), the only
    public severity-related contrast: a variant acting through baseline severity should lose effect on adjustment.
Raw API responses are cached in ../data/cdkp_cache/ so that the table regenerates offline.

Run:  python lead_locus_incidence_check.py   -> ../results/tables/lead_locus_incidence_check.csv
"""
import json, math, os, time, urllib.request

from scipy.stats import norm

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "..", "data", "cdkp_cache")
OUT = os.path.join(HERE, "..", "results", "tables", "lead_locus_incidence_check.csv")
os.makedirs(CACHE, exist_ok=True)

# rsID, source study, locus label, allele reported as worsening outcome in the source (None: direction not comparable)
LEADS = [
    ("rs1842681", "GISCOME (Soderholm 2019)", "LOC105372028 (18q11.2)", "A"),
    ("rs76221407", "Mola-Caminal 2019", "PATJ", "G"),
    ("rs11109607", "STROMICS (Chen 2024)", "ANKS1B", None),
    ("rs9660272", "GENISIS (Ibanez 2022)", "RN7SL299P, DISC1", None),
    ("rs9545725", "GENISIS (Ibanez 2022)", "HIGD1AP2, PTMAP5", None),
    ("rs1451040", "GENISIS (Ibanez 2022)", "OLFM3, COL11A1", None),
    ("rs17115057", "GENISIS (Ibanez 2022)", "GRIA1", None),
    ("rs58763243", "GENISIS (Ibanez 2022)", "RNU6ATAC37P, LINC01871", None),
    ("rs7750184", "GENISIS (Ibanez 2022)", "RPL21P67, AKAP7", None),
    ("rs12641856", "GENISIS (Ibanez 2022)", "TENM3-AS1, LINC02500", None),
    ("rs140623437", "GENISIS (Ibanez 2022)", "MDGA2", None),
    ("rs10807797", "GENISIS (Ibanez 2022)", "MACC1-OT1", None),
    ("rs6928889", "GENISIS (Ibanez 2022)", "PRKN", None),
    ("rs12293317", "GENISIS (Ibanez 2022)", "POLD3", None),
    ("rs72956634", "GENISIS (Ibanez 2022)", "ADAM23", None),
    ("rs76730234", "GENISIS (Ibanez 2022)", "LINC01435", None),
    ("rs6265", "STRONG candidate (Cramer 2024)", "BDNF Val66Met", None),
    ("rs429358", "STRONG candidate (Cramer 2024)", "APOE (e4 tag)", None),
]
# allele reported in the GWAS Catalog export (../data/gwas_catalog_stroke_outcome_severity.csv)
_cat = pd.read_csv(os.path.join(HERE, "..", "data", "gwas_catalog_stroke_outcome_severity.csv"))
CATALOG_ALLELE = {r.split("-")[0]: r.split("-")[1] for r in _cat.riskAllele if r.startswith("rs") and not r.endswith("?")}
GIGA = "Mishra2022_Stroke_Mixed"
INCIDENCE = ["Stroke", "Stroke_ischemic", "Stroke_largeartery", "Stroke_cardioembolic", "Stroke_smallvessel"]
GISCOME = ["mRS012v3456", "mRS012v3456AdjSever", "mRSOrdinal", "mRSOrdinalAdjSever"]


def get(url, fname):
    path = os.path.join(CACHE, fname)
    if not os.path.exists(path):
        req = urllib.request.Request(url, headers={"User-Agent": "review-code/1.1"})
        data = urllib.request.urlopen(req, timeout=60).read()
        open(path, "wb").write(data)
        time.sleep(0.5)
    return json.load(open(path, encoding="utf-8"))


rows = []
for rsid, study, locus, worse in LEADS:
    ens = get(f"https://grch37.rest.ensembl.org/variation/human/{rsid}?content-type=application/json", f"ensembl_{rsid}.json")
    m = [x for x in ens["mappings"] if x["seq_region_name"] in [str(c) for c in range(1, 23)]][0]
    alleles = m["allele_string"].split("/")
    hits = []
    for a in alleles:                              # the portal keys variants as chr:pos:ref:alt
        for b in alleles:
            if a == b or len(a) != 1 or len(b) != 1:
                continue
            vid = f"{m['seq_region_name']}:{m['start']}:{a}:{b}"
            d = get(f"https://bioindex.hugeamp.org/api/bio/query/variant-dataset-associations?q={vid}",
                    f"cdkp_{vid.replace(':', '_')}.json")
            if d["count"]:
                hits.append((vid, a, b, d["data"]))
    if len(hits) > 1:                              # multi-allelic site: keep the pair with the reported allele
        rep = CATALOG_ALLELE.get(rsid)
        hits = [h for h in hits if rep in (h[1], h[2])] if rep else hits
        hits = sorted(hits, key=lambda h: -len(h[3]))[:1]
    assert len(hits) <= 1, (rsid, [h[0] for h in hits])
    if not hits:                                   # not in the portal (e.g. low frequency): reported as not available
        rows.append({"rsid": rsid, "study": study, "locus": locus, "varId_GRCh37": "not in portal"})
        continue
    vid, ref, alt, data = hits[0]
    rec = {"rsid": rsid, "study": study, "locus": locus, "varId_GRCh37": vid, "effect_allele": alt,
           "allele_worse_outcome_in_source": worse or ""}
    for ph in INCIDENCE:
        x = [r for r in data if r["dataset"] == GIGA and r["phenotype"] == ph]
        rec[f"GIGASTROKE_{ph}_logOR"] = x[0]["beta"] if x else None
        rec[f"GIGASTROKE_{ph}_p"] = x[0]["pValue"] if x else None
    for ph in GISCOME:
        x = [r for r in data if r["dataset"].startswith("GWAS_GISCOME") and r["phenotype"] == ph]
        rec[f"GISCOME_{ph}_beta"] = x[0]["beta"] if x else None
        rec[f"GISCOME_{ph}_p"] = x[0]["pValue"] if x else None
    pinc = {ph: rec[f"GIGASTROKE_{ph}_p"] for ph in INCIDENCE if rec[f"GIGASTROKE_{ph}_p"] is not None}
    rec["min_incidence_p"] = min(pinc.values()) if pinc else None
    rec["min_incidence_p_phenotype"] = min(pinc, key=pinc.get) if pinc else None
    rec["incidence_tests"] = len(pinc)
    b, pv = rec["GIGASTROKE_Stroke_ischemic_logOR"], rec["GIGASTROKE_Stroke_ischemic_p"]
    if b is not None and pv is not None:            # standard error back-calculated from the two-sided p value
        se = abs(b) / norm.isf(pv / 2) if b else float("nan")
        rec["IS_OR"], rec["IS_OR_lo"], rec["IS_OR_hi"] = (math.exp(b), math.exp(b - 1.96 * se), math.exp(b + 1.96 * se))
    rows.append(rec)

df = pd.DataFrame(rows)
df.to_csv(OUT, index=False)
pd.set_option("display.width", 250)
n_tests = int(df.incidence_tests.sum())
print(f"{n_tests} incidence tests; Bonferroni threshold {0.05 / n_tests:.2g}; smallest p {df.min_incidence_p.min():.3g}")
print(df[["rsid", "locus", "effect_allele", "IS_OR", "IS_OR_lo", "IS_OR_hi", "GIGASTROKE_Stroke_ischemic_p",
          "min_incidence_p", "min_incidence_p_phenotype", "GISCOME_mRS012v3456_beta", "GISCOME_mRS012v3456_p", "GISCOME_mRS012v3456AdjSever_beta",
          "GISCOME_mRS012v3456AdjSever_p"]].to_string())
