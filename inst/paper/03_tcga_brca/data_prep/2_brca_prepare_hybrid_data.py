# brca_prepare_hybrid_data.py -- final TCGA BRCA HOXA hybrid data set for HPCA (functional: 450k beta
# curves over the HOXA cluster; vector: expression of 67 genes). Starts from the exploratory extract
# (hoxa_beta.csv, hoxa_expr.csv, hoxa_probes.csv, hoxa_clin.csv produced by hoxa_prepare_data.py from
# the UCSC Xena legacy TCGA hub) and adds:
#   1. probe filtering with the Zhou et al. (2017) HM450 mask (any flag: SNP with MAF>=1% in a 1000G
#      super-population at the probe / extension base, or non-unique mapping)          -> 496 of 506 probes
#   2. PAM50 calls of the TCGA PanCanAtlas (TCGASubtype.20170308.tsv, Subtype_mRNA; Xena pancanatlas hub),
#      which cover all 868 samples and agree with every legacy PAM50Call_RNAseq call  (617/617)
#   3. ABSOLUTE tumour purity (PanCanAtlas TCGA_mastercalls.abs_tables_JSedit.fixed.txt, GDC file
#      4f277128-f793-4354-a13d-30cc7fe9f6b5; 'called' solutions only)                 -> 730 of 783 tumours
#   4. gene groups: 11-gene proliferation set (Parker et al. 2009), HER2 amplicon (ERBB2, GRB7), remaining
#      PAM50 genes split by sign of the PAM50 robust centroid difference (LumA+LumB)/2 - Basal (genefu
#      pam50.robust), GATA3 luminal, 13 HOXA-cluster genes, 3 flanking controls (SKAP2, HIBADH, TAX1BP1)
#   5. hg19 gene coordinates (Xena probeMap/hugo_gencode_good_hg19_V24lift37_probemap) for the gene track
#   6. curve argument t = (position - min)/(max - min) on the 127-kb window (genomic coordinate domain)
import json, re, io, numpy as np, pandas as pd, requests

def xena(q, hub):
    r = requests.post(hub + "/data/", data=q, headers={"Content-Type": "text/plain"}, timeout=300)
    r.raise_for_status(); return r.json()

pr = pd.read_csv("hoxa_probes.csv"); beta = pd.read_csv("hoxa_beta.csv", index_col=0)
ex = pd.read_csv("hoxa_expr.csv", index_col=0); cl = pd.read_csv("hoxa_clin.csv")
assert (beta.columns == pr.probe).all() and (beta.index == ex.index).all() and (cl.sampleID == beta.index).all()

# 1. Zhou et al. 2017 mask
open("HM450.hg38.mask.tsv.gz", "wb").write(requests.get(
    "https://github.com/zhou-lab/InfiniumAnnotationV1/raw/main/Anno/HM450/HM450.hg38.mask.tsv.gz", timeout=300).content)
mk = pd.read_csv("HM450.hg38.mask.tsv.gz", sep="\t").set_index("Probe_ID").reindex(pr.probe)
pr["zhou_mask"] = mk["maskUniq"].fillna("").values
prf = pr[pr.zhou_mask == ""].reset_index(drop=True)
prf["t"] = (prf.pos - prf.pos.min()) / (prf.pos.max() - prf.pos.min())
B = beta[prf.probe]

# 2. PanCanAtlas PAM50
pan = "https://pancanatlas.xenahubs.net"
st = pd.DataFrame(xena('(xena-query {:select ["sampleID" "Subtype_mRNA"] :from ["TCGASubtype.20170308.tsv"] '
                       ':where [:in "sampleID" %s]})' % json.dumps(cl.sampleID.tolist()), pan)).set_index("sampleID")
cl["PAM50_pancan"] = st.Subtype_mRNA.reindex(cl.sampleID).values
both = cl.PAM50.notna()
assert (cl.PAM50[both] == cl.PAM50_pancan[both]).all()

# 3. ABSOLUTE purity
r = requests.get("https://api.gdc.cancer.gov/data/4f277128-f793-4354-a13d-30cc7fe9f6b5", timeout=300)
ab = pd.read_csv(io.BytesIO(r.content), sep="\t")
ab = ab[ab["call status"] == "called"].drop_duplicates("array").set_index("array")
cl["purity"] = ab.purity.reindex(cl.sampleID).values
cl["tissue"] = np.where(cl.sample_type == "Solid Tissue Normal", "Normal", "Tumour")
cl["group"] = np.where(cl.tissue == "Normal", "Normal tissue",
                       cl.PAM50_pancan.map({"LumA": "LumA", "LumB": "LumB", "Basal": "Basal", "Her2": "Her2", "Normal": "Normal-like"}))

# 4. gene groups (pam50_centroids.csv = genefu::pam50.robust$centroids written from R)
cen = pd.read_csv("pam50_centroids.csv").set_index("gene")
cen.index = [{"CDCA1": "NUF2", "KNTC2": "NDC80"}.get(g, g) for g in cen.index]
d = (cen.LumA + cen.LumB) / 2 - cen.Basal
prolif11 = ["BIRC5", "CCNB1", "CDC20", "NUF2", "CEP55", "NDC80", "MKI67", "PTTG1", "RRM2", "TYMS", "UBE2C"]
hoxa_cis = ["HOXA1", "HOXA2", "HOXA3", "HOXA4", "HOXA5", "HOXA6", "HOXA7", "HOXA9", "HOXA10", "HOXA11", "HOXA11AS", "HOXA13", "EVX1"]
def grp(g):
    if g in hoxa_cis: return "HOXA cis"
    if g in ["SKAP2", "HIBADH", "TAX1BP1"]: return "Flanking control"
    if g in prolif11: return "Proliferation"
    if g in ["ERBB2", "GRB7"]: return "HER2 amplicon"
    if g == "GATA3": return "Luminal"
    return "Luminal" if d[g] > 0 else "Basal"
gg = pd.DataFrame({"gene": ex.columns}); gg["group"] = gg.gene.map(grp)
gg["centroid_lum_minus_basal"] = gg.gene.map(lambda g: d.get(g, np.nan))

# 5. gene coordinates
g = xena('(xena-query {:select ["name" "position"] :from ["probeMap/hugo_gencode_good_hg19_V24lift37_probemap"] '
         ':where [:in "position" [["chr7" 27120000 27260000]]]})', "https://tcga.xenahubs.net")
gd = pd.DataFrame({"gene": g["name"], "start": [p["chromstart"] for p in g["position"]],
                   "end": [p["chromend"] for p in g["position"]], "strand": [p["strand"] for p in g["position"]]})

B.to_csv("brca_hoxa_beta_filtered.csv"); ex.to_csv("brca_hoxa_expr.csv")
prf.to_csv("brca_hoxa_probes_filtered.csv", index=False); cl.to_csv("brca_hoxa_clinical.csv", index=False)
gg.to_csv("brca_gene_groups.csv", index=False); gd.sort_values("start").to_csv("hoxa_gene_track_hg19.csv", index=False)
print(B.shape, ex.shape, cl.group.value_counts().to_dict(), int(cl.purity.notna().sum()))
