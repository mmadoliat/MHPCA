# hoxa_prepare_data.py -- download + assemble TCGA BRCA HOXA methylation / expression / clinical (UCSC Xena legacy hub)
# Requires: pip install xenaPython requests pandas numpy ; network access to tcga.xenahubs.net
import json, numpy as np, pandas as pd, requests, xenaPython as xena
hub = "https://tcga.xenahubs.net"
DS = "TCGA.BRCA.sampleMap/HumanMethylation450"; PM = "probeMap/illuminaMethyl450_hg19_GPL16304_TCGAlegacy"
EX = "TCGA.BRCA.sampleMap/HiSeqV2"; CL = "TCGA.BRCA.sampleMap/BRCA_clinicalMatrix"
def post(q):
    r = requests.post(hub + "/data/", data=q, headers={"Content-Type": "text/plain"}, timeout=300); r.raise_for_status(); return r.json()
def fetch(ds, samples, cols):
    return np.array(post('(fetch [{:table "%s" :columns %s :samples %s}])' % (ds, json.dumps(cols), json.dumps(samples))), dtype=float)
# 1. probes in the HOXA cluster window (hg19)
P = post('(xena-query {:select ["name" "position" "genes"] :from ["%s"] :where [:in "position" [["chr7" 27125000 27255000]]]})' % PM)
pr = pd.DataFrame({"probe": P["name"], "chrom": [p["chrom"] for p in P["position"]],
                   "pos": [p["chromstart"] for p in P["position"]], "genes": [";".join(g) for g in P["genes"]]})
samples = xena.dataset_samples(hub, DS, None)
Bm = pd.DataFrame(fetch(DS, samples, list(pr.probe)).T, index=samples, columns=pr.probe)
# 2. clinical
clf = ["sample_type", "PAM50Call_RNAseq", "breast_carcinoma_estrogen_receptor_status", "breast_carcinoma_progesterone_receptor_status",
       "lab_proc_her2_neu_immunohistochemistry_receptor_status", "age_at_initial_pathologic_diagnosis", "histological_type"]
cls = xena.dataset_samples(hub, CL, None)
cd = post('(xena-query {:select %s :from ["%s"] :where [:in "sampleID" %s]})' % (json.dumps(["sampleID"] + clf), CL, json.dumps(cls)))
clin = pd.DataFrame({k: cd[k] for k in ["sampleID"] + clf}).set_index("sampleID").reindex(samples)
# 3. expression: HOXA cluster genes + flanking genes + PAM50 + GATA3 (log2(RSEM+1), HiSeqV2)
pam50 = ("UBE2T BIRC5 NUF2 CDC6 CCNB1 TYMS MYBL2 CEP55 MELK NDC80 RRM2 UBE2C CENPF PTTG1 EXO1 ORC6L ANLN CCNE1 CDC20 MKI67 KIF2C "
         "ACTR3B MYC EGFR KRT5 PHGDH CDH3 MIA KRT17 FOXC1 SFRP1 KRT14 ESR1 SLC39A6 BAG1 MAPT PGR CXXC5 MLPH BCL2 MDM2 NAT1 FOXA1 "
         "BLVRA MMP11 GPR160 FGFR4 GRB7 TMEM45B ERBB2").split()
hoxa = "HOXA1 HOXA2 HOXA3 HOXA4 HOXA5 HOXA6 HOXA7 HOXA9 HOXA10 HOXA11 HOXA13 HOXA11AS EVX1 SKAP2 HIBADH TAX1BP1".split()
genes = list(dict.fromkeys(hoxa + pam50 + ["GATA3"]))
feat = set(xena.dataset_field(hub, EX)); genes = [g for g in genes if g in feat]        # 67 genes available
exs = xena.dataset_samples(hub, EX, None)
expr = pd.DataFrame(fetch(EX, exs, genes).T, index=exs, columns=genes)
# 4. samples with both assays, primary tumour or solid tissue normal
keep = [s for s in samples if s in set(exs) and clin.loc[s, "sample_type"] in ("Primary Tumor", "Solid Tissue Normal")]
o = np.argsort(pr.pos.values); pr = pr.iloc[o].reset_index(drop=True)
B = Bm.loc[keep, pr.probe]; na = B.isna().mean(); pr = pr[na.values <= 0.05].reset_index(drop=True); B = B[pr.probe]
B = B.fillna(B.median())                                                                # 0.04% missing, probe-median imputed
C = clin.loc[keep]; C.columns = ["sample_type", "PAM50", "ER", "PR", "HER2_IHC", "age", "histology"]
pr.to_csv("hoxa_probes.csv", index=False); B.to_csv("hoxa_beta.csv"); expr.loc[keep].to_csv("hoxa_expr.csv"); C.to_csv("hoxa_clin.csv")
print(len(keep), B.shape, expr.loc[keep].shape)
