# brca_analysis_figures.py -- interpretation, validation, tables and figures for the TCGA BRCA HOXA
# hybrid PCA (outputs of brca_hpca_fit.R on raj). Run from the folder that contains data/, fits/out/
# (main + sensitivity fits) and subfits/out/ (100 re-tuned fits on 80% subsamples).
# Needs: numpy, pandas, scipy, scikit-learn, matplotlib. Writes figures/, tables/, results/.
import os, json, warnings
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from scipy import stats
from scipy.stats import hypergeom
from scipy.optimize import linear_sum_assignment
from sklearn.metrics import roc_auc_score, adjusted_rand_score, normalized_mutual_info_score
from sklearn.cluster import KMeans
warnings.filterwarnings("ignore")
for d in ["figures", "tables", "results"]: os.makedirs(d, exist_ok=True)
R, SR = "fits/out/", "subfits/out/"
PCS = [f"PC{j}" for j in range(1, 5)]
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
                     "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titlelocation": "left", "pdf.fonttype": 42, "savefig.dpi": 300})
FOC = "#c2185b"; ZCOL = "#fce4ec"
GCOL = {"Normal tissue": "#4d4d4d", "LumA": "#1f5fa8", "LumB": "#6baed6", "Her2": "#8e44ad", "Basal": "#d9541e", "Normal-like": "#a6a14b"}
GORD = list(GCOL)
GROUPS = ["HOXA cis", "Flanking control", "Proliferation", "Luminal", "HER2 amplicon", "Basal"]
GLAB = {"HOXA cis": "HOXA cis", "Flanking control": "flank", "Proliferation": "proliferation", "Luminal": "luminal",
        "HER2 amplicon": "HER2", "Basal": "basal-high"}

# ---------------------------------------------------------------- data
B = pd.read_csv("data/brca_hoxa_beta_filtered.csv", index_col=0)
E = pd.read_csv("data/brca_hoxa_expr.csv", index_col=0)
prb = pd.read_csv("data/brca_hoxa_probes_filtered.csv")
cl = pd.read_csv("data/brca_hoxa_clinical.csv")
gg = pd.read_csv("data/brca_gene_groups.csv").set_index("gene")
gtrack = pd.read_csv("data/hoxa_gene_track_hg19.csv")
assert (B.index == E.index).all() and (cl.sampleID == B.index).all()
genes = E.columns.tolist(); grp = cl.group.values; tum = (cl.tissue == "Tumour").values
pos = prb.pos.values; L0, L1 = pos.min(), pos.max()
Xc = B.values - B.values.mean(0); Zc = ((E - E.mean()) / E.std(ddof=1)).values

# ---------------------------------------------------------------- main fit (sign: mean functional loading > 0)
tun = pd.read_csv(R + "main_tuning.csv"); tun_min = pd.read_csv(R + "main_min_tuning.csv")
fdl = pd.read_csv(R + "main_fd_loadings.csv"); fdf = pd.read_csv(R + "main_fd_loadings_fine.csv")
nf = pd.read_csv(R + "main_nfd_loadings.csv").set_index("gene").loc[genes]
sc = pd.read_csv(R + "main_scores.csv").set_index("sample").loc[B.index]
sgn = pd.Series({c: np.sign(fdl[c].mean()) for c in PCS})
fdf["pos"] = L0 + fdf.t * (L1 - L0)
F = fdf[PCS].values * sgn.values; V = nf[PCS].values * sgn.values; S = sc[PCS].values * sgn.values
dtf = np.gradient(fdf.t.values)
zeroF = np.abs(F) < 1e-12
K = int(tun.K[0]); omega = float(tun.omega[0])

# ---------------------------------------------------------------- subsample stability (align by Hungarian on hybrid cosine)
def unit(fd_, nf_):
    n_ = np.sqrt((fd_ ** 2 * dtf[:, None]).sum(0) + (nf_ ** 2).sum(0)); return fd_ / n_, nf_ / n_
Fu, Vu = unit(F, V)
subF, subV, subT, cosH, cosF, cosV = [], [], [], [], [], []
for b in range(1, 101):
    tg = f"sub_cv_b{b:03d}"
    if not os.path.exists(SR + tg + "_tuning.csv"): continue
    f1 = pd.read_csv(SR + tg + "_fd_loadings_fine.csv")[PCS].values
    n1 = pd.read_csv(SR + tg + "_nfd_loadings.csv").set_index("gene").loc[genes][PCS].values
    t1 = pd.read_csv(SR + tg + "_tuning.csv")
    a, bb = unit(f1, n1); C = (Fu.T * dtf) @ a + Vu.T @ bb
    _, perm = linear_sum_assignment(-np.abs(C)); sg = np.sign(C[np.arange(4), perm])
    subF.append(f1[:, perm] * sg); subV.append(n1[:, perm] * sg)
    t1 = t1.iloc[perm].copy(); t1["comp_main"] = np.arange(1, 5); t1["b"] = b; subT.append(t1)
    cosH.append(np.abs(C[np.arange(4), perm]))
    fa = f1[:, perm]; na = n1[:, perm]
    cosF.append([abs(np.sum(F[:, j] * fa[:, j] * dtf)) / np.sqrt(np.sum(F[:, j] ** 2 * dtf) * np.sum(fa[:, j] ** 2 * dtf)) for j in range(4)])
    cosV.append([abs(V[:, j] @ na[:, j]) / np.linalg.norm(V[:, j]) / np.linalg.norm(na[:, j]) for j in range(4)])
subF = np.array(subF); subV = np.array(subV); subT = pd.concat(subT); cosH = np.array(cosH); NB = len(subF)
zfreq_t = (np.abs(subF) < 1e-12).mean(0)          # grid x 4
zfreq_g = pd.DataFrame((subV == 0).mean(0), index=genes, columns=PCS)
# pointwise band of the subsample loadings after rescaling each to the L2 norm of the full-data loading (shape stability)
nrm_main = np.sqrt((F ** 2 * dtf[:, None]).sum(0)); nrm_sub = np.sqrt((subF ** 2 * dtf[None, :, None]).sum(1))
subFn = subF / nrm_sub[:, None, :] * nrm_main[None, None, :]
band_lo, band_hi = np.percentile(subFn, 5, axis=0), np.percentile(subFn, 95, axis=0)

# ---------------------------------------------------------------- score associations
assoc = []
pur = cl.purity.values; okp = tum & ~np.isnan(pur)
for j, c in enumerate(PCS):
    s = S[:, j]
    gm = pd.Series(s).groupby(grp).mean()
    eta2 = sum((grp == g).sum() * (gm[g] - s.mean()) ** 2 for g in gm.index) / ((s - s.mean()) ** 2).sum()
    rp = stats.spearmanr(s[okp], pur[okp])
    auc_nt = roc_auc_score(tum.astype(int), s)                        # tumour higher than normal
    auc_bas = roc_auc_score((grp[tum] != "Basal").astype(int), s[tum])  # non-basal tumours higher than basal
    auc_lum = roc_auc_score(np.isin(grp[tum], ["LumA", "LumB"]).astype(int), s[tum])
    assoc.append(dict(PC=c, AUC_tumour_vs_normal=auc_nt, AUC_nonbasal_vs_basal=auc_bas, AUC_luminal_vs_other=auc_lum,
                      eta2=eta2, rho_purity=rp.correlation, p_purity=rp.pvalue, n_purity=int(okp.sum()),
                      **{f"mean_{g}": gm[g] for g in GORD}))
assoc = pd.DataFrame(assoc)

# ---------------------------------------------------------------- k-means on scores (yeast-style clustering)
U_e = np.linalg.svd(Zc, full_matrices=False)[0][:, :4]
w = np.zeros(len(pos)); tt = prb.t.values; dt = np.diff(tt); w[:-1] += dt / 2; w[1:] += dt / 2
U_m = np.linalg.svd(Xc * np.sqrt(w), full_matrices=False)[0][:, :4]
S_sm = pd.read_csv(R + "smooth_main_scores.csv").set_index("sample").loc[B.index][PCS].values
km_rows = []; pam = cl.PAM50_pancan.values
for nm, X in [("HPCA", S), ("HPCA, smoothing only", S_sm), ("PCA of expression (67 genes)", U_e), ("PCA of methylation (496 CpGs)", U_m)]:
    for setn, msk, lab, k in [("all", np.ones(len(grp), bool), grp, 6), ("tumours", tum, pam, 5)]:
        A_, N_ = [], []
        for sd in range(10):
            lb = KMeans(k, n_init=50, random_state=sd).fit_predict(X[msk])
            A_.append(adjusted_rand_score(lab[msk], lb)); N_.append(normalized_mutual_info_score(lab[msk], lb))
        km_rows.append(dict(scores=nm, set=setn, k=k, ARI=np.mean(A_), ARI_sd=np.std(A_), NMI=np.mean(N_)))
km = pd.DataFrame(km_rows)
lab6 = KMeans(6, n_init=50, random_state=0).fit_predict(S)
ct6 = pd.crosstab(pd.Series(lab6, name="cluster"), pd.Series(grp, name="group"))[GORD]

# ---------------------------------------------------------------- gene sets: signed top-10 hypergeometric and zeros
grpS = gg.group.reindex(genes).values
hg = []
for j, c in enumerate(PCS):
    v = V[:, j]; nz = v != 0
    for side in ["+", "-"]:
        o = np.argsort(-v) if side == "+" else np.argsort(v)
        top = [i for i in o[:10] if (v[i] > 0 if side == "+" else v[i] < 0)]
        for G in GROUPS:
            inG = grpS == G; kk = int(inG[top].sum())
            hg.append(dict(PC=c, side=side, group=G, size=int(inG.sum()), n_top=len(top), k=kk,
                           p=hypergeom.sf(kk - 1, len(genes), inG.sum(), len(top)),
                           genes=",".join(np.array(genes)[[i for i in top if inG[i]]])))
hg = pd.DataFrame(hg)
zero_genes = {c: [g for g, x in zip(genes, V[:, j]) if x == 0] for j, c in enumerate(PCS)}
cisflank = np.isin(grpS, ["HOXA cis", "Flanking control"])

# ---------------------------------------------------------------- zero regions of the functional loadings
def runs(mask):
    i = np.where(mask)[0]
    return [] if len(i) == 0 else np.split(i, np.where(np.diff(i) > 1)[0] + 1)
zreg = []
for j, c in enumerate(PCS):
    for r in runs(zeroF[:, j]):
        a, b = fdf.pos.values[r[0]], fdf.pos.values[r[-1]]
        zreg.append(dict(PC=c, start=int(a), end=int(b), n_cpg=int(((pos >= a) & (pos <= b)).sum()),
                         subsample_zero_freq_inside=float(zfreq_t[r, j].mean()),
                         subsample_zero_freq_outside=float(zfreq_t[~zeroF[:, j], j].mean())))
zreg = pd.DataFrame(zreg)
stab50 = {c: runs(zfreq_t[:, j] >= 0.5) for j, c in enumerate(PCS)}
stab50_txt = {c: [(int(fdf.pos.values[r[0]]), int(fdf.pos.values[r[-1]])) for r in v] for c, v in stab50.items()}

# ---------------------------------------------------------------- sensitivity (smoothing-only fits)
sens = []
for tg, desc in [("smooth_K40", "$K=40$ (knots at probe quantiles)"), ("smooth_K80", "$K=80$ (knots at probe quantiles)"),
                 ("smooth_index", "CpG-index domain, $K=60$ equally spaced knots"),
                 ("smooth_w05", r"$\omega/2$"), ("smooth_w2", r"$2\omega$"), ("main", "smoothing and sparsity (reported fit)")]:
    X_ = pd.read_csv(R + f"{tg}_scores.csv").set_index("sample").loc[B.index][PCS].values
    Cc = np.abs(np.corrcoef(S_sm.T, X_.T)[:4, 4:]); _, ci = linear_sum_assignment(-Cc)
    sens.append(dict(variant=desc, **{c: Cc[j, ci[j]] for j, c in enumerate(PCS)}, order="".join(str(x + 1) for x in ci)))
sens = pd.DataFrame(sens)

# ---------------------------------------------------------------- scree
sx = np.linalg.svd(Xc * np.sqrt(w), compute_uv=False); vex = sx ** 2 / np.sum(sx ** 2)
Hy = np.hstack([np.sqrt(omega) * Xc * np.sqrt(w), Zc]); sh = np.linalg.svd(Hy, compute_uv=False); veh = sh ** 2 / np.sum(sh ** 2)

# ================================================================ tables
fd_share = tun.fd_norm ** 2 / (tun.fd_norm ** 2 + tun.nfd_norm ** 2)
def f3(x): return f"{x:.3f}"
with open("tables/tab_brca_tuning.tex", "w") as fh:
    fh.write("% generated by brca_analysis_figures.py\n\\begin{tabular}{lrrrr}\n\\toprule\n & PC1 & PC2 & PC3 & PC4\\\\\n\\midrule\n")
    fh.write("$\\log_2\\alpha$ (GCV) & " + " & ".join(f"{np.log2(a):.0f}" for a in tun.alpha) + "\\\\\n")
    fh.write(f"zero scores (of {len(B)}) & " + " & ".join(str(int(x)) for x in tun.n_zero_scores) + "\\\\\n")
    fh.write(f"zero B-spline coefficients (of {K}) & " + " & ".join(str(int(x)) for x in tun.n_zero_coefs) + "\\\\\n")
    fh.write(f"CpGs in zero region (of {len(pos)}) & " + " & ".join(str(int(x)) for x in tun.n_zero_probes) + "\\\\\n")
    fh.write(f"zero gene loadings (of {len(genes)}) & " + " & ".join(str(int(x)) for x in tun.n_zero_genes) + "\\\\\n")
    fh.write("functional share $\\Vert\\psi\\Vert^2/(\\Vert\\psi\\Vert^2+\\Vert\\bm{v}\\Vert^2)$ & " + " & ".join(f"{x:.2f}" for x in fd_share) + "\\\\\n")
    fh.write("\\midrule\n")
    fh.write("AUC, tumour vs.\\ normal tissue & " + " & ".join(f"{x:.3f}" for x in assoc.AUC_tumour_vs_normal) + "\\\\\n")
    fh.write("AUC, non-basal vs.\\ basal tumours & " + " & ".join(f"{x:.3f}" for x in assoc.AUC_nonbasal_vs_basal) + "\\\\\n")
    fh.write("$\\eta^2$, six tissue/PAM50 groups & " + " & ".join(f"{x:.2f}" for x in assoc.eta2) + "\\\\\n")
    fh.write("Spearman $\\rho$ with tumour purity & " + " & ".join(f"{x:.2f}" for x in assoc.rho_purity) + "\\\\\n")
    fh.write("median hybrid cosine, 100 subsamples & " + " & ".join(f"{x:.3f}" for x in np.median(cosH, 0)) + "\\\\\n")
    fh.write("\\bottomrule\n\\end{tabular}\n")
with open("tables/tab_brca_sensitivity.tex", "w") as fh:
    fh.write("% generated by brca_analysis_figures.py; |corr| of scores with the smoothing-only reference fit (K=60, quantile knots, omega)\n")
    fh.write("\\begin{tabular}{lrrrr}\n\\toprule\nvariant & PC1 & PC2 & PC3 & PC4\\\\\n\\midrule\n")
    for _, r in sens.iterrows(): fh.write(r.variant + " & " + " & ".join(f"{r[c]:.3f}" for c in PCS) + "\\\\\n")
    fh.write("\\bottomrule\n\\end{tabular}\n")
with open("tables/tab_brca_kmeans.tex", "w") as fh:
    fh.write("% generated by brca_analysis_figures.py; mean over 10 k-means seeds (50 starts each)\n")
    fh.write("\\begin{tabular}{lcccc}\n\\toprule\n & \\multicolumn{2}{c}{all samples, $k=6$} & \\multicolumn{2}{c}{tumours, $k=5$}\\\\\n")
    fh.write("\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\nscores & ARI & NMI & ARI & NMI\\\\\n\\midrule\n")
    for nm in km.scores.unique():
        a = km[(km.scores == nm) & (km.set == "all")].iloc[0]; t = km[(km.scores == nm) & (km.set == "tumours")].iloc[0]
        fh.write(f"{nm} & {a.ARI:.2f} & {a.NMI:.2f} & {t.ARI:.2f} & {t.NMI:.2f}\\\\\n")
    fh.write("\\bottomrule\n\\end{tabular}\n")
with open("tables/tab_brca_enrichment.tex", "w") as fh:
    fh.write("% generated by brca_analysis_figures.py; hypergeometric p for group members among the 10 largest positive / negative gene loadings\n")
    fh.write("\\begin{tabular}{llllr}\n\\toprule\nPC & side & group & genes & $p$\\\\\n\\midrule\n")
    for _, r in hg[hg.p < 0.05].iterrows():
        gl = ", ".join("\\textit{" + g + "}" for g in r.genes.split(","))
        fh.write(f"{r.PC} & ${r.side}$ & {r.group} ({r.k}/{r.n_top}; {r['size']} in list) & {gl} & {r.p:.1e}\\\\\n")
    fh.write("\\bottomrule\n\\end{tabular}\n")

# ================================================================ figures
track_genes = ["HOXA1", "HOTAIRM1", "HOXA2", "HOXA3", "HOXA4", "HOXA5", "HOXA6", "HOXA7", "HOXA9", "HOXA10", "HOXA11", "HOXA13", "HOTTIP"]
def short(g): return g.replace("HOXA", "A") if g.startswith("HOXA") else g
xlo, xhi = L0 / 1e6 - 0.001, L1 / 1e6 + 0.001
def gene_track(ax, rug=True, fs=6):
    gt = gtrack[gtrack.gene.isin(track_genes)].sort_values("start").reset_index(drop=True)
    cw = (xhi - xlo) / 105; ends, ys = [], []
    for _, r in gt.iterrows():
        lab = short(r.gene); c = (r.start + r.end) / 2e6
        lo = min(r.start / 1e6, c - len(lab) * cw / 2) - 0.0008; hi = max(r.end / 1e6, c + len(lab) * cw / 2) + 0.0008
        k = 0
        while True:
            if k >= len(ends): ends.append(-1e9)
            if lo > ends[k]: ends[k] = hi; ys.append(k); break
            k += 1
    nrow = max(ys) + 1
    for (_, r), k in zip(gt.iterrows(), ys):
        y = (nrow - 1 - k) * 1.3
        ax.plot([r.start / 1e6, r.end / 1e6], [y, y], lw=3.5, color="#5a5a5a", solid_capstyle="butt")
        ax.text((r.start + r.end) / 2e6, y + 0.35, short(r.gene), ha="center", va="bottom", fontsize=fs, style="italic")
    if rug: ax.vlines(pos / 1e6, -1.2, -0.6, color="#9a9a9a", lw=0.3)
    ax.set_ylim(-1.3, (nrow - 1) * 1.3 + 1.2); ax.set_yticks([]); ax.set_xlim(xlo, xhi)
    for s in ["left", "right", "top"]: ax.spines[s].set_visible(False)
    ax.tick_params(axis="x", length=0); plt.setp(ax.get_xticklabels(), visible=False)
def save(fig, name):
    fig.savefig(f"figures/{name}.pdf", bbox_inches="tight"); fig.savefig(f"figures/{name}.png", dpi=300, bbox_inches="tight"); plt.close(fig)

# --- Figure 1: data overview
Zdf = pd.DataFrame(Zc, columns=genes)
M = np.vstack([Zdf[grp == g].mean(0).values for g in GORD])
go = pd.DataFrame({"gene": genes, "group": grpS}); go["o"] = go.group.map({g: i for i, g in enumerate(GROUPS)})
go["d"] = M[1] - M[4]; go = go.sort_values(["o", "d"]); oi = [genes.index(g) for g in go.gene]
bnd = np.cumsum(go.groupby("o", sort=True).size().values); st_ = np.r_[0, bnd[:-1]]
fig = plt.figure(figsize=(6.5, 6.2)); gs = fig.add_gridspec(4, 1, height_ratios=[0.7, 2.2, 0.35, 2.4], hspace=0.25)
axg = fig.add_subplot(gs[0]); axm = fig.add_subplot(gs[1], sharex=axg)
gene_track(axg); axg.set_title(f"(a) HOXA cluster on chr7 (hg19); A1–A13 = HOXA1–HOXA13, ticks = {len(pos)} CpG probes", fontsize=7)
for g in GORD:
    m = grp == g; mb = B.values[m].mean(0); k = 5; ms = np.convolve(mb, np.ones(k) / k, mode="same"); ms[:2] = mb[:2]; ms[-2:] = mb[-2:]
    axm.plot(pos / 1e6, ms, color=GCOL[g], lw=1.5 if g in ("Normal tissue", "Basal") else 1.0, label=f"{g} ({m.sum()})")
axm.set_ylabel("mean β"); axm.set_xlabel("chr7 position (Mb, hg19)"); axm.set_ylim(-0.12, 1.0)
axm.set_title("(b) Mean methylation profile by tissue and PAM50 subtype (5-probe running mean)", fontsize=7)
axm.legend(ncol=6, frameon=False, loc="lower left", bbox_to_anchor=(0, -0.02), fontsize=5.5, handlelength=1.2, columnspacing=0.8)
axh = fig.add_subplot(gs[3])
im = axh.imshow(M[:, oi], aspect="auto", cmap="RdBu_r", vmin=-1.5, vmax=1.5, interpolation="nearest")
axh.set_yticks(range(6)); axh.set_yticklabels(GORD, fontsize=6)
axh.set_xticks(range(len(oi))); axh.set_xticklabels([genes[i] for i in oi], rotation=90, fontsize=4.5, style="italic")
for bx in bnd[:-1]: axh.axvline(bx - 0.5, color="k", lw=0.6)
for g, a, b in zip(GROUPS, st_, bnd): axh.text((a + b - 1) / 2, -0.6, GLAB[g], ha="center", va="bottom", fontsize=6)
axh.set_title("(c) Mean expression (gene-wise z-score) of the 67 genes by group", pad=12, fontsize=7)
cb = fig.colorbar(im, ax=axh, fraction=0.02, pad=0.01); cb.set_label("mean z", fontsize=6); cb.ax.tick_params(labelsize=5)
save(fig, "fig_brca_data_overview")

# --- Figure 2: functional loadings (liked style)
titles = {"PC1": "PC1: cluster-wide hypermethylation (tumour vs normal)",
          "PC2": "PC2: HOXA7–HOXA13 methylation with the luminal (ER) programme",
          "PC3": "PC3: HOXA1–HOXA5 methylation with HOXA expression (high in normal tissue)",
          "PC4": "PC4: HOXA1–A5 vs HOXA10–A13 contrast, exactly zero over HOXA7–HOXA9"}
fig = plt.figure(figsize=(6.5, 7.4)); gs = fig.add_gridspec(5, 1, height_ratios=[0.75, 1, 1, 1, 1], hspace=0.55)
axg = fig.add_subplot(gs[0]); gene_track(axg)
axg.set_title(f"Functional loadings ψ(t) over the HOXA cluster; A1–A13 = HOXA1–HOXA13, ticks = {len(pos)} CpGs")
x = fdf.pos.values / 1e6
for j, c in enumerate(PCS):
    ax = fig.add_subplot(gs[j + 1], sharex=axg)
    for r in runs(zeroF[:, j]): ax.axvspan(x[r[0]], x[r[-1]], color=ZCOL, lw=0, zorder=0)
    ax.fill_between(x, band_lo[:, j], band_hi[:, j], color="#bdbdbd", alpha=0.55, lw=0, zorder=1, label="5–95% band of 100 refits on 80% subsamples" if j == 0 else None)
    ax.axhline(0, color="#cfcfcf", lw=0.7, zorder=1)
    ax.plot(x, F[:, j], color=FOC, lw=1.4, zorder=3, label="HPCA" if j == 0 else None)
    for r in runs(zeroF[:, j]):
        ax.text((x[r[0]] + x[r[-1]]) / 2, ax.get_ylim()[1] * 0.92 if F[:, j].max() > 0 else 0, "exactly zero", color=FOC, fontsize=6, ha="center", va="top")
    ax.set_title(titles[c]); ax.set_ylabel("ψ(t)"); ax.set_xlim(xlo, xhi)
    if j == 0: ax.legend(frameon=False, loc="lower right", fontsize=6)
    if j < 3: plt.setp(ax.get_xticklabels(), visible=False)
    else: ax.set_xlabel("chr7 position (Mb, hg19)")
save(fig, "fig_brca_functional_loadings")

# --- Figure 3: gene loadings heatmap (4 x 67), exact zeros in grey
vmax = np.abs(V).max()
fig, ax = plt.subplots(figsize=(6.5, 2.3))
Vo = V[oi, :].T
cm = mpl.colormaps["RdBu_r"].copy(); im = ax.imshow(np.ma.masked_equal(Vo, 0), aspect="auto", cmap=cm, vmin=-vmax, vmax=vmax, interpolation="nearest")
zi, zj = np.where(Vo == 0)
for a, b in zip(zi, zj): ax.add_patch(mpl.patches.Rectangle((b - 0.5, a - 0.5), 1, 1, facecolor="#9e9e9e", edgecolor="white", lw=0.3))
ax.set_yticks(range(4)); ax.set_yticklabels(PCS)
ax.set_xticks(range(len(oi))); ax.set_xticklabels([genes[i] for i in oi], rotation=90, fontsize=4.5, style="italic")
for bx in bnd[:-1]: ax.axvline(bx - 0.5, color="k", lw=0.6)
for g, a, b in zip(GROUPS, st_, bnd): ax.text((a + b - 1) / 2, -0.62, GLAB[g], ha="center", va="bottom", fontsize=6)
ax.set_title("Gene loadings v of the four hybrid PCs (grey = exactly zero)", pad=12)
cb = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.01); cb.set_label("loading", fontsize=6); cb.ax.tick_params(labelsize=5)
save(fig, "fig_brca_gene_loadings")

# --- Figure 4: scores by tissue / subtype
fig = plt.figure(figsize=(6.5, 3.3)); gs = fig.add_gridspec(2, 3, width_ratios=[1.35, 1, 1], wspace=0.35, hspace=0.6)
ax = fig.add_subplot(gs[:, 0])
for g in GORD:
    m = grp == g; ax.scatter(S[m, 0], S[m, 1], s=4, color=GCOL[g], alpha=0.75, lw=0, label=g)
ax.set_xlabel("PC1 score"); ax.set_ylabel("PC2 score"); ax.set_title("PC1 vs PC2 scores")
ax.legend(frameon=False, fontsize=5.5, markerscale=2, loc="lower right", handletextpad=0.2, borderaxespad=0.1)
for j, c in enumerate(PCS):
    a = fig.add_subplot(gs[j // 2, 1 + j % 2])
    data = [S[grp == g, j] for g in GORD]
    bp = a.boxplot(data, widths=0.6, patch_artist=True, showfliers=False, medianprops=dict(color="k", lw=0.8), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
    for p_, g in zip(bp["boxes"], GORD): p_.set_facecolor(GCOL[g]); p_.set_alpha(0.8); p_.set_linewidth(0.5)
    a.axhline(0, color="#cfcfcf", lw=0.6, zorder=0)
    a.set_xticks(range(1, 7)); a.set_xticklabels(["Normal", "LumA", "LumB", "Her2", "Basal", "N-like"], rotation=45, fontsize=5.5, ha="right")
    a.set_title(f"{c} ($\\eta^2$ = {assoc.eta2[j]:.2f})", fontsize=7); a.tick_params(axis="y", labelsize=5.5)
save(fig, "fig_brca_scores")

# --- Appendix figure A1: scree, GCV, CV curves
cvd = pd.read_csv("fits/main_cv_curves.csv"); gcv = pd.read_csv("fits/main_gcv_curves.csv")
fig = plt.figure(figsize=(6.5, 4.0)); g2 = fig.add_gridspec(2, 6, hspace=0.6, wspace=1.4)
axs = [fig.add_subplot(g2[0, 0:3]), fig.add_subplot(g2[0, 3:6]), fig.add_subplot(g2[1, 0:2]), fig.add_subplot(g2[1, 2:4]), fig.add_subplot(g2[1, 4:6])]
axs[0].plot(range(1, 11), vex[:10], "o-", ms=2.5, color="k", lw=0.8, label="methylation")
axs[0].plot(range(1, 11), veh[:10], "s--", ms=2.5, color=FOC, lw=0.8, label="hybrid")
axs[0].axvline(4, color="#bdbdbd", lw=0.6); axs[0].set_xlabel("component"); axs[0].set_ylabel("variance share"); axs[0].set_title("(a) scree"); axs[0].legend(frameon=False, fontsize=5)
cols = ["#1b1b1b", "#c2185b", "#1f5fa8", "#d9541e"]
for j in range(4):
    gj = gcv[gcv.PC == j + 1]; axs[1].plot(gj.log2alpha, gj.gcv / gj.gcv.min(), color=cols[j], lw=0.8, label=f"PC{j+1}")
axs[1].set_xlabel(r"$\log_2\alpha$"); axs[1].set_ylabel("GCV / min"); axs[1].set_title("(b) GCV"); axs[1].set_ylim(0.98, 1.3); axs[1].legend(frameon=False, fontsize=5)
for k, (blk, lab) in enumerate([("u", "zero scores"), ("fd", "zero coefficients"), ("nfd", "zero genes")]):
    a = axs[2 + k]
    for j in range(4):
        d = cvd[(cvd.block == blk) & (cvd.PC == j + 1)]
        a.plot(d.degree, d.cv / d.cv.min(), color=cols[j], lw=0.8)
        sel = {"u": tun.sel_u, "fd": tun.sel_fd, "nfd": tun.sel_nfd}[blk][j]
        dd = d[d.degree == sel]; a.plot(dd.degree, dd.cv / d.cv.min(), "o", ms=2.5, color=cols[j])
    a.set_xlabel(lab); a.set_title(f"({'cde'[k]}) CV, {blk}"); a.set_ylim(0.995, {"u": 1.02, "fd": 1.6, "nfd": 1.15}[blk])
    a.set_ylabel("CV / min")
save(fig, "fig_brca_tuning_curves")

# --- Appendix figure A2: stability
fig, axs = plt.subplots(1, 2, figsize=(6.5, 2.4), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.3))
for j in range(4): axs[0].plot(x, zfreq_t[:, j], color=cols[j], lw=0.9, label=f"PC{j+1}")
for r in runs(zeroF[:, 3]): axs[0].axvspan(x[r[0]], x[r[-1]], color=ZCOL, lw=0, zorder=0)
axs[0].set_xlabel("chr7 position (Mb, hg19)"); axs[0].set_ylabel("share of refits with ψ(t) = 0"); axs[0].set_ylim(-0.02, 1)
axs[0].set_title("(a) Where ψ(t) is exactly zero across 100 refits"); axs[0].legend(frameon=False, fontsize=5.5, ncol=4)
showg = zfreq_g.max(1).sort_values(ascending=False); showg = showg[showg >= 0.2].index.tolist()
zz = zfreq_g.loc[showg].T.values
im = axs[1].imshow(zz, aspect="auto", cmap="Greys", vmin=0, vmax=1)
for jj in range(4):
    for ii, g in enumerate(showg):
        if V[genes.index(g), jj] == 0: axs[1].add_patch(mpl.patches.Rectangle((ii - 0.5, jj - 0.5), 1, 1, fill=False, edgecolor=FOC, lw=0.8))
axs[1].set_yticks(range(4)); axs[1].set_yticklabels(PCS); axs[1].set_xticks(range(len(showg))); axs[1].set_xticklabels(showg, rotation=90, fontsize=5, style="italic")
axs[1].set_title("(b) Share of refits with zero gene loading")
cb = fig.colorbar(im, ax=axs[1], fraction=0.03, pad=0.02); cb.ax.tick_params(labelsize=5)
save(fig, "fig_brca_stability")

# ================================================================ results files
assoc.to_csv("results/brca_score_associations.csv", index=False); km.to_csv("results/brca_kmeans_ari_nmi.csv", index=False)
hg.to_csv("results/brca_gene_group_hypergeometric.csv", index=False); zreg.to_csv("results/brca_zero_regions.csv", index=False)
sens.to_csv("results/brca_sensitivity.csv", index=False); zfreq_g.to_csv("results/brca_subsample_gene_zero_freq.csv")
subT.to_csv("results/brca_subsample_tuning.csv", index=False); ct6.to_csv("results/brca_kmeans6_crosstab.csv")
pd.DataFrame({"gene": genes, "group": grpS, **{c: V[:, j] for j, c in enumerate(PCS)}}).to_csv("results/brca_gene_loadings.csv", index=False)
pd.DataFrame({"pos": fdf.pos.values, **{c: F[:, j] for j, c in enumerate(PCS)}}).to_csv("results/brca_functional_loadings_fine.csv", index=False)
pd.DataFrame({"sample": B.index, "group": grp, **{c: S[:, j] for j, c in enumerate(PCS)}}).to_csv("results/brca_scores.csv", index=False)
key = dict(N=len(B), n_tumour=int(tum.sum()), n_normal=int((~tum).sum()), P=len(pos), W=len(genes), K=K, omega=omega,
           ss_x=float(tun.ss_x[0]), ss_y=float(tun.ss_y[0]),
           group_counts=pd.Series(grp).value_counts().to_dict(), n_purity=int(okp.sum()),
           scree_methylation=vex[:6].round(4).tolist(), scree_hybrid=veh[:6].round(4).tolist(),
           tuning=tun[["alpha", "sel_u", "sel_fd", "sel_nfd", "n_zero_scores", "n_zero_coefs", "n_zero_probes", "n_zero_genes", "fd_norm", "nfd_norm"]].to_dict("list"),
           log2alpha=np.log2(tun.alpha).round(0).tolist(), fd_share=fd_share.round(3).tolist(),
           tuning_min_rule=tun_min[["sel_u", "sel_fd", "sel_nfd", "n_zero_probes", "n_zero_genes"]].to_dict("list"),
           time_main_s=float(tun.time_s[0]),
           assoc=assoc.drop(columns=[c for c in assoc.columns if c.startswith("mean_")]).to_dict("list"),
           zero_genes=zero_genes, zero_regions=zreg.to_dict("list"), stable50_regions=stab50_txt,
           subsample_B=NB, subsample_median_hybrid_cos=np.median(cosH, 0).round(4).tolist(),
           subsample_q05_hybrid_cos=np.percentile(cosH, 5, axis=0).round(4).tolist(),
           subsample_median_fd_cos=np.median(cosF, 0).round(4).tolist(), subsample_median_nfd_cos=np.median(cosV, 0).round(4).tolist(),
           subsample_share_with_fd_zero=subT.groupby("comp_main").n_zero_probes.apply(lambda s: float((s > 0).mean())).tolist(),
           subsample_median_zero_cpg=subT.groupby("comp_main").n_zero_probes.median().tolist(),
           subsample_median_zero_genes=subT.groupby("comp_main").n_zero_genes.median().tolist(),
           kmeans=km.to_dict("list"))
json.dump(key, open("results/brca_key_numbers.json", "w"), indent=1, default=float)
print(json.dumps({k: key[k] for k in ["tuning", "assoc", "zero_genes", "zero_regions", "stable50_regions", "subsample_median_hybrid_cos"]}, default=float)[:3000])
