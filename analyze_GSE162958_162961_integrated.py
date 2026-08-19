import os
import re
import gzip
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt

MIRNA_FILE = "GSE162958_miRNA_ALL_norm_counts.txt.gz"
RNA_FILE   = "GSE162961_genecounts_renamed_normalized.txt.gz"

OUTDIR = "results_GSE162958_162961_integrated"
os.makedirs(OUTDIR, exist_ok=True)

GENESETS = {
    "TIER_A_CORE": ["Casp4","Ifit2","Il1a","Il1b","Nfkbia","Nlrp3","Oas1a","Relb","Tnfaip3"],
    "TIER_B_10K": ["Ccl3","Ccl5","Cxcl1","Cxcl2","Cxcl8","Ifit3","Igfbp3","Isg15","Mmp9","Tnf"],
    "TIER_B_SEC": ["Cdkn1a","Nfkb1","Oas2","Oas3","Stat1"],
    "CYTOKINE_CHEMOKINE": [
        "Il1a","Il1b","Il6","Il10","Il18","Tnf","Ifnb1","Tgfb1",
        "Ccl2","Ccl3","Ccl4","Ccl5","Cxcl1","Cxcl2","Cxcl3","Cxcl9","Cxcl10"
    ],
    "INFLAMMASOME": ["Nlrp3","Pycard","Casp1","Casp4","Casp11","Gsdmd","Aim2","Nlrc4","Il1b","Il18"],
    "INTERFERON": ["Ifnb1","Stat1","Stat2","Irf3","Irf7","Isg15","Ifit1","Ifit2","Ifit3","Mx1","Mx2","Oas1a","Oas2","Oas3"],
    "NFKB": ["Nfkb1","Nfkb2","Rela","Relb","Nfkbia","Nfkbie","Tnfaip3","Traf1","Traf2","Traf6","Icam1","Tnf","Il1b"],
    "SASP": ["Il1a","Il1b","Il6","Ccl2","Ccl5","Cxcl1","Cxcl2","Cxcl3","Mmp3","Mmp9","Mmp10","Serpine1","Igfbp3","Igfbp4","Igfbp7"],
    "SENESCENCE": ["Cdkn1a","Cdkn2a","Trp53","Rb1","Serpine1","Glb1","Gdf15","Igfbp7"],
    "OXIDATIVE_STRESS": ["Nfe2l2","Keap1","Hmox1","Nqo1","Sod1","Sod2","Cat","Gpx1","Gpx4","Gclc","Gclm","Txn","Txnrd1","Prdx1","Prdx2","Prdx3","Nox1","Nox4"],
}

def bh(pvalues):
    p = np.asarray(pvalues, dtype=float)
    p = np.where(np.isfinite(p), p, 1.0)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.minimum(q, 1.0)
    out = np.empty(n)
    out[order] = q
    return out

def welch_rows(mat, cols_a, cols_b, pseudocount=1.0):
    rows = []
    logm = np.log2(mat + pseudocount)
    for feat in mat.index:
        a = logm.loc[feat, cols_a].values.astype(float)
        b = logm.loc[feat, cols_b].values.astype(float)
        lfc = np.mean(a) - np.mean(b)
        t, p = stats.ttest_ind(a, b, equal_var=False, nan_policy="omit")
        rows.append([feat, lfc, p, np.mean(a), np.mean(b)])
    out = pd.DataFrame(rows, columns=["feature","log2FC","pvalue","mean_A_log2","mean_B_log2"])
    out["FDR"] = bh(out["pvalue"].values)
    return out.sort_values(["FDR","pvalue"])

def map_mouse_ensembl(ids):
    try:
        import mygene
    except Exception:
        print("mygene not installed; continuing without gene symbols.")
        return {}
    clean = sorted(set(str(x).split(".")[0] for x in ids))
    mg = mygene.MyGeneInfo()
    out = {}
    for start in range(0, len(clean), 1000):
        batch = clean[start:start+1000]
        try:
            res = mg.querymany(batch, scopes="ensembl.gene", fields="symbol", species="mouse",
                               as_dataframe=False, verbose=False)
        except Exception as e:
            print("MyGene query failed:", e)
            break
        for r in res:
            if r.get("query") and r.get("symbol"):
                out[str(r["query"])] = str(r["symbol"])
    return out

print("\n[1/8] Reading processed miRNA and recipient-RNA matrices...")

mir = pd.read_csv(MIRNA_FILE, compression="gzip", index_col=0)
rna = pd.read_csv(RNA_FILE, compression="gzip", index_col=0)

print("miRNAs:", mir.shape[0], "samples:", mir.shape[1])
print("recipient genes:", rna.shape[0], "samples:", rna.shape[1])

HG_EXO = [c for c in mir.columns if c.startswith("HG_exo_")]
LG_EXO = [c for c in mir.columns if c.startswith("LG_exo_")]

HG_REC = [c for c in rna.columns if c.startswith("BMDM_stim_HGexo_")]
LG_REC = [c for c in rna.columns if c.startswith("BMDM_stim_LGexo_")]
UNSTIM = [c for c in rna.columns if c.startswith("Unstim_")]

print("\nEV miRNA samples:", len(HG_EXO), "HG vs", len(LG_EXO), "LG")
print("Recipient RNA samples:", len(HG_REC), "HG-EV vs", len(LG_REC), "LG-EV")
print("Unstimulated controls:", len(UNSTIM))

if len(HG_EXO) != 4 or len(LG_EXO) != 4:
    raise RuntimeError("Expected 4 HG-exo and 4 LG-exo miRNA samples.")
if len(HG_REC) != 4 or len(LG_REC) != 4:
    raise RuntimeError("Expected 4 HG-EV and 4 LG-EV recipient RNA samples.")

print("\n[2/8] EV miRNA differential analysis...")

# Keep miRNAs with non-trivial normalized abundance in at least 2/8 exosome samples
mir_sub = mir[HG_EXO + LG_EXO].copy()
keep_mir = (mir_sub > 1).sum(axis=1) >= 2
mir_f = mir_sub.loc[keep_mir]

mir_de = welch_rows(mir_f, HG_EXO, LG_EXO, pseudocount=1.0)
mir_de = mir_de.rename(columns={"feature":"miRNA"})
mir_de.to_csv(os.path.join(OUTDIR, "HG_vs_LG_EV_miRNA.tsv"), sep="\t", index=False)

print("miRNAs tested:", len(mir_de))
print("miRNAs FDR<0.05:", int((mir_de["FDR"] < 0.05).sum()))

print("\n[3/8] Recipient macrophage RNA differential analysis...")

rna_sub = rna[HG_REC + LG_REC].copy()
keep_rna = (rna_sub > 1).sum(axis=1) >= 2
rna_f = rna_sub.loc[keep_rna]

rna_de = welch_rows(rna_f, HG_REC, LG_REC, pseudocount=1.0)
rna_de = rna_de.rename(columns={"feature":"EnsemblID"})

mapping = map_mouse_ensembl(rna_de["EnsemblID"].tolist())
rna_de["EnsemblID_clean"] = rna_de["EnsemblID"].astype(str).str.split(".").str[0]
rna_de["gene_symbol"] = rna_de["EnsemblID_clean"].map(mapping)

rna_de.to_csv(os.path.join(OUTDIR, "HG_EV_vs_LG_EV_recipient_RNA.tsv"), sep="\t", index=False)

print("recipient genes tested:", len(rna_de))
print("recipient genes FDR<0.05:", int((rna_de["FDR"] < 0.05).sum()))

print("\n[4/8] Recipient pathway/signature analysis...")

# Collapse normalized recipient expression to gene symbols
expr = rna_sub.copy()
expr["EnsemblID_clean"] = [str(x).split(".")[0] for x in expr.index]
expr["gene_symbol"] = expr["EnsemblID_clean"].map(mapping)
gene_expr = expr.dropna(subset=["gene_symbol"]).groupby("gene_symbol")[HG_REC+LG_REC].mean()

z = np.log2(gene_expr + 1.0)
z = z.sub(z.mean(axis=1), axis=0)
z = z.div(z.std(axis=1).replace(0, np.nan), axis=0)

score_rows = []
for sample in HG_REC + LG_REC:
    row = {"sample":sample, "group":"HG_EV" if sample in HG_REC else "LG_EV"}
    for name, genes in GENESETS.items():
        av = [g for g in genes if g in z.index]
        row[name] = z.loc[av, sample].mean() if av else np.nan
        row[name+"_nGenes"] = len(av)
    score_rows.append(row)

scores = pd.DataFrame(score_rows)
scores.to_csv(os.path.join(OUTDIR, "recipient_pathway_scores.tsv"), sep="\t", index=False)

tests = []
for name in GENESETS:
    a = scores.loc[scores["group"]=="HG_EV", name].dropna().values
    b = scores.loc[scores["group"]=="LG_EV", name].dropna().values
    if len(a) < 3 or len(b) < 3:
        continue
    t,p = stats.ttest_ind(a,b,equal_var=False)
    tests.append([name, int(scores[name+"_nGenes"].max()), np.mean(a)-np.mean(b), t, p])

pathway = pd.DataFrame(tests, columns=["gene_set","genes_available","score_change_HG_EV_vs_LG_EV","t_stat","pvalue"])
if len(pathway):
    pathway["FDR"] = bh(pathway["pvalue"].values)
pathway.to_csv(os.path.join(OUTDIR, "recipient_pathway_tests.tsv"), sep="\t", index=False)

print("\nRecipient pathway results:")
print(pathway.sort_values("pvalue").to_string(index=False))

print("\n[5/8] Focused inflammatory genes...")

targets = sorted(set(g for genes in GENESETS.values() for g in genes))
focus = rna_de[rna_de["gene_symbol"].isin(targets)].copy()
focus["gene_sets"] = focus["gene_symbol"].apply(
    lambda g: ";".join(k for k,v in GENESETS.items() if g in v)
)
focus = focus.sort_values(["FDR","pvalue"])
focus.to_csv(os.path.join(OUTDIR, "focused_recipient_inflammatory_genes.tsv"), sep="\t", index=False)

print("\n[6/8] Positive-control: HG-EV vs unstimulated and LG-EV vs unstimulated...")

pc_rows = []
if len(UNSTIM) >= 3:
    rna_pc = rna[HG_REC + LG_REC + UNSTIM].copy()
    keep = (rna_pc > 1).sum(axis=1) >= 2
    rna_pc = rna_pc.loc[keep]

    for label, A in [("HG_EV_vs_Unstim",HG_REC),("LG_EV_vs_Unstim",LG_REC)]:
        tmp = welch_rows(rna_pc, A, UNSTIM, pseudocount=1.0)
        tmp = tmp.rename(columns={"feature":"EnsemblID"})
        tmp["EnsemblID_clean"] = tmp["EnsemblID"].astype(str).str.split(".").str[0]
        tmp["gene_symbol"] = tmp["EnsemblID_clean"].map(mapping)
        tmp.to_csv(os.path.join(OUTDIR, f"{label}.tsv"), sep="\t", index=False)
        pc_rows.append([label, len(tmp), int((tmp["FDR"]<0.05).sum())])

pd.DataFrame(pc_rows, columns=["contrast","genes_tested","FDR05"]).to_csv(
    os.path.join(OUTDIR, "recipient_positive_control_summary.tsv"), sep="\t", index=False
)

print("\n[7/8] Figures...")

# Volcano recipient
v = rna_de.copy()
v["minus_log10_FDR"] = -np.log10(v["FDR"].clip(lower=1e-300))
plt.figure(figsize=(8,6))
plt.scatter(v["log2FC"], v["minus_log10_FDR"], s=10, alpha=0.4)
plt.axhline(-np.log10(0.05), linewidth=1)
plt.axvline(1, linewidth=1)
plt.axvline(-1, linewidth=1)
plt.xlabel("log2FC recipient RNA (HG-EV vs LG-EV)")
plt.ylabel("-log10 FDR")
plt.title("Recipient macrophage response to high-glucose EVs")
plt.tight_layout()
plt.savefig(os.path.join(OUTDIR, "recipient_volcano.png"), dpi=220)
plt.close()

# miRNA volcano
m = mir_de.copy()
m["minus_log10_FDR"] = -np.log10(m["FDR"].clip(lower=1e-300))
plt.figure(figsize=(8,6))
plt.scatter(m["log2FC"], m["minus_log10_FDR"], s=12, alpha=0.5)
plt.axhline(-np.log10(0.05), linewidth=1)
plt.axvline(1, linewidth=1)
plt.axvline(-1, linewidth=1)
plt.xlabel("log2FC EV miRNA (HG vs LG)")
plt.ylabel("-log10 FDR")
plt.title("High glucose remodels macrophage EV miRNA cargo")
plt.tight_layout()
plt.savefig(os.path.join(OUTDIR, "EV_miRNA_volcano.png"), dpi=220)
plt.close()

print("\n[8/8] Excel summary...")

summary = pd.DataFrame([
    ["HG_EV_miRNA_samples", len(HG_EXO)],
    ["LG_EV_miRNA_samples", len(LG_EXO)],
    ["miRNAs_tested", len(mir_de)],
    ["miRNAs_FDR05", int((mir_de["FDR"]<0.05).sum())],
    ["HG_EV_recipient_samples", len(HG_REC)],
    ["LG_EV_recipient_samples", len(LG_REC)],
    ["recipient_genes_tested", len(rna_de)],
    ["recipient_genes_FDR05", int((rna_de["FDR"]<0.05).sum())],
], columns=["metric","value"])

try:
    with pd.ExcelWriter(os.path.join(OUTDIR, "HG_EV_integrated_summary.xlsx"), engine="openpyxl") as writer:
        summary.to_excel(writer, sheet_name="Summary", index=False)
        pathway.to_excel(writer, sheet_name="Pathway_tests", index=False)
        focus.head(500).to_excel(writer, sheet_name="Inflammatory_genes", index=False)
        mir_de.head(500).to_excel(writer, sheet_name="Top_EV_miRNAs", index=False)
        rna_de.head(1000).to_excel(writer, sheet_name="Top_recipient_genes", index=False)
except Exception as e:
    print("Excel export failed:", e)

print("\n====================================================")
print("HIGH-GLUCOSE EV INTEGRATED ANALYSIS COMPLETE")
print("====================================================")
print("Results folder:", os.path.abspath(OUTDIR))
print("Key outputs:")
print("  HG_EV_integrated_summary.xlsx")
print("  HG_vs_LG_EV_miRNA.tsv")
print("  HG_EV_vs_LG_EV_recipient_RNA.tsv")
print("  recipient_pathway_tests.tsv")
print("  focused_recipient_inflammatory_genes.tsv")
print("  recipient_positive_control_summary.tsv")
print("  EV_miRNA_volcano.png")
print("  recipient_volcano.png")
print("\nZip results_GSE162958_162961_integrated and upload it here.")
