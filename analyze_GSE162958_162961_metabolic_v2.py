import os
import re
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt

MIRNA_FILE = "GSE162958_miRNA_ALL_norm_counts.txt.gz"
RNA_FILE   = "GSE162961_genecounts_renamed_normalized.txt.gz"

OUTDIR = "results_GSE162958_162961_metabolic_v2"
os.makedirs(OUTDIR, exist_ok=True)

# ============================================================
# PATHWAY DEFINITIONS
# ============================================================

GENESETS = {
    "GLYCOLYSIS": [
        "Hk1","Hk2","Gpi1","Pfkl","Pfkm","Pfkp","Aldoa","Aldob","Aldoc",
        "Tpi1","Gapdh","Pgk1","Pgam1","Eno1","Eno2","Pkm","Ldha","Ldhb"
    ],
    "GLUCOSE_TRANSPORT": [
        "Slc2a1","Slc2a3","Slc2a4","Slc2a6","Slc2a8","Slc2a9",
        "Slc2a10","Slc2a12"
    ],
    "AKT_MTOR": [
        "Akt1","Akt2","Akt3","Mtor","Raptor","Rictor","Tsc1","Tsc2",
        "Rheb","Rps6kb1","Rps6kb2","Eif4ebp1","Pik3ca","Pik3cb",
        "Pik3cd","Pik3r1","Pten"
    ],
    "MYC": [
        "Myc","Max","Mxd1","Mxd3","Mxd4","Mxi1","Ncl","Odc1","Cad",
        "Npm1","Eif4e","Eif2s1","Rplp0","Rps3"
    ],
    "CELL_CYCLE": [
        "Mki67","Pcna","Ccna2","Ccnb1","Ccnb2","Ccnd1","Ccnd2","Ccne1",
        "Cdk1","Cdk2","Cdk4","Cdk6","E2f1","E2f2","E2f3","Mcm2","Mcm3",
        "Mcm4","Mcm5","Mcm6","Mcm7","Top2a","Aurkb","Plk1"
    ],
    "PROLIFERATION": [
        "Mki67","Pcna","Myc","Ccnd1","Ccnd2","Cdk4","Cdk6","E2f1",
        "Mcm2","Mcm5","Top2a","Foxm1"
    ],
    "HEMATOPOIETIC_PROGENITOR": [
        "Kit","Flt3","Cd34","Ly6a","Runx1","Gata2","Myb","Spi1","Cebpa",
        "Cebpb","Klf1","Tal1","Lmo2","Meis1","Hoxa9"
    ],
    "MACROPHAGE_ACTIVATION": [
        "Spi1","Csf1r","Adgre1","Cd68","Lyz2","Itgam","Mertk","C1qa",
        "C1qb","C1qc","Aif1"
    ],
    "LIPID_METABOLISM": [
        "Srebf1","Srebf2","Fasn","Acaca","Acacb","Scd1","Scd2","Hmgcr",
        "Hmgcs1","Ldlr","Abca1","Abcg1","Lpl","Cd36","Pparg","Ppara",
        "Cpt1a","Cpt2"
    ],
    "OXIDATIVE_STRESS": [
        "Nfe2l2","Keap1","Hmox1","Nqo1","Sod1","Sod2","Cat","Gpx1",
        "Gpx4","Gclc","Gclm","Txn","Txnrd1","Prdx1","Prdx2","Prdx3",
        "Nox1","Nox2","Nox4"
    ],
    "INFLAMMATORY_COMPARATOR": [
        "Il1a","Il1b","Il6","Tnf","Nlrp3","Casp1","Casp11","Gsdmd",
        "Nfkb1","Nfkb2","Rela","Relb","Nfkbia","Tnfaip3",
        "Ccl2","Ccl3","Ccl4","Ccl5","Cxcl1","Cxcl2","Cxcl9","Cxcl10",
        "Ifit1","Ifit2","Ifit3","Isg15","Stat1","Oas1a","Oas2","Oas3"
    ],
}

# miR-486 family: mouse miRBase naming can vary by arm/isomiR
MIR486_PATTERNS = [
    r"mmu-miR-486",
    r"mmu-mir-486"
]

# A focused, literature-grounded set of commonly discussed miR-486 targets/pathways.
# This is used only as an exploratory target-response module, not as proof of direct targeting.
MIR486_TARGET_CANDIDATES = [
    "Pten","Foxo1","Pik3r1","Tob1","Cdkn1a","Olfm4","Sirt1","Smad2",
    "Smad4","Bcl2l11","Arhgap5"
]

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

def welch_log2(mat, cols_a, cols_b, pseudocount=1.0):
    logm = np.log2(mat + pseudocount)
    rows = []
    for feat in mat.index:
        a = logm.loc[feat, cols_a].astype(float).values
        b = logm.loc[feat, cols_b].astype(float).values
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
        print("mygene not installed; continuing without symbols.")
        return {}
    clean = sorted(set(str(x).split(".")[0] for x in ids))
    mg = mygene.MyGeneInfo()
    out = {}
    for start in range(0, len(clean), 1000):
        batch = clean[start:start+1000]
        try:
            res = mg.querymany(
                batch,
                scopes="ensembl.gene",
                fields="symbol",
                species="mouse",
                as_dataframe=False,
                verbose=False
            )
        except Exception as e:
            print("MyGene query failed:", e)
            break
        for r in res:
            q = r.get("query")
            sym = r.get("symbol")
            if q and sym:
                out[str(q)] = str(sym)
    return out

# ============================================================
# 1. LOAD DATA
# ============================================================

print("\n[1/9] Loading processed matrices...")

mir = pd.read_csv(MIRNA_FILE, compression="gzip", index_col=0)
rna = pd.read_csv(RNA_FILE, compression="gzip", index_col=0)

HG_EXO = [c for c in mir.columns if c.startswith("HG_exo_")]
LG_EXO = [c for c in mir.columns if c.startswith("LG_exo_")]

HG_REC = [c for c in rna.columns if c.startswith("BMDM_stim_HGexo_")]
LG_REC = [c for c in rna.columns if c.startswith("BMDM_stim_LGexo_")]
UNSTIM = [c for c in rna.columns if c.startswith("Unstim_")]

print("HG EV miRNA n =", len(HG_EXO))
print("LG EV miRNA n =", len(LG_EXO))
print("HG-EV recipient n =", len(HG_REC))
print("LG-EV recipient n =", len(LG_REC))
print("Unstim recipient n =", len(UNSTIM))

# ============================================================
# 2. miR-486 + EV miRNA ANALYSIS
# ============================================================

print("\n[2/9] EV miRNA analysis with explicit miR-486 reconstruction...")

mir_sub = mir[HG_EXO + LG_EXO].copy()
keep = (mir_sub > 1).sum(axis=1) >= 2
mir_de = welch_log2(mir_sub.loc[keep], HG_EXO, LG_EXO, pseudocount=1.0)
mir_de = mir_de.rename(columns={"feature":"miRNA"})

def is_mir486(x):
    s = str(x)
    return any(re.search(p, s, flags=re.I) for p in MIR486_PATTERNS)

mir_de["is_miR486"] = mir_de["miRNA"].apply(is_mir486)
mir486 = mir_de[mir_de["is_miR486"]].copy()

mir_de.to_csv(os.path.join(OUTDIR, "HG_vs_LG_EV_miRNA_full.tsv"), sep="\t", index=False)
mir486.to_csv(os.path.join(OUTDIR, "miR486_EV_results.tsv"), sep="\t", index=False)

print("\nmiR-486 rows:")
print(mir486.to_string(index=False) if len(mir486) else "No miR-486 row found.")

# ============================================================
# 3. RECIPIENT RNA + GENE MAPPING
# ============================================================

print("\n[3/9] Recipient macrophage response...")

rna_sub = rna[HG_REC + LG_REC].copy()
keep = (rna_sub > 1).sum(axis=1) >= 2
rna_de = welch_log2(rna_sub.loc[keep], HG_REC, LG_REC, pseudocount=1.0)
rna_de = rna_de.rename(columns={"feature":"EnsemblID"})

mapping = map_mouse_ensembl(rna_de["EnsemblID"].tolist())
rna_de["EnsemblID_clean"] = rna_de["EnsemblID"].astype(str).str.split(".").str[0]
rna_de["gene_symbol"] = rna_de["EnsemblID_clean"].map(mapping)

rna_de.to_csv(os.path.join(OUTDIR, "HG_EV_vs_LG_EV_recipient_RNA_v2.tsv"), sep="\t", index=False)

# ============================================================
# 4. PATHWAY SCORES
# ============================================================

print("\n[4/9] Metabolic/proliferative pathway scores...")

expr = rna_sub.copy()
expr["EnsemblID_clean"] = [str(x).split(".")[0] for x in expr.index]
expr["gene_symbol"] = expr["EnsemblID_clean"].map(mapping)
gene_expr = expr.dropna(subset=["gene_symbol"]).groupby("gene_symbol")[HG_REC + LG_REC].mean()

logg = np.log2(gene_expr + 1)
z = logg.sub(logg.mean(axis=1), axis=0)
z = z.div(logg.std(axis=1).replace(0, np.nan), axis=0)

score_rows = []
for sample in HG_REC + LG_REC:
    row = {"sample":sample, "group":"HG_EV" if sample in HG_REC else "LG_EV"}
    for name, genes in GENESETS.items():
        av = [g for g in genes if g in z.index]
        row[name] = z.loc[av, sample].mean() if av else np.nan
        row[name+"_nGenes"] = len(av)
    score_rows.append(row)

scores = pd.DataFrame(score_rows)
scores.to_csv(os.path.join(OUTDIR, "metabolic_pathway_scores_by_sample.tsv"), sep="\t", index=False)

tests = []
for name in GENESETS:
    a = scores.loc[scores["group"]=="HG_EV", name].dropna().values
    b = scores.loc[scores["group"]=="LG_EV", name].dropna().values
    if len(a) < 3 or len(b) < 3:
        continue
    t,p = stats.ttest_ind(a,b,equal_var=False)
    tests.append([name, int(scores[name+"_nGenes"].max()), np.mean(a)-np.mean(b), t, p])

pathway = pd.DataFrame(tests, columns=[
    "gene_set","genes_available","score_change_HG_EV_vs_LG_EV","t_stat","pvalue"
])
if len(pathway):
    pathway["FDR"] = bh(pathway["pvalue"].values)
pathway = pathway.sort_values(["FDR","pvalue"])
pathway.to_csv(os.path.join(OUTDIR, "metabolic_pathway_tests.tsv"), sep="\t", index=False)

print("\nPathway results:")
print(pathway.to_string(index=False))

# ============================================================
# 5. miR-486 TARGET MODULE
# ============================================================

print("\n[5/9] miR-486 candidate target response...")

target_res = rna_de[rna_de["gene_symbol"].isin(MIR486_TARGET_CANDIDATES)].copy()
target_res["candidate_module"] = "miR486_candidate_targets"
target_res = target_res.sort_values(["FDR","pvalue"])
target_res.to_csv(os.path.join(OUTDIR, "miR486_candidate_target_response.tsv"), sep="\t", index=False)

# Directional module score
av_targets = [g for g in MIR486_TARGET_CANDIDATES if g in z.index]
if av_targets:
    target_score = z.loc[av_targets].mean(axis=0)
    a = target_score[HG_REC].values
    b = target_score[LG_REC].values
    t,p = stats.ttest_ind(a,b,equal_var=False)
    mir486_target_summary = pd.DataFrame([{
        "genes_available":len(av_targets),
        "genes":",".join(av_targets),
        "score_change_HG_EV_vs_LG_EV":float(np.mean(a)-np.mean(b)),
        "t_stat":float(t),
        "pvalue":float(p)
    }])
else:
    mir486_target_summary = pd.DataFrame([{
        "genes_available":0,"genes":"","score_change_HG_EV_vs_LG_EV":np.nan,
        "t_stat":np.nan,"pvalue":np.nan
    }])

mir486_target_summary.to_csv(
    os.path.join(OUTDIR, "miR486_candidate_target_module_test.tsv"),
    sep="\t", index=False
)

# ============================================================
# 6. NOMINAL SIGNALS IN METABOLIC/PROLIFERATIVE GENES
# ============================================================

print("\n[6/9] Focused gene-level results...")

all_focus = sorted(set(g for genes in GENESETS.values() for g in genes) | set(MIR486_TARGET_CANDIDATES))
focus = rna_de[rna_de["gene_symbol"].isin(all_focus)].copy()

def gene_sets_for(g):
    sets = [k for k,v in GENESETS.items() if g in v]
    if g in MIR486_TARGET_CANDIDATES:
        sets.append("miR486_candidate_targets")
    return ";".join(sets)

focus["gene_sets"] = focus["gene_symbol"].apply(gene_sets_for)
focus = focus.sort_values(["FDR","pvalue"])
focus.to_csv(os.path.join(OUTDIR, "focused_metabolic_proliferative_genes.tsv"), sep="\t", index=False)

# ============================================================
# 7. HG-EV vs UNSTIM / LG-EV vs UNSTIM
# ============================================================

print("\n[7/9] Contextualizing EV effects against unstimulated macrophages...")

pc_rows = []
if len(UNSTIM) >= 3:
    pc_mat = rna[HG_REC + LG_REC + UNSTIM].copy()
    keep = (pc_mat > 1).sum(axis=1) >= 2
    pc_mat = pc_mat.loc[keep]
    for label, A in [("HG_EV_vs_Unstim",HG_REC),("LG_EV_vs_Unstim",LG_REC)]:
        tmp = welch_log2(pc_mat, A, UNSTIM, pseudocount=1.0)
        tmp = tmp.rename(columns={"feature":"EnsemblID"})
        tmp["EnsemblID_clean"] = tmp["EnsemblID"].astype(str).str.split(".").str[0]
        tmp["gene_symbol"] = tmp["EnsemblID_clean"].map(mapping)

        # pathway score on this contrast, using same z-based strategy
        pc_rows.append({
            "contrast":label,
            "genes_tested":len(tmp),
            "FDR05":int((tmp["FDR"]<0.05).sum()),
            "nominal_p_lt_0_05":int((tmp["pvalue"]<0.05).sum())
        })
        tmp.to_csv(os.path.join(OUTDIR, f"{label}_v2.tsv"), sep="\t", index=False)

pd.DataFrame(pc_rows).to_csv(
    os.path.join(OUTDIR, "context_vs_unstimulated_summary.tsv"), sep="\t", index=False
)

# ============================================================
# 8. FIGURES
# ============================================================

print("\n[8/9] Figures...")

# Pathway bar plot
if len(pathway):
    d = pathway.copy().sort_values("score_change_HG_EV_vs_LG_EV")
    plt.figure(figsize=(9,6))
    plt.barh(d["gene_set"], d["score_change_HG_EV_vs_LG_EV"])
    plt.axvline(0, linewidth=1)
    plt.xlabel("Pathway score change (HG-EV vs LG-EV)")
    plt.title("Recipient macrophage pathway response to high-glucose EVs")
    plt.tight_layout()
    plt.savefig(os.path.join(OUTDIR, "metabolic_pathway_changes.png"), dpi=220)
    plt.close()

# miR-486 plot
if len(mir486):
    plt.figure(figsize=(7,4))
    names = mir486["miRNA"].astype(str).tolist()
    vals = mir486["log2FC"].values
    plt.bar(np.arange(len(vals)), vals)
    plt.axhline(0, linewidth=1)
    plt.xticks(np.arange(len(vals)), names, rotation=45, ha="right")
    plt.ylabel("log2FC HG-EV vs LG-EV")
    plt.title("miR-486 family in high-glucose macrophage EVs")
    plt.tight_layout()
    plt.savefig(os.path.join(OUTDIR, "miR486_EV_changes.png"), dpi=220)
    plt.close()

# ============================================================
# 9. EXCEL SUMMARY
# ============================================================

print("\n[9/9] Excel summary...")

summary = pd.DataFrame([
    ["HG_EV_miRNA_samples",len(HG_EXO)],
    ["LG_EV_miRNA_samples",len(LG_EXO)],
    ["miR486_rows_found",len(mir486)],
    ["HG_EV_recipient_samples",len(HG_REC)],
    ["LG_EV_recipient_samples",len(LG_REC)],
    ["recipient_genes_tested",len(rna_de)],
    ["recipient_genes_FDR05",int((rna_de["FDR"]<0.05).sum())],
], columns=["metric","value"])

try:
    with pd.ExcelWriter(os.path.join(OUTDIR, "metabolic_second_pass_summary.xlsx"), engine="openpyxl") as writer:
        summary.to_excel(writer, sheet_name="Summary", index=False)
        pathway.to_excel(writer, sheet_name="Pathway_tests", index=False)
        mir486.to_excel(writer, sheet_name="miR486", index=False)
        mir486_target_summary.to_excel(writer, sheet_name="miR486_target_module", index=False)
        target_res.to_excel(writer, sheet_name="miR486_targets", index=False)
        focus.head(500).to_excel(writer, sheet_name="Focused_genes", index=False)
        mir_de.head(500).to_excel(writer, sheet_name="Top_EV_miRNAs", index=False)
except Exception as e:
    print("Excel export failed:", e)

print("\n====================================================")
print("METABOLIC/PROLIFERATIVE SECOND PASS COMPLETE")
print("====================================================")
print("Results folder:", os.path.abspath(OUTDIR))
print("Key outputs:")
print("  metabolic_second_pass_summary.xlsx")
print("  miR486_EV_results.tsv")
print("  metabolic_pathway_tests.tsv")
print("  miR486_candidate_target_module_test.tsv")
print("  miR486_candidate_target_response.tsv")
print("  focused_metabolic_proliferative_genes.tsv")
print("  metabolic_pathway_changes.png")
print("  miR486_EV_changes.png")
print("\nZip results_GSE162958_162961_metabolic_v2 and upload it here.")
