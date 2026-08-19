import os, glob, re
import numpy as np
import pandas as pd

BASE = r"C:\IGOR\Papers\Exosomes"
OUT = os.path.join(BASE, "Cross_Dataset_Functional_Modules")
os.makedirs(OUT, exist_ok=True)

MODULE_MAP = {
    "cytokine":"CYTOKINE_CHEMOKINE",
    "cytokine_chemokine":"CYTOKINE_CHEMOKINE",
    "inflammasome":"INFLAMMASOME",
    "interferon":"INTERFERON",
    "nfkb":"NFKB",
    "nf-kb":"NFKB",
    "sasp":"SASP",
    "senescence":"SENESCENCE",
    "oxidative_stress":"OXIDATIVE_STRESS",
    "oxidative stress":"OXIDATIVE_STRESS",
    "tier_a_core":"PRIOR_EV_CORE",
    "prior_ev_core":"PRIOR_EV_CORE",
    "inflammatory_comparator":"INFLAMMATORY_COMPARATOR",
    "glycolysis":"GLYCOLYSIS",
    "glucose_transport":"GLUCOSE_TRANSPORT",
    "akt_mtor":"AKT_MTOR",
    "myc":"MYC",
    "cell_cycle":"CELL_CYCLE",
    "proliferation":"PROLIFERATION",
    "hematopoietic_progenitor":"HEMATOPOIETIC_PROGENITOR",
    "macrophage_activation":"MACROPHAGE_ACTIVATION",
    "lipid_metabolism":"LIPID_METABOLISM",
}

def norm_module(x):
    s = str(x).strip().lower().replace(" ","_").replace("/","_")
    return MODULE_MAP.get(s, s.upper())

def safe_read(path):
    if not os.path.exists(path):
        return None
    try:
        if path.endswith(".gz"):
            return pd.read_csv(path, sep="\t", compression="gzip")
        return pd.read_csv(path, sep="\t")
    except Exception as e:
        print("Could not read", path, e)
        return None

rows = []

# ------------------------------------------------------------------
# 1. GSE180708 inflammatory donor EV cargo
# ------------------------------------------------------------------
print("[1/6] GSE180708 donor EV pathway-level evidence...")

cand = [
    os.path.join(BASE, "results_GSE180708", "EV_gene_set_scores.tsv"),
    os.path.join(BASE, "results_GSE180708_v2", "EV_gene_set_scores_batch_adjusted.tsv"),
    os.path.join(BASE, "results_GSE180708_v3", "EV_gene_set_scores_v3.tsv"),
]
for path in cand:
    df = safe_read(path)
    if df is None:
        continue
    # Try flexible extraction
    cols = {c.lower():c for c in df.columns}
    gene_col = next((c for c in df.columns if "gene_set" in c.lower() or "pathway" in c.lower()), None)
    effect_col = next((c for c in df.columns if "score_change" in c.lower() or "effect" in c.lower() or "delta" in c.lower()), None)
    p_col = next((c for c in df.columns if c.lower()=="pvalue" or "p_value" in c.lower()), None)
    fdr_col = next((c for c in df.columns if "fdr" in c.lower() or "padj" in c.lower()), None)
    if gene_col and effect_col:
        for _,r in df.iterrows():
            rows.append({
                "dataset":"GSE180708",
                "system":"Inflammatory donor macrophage EV cargo",
                "layer":"EV RNA pathway score",
                "module":norm_module(r[gene_col]),
                "effect":pd.to_numeric(r[effect_col],errors="coerce"),
                "pvalue":pd.to_numeric(r[p_col],errors="coerce") if p_col else np.nan,
                "FDR":pd.to_numeric(r[fdr_col],errors="coerce") if fdr_col else np.nan,
                "source_file":os.path.basename(path)
            })
        break

# ------------------------------------------------------------------
# 2. GSE162961 recipient macrophage pathway response
# ------------------------------------------------------------------
print("[2/6] GSE162961 high-glucose EV recipient pathway evidence...")

for path in [
    os.path.join(BASE,"High_Glucose_Macrophage_EV","results_GSE162958_162961_integrated","recipient_pathway_tests.tsv"),
    os.path.join(BASE,"High_Glucose_Macrophage_EV","results_GSE162958_162961_metabolic_v2","metabolic_pathway_tests.tsv"),
]:
    df=safe_read(path)
    if df is None: continue
    gene_col=next((c for c in df.columns if "gene_set" in c.lower()),None)
    effect_col=next((c for c in df.columns if "score_change" in c.lower()),None)
    p_col=next((c for c in df.columns if c.lower()=="pvalue"),None)
    fdr_col=next((c for c in df.columns if "fdr" in c.lower()),None)
    if gene_col and effect_col:
        for _,r in df.iterrows():
            rows.append({
                "dataset":"GSE162961",
                "system":"Recipient macrophages exposed to high-glucose EVs",
                "layer":"Recipient transcriptome pathway score",
                "module":norm_module(r[gene_col]),
                "effect":pd.to_numeric(r[effect_col],errors="coerce"),
                "pvalue":pd.to_numeric(r[p_col],errors="coerce") if p_col else np.nan,
                "FDR":pd.to_numeric(r[fdr_col],errors="coerce") if fdr_col else np.nan,
                "source_file":os.path.basename(path)
            })

# ------------------------------------------------------------------
# 3. GSE139932 pancreatic islet EV long-RNA pathway response
# ------------------------------------------------------------------
print("[3/6] GSE139932 pancreatic-islet EV long-RNA pathway evidence...")

path=os.path.join(BASE,"Pancreatic_Islet_EV","results_GSE139932_paired_EV","EV_signature_paired_tests.tsv")
df=safe_read(path)
if df is not None:
    gene_col=next((c for c in df.columns if "gene_set" in c.lower()),None)
    effect_col=next((c for c in df.columns if "score_change" in c.lower()),None)
    p_col=next((c for c in df.columns if c.lower()=="pvalue"),None)
    fdr_col=next((c for c in df.columns if "fdr" in c.lower()),None)
    if gene_col and effect_col:
        for _,r in df.iterrows():
            rows.append({
                "dataset":"GSE139932_longRNA",
                "system":"Cytokine-stressed human islet EV long RNA",
                "layer":"EV long-RNA pathway score",
                "module":norm_module(r[gene_col]),
                "effect":pd.to_numeric(r[effect_col],errors="coerce"),
                "pvalue":pd.to_numeric(r[p_col],errors="coerce") if p_col else np.nan,
                "FDR":pd.to_numeric(r[fdr_col],errors="coerce") if fdr_col else np.nan,
                "source_file":os.path.basename(path)
            })

# ------------------------------------------------------------------
# 4. GSE139932 small-RNA class-level evidence
# ------------------------------------------------------------------
print("[4/6] GSE139932 small-RNA remodeling evidence...")

path=os.path.join(BASE,"Pancreatic_Islet_EV","results_GSE139932_smallRNA_paired","smallRNA_class_summary.tsv")
df=safe_read(path)
if df is not None:
    for _,r in df.iterrows():
        cls=str(r.get("RNA_class",""))
        tested=float(r.get("features_tested",np.nan))
        fdr=float(r.get("FDR05",0))
        nom=float(r.get("nominal_P05",0))
        cons=float(r.get("P05_and_consistency_ge80pct",0))
        rows.append({
            "dataset":"GSE139932_smallRNA",
            "system":"Cytokine-stressed human islet EV small RNA",
            "layer":"Small-RNA class remodeling",
            "module":"SMALLRNA_"+cls.upper(),
            "effect":cons/tested if tested else np.nan,
            "pvalue":np.nan,
            "FDR":0.0 if fdr>0 else np.nan,
            "source_file":os.path.basename(path),
            "features_tested":tested,
            "FDR05_features":fdr,
            "nominal_P05_features":nom,
            "consistent_P05_features":cons
        })

# Add corrected tRNA family evidence
for fname,moduleprefix in [
    ("tRNA_family_paired_VSD.tsv","TRNA_ANTICODON_FAMILY"),
    ("tRNA_amino_acid_paired_VSD.tsv","TRNA_AMINO_ACID_FAMILY")
]:
    path=os.path.join(BASE,"Pancreatic_Islet_EV","results_GSE139932_smallRNA_fourthpass",fname)
    df=safe_read(path)
    if df is not None and len(df):
        top=df.sort_values(["FDR","pvalue"]).head(10)
        for _,r in top.iterrows():
            rows.append({
                "dataset":"GSE139932_smallRNA",
                "system":"Cytokine-stressed human islet EV tRNA",
                "layer":"tRNA family remodeling",
                "module":moduleprefix+":"+str(r["feature"]),
                "effect":pd.to_numeric(r["mean_paired_effect"],errors="coerce"),
                "pvalue":pd.to_numeric(r["pvalue"],errors="coerce"),
                "FDR":pd.to_numeric(r["FDR"],errors="coerce"),
                "source_file":fname
            })

# ------------------------------------------------------------------
# 5. Build evidence table and cross-system matrix
# ------------------------------------------------------------------
print("[5/6] Building integrated evidence matrix...")

ev=pd.DataFrame(rows)
if ev.empty:
    raise SystemExit("No pathway-level result files found. Check directory names.")

def evidence_class(r):
    fdr=r.get("FDR",np.nan); p=r.get("pvalue",np.nan)
    if pd.notna(fdr) and fdr < 0.05:
        return "FDR-significant"
    if pd.notna(p) and p < 0.05:
        return "Nominal"
    return "Trend/NS"

ev["evidence_class"]=ev.apply(evidence_class,axis=1)
ev["direction"]=np.where(ev["effect"]>0,"UP",np.where(ev["effect"]<0,"DOWN","NEUTRAL"))
ev.to_csv(os.path.join(OUT,"functional_module_evidence_long.tsv"),sep="\t",index=False)

# core modules only
coremods=[
    "CYTOKINE_CHEMOKINE","INFLAMMASOME","INTERFERON","NFKB","SASP","SENESCENCE",
    "OXIDATIVE_STRESS","PRIOR_EV_CORE","INFLAMMATORY_COMPARATOR",
    "GLYCOLYSIS","GLUCOSE_TRANSPORT","AKT_MTOR","MYC","CELL_CYCLE",
    "PROLIFERATION","HEMATOPOIETIC_PROGENITOR","MACROPHAGE_ACTIVATION","LIPID_METABOLISM"
]
core=ev[ev["module"].isin(coremods)].copy()

# one best row per dataset/module
rank={"FDR-significant":0,"Nominal":1,"Trend/NS":2}
core["rank"]=core["evidence_class"].map(rank)
best=(core.sort_values(["dataset","module","rank","FDR","pvalue"],na_position="last")
          .groupby(["dataset","module"],as_index=False).first())

matrix=best.pivot(index="module",columns="dataset",values="effect")
matrix.to_csv(os.path.join(OUT,"functional_module_effect_matrix.tsv"),sep="\t")

# direction concordance across datasets where module appears >=2 times
conc=[]
for mod,g in best.groupby("module"):
    g=g.dropna(subset=["effect"])
    if len(g)>=2:
        signs=np.sign(g["effect"])
        same=(signs==signs.iloc[0]).all()
        conc.append({
            "module":mod,
            "datasets_present":len(g),
            "all_same_direction":bool(same),
            "positive_count":int((g.effect>0).sum()),
            "negative_count":int((g.effect<0).sum()),
            "FDR_significant_count":int((g.evidence_class=="FDR-significant").sum()),
            "nominal_count":int((g.evidence_class=="Nominal").sum()),
        })
conc=pd.DataFrame(conc).sort_values(
    ["FDR_significant_count","nominal_count","datasets_present"],
    ascending=[False,False,False]
)
conc.to_csv(os.path.join(OUT,"module_direction_concordance.tsv"),sep="\t",index=False)

# ------------------------------------------------------------------
# 6. Excel + interpretation-ready summary
# ------------------------------------------------------------------
print("[6/6] Writing Excel summary...")

summary_rows=[
    ["Systems integrated", ev["dataset"].nunique()],
    ["Evidence rows", len(ev)],
    ["Core functional modules", best["module"].nunique()],
    ["Modules represented in >=2 datasets", len(conc)],
    ["Same-direction modules among shared modules",
     int(conc["all_same_direction"].sum()) if len(conc) else 0],
]
summary=pd.DataFrame(summary_rows,columns=["metric","value"])

with pd.ExcelWriter(os.path.join(OUT,"Cross_Dataset_Functional_Module_Integration.xlsx"),engine="openpyxl") as w:
    summary.to_excel(w,sheet_name="Summary",index=False)
    ev.to_excel(w,sheet_name="All_evidence",index=False)
    best.to_excel(w,sheet_name="Core_modules",index=False)
    matrix.reset_index().to_excel(w,sheet_name="Effect_matrix",index=False)
    conc.to_excel(w,sheet_name="Concordance",index=False)

print("\n==============================================")
print("FUNCTIONAL-MODULE INTEGRATION COMPLETE")
print("==============================================")
print(summary.to_string(index=False))
print("\nShared-module concordance:")
print(conc.to_string(index=False) if len(conc) else "No modules present in >=2 datasets.")
print("\nOutput:",OUT)
