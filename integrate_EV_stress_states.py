import os
import re
import numpy as np
import pandas as pd

BASE = r"C:\IGOR\Papers\Exosomes"
OUT = os.path.join(BASE, "Cross_Dataset_EV_Stress_State_Integration")
os.makedirs(OUT, exist_ok=True)

# ------------------------------------------------------------------
# Input files from completed analyses
# ------------------------------------------------------------------

SENESCENCE_SEQ = os.path.join(
    BASE,
    "Senescence_EV_GSE128927",
    "results_GSE128927_fragment_annotation_stage2_FIXED",
    "fragment_annotation_stage2_FIXED_all.tsv"
)

ISLET_MIR = os.path.join(
    BASE,
    "Pancreatic_Islet_EV",
    "results_GSE139932_smallRNA_paired",
    "miRNA_ranked_with_consistency.tsv"
)

HG_MIR = os.path.join(
    BASE,
    "High_Glucose_Macrophage_EV",
    "results_GSE162958_162961_integrated",
    "HG_vs_LG_EV_miRNA.tsv"
)

INFLAM_MODULES = os.path.join(
    BASE,
    "Cross_Dataset_EV_Integration_final",
    "GSE180708_exact_batch_adjusted_pathways.tsv"
)

ISLET_LONG_MODULES = os.path.join(
    BASE,
    "Cross_Dataset_EV_Integration_final",
    "GSE139932_longRNA_pathways.tsv"
)

HG_RECIP_MODULES = os.path.join(
    BASE,
    "Cross_Dataset_EV_Integration_final",
    "GSE162961_pathways.tsv"
)

T2D_HUMAN = os.path.join(
    BASE,
    "Diabetes_Human_EV",
    "results_GSE218929_robustness",
    "key_gene_QC_adjusted_results.tsv"
)

# ------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------

def read_tsv(path):
    if not os.path.exists(path):
        print("MISSING:", path)
        return None
    return pd.read_csv(path, sep="\t")

def norm_mir_name(x):
    s = str(x).strip().lower()
    s = s.replace("hsa-", "").replace("mmu-", "")
    s = s.replace("_", "-")
    return s

def mir_family(x):
    s = norm_mir_name(x)
    if s.startswith("let-7"):
        return "let-7"
    m = re.match(r"(mir-\d+[a-z]?)", s)
    return m.group(1) if m else s

# ------------------------------------------------------------------
# 1. Build canonical miRNA tables for the three small-RNA datasets
# ------------------------------------------------------------------

print("[1/7] Loading canonical miRNA evidence...")

sen = read_tsv(SENESCENCE_SEQ)
isl = read_tsv(ISLET_MIR)
hg  = read_tsv(HG_MIR)

if sen is None or isl is None or hg is None:
    raise SystemExit("One or more required small-RNA result files are missing.")

# Senescence: retain canonical annotated miRNAs only
sen = sen.copy()
sen["canonical_clean"] = sen["canonical_hsa_miRNA"].fillna("").astype(str).str.strip()
sen_can = sen[sen["canonical_clean"] != ""].copy()

# Split multi-alias fields conservatively: use first canonical mature name
sen_can["miRNA"] = sen_can["canonical_clean"].str.split(";").str[0]
sen_can["norm_name"] = sen_can["miRNA"].map(norm_mir_name)
sen_can["family"] = sen_can["miRNA"].map(mir_family)
sen_can = sen_can.rename(columns={
    "log2FC":"senescence_effect",
    "sequence_level_FDR":"senescence_FDR"
})
sen_can["senescence_pvalue"] = pd.to_numeric(
    sen_can.get("pvalue", np.nan), errors="coerce"
)

# Islet cytokine EV
isl = isl.copy()
isl["norm_name"] = isl["feature"].map(norm_mir_name)
isl["family"] = isl["feature"].map(mir_family)
isl = isl.rename(columns={
    "feature":"islet_miRNA",
    "mean_paired_effect":"islet_effect",
    "pvalue":"islet_pvalue",
    "FDR":"islet_FDR",
    "direction_consistency":"islet_consistency"
})

# High-glucose macrophage EV
hg = hg.copy()
hg["norm_name"] = hg["miRNA"].map(norm_mir_name)
hg["family"] = hg["miRNA"].map(mir_family)
hg = hg.rename(columns={
    "miRNA":"HG_miRNA",
    "log2FC":"HG_effect",
    "pvalue":"HG_pvalue",
    "FDR":"HG_FDR"
})

sen_cols = ["miRNA","norm_name","family","senescence_effect","senescence_pvalue","senescence_FDR"]
isl_cols = ["islet_miRNA","norm_name","family","islet_effect","islet_pvalue","islet_FDR","islet_consistency"]
hg_cols  = ["HG_miRNA","norm_name","family","HG_effect","HG_pvalue","HG_FDR"]

# exact-name overlap
exact = sen_can[sen_cols].merge(
    isl[isl_cols], on=["norm_name","family"], how="outer"
).merge(
    hg[hg_cols], on=["norm_name","family"], how="outer"
)

# ------------------------------------------------------------------
# 2. Stress-state classification per miRNA
# ------------------------------------------------------------------

print("[2/7] Classifying shared vs stress-specific miRNAs...")

def sig_level(effect, p, fdr):
    if pd.notna(fdr) and fdr < 0.05:
        return "FDR"
    if pd.notna(p) and p < 0.05:
        return "nominal"
    if pd.notna(effect):
        return "trend"
    return "absent"

def classify_row(r):
    datasets = []
    effects = []
    for prefix in ["senescence","islet","HG"]:
        eff = r.get(f"{prefix}_effect", np.nan)
        p = r.get(f"{prefix}_pvalue", np.nan)
        f = r.get(f"{prefix}_FDR", np.nan)
        if pd.notna(eff):
            datasets.append(prefix)
            effects.append((prefix, float(eff), sig_level(eff,p,f)))

    if len(datasets) == 0:
        return "unclassified", 0, np.nan

    sigsets = [x for x in effects if x[2] in ("FDR","nominal")]

    if len(sigsets) == 1:
        return f"{sigsets[0][0]}_specific", len(datasets), np.nan

    if len(sigsets) >= 2:
        signs = np.sign([x[1] for x in sigsets])
        same = bool(np.all(signs == signs[0]))
        return ("shared_same_direction" if same else "shared_opposite_direction"), len(datasets), same

    # no significant recurrence
    return "shared_trend_only" if len(datasets) >= 2 else f"{datasets[0]}_trend_only", len(datasets), np.nan

classes = exact.apply(classify_row, axis=1, result_type="expand")
exact["stress_state_class"] = classes[0]
exact["datasets_present"] = classes[1]
exact["same_direction_if_recurrent"] = classes[2]

exact.to_csv(
    os.path.join(OUT, "canonical_miRNA_stress_state_matrix.tsv"),
    sep="\t", index=False
)

# ------------------------------------------------------------------
# 3. Family-level recurrence
# ------------------------------------------------------------------

print("[3/7] Building miRNA-family recurrence table...")

def collapse_family(df, effect_col, p_col, fdr_col, prefix):
    return (df.groupby("family", as_index=False)
              .agg(**{
                  f"{prefix}_median_effect":(effect_col,"median"),
                  f"{prefix}_min_pvalue":(p_col,"min"),
                  f"{prefix}_min_FDR":(fdr_col,"min"),
                  f"{prefix}_n":("family","size")
              }))

sf = collapse_family(sen_can, "senescence_effect","senescence_pvalue","senescence_FDR","senescence")
ifam = collapse_family(isl, "islet_effect","islet_pvalue","islet_FDR","islet")
hgf = collapse_family(hg, "HG_effect","HG_pvalue","HG_FDR","HG")

fam = sf.merge(ifam,on="family",how="outer").merge(hgf,on="family",how="outer")

def family_concordance(r):
    vals = []
    for c in ["senescence_median_effect","islet_median_effect","HG_median_effect"]:
        if pd.notna(r.get(c,np.nan)):
            vals.append(float(r[c]))
    if len(vals) < 2:
        return np.nan
    signs = np.sign(vals)
    return bool(np.all(signs == signs[0]))

fam["same_direction_across_available"] = fam.apply(family_concordance, axis=1)
fam.to_csv(
    os.path.join(OUT, "miRNA_family_stress_state_matrix.tsv"),
    sep="\t", index=False
)

# ------------------------------------------------------------------
# 4. Functional-module stress-state matrix
# ------------------------------------------------------------------

print("[4/7] Building pathway/module stress-state matrix...")

g180 = read_tsv(INFLAM_MODULES)
g139 = read_tsv(ISLET_LONG_MODULES)
g162 = read_tsv(HG_RECIP_MODULES)

module_rows = []

if g180 is not None:
    # summarize exact inflammatory macrophage EV contrasts per module
    s = (g180.groupby("module", as_index=False)
            .agg(
                inflammatory_EV_median_effect=("effect","median"),
                inflammatory_EV_min_pvalue=("pvalue","min"),
                inflammatory_EV_min_FDR=("FDR","min"),
                inflammatory_EV_FDR05_contrasts=("FDR", lambda x:int((x<0.05).sum())),
                inflammatory_EV_positive_fraction=("effect", lambda x:float((x>0).mean()))
            ))
else:
    s = pd.DataFrame(columns=["module"])

if g139 is not None:
    i = g139[["module","effect","pvalue","FDR"]].copy()
    i = i.rename(columns={
        "effect":"islet_longRNA_effect",
        "pvalue":"islet_longRNA_pvalue",
        "FDR":"islet_longRNA_FDR"
    })
else:
    i = pd.DataFrame(columns=["module"])

if g162 is not None:
    h = g162[["module","effect","pvalue","FDR"]].copy()
    h = h.rename(columns={
        "effect":"HG_recipient_effect",
        "pvalue":"HG_recipient_pvalue",
        "FDR":"HG_recipient_FDR"
    })
else:
    h = pd.DataFrame(columns=["module"])

modules = s.merge(i,on="module",how="outer").merge(h,on="module",how="outer")

def module_class(r):
    effs = []
    sigs = []
    for prefix in ["inflammatory_EV","islet_longRNA","HG_recipient"]:
        e = r.get(f"{prefix}_effect", r.get(f"{prefix}_median_effect", np.nan))
        p = r.get(f"{prefix}_pvalue", r.get(f"{prefix}_min_pvalue", np.nan))
        f = r.get(f"{prefix}_FDR", r.get(f"{prefix}_min_FDR", np.nan))
        if pd.notna(e):
            effs.append((prefix,float(e)))
        if pd.notna(f) and f<0.05:
            sigs.append((prefix,float(e),"FDR"))
        elif pd.notna(p) and p<0.05:
            sigs.append((prefix,float(e),"nominal"))
    if len(sigs)>=2:
        signs=np.sign([x[1] for x in sigs])
        return "shared_same_direction" if np.all(signs==signs[0]) else "shared_opposite_direction"
    if len(sigs)==1:
        return sigs[0][0] + "_specific"
    if len(effs)>=2:
        signs=np.sign([x[1] for x in effs])
        return "shared_trend_same_direction" if np.all(signs==signs[0]) else "shared_trend_mixed"
    return "single_system_trend"

modules["stress_state_class"] = modules.apply(module_class,axis=1)
modules.to_csv(
    os.path.join(OUT, "functional_module_stress_state_matrix.tsv"),
    sep="\t", index=False
)

# ------------------------------------------------------------------
# 5. Human T2D supportive evidence
# ------------------------------------------------------------------

print("[5/7] Adding human T2D supportive evidence...")

t2d = read_tsv(T2D_HUMAN)
if t2d is not None:
    t2d.to_csv(
        os.path.join(OUT, "human_T2D_supportive_QC_adjusted_genes.tsv"),
        sep="\t", index=False
    )

# ------------------------------------------------------------------
# 6. Manuscript-oriented summary tables
# ------------------------------------------------------------------

print("[6/7] Building universal/shared vs specific summaries...")

mir_summary = (
    exact.groupby("stress_state_class")
         .size()
         .reset_index(name="n_canonical_miRNAs")
         .sort_values("n_canonical_miRNAs",ascending=False)
)

mod_summary = (
    modules.groupby("stress_state_class")
           .size()
           .reset_index(name="n_modules")
           .sort_values("n_modules",ascending=False)
)

# Canonical senescence-specific FDR miRNAs
sen_specific = exact[
    (exact["stress_state_class"]=="senescence_specific")
    & (exact["senescence_FDR"]<0.05)
].copy()

# recurring exact canonical miRNAs with at least nominal evidence in >=2 systems
def n_sig(r):
    n=0
    for p,f in [
        ("senescence_pvalue","senescence_FDR"),
        ("islet_pvalue","islet_FDR"),
        ("HG_pvalue","HG_FDR")
    ]:
        if pd.notna(r.get(f,np.nan)) and r[f]<0.05:
            n+=1
        elif pd.notna(r.get(p,np.nan)) and r[p]<0.05:
            n+=1
    return n

exact["n_systems_nominal_or_FDR"] = exact.apply(n_sig,axis=1)
recurrent = exact[exact["n_systems_nominal_or_FDR"]>=2].copy()

sen_specific.to_csv(
    os.path.join(OUT, "senescence_specific_canonical_miRNAs.tsv"),
    sep="\t", index=False
)
recurrent.to_csv(
    os.path.join(OUT, "recurrent_canonical_miRNAs.tsv"),
    sep="\t", index=False
)

# ------------------------------------------------------------------
# 7. Excel package
# ------------------------------------------------------------------

print("[7/7] Writing Excel package...")

summary = pd.DataFrame([
    ["Canonical senescence miRNAs", len(sen_can)],
    ["Canonical miRNAs in integrated matrix", len(exact)],
    ["Canonical miRNAs with nominal/FDR evidence in >=2 systems", len(recurrent)],
    ["Functional modules integrated", len(modules)],
    ["Human T2D supportive table present", bool(t2d is not None)]
], columns=["metric","value"])

with pd.ExcelWriter(
    os.path.join(OUT, "EV_Stress_State_Integration.xlsx"),
    engine="openpyxl"
) as w:
    summary.to_excel(w,sheet_name="Summary",index=False)
    mir_summary.to_excel(w,sheet_name="miRNA_class_summary",index=False)
    mod_summary.to_excel(w,sheet_name="Module_class_summary",index=False)
    exact.to_excel(w,sheet_name="Canonical_miRNAs",index=False)
    fam.to_excel(w,sheet_name="miRNA_families",index=False)
    recurrent.to_excel(w,sheet_name="Recurrent_miRNAs",index=False)
    sen_specific.to_excel(w,sheet_name="Senescence_specific",index=False)
    modules.to_excel(w,sheet_name="Functional_modules",index=False)
    if t2d is not None:
        t2d.to_excel(w,sheet_name="Human_T2D_supportive",index=False)

print("\n===================================================")
print("EV STRESS-STATE INTEGRATION COMPLETE")
print("===================================================")
print(summary.to_string(index=False))
print("\nmiRNA class summary:")
print(mir_summary.to_string(index=False))
print("\nModule class summary:")
print(mod_summary.to_string(index=False))
print("\nOutput:", OUT)
print("Zip this folder and upload it.")
