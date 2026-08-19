import os
import numpy as np
import pandas as pd

BASE = r"C:\IGOR\Papers\Exosomes"
OUT = os.path.join(BASE, "Cross_Dataset_EV_Integration_final")
os.makedirs(OUT, exist_ok=True)

GSE180708_FILE = os.path.join(
    BASE,
    "results_GSE180708_v2",
    "EV_gene_set_score_tests.tsv"
)

GSE162961_FILE = os.path.join(
    BASE,
    "High_Glucose_Macrophage_EV",
    "results_GSE162958_162961_integrated",
    "recipient_pathway_tests.tsv"
)

GSE139932_FILE = os.path.join(
    BASE,
    "Pancreatic_Islet_EV",
    "results_GSE139932_paired_EV",
    "EV_signature_paired_tests.tsv"
)

SMALLRNA_FILE = os.path.join(
    BASE,
    "Pancreatic_Islet_EV",
    "results_GSE139932_smallRNA_paired",
    "smallRNA_class_summary.tsv"
)

TRNA_FAMILY_FILE = os.path.join(
    BASE,
    "Pancreatic_Islet_EV",
    "results_GSE139932_smallRNA_fourthpass",
    "tRNA_family_paired_VSD.tsv"
)

TRNA_AA_FILE = os.path.join(
    BASE,
    "Pancreatic_Islet_EV",
    "results_GSE139932_smallRNA_fourthpass",
    "tRNA_amino_acid_paired_VSD.tsv"
)

def read_tsv(path):
    if not os.path.exists(path):
        print("MISSING:", path)
        return None
    return pd.read_csv(path, sep="\t")

def norm_module(x):
    s = str(x).strip().upper().replace(" ", "_").replace("/", "_")
    aliases = {
        "CYTOKINE": "CYTOKINE_CHEMOKINE",
        "CYTOKINE_CHEMOKINE": "CYTOKINE_CHEMOKINE",
        "INFLAMMASOME": "INFLAMMASOME",
        "INTERFERON": "INTERFERON",
        "NFKB": "NFKB",
        "NF-KB": "NFKB",
        "SASP": "SASP",
        "SENESCENCE": "SENESCENCE",
        "OXIDATIVE_STRESS": "OXIDATIVE_STRESS",
        "PRIOR_EV_CORE": "PRIOR_EV_CORE",
        "TIER_A_CORE": "PRIOR_EV_CORE",
        "INFLAMMATORY_COMPARATOR": "INFLAMMATORY_COMPARATOR",
        "GLYCOLYSIS": "GLYCOLYSIS",
        "GLUCOSE_TRANSPORT": "GLUCOSE_TRANSPORT",
        "AKT_MTOR": "AKT_MTOR",
        "MYC": "MYC",
        "CELL_CYCLE": "CELL_CYCLE",
        "PROLIFERATION": "PROLIFERATION",
        "HEMATOPOIETIC_PROGENITOR": "HEMATOPOIETIC_PROGENITOR",
        "MACROPHAGE_ACTIVATION": "MACROPHAGE_ACTIVATION",
        "LIPID_METABOLISM": "LIPID_METABOLISM",
    }
    return aliases.get(s, s)

# ============================================================
# 1. GSE180708: exact batch-adjusted pathway contrasts
# ============================================================

print("[1/6] Loading exact GSE180708 batch-adjusted pathway contrasts...")

d180 = read_tsv(GSE180708_FILE)
if d180 is None:
    raise SystemExit("Cannot continue without EV_gene_set_score_tests.tsv")

required = {
    "fraction",
    "treatment",
    "gene_set",
    "batch_adjusted_score_change",
    "pvalue",
    "FDR"
}
missing = required - set(d180.columns)
if missing:
    raise SystemExit(f"GSE180708 table missing required columns: {missing}")

d180["module"] = d180["gene_set"].map(norm_module)
d180["effect"] = pd.to_numeric(
    d180["batch_adjusted_score_change"],
    errors="coerce"
)
d180["pvalue"] = pd.to_numeric(d180["pvalue"], errors="coerce")
d180["FDR"] = pd.to_numeric(d180["FDR"], errors="coerce")
d180["dataset"] = "GSE180708"
d180["system"] = "Inflammatory donor macrophage EV cargo"
d180["layer"] = "EV RNA pathway score"
d180["comparison"] = (
    d180["fraction"].astype(str)
    + " | "
    + d180["treatment"].astype(str)
)

g180 = d180[
    [
        "dataset","system","layer","comparison",
        "fraction","treatment","module","effect","pvalue","FDR"
    ]
].copy()

g180.to_csv(
    os.path.join(OUT, "GSE180708_exact_batch_adjusted_pathways.tsv"),
    sep="\t",
    index=False
)

print("GSE180708 rows:", len(g180))
print("GSE180708 FDR<0.05 rows:", int((g180["FDR"] < 0.05).sum()))

# ============================================================
# 2. GSE162961: HG-EV recipient pathway effects
# ============================================================

print("[2/6] Loading high-glucose EV recipient pathway effects...")

d162 = read_tsv(GSE162961_FILE)

rows162 = []
if d162 is not None:
    for _, r in d162.iterrows():
        rows162.append({
            "dataset": "GSE162961",
            "system": "Recipient macrophages exposed to high-glucose EVs",
            "layer": "Recipient transcriptome pathway score",
            "comparison": "HG-EV vs LG-EV",
            "fraction": np.nan,
            "treatment": "HG-EV vs LG-EV",
            "module": norm_module(r["gene_set"]),
            "effect": pd.to_numeric(r["score_change_HG_EV_vs_LG_EV"], errors="coerce"),
            "pvalue": pd.to_numeric(r["pvalue"], errors="coerce"),
            "FDR": pd.to_numeric(r["FDR"], errors="coerce") if "FDR" in d162.columns else np.nan
        })

g162 = pd.DataFrame(rows162)
g162.to_csv(
    os.path.join(OUT, "GSE162961_pathways.tsv"),
    sep="\t",
    index=False
)

# ============================================================
# 3. GSE139932: islet EV long-RNA pathway effects
# ============================================================

print("[3/6] Loading pancreatic-islet EV long-RNA pathway effects...")

d139 = read_tsv(GSE139932_FILE)

rows139 = []
if d139 is not None:
    for _, r in d139.iterrows():
        rows139.append({
            "dataset": "GSE139932_longRNA",
            "system": "Cytokine-stressed human islet EV long RNA",
            "layer": "EV long-RNA pathway score",
            "comparison": "Cytokine vs control",
            "fraction": np.nan,
            "treatment": "Cytokine vs control",
            "module": norm_module(r["gene_set"]),
            "effect": pd.to_numeric(r["score_change"], errors="coerce"),
            "pvalue": pd.to_numeric(r["pvalue"], errors="coerce"),
            "FDR": pd.to_numeric(r["FDR"], errors="coerce") if "FDR" in d139.columns else np.nan
        })

g139 = pd.DataFrame(rows139)
g139.to_csv(
    os.path.join(OUT, "GSE139932_longRNA_pathways.tsv"),
    sep="\t",
    index=False
)

# ============================================================
# 4. Combine only comparable functional pathway evidence
# ============================================================

print("[4/6] Building clean cross-system pathway comparison...")

combined = pd.concat(
    [g180, g162, g139],
    ignore_index=True
)

def evidence_class(r):
    if pd.notna(r["FDR"]) and r["FDR"] < 0.05:
        return "FDR-significant"
    if pd.notna(r["pvalue"]) and r["pvalue"] < 0.05:
        return "Nominal"
    return "Trend/NS"

combined["evidence_class"] = combined.apply(evidence_class, axis=1)
combined["direction"] = np.where(
    combined["effect"] > 0,
    "UP",
    np.where(combined["effect"] < 0, "DOWN", "NEUTRAL")
)

combined.to_csv(
    os.path.join(OUT, "three_system_functional_evidence_clean.tsv"),
    sep="\t",
    index=False
)

# ============================================================
# 5. GSE180708 condition-by-condition interpretation
# ============================================================

print("[5/6] Summarizing GSE180708 by module and condition...")

# Keep each fraction+treatment contrast separate.
condition_matrix = g180.pivot_table(
    index="module",
    columns="comparison",
    values="effect",
    aggfunc="mean"
)
condition_matrix.to_csv(
    os.path.join(OUT, "GSE180708_condition_effect_matrix.tsv"),
    sep="\t"
)

# Significant rows only
sig180 = g180[g180["FDR"] < 0.05].copy()
sig180 = sig180.sort_values(
    ["module","fraction","FDR","pvalue"]
)
sig180.to_csv(
    os.path.join(OUT, "GSE180708_FDR05_pathway_contrasts.tsv"),
    sep="\t",
    index=False
)

# For cross-system comparison, summarize GSE180708 by module using:
# median effect across all contrasts + strongest evidence.
mod180 = (
    g180.groupby("module", as_index=False)
    .agg(
        GSE180708_median_effect=("effect","median"),
        GSE180708_mean_effect=("effect","mean"),
        GSE180708_min_pvalue=("pvalue","min"),
        GSE180708_min_FDR=("FDR","min"),
        GSE180708_n_contrasts=("comparison","size"),
        GSE180708_n_FDR05=("FDR", lambda x: int((x < 0.05).sum())),
        GSE180708_positive_fraction=("effect", lambda x: float((x > 0).mean()))
    )
)

mod162 = (
    g162.groupby("module", as_index=False)
    .agg(
        GSE162961_effect=("effect","mean"),
        GSE162961_pvalue=("pvalue","min"),
        GSE162961_FDR=("FDR","min")
    )
    if len(g162)
    else pd.DataFrame(columns=["module"])
)

mod139 = (
    g139.groupby("module", as_index=False)
    .agg(
        GSE139932_effect=("effect","mean"),
        GSE139932_pvalue=("pvalue","min"),
        GSE139932_FDR=("FDR","min")
    )
    if len(g139)
    else pd.DataFrame(columns=["module"])
)

cross = mod180.merge(mod162, on="module", how="outer").merge(
    mod139, on="module", how="outer"
)

def same_dir(vals):
    vals = [v for v in vals if pd.notna(v) and v != 0]
    if len(vals) < 2:
        return np.nan
    signs = np.sign(vals)
    return bool(np.all(signs == signs[0]))

cross["same_direction_across_available_systems"] = cross.apply(
    lambda r: same_dir([
        r.get("GSE180708_median_effect", np.nan),
        r.get("GSE162961_effect", np.nan),
        r.get("GSE139932_effect", np.nan)
    ]),
    axis=1
)

cross.to_csv(
    os.path.join(OUT, "cross_system_module_summary.tsv"),
    sep="\t",
    index=False
)

# ============================================================
# 6. Keep small-RNA/tRNA evidence explicitly separate
# ============================================================

print("[6/6] Adding non-pathway small-RNA evidence as separate sheets...")

sm = read_tsv(SMALLRNA_FILE)
tf = read_tsv(TRNA_FAMILY_FILE)
taa = read_tsv(TRNA_AA_FILE)

if sm is not None:
    sm.to_csv(
        os.path.join(OUT, "islet_smallRNA_feature_level_summary_SEPARATE.tsv"),
        sep="\t",
        index=False
    )

if tf is not None:
    tf.to_csv(
        os.path.join(OUT, "islet_tRNA_family_results_SEPARATE.tsv"),
        sep="\t",
        index=False
    )

if taa is not None:
    taa.to_csv(
        os.path.join(OUT, "islet_tRNA_amino_acid_results_SEPARATE.tsv"),
        sep="\t",
        index=False
    )

summary = pd.DataFrame([
    ["GSE180708 pathway contrasts", len(g180)],
    ["GSE180708 pathway contrasts FDR<0.05", int((g180["FDR"] < 0.05).sum())],
    ["GSE162961 pathway rows", len(g162)],
    ["GSE139932 long-RNA pathway rows", len(g139)],
    ["Cross-system modules", cross["module"].nunique()]
], columns=["metric","value"])

xlsx = os.path.join(
    OUT,
    "Cross_Dataset_EV_Integration_FINAL.xlsx"
)

with pd.ExcelWriter(xlsx, engine="openpyxl") as w:
    summary.to_excel(w, sheet_name="Summary", index=False)
    g180.to_excel(w, sheet_name="GSE180708_exact", index=False)
    sig180.to_excel(w, sheet_name="GSE180708_FDR05", index=False)
    g162.to_excel(w, sheet_name="GSE162961", index=False)
    g139.to_excel(w, sheet_name="GSE139932_longRNA", index=False)
    cross.to_excel(w, sheet_name="Cross_system_modules", index=False)
    if sm is not None:
        sm.to_excel(w, sheet_name="SmallRNA_separate", index=False)
    if tf is not None:
        tf.to_excel(w, sheet_name="tRNA_family_separate", index=False)
    if taa is not None:
        taa.to_excel(w, sheet_name="tRNA_AA_separate", index=False)

print("\n======================================================")
print("FINAL CLEAN CROSS-DATASET INTEGRATION COMPLETE")
print("======================================================")
print(summary.to_string(index=False))
print("\nCross-system module summary:")
print(cross.to_string(index=False))
print("\nOutput:", OUT)
print("Please zip this folder and upload it.")
