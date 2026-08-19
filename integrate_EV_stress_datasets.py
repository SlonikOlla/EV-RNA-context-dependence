import os, re, math
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"C:\IGOR\Papers\Exosomes"

# Existing result locations
HG_DIR = os.path.join(BASE, "High_Glucose_Macrophage_EV", "results_GSE162958_162961_integrated")
HG_V2_DIR = os.path.join(BASE, "High_Glucose_Macrophage_EV", "results_GSE162958_162961_metabolic_v2")
ISLET_DIR = os.path.join(BASE, "Pancreatic_Islet_EV", "results_GSE139932_smallRNA_paired")
ISLET_4_DIR = os.path.join(BASE, "Pancreatic_Islet_EV", "results_GSE139932_smallRNA_fourthpass")

OUT = os.path.join(BASE, "Cross_Dataset_EV_Integration")
os.makedirs(OUT, exist_ok=True)

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

def read_tsv(path):
    if not os.path.exists(path):
        print("MISSING:", path)
        return None
    return pd.read_csv(path, sep="\t")

def norm_mir_name(x):
    s = str(x).strip()
    s = s.replace("hsa-","").replace("mmu-","")
    s = s.lower()
    s = s.replace("mir-","miR-")
    # keep arm if present
    return s

def mir_family(x):
    s = norm_mir_name(x)
    m = re.search(r'mir[-_]?(\d+[a-z]?)', s, re.I)
    if not m:
        return s
    return "miR-" + m.group(1).lower()

# ------------------------------------------------------------
# 1. High-glucose EV miRNA
# ------------------------------------------------------------

print("[1/6] Loading high-glucose macrophage EV miRNA results...")

hg = read_tsv(os.path.join(HG_DIR, "HG_vs_LG_EV_miRNA.tsv"))
if hg is None:
    raise SystemExit("High-glucose EV miRNA table not found.")

hg = hg.rename(columns={
    "miRNA":"feature",
    "log2FC":"HG_log2FC",
    "pvalue":"HG_pvalue",
    "FDR":"HG_FDR"
})
hg["norm_name"] = hg["feature"].map(norm_mir_name)
hg["family"] = hg["feature"].map(mir_family)

# ------------------------------------------------------------
# 2. Cytokine-stressed islet EV miRNA
# ------------------------------------------------------------

print("[2/6] Loading pancreatic-islet EV miRNA results...")

islet = read_tsv(os.path.join(ISLET_DIR, "miRNA_ranked_with_consistency.tsv"))
if islet is None:
    raise SystemExit("Islet miRNA table not found.")

islet = islet.rename(columns={
    "feature":"feature_islet",
    "mean_paired_effect":"ISLET_effect",
    "pvalue":"ISLET_pvalue",
    "FDR":"ISLET_FDR",
    "direction_consistency":"ISLET_consistency"
})
islet["norm_name"] = islet["feature_islet"].map(norm_mir_name)
islet["family"] = islet["feature_islet"].map(mir_family)

# ------------------------------------------------------------
# 3. Exact-name and family-level recurrence
# ------------------------------------------------------------

print("[3/6] Computing cross-stress recurrence...")

exact = hg.merge(
    islet[
        ["feature_islet","norm_name","family","ISLET_effect","ISLET_pvalue","ISLET_FDR","ISLET_consistency"]
    ],
    on="norm_name",
    how="inner",
    suffixes=("_HG","_ISLET")
)

if len(exact):
    exact["same_direction"] = np.sign(exact["HG_log2FC"]) == np.sign(exact["ISLET_effect"])
    exact["combined_rank"] = (
        -np.log10(exact["HG_pvalue"].clip(lower=1e-300))
        -np.log10(exact["ISLET_pvalue"].clip(lower=1e-300))
    )
    exact = exact.sort_values(["same_direction","combined_rank"], ascending=[False,False])

exact.to_csv(
    os.path.join(OUT, "exact_miRNA_recurrence_HG_vs_islet.tsv"),
    sep="\t", index=False
)

# Family-level collapse
hg_fam = (hg.groupby("family", as_index=False)
            .agg(HG_mean_log2FC=("HG_log2FC","mean"),
                 HG_min_pvalue=("HG_pvalue","min"),
                 HG_min_FDR=("HG_FDR","min"),
                 HG_n=("feature","size")))

islet_fam = (islet.groupby("family", as_index=False)
                .agg(ISLET_mean_effect=("ISLET_effect","mean"),
                     ISLET_min_pvalue=("ISLET_pvalue","min"),
                     ISLET_min_FDR=("ISLET_FDR","min"),
                     ISLET_mean_consistency=("ISLET_consistency","mean"),
                     ISLET_n=("feature_islet","size")))

fam = hg_fam.merge(islet_fam, on="family", how="inner")
fam["same_direction"] = np.sign(fam["HG_mean_log2FC"]) == np.sign(fam["ISLET_mean_effect"])
fam["combined_rank"] = (
    -np.log10(fam["HG_min_pvalue"].clip(lower=1e-300))
    -np.log10(fam["ISLET_min_pvalue"].clip(lower=1e-300))
)
fam = fam.sort_values(["same_direction","combined_rank"], ascending=[False,False])

fam.to_csv(
    os.path.join(OUT, "miRNA_family_recurrence_HG_vs_islet.tsv"),
    sep="\t", index=False
)

# ------------------------------------------------------------
# 4. Focused recurring miRNAs
# ------------------------------------------------------------

print("[4/6] Building focused recurring-miRNA table...")

focus_names = ["miR-486","miR-34","miR-17","miR-18","miR-223","miR-193","miR-29","miR-101"]

def focus_match(df, col):
    mask = np.zeros(len(df), dtype=bool)
    for n in focus_names:
        mask |= df[col].astype(str).str.contains(n, case=False, regex=False).values
    return df.loc[mask].copy()

hg_focus = focus_match(hg, "feature")
islet_focus = focus_match(islet, "feature_islet")

hg_focus.to_csv(os.path.join(OUT, "focused_HG_EV_miRNAs.tsv"), sep="\t", index=False)
islet_focus.to_csv(os.path.join(OUT, "focused_islet_EV_miRNAs.tsv"), sep="\t", index=False)

# ------------------------------------------------------------
# 5. Islet tRNA family summary
# ------------------------------------------------------------

print("[5/6] Adding corrected islet tRNA-family results...")

trna_fam = read_tsv(os.path.join(ISLET_4_DIR, "tRNA_family_paired_VSD.tsv"))
trna_aa = read_tsv(os.path.join(ISLET_4_DIR, "tRNA_amino_acid_paired_VSD.tsv"))

if trna_fam is not None:
    trna_fam.to_csv(os.path.join(OUT, "islet_tRNA_family_summary.tsv"), sep="\t", index=False)
if trna_aa is not None:
    trna_aa.to_csv(os.path.join(OUT, "islet_tRNA_amino_acid_summary.tsv"), sep="\t", index=False)

# ------------------------------------------------------------
# 6. Human-readable integrated summary
# ------------------------------------------------------------

print("[6/6] Writing integrated summary...")

summary_rows = []

summary_rows.append({
    "finding":"Cross-stress exact miRNA overlap",
    "value":len(exact),
    "interpretation":"Number of miRNA entries matched exactly between high-glucose macrophage EVs and cytokine-stressed islet EVs."
})

if len(exact):
    summary_rows.append({
        "finding":"Exact-overlap same-direction fraction",
        "value":float(exact["same_direction"].mean()),
        "interpretation":"Fraction of exact overlapping miRNAs moving in the same direction across the two stress paradigms."
    })

summary_rows.append({
    "finding":"Cross-stress miRNA family overlap",
    "value":len(fam),
    "interpretation":"Number of miRNA families represented in both datasets."
})

if len(fam):
    summary_rows.append({
        "finding":"Family-overlap same-direction fraction",
        "value":float(fam["same_direction"].mean()),
        "interpretation":"Fraction of shared miRNA families moving in the same direction."
    })

# Explicit miR-486 readout
mir486_exact = exact[
    exact["norm_name"].astype(str).str.contains("486", case=False, regex=False)
].copy()

if len(mir486_exact):
    for _, r in mir486_exact.iterrows():
        summary_rows.append({
            "finding":"miR-486 recurrence",
            "value":f'HG {r["HG_log2FC"]:.3f}; islet {r["ISLET_effect"]:.3f}',
            "interpretation":f'Same direction={bool(r["same_direction"])}; HG p={r["HG_pvalue"]:.3g}; islet p={r["ISLET_pvalue"]:.3g}.'
        })

summary = pd.DataFrame(summary_rows)
summary.to_csv(os.path.join(OUT, "cross_dataset_summary.tsv"), sep="\t", index=False)

# Excel package
with pd.ExcelWriter(os.path.join(OUT, "Cross_Dataset_EV_Integration.xlsx"), engine="openpyxl") as w:
    summary.to_excel(w, sheet_name="Summary", index=False)
    exact.head(1000).to_excel(w, sheet_name="Exact_miRNA_overlap", index=False)
    fam.head(1000).to_excel(w, sheet_name="miRNA_family_overlap", index=False)
    hg_focus.to_excel(w, sheet_name="Focused_HG_miRNAs", index=False)
    islet_focus.to_excel(w, sheet_name="Focused_islet_miRNAs", index=False)
    if trna_fam is not None:
        trna_fam.to_excel(w, sheet_name="Islet_tRNA_family", index=False)
    if trna_aa is not None:
        trna_aa.to_excel(w, sheet_name="Islet_tRNA_aminoacid", index=False)

print("\n==============================================")
print("CROSS-DATASET EV INTEGRATION COMPLETE")
print("==============================================")
print("Exact overlapping miRNAs:", len(exact))
if len(exact):
    print("Exact same-direction fraction:", round(float(exact["same_direction"].mean()),3))
print("Shared miRNA families:", len(fam))
if len(fam):
    print("Family same-direction fraction:", round(float(fam["same_direction"].mean()),3))
print("\nTop exact recurrent miRNAs:")
if len(exact):
    cols=["feature","feature_islet","HG_log2FC","HG_pvalue","ISLET_effect","ISLET_pvalue","ISLET_consistency","same_direction"]
    print(exact[cols].head(20).to_string(index=False))
print("\nOutput:", OUT)
