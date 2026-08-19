import os, re
import numpy as np
import pandas as pd

BASE = r"C:\IGOR\Papers\Exosomes"
INTEGRATION = os.path.join(BASE, "Cross_Dataset_EV_Stress_State_Integration")
OUT = os.path.join(BASE, "EV_Stress_vs_CellOrigin_Robustness")
os.makedirs(OUT, exist_ok=True)

MIR = os.path.join(INTEGRATION, "canonical_miRNA_stress_state_matrix.tsv")
MOD = os.path.join(INTEGRATION, "functional_module_stress_state_matrix.tsv")

def load(path):
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    return pd.read_csv(path, sep="\t")

print("[1/5] Loading integrated matrices...")
mir = load(MIR)
mod = load(MOD)

# Experimental-design audit: only combinations actually represented by the
# integrated analysis are declared here.
design = pd.DataFrame([
    ["GSE128927", "human", "senescence model", "senescence", "EV small RNA", "miRNA"],
    ["GSE139932", "human", "pancreatic islet", "cytokine exposure", "EV small RNA", "miRNA"],
    ["GSE162958", "mouse", "macrophage", "high glucose", "EV small RNA", "miRNA"],
    ["GSE180708", "human", "macrophage", "inflammatory stimulation", "EV RNA", "functional modules"],
    ["GSE139932", "human", "pancreatic islet", "cytokine exposure", "EV long RNA", "functional modules"],
    ["GSE162961", "mouse", "macrophage recipient", "high-glucose EV exposure", "recipient transcriptome", "functional modules"],
], columns=["dataset","species","cell_system","perturbation","measurement","analysis_layer"])

# Identifiability: full stress x cell separation requires repeated stresses
# across cells and/or repeated cells across stresses in the SAME analysis layer.
def identifiability(d):
    rows=[]
    for layer,g in d.groupby("analysis_layer"):
        cells=g["cell_system"].nunique()
        stresses=g["perturbation"].nunique()
        repeated_cells=(g.groupby("cell_system")["perturbation"].nunique()>1).sum()
        repeated_stresses=(g.groupby("perturbation")["cell_system"].nunique()>1).sum()
        crossed = repeated_cells>0 and repeated_stresses>0
        rows.append([layer,len(g),cells,stresses,repeated_cells,repeated_stresses,crossed])
    return pd.DataFrame(rows,columns=[
        "analysis_layer","n_dataset_rows","n_cell_systems","n_perturbations",
        "cell_systems_with_multiple_perturbations",
        "perturbations_seen_in_multiple_cell_systems",
        "fully_crossed_stress_x_cell_design"
    ])

ident = identifiability(design)

print("[2/5] Quantifying miRNA effect-vector similarities...")
effect_cols = ["senescence_effect","islet_effect","HG_effect"]
labels = ["Senescence","Cytokine_islet","High_glucose_macrophage"]

pair_rows=[]
for i in range(len(effect_cols)):
    for j in range(i+1,len(effect_cols)):
        a,b=effect_cols[i],effect_cols[j]
        z=mir[[a,b]].apply(pd.to_numeric,errors="coerce").dropna()
        if len(z)>=3:
            pear=z[a].corr(z[b],method="pearson")
            spear=z[a].corr(z[b],method="spearman")
            sign=np.mean(np.sign(z[a])==np.sign(z[b]))
        else:
            pear=spear=sign=np.nan
        pair_rows.append([labels[i],labels[j],len(z),pear,spear,sign])

mir_sim=pd.DataFrame(pair_rows,columns=[
    "system_A","system_B","n_shared_miRNAs","pearson_effect_correlation",
    "spearman_effect_correlation","same_direction_fraction"
])

print("[3/5] Quantifying functional-module similarities...")
module_specs = [
    ("Inflammatory_macrophage_EV","inflammatory_EV_median_effect"),
    ("Cytokine_islet_longRNA","islet_longRNA_effect"),
    ("High_glucose_EV_recipient","HG_recipient_effect"),
]
mod_rows=[]
for i in range(len(module_specs)):
    for j in range(i+1,len(module_specs)):
        la,a=module_specs[i]; lb,b=module_specs[j]
        if a not in mod.columns or b not in mod.columns:
            mod_rows.append([la,lb,0,np.nan,np.nan,np.nan]); continue
        z=mod[[a,b]].apply(pd.to_numeric,errors="coerce").dropna()
        if len(z)>=3:
            pear=z[a].corr(z[b],method="pearson")
            spear=z[a].corr(z[b],method="spearman")
            sign=np.mean(np.sign(z[a])==np.sign(z[b]))
        else:
            pear=spear=sign=np.nan
        mod_rows.append([la,lb,len(z),pear,spear,sign])

mod_sim=pd.DataFrame(mod_rows,columns=[
    "system_A","system_B","n_shared_modules","pearson_effect_correlation",
    "spearman_effect_correlation","same_direction_fraction"
])

print("[4/5] Creating conservative inference table...")
# This is intentionally rule-based: no attempt to estimate variance components
# when the design is not crossed.
fully_crossed = bool(ident["fully_crossed_stress_x_cell_design"].all()) if len(ident) else False
inference = pd.DataFrame([
    ["Can stress and cell-of-origin effects be independently estimated?",
     "YES" if fully_crossed else "NO",
     "A crossed design requires the same perturbation in multiple cell types and multiple perturbations within the same cell type at a comparable molecular layer."],
    ["Can we test whether exact miRNA responses recur across available systems?",
     "YES",
     "Effect-vector correlation and directional concordance can be measured for miRNAs shared between datasets."],
    ["Can we compare convergence at functional-module level?",
     "YES_WITH_CAUTION",
     "Module-level comparison reduces feature/platform mismatch, but the datasets still differ in species, cell system and measurement context."],
    ["Can observed between-dataset differences be attributed uniquely to stress identity?",
     "NO",
     "Stress, source cell, species and platform are partly confounded in the current collection."]
], columns=["question","answer","reason"])

print("[5/5] Writing outputs...")
design.to_csv(os.path.join(OUT,"experimental_design_audit.tsv"),sep="\t",index=False)
ident.to_csv(os.path.join(OUT,"stress_cell_identifiability.tsv"),sep="\t",index=False)
mir_sim.to_csv(os.path.join(OUT,"miRNA_effect_similarity.tsv"),sep="\t",index=False)
mod_sim.to_csv(os.path.join(OUT,"functional_module_similarity.tsv"),sep="\t",index=False)
inference.to_csv(os.path.join(OUT,"conservative_inference.tsv"),sep="\t",index=False)

with pd.ExcelWriter(os.path.join(OUT,"EV_Stress_vs_CellOrigin_Robustness.xlsx"),engine="openpyxl") as w:
    inference.to_excel(w,sheet_name="Conclusions",index=False)
    design.to_excel(w,sheet_name="Design_audit",index=False)
    ident.to_excel(w,sheet_name="Identifiability",index=False)
    mir_sim.to_excel(w,sheet_name="miRNA_similarity",index=False)
    mod_sim.to_excel(w,sheet_name="Module_similarity",index=False)

print("\n================================================")
print("STRESS-vs-CELL-ORIGIN ROBUSTNESS ANALYSIS DONE")
print("================================================")
print("\nIDENTIFIABILITY:")
print(ident.to_string(index=False))
print("\nmiRNA EFFECT SIMILARITY:")
print(mir_sim.to_string(index=False))
print("\nMODULE EFFECT SIMILARITY:")
print(mod_sim.to_string(index=False))
print("\nCONSERVATIVE INFERENCE:")
print(inference[["question","answer"]].to_string(index=False))
print("\nOutput:", OUT)
print("Zip this folder and upload it here.")
