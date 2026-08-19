import os, glob, re
import numpy as np
import pandas as pd

BASE = r"C:\IGOR\Papers\Exosomes"
OUT = os.path.join(BASE, "Cross_Dataset_EV_Integration_v2")
os.makedirs(OUT, exist_ok=True)

def read_any(path):
    try:
        if path.lower().endswith(".xlsx"):
            return pd.read_excel(path)
        return pd.read_csv(path, sep="\t", compression="infer")
    except Exception:
        return None

def find_files(keywords):
    hits=[]
    for root, dirs, files in os.walk(BASE):
        # avoid recursively reading our integration output folders
        if "Cross_Dataset" in root:
            continue
        for f in files:
            lo=f.lower()
            if any(k.lower() in lo for k in keywords) and lo.endswith((".tsv",".txt",".csv",".xlsx",".gz")):
                hits.append(os.path.join(root,f))
    return hits

def first_col(df, terms):
    for c in df.columns:
        s=str(c).lower()
        if any(t in s for t in terms):
            return c
    return None

print("[1/5] Discovering GSE180708 result files...")
hits=find_files(["gse180708","gene_set","pathway","inflammatory_senescence","ev_gene_stats"])
manifest=[]
for p in hits:
    manifest.append([p,os.path.getsize(p)])
pd.DataFrame(manifest,columns=["path","bytes"]).to_csv(os.path.join(OUT,"discovered_candidate_files.tsv"),sep="\t",index=False)
print("Candidate files:",len(hits))

print("[2/5] Inspecting candidate tables...")
inspect=[]
usable=[]
for p in hits:
    df=read_any(p)
    if df is None or df.empty: continue
    cols=" | ".join(map(str,df.columns))
    inspect.append([p,len(df),cols])
    if ("180708" in p.lower() or "ev_gene_stats" in p.lower() or "inflammatory_senescence" in p.lower()):
        usable.append((p,df))
pd.DataFrame(inspect,columns=["path","rows","columns"]).to_csv(os.path.join(OUT,"candidate_table_inventory.tsv"),sep="\t",index=False)

# Gene modules for a transparent gene-level reconstruction if no precomputed pathway table exists.
MODULES={
"CYTOKINE_CHEMOKINE":["IL1B","IL6","TNF","CXCL8","CXCL10","CCL2","CCL3","CCL4","CCL5"],
"INFLAMMASOME":["NLRP3","PYCARD","CASP1","IL1B","IL18","GSDMD"],
"INTERFERON":["IFIT1","IFIT2","IFIT3","ISG15","MX1","OAS1","OAS2","STAT1","IRF7"],
"NFKB":["NFKB1","RELA","NFKBIA","TNFAIP3","IKBKB"],
"SASP":["IL6","IL1B","CXCL8","CCL2","MMP3","MMP9","SERPINE1","IGFBP7"],
"SENESCENCE":["CDKN1A","CDKN2A","TP53","SERPINE1","GLB1","LMNB1"],
"OXIDATIVE_STRESS":["NFE2L2","HMOX1","NQO1","SOD1","SOD2","CAT","GPX1","GCLC"],
}

print("[3/5] Recovering GSE180708 module evidence...")
evidence=[]
# First prefer precomputed pathway/gene-set tables.
for p,df in usable:
    modcol=first_col(df,["gene_set","pathway","module","signature"])
    effcol=first_col(df,["score_change","effect","delta","estimate","log2fc"])
    pcol=first_col(df,["pvalue","p_value","p.value"])
    fdrcol=first_col(df,["fdr","padj","adj"])
    if modcol is not None and effcol is not None:
        for _,r in df.iterrows():
            evidence.append(["GSE180708",os.path.basename(p),str(r[modcol]),
                             pd.to_numeric(r[effcol],errors="coerce"),
                             pd.to_numeric(r[pcol],errors="coerce") if pcol else np.nan,
                             pd.to_numeric(r[fdrcol],errors="coerce") if fdrcol else np.nan,
                             "precomputed_module"])
if not evidence:
    # Reconstruct module summaries from the most informative gene-level table.
    candidates=[]
    for p,df in usable:
        gene=first_col(df,["gene_symbol","symbol","gene"])
        eff=first_col(df,["log2fc","effect","estimate","delta"])
        pcol=first_col(df,["pvalue","p_value","p.value"])
        if gene is not None and eff is not None:
            candidates.append((len(df),p,df,gene,eff,pcol))
    if candidates:
        _,p,df,gene,eff,pcol=max(candidates,key=lambda x:x[0])
        d=df.copy()
        d["_gene"]=d[gene].astype(str).str.upper()
        d["_effect"]=pd.to_numeric(d[eff],errors="coerce")
        for mod,genes in MODULES.items():
            q=d[d["_gene"].isin(genes)].dropna(subset=["_effect"])
            if len(q):
                evidence.append(["GSE180708",os.path.basename(p),mod,
                                 q["_effect"].mean(),np.nan,np.nan,
                                 "reconstructed_gene_mean_n="+str(len(q))])

ev180=pd.DataFrame(evidence,columns=["dataset","source_file","module","effect","pvalue","FDR","evidence_type"])
ev180.to_csv(os.path.join(OUT,"GSE180708_recovered_module_evidence.tsv"),sep="\t",index=False)

print("[4/5] Importing prior integration without misclassifying tRNA as pathway evidence...")
old=os.path.join(BASE,"Cross_Dataset_Functional_Modules","functional_module_evidence_long.tsv")
prior=read_any(old) if os.path.exists(old) else None
if prior is None:
    prior=pd.DataFrame()
else:
    # Keep only actual pathway-score layers for the functional comparison.
    layer=prior["layer"].astype(str).str.lower() if "layer" in prior else pd.Series("",index=prior.index)
    prior=prior[layer.str.contains("pathway")].copy()
    if "dataset" in prior:
        prior=prior[prior["dataset"]!="GSE180708"]

# harmonize
if len(prior):
    keep=[]
    for _,r in prior.iterrows():
        keep.append([r.get("dataset"),r.get("source_file",""),r.get("module"),
                     r.get("effect",np.nan),r.get("pvalue",np.nan),r.get("FDR",np.nan),
                     "prior_pathway_score"])
    prior2=pd.DataFrame(keep,columns=ev180.columns)
else:
    prior2=pd.DataFrame(columns=ev180.columns)

combined=pd.concat([ev180,prior2],ignore_index=True)
combined["module"]=combined["module"].astype(str).str.upper().str.replace(" ","_",regex=False)
combined.to_csv(os.path.join(OUT,"three_system_functional_evidence.tsv"),sep="\t",index=False)

# Separate non-pathway small-RNA evidence, explicitly labeled.
small=os.path.join(BASE,"Pancreatic_Islet_EV","results_GSE139932_smallRNA_paired","smallRNA_class_summary.tsv")
sm=read_any(small) if os.path.exists(small) else None
if sm is not None:
    sm.to_csv(os.path.join(OUT,"islet_smallRNA_feature_level_evidence_SEPARATE.tsv"),sep="\t",index=False)

print("[5/5] Building comparison matrix...")
mat=combined.pivot_table(index="module",columns="dataset",values="effect",aggfunc="mean")
mat.to_csv(os.path.join(OUT,"three_system_module_effect_matrix.tsv"),sep="\t")

shared=[]
for mod,row in mat.iterrows():
    vals=row.dropna()
    if len(vals)>=2:
        signs=np.sign(vals.values)
        shared.append([mod,len(vals),bool(np.all(signs==signs[0])),
                       "; ".join(f"{k}={v:.4g}" for k,v in vals.items())])
shared=pd.DataFrame(shared,columns=["module","datasets_present","same_direction","effects"])
shared.to_csv(os.path.join(OUT,"shared_module_direction_summary.tsv"),sep="\t",index=False)

with pd.ExcelWriter(os.path.join(OUT,"Cross_Dataset_EV_Integration_v2.xlsx"),engine="openpyxl") as w:
    ev180.to_excel(w,sheet_name="GSE180708_recovered",index=False)
    combined.to_excel(w,sheet_name="Functional_evidence",index=False)
    mat.reset_index().to_excel(w,sheet_name="Effect_matrix",index=False)
    shared.to_excel(w,sheet_name="Shared_modules",index=False)
    if sm is not None:
        sm.to_excel(w,sheet_name="SmallRNA_separate",index=False)

print("\n================================================")
print("CROSS-DATASET INTEGRATION V2 COMPLETE")
print("================================================")
print("Recovered GSE180708 module rows:",len(ev180))
print("Datasets in functional matrix:",sorted(combined.dataset.dropna().unique().tolist()))
print("Shared modules:",len(shared))
if len(shared):
    print(shared.to_string(index=False))
print("\nOutput:",OUT)
print("Please zip this folder and upload it.")
