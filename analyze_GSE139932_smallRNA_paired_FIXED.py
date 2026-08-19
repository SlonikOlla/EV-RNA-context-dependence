import os, re, sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt

RAW_FILE="Supplementary Table S7 - Raw counts of small noncoding RNAs.xlsx"
VSD_FILE="Supplementary Table S8 - vsd counts of small noncoding RNAs.xlsx"
OUT="results_GSE139932_smallRNA_paired"
os.makedirs(OUT,exist_ok=True)

CLASSES={
 "miRNA":("S7a. miRNA raw counts","S8a. miRNA vsd counts"),
 "piRNA":("S7b. piRNA raw counts","S8b. piRNA vsd counts"),
 "snoRNA":("S7c. snoRNA raw counts","S8c. snoRNA vsd counts"),
 "tRNA":("S7d. tRNA raw counts","S8d. tRNA vsd counts")
}

def bh(p):
    p=np.asarray(p,float); p=np.where(np.isfinite(p),p,1.0); n=len(p)
    o=np.argsort(p); r=p[o]; q=r*n/np.arange(1,n+1)
    q=np.minimum.accumulate(q[::-1])[::-1]; q=np.minimum(q,1)
    z=np.empty(n); z[o]=q; return z

def read_sheet(path,sheet):
    # first row is title, second row contains actual headers
    d=pd.read_excel(path,sheet_name=sheet,header=1)
    d=d.dropna(axis=1,how="all").dropna(axis=0,how="all")
    d=d.rename(columns={d.columns[0]:"feature"})
    d["feature"]=d["feature"].astype(str)
    for c in d.columns[1:]:
        d[c]=pd.to_numeric(d[c],errors="coerce")
    return d.set_index("feature")

def sample_meta(cols):
    rows=[]
    for c in cols:
        s=str(c); lo=s.lower()
        if "cyto" in lo: g="CYTOKINE"
        elif "ctrl" in lo: g="CONTROL"
        else: g=None
        m=re.search(r'SAMN(\d+)',s,re.I)
        donor=m.group(1) if m else None
        rows.append([s,g,donor])
    return pd.DataFrame(rows,columns=["sample","group","donor"])

def paired_test(vsd, meta):
    donors = sorted(set(meta.loc[meta["group"]=="CONTROL","donor"]) & set(meta.loc[meta["group"]=="CYTOKINE","donor"]))
    rows = []
    for feat in vsd.index:
        ctrl, cyto, diffs = [], [], []
        for d in donors:
            c = meta.loc[(meta["donor"]==d) & (meta["group"]=="CONTROL"), "sample"].tolist()
            tr = meta.loc[(meta["donor"]==d) & (meta["group"]=="CYTOKINE"), "sample"].tolist()
            if c and tr:
                cv, tv = float(vsd.loc[feat,c[0]]), float(vsd.loc[feat,tr[0]])
                if np.isfinite(cv) and np.isfinite(tv):
                    ctrl.append(cv); cyto.append(tv); diffs.append(tv-cv)
        if len(diffs) >= 3:
            tt,pv = stats.ttest_rel(cyto,ctrl,nan_policy="omit")
            md=np.mean(diffs)
            cons=np.mean(np.sign(diffs)==np.sign(md)) if md != 0 else np.nan
            rows.append([feat,len(diffs),md,np.median(diffs),cons,pv,np.mean(cyto),np.mean(ctrl)])
    out=pd.DataFrame(rows,columns=["feature","n_pairs","mean_paired_effect","median_paired_effect","direction_consistency","pvalue","mean_cytokine","mean_control"])
    if len(out):
        out["FDR"]=bh(out["pvalue"].values)
        out=out.sort_values(["FDR","pvalue"])
    return out

allres={}; summaries=[]; metas=[]
for cls,(rs,vs) in CLASSES.items():
    print(f"\n[{cls}] loading...")
    raw=read_sheet(RAW_FILE,rs)
    vst=read_sheet(VSD_FILE,vs)
    meta=sample_meta(vst.columns)
    meta["RNA_class"]=cls
    metas.append(meta)
    print(meta.to_string(index=False))
    if meta["group"].isna().any() or meta["donor"].isna().any():
        sys.exit(f"Could not safely infer all {cls} samples.")
    donors=set(meta.loc[meta["group"]=="CONTROL","donor"])&set(meta.loc[meta["group"]=="CYTOKINE","donor"])
    print("Matched pairs:",len(donors))
    if len(donors)!=10:
        print("WARNING: expected 10 matched pairs.")
    res=paired_test(vst,meta)
    allres[cls]=res
    res.to_csv(os.path.join(OUT,f"{cls}_paired_results.tsv"),sep="\t",index=False)
    summaries.append([cls,len(res),len(donors),int((res.FDR<.05).sum()),
                      int((res.pvalue<.05).sum()),
                      int(((res.pvalue<.05)&(res.direction_consistency>=.8)).sum())])
    print("tested",len(res),"FDR<0.05",int((res.FDR<.05).sum()),
          "nominal P<0.05",int((res.pvalue<.05).sum()))

summary=pd.DataFrame(summaries,columns=["RNA_class","features_tested","matched_pairs",
                                        "FDR05","nominal_P05","P05_and_consistency_ge80pct"])
pd.concat(metas).to_csv(os.path.join(OUT,"sample_metadata_all_classes.tsv"),sep="\t",index=False)
summary.to_csv(os.path.join(OUT,"smallRNA_class_summary.tsv"),sep="\t",index=False)

# miRNA-focused output
mir=allres["miRNA"].copy()
mir["abs_effect"]=mir.mean_paired_effect.abs()
mir["robust_nominal"]=(mir.pvalue<.05)&(mir.direction_consistency>=.8)
mir=mir.sort_values(["FDR","pvalue"])
mir.to_csv(os.path.join(OUT,"miRNA_ranked_with_consistency.tsv"),sep="\t",index=False)

# Top consistent signals across classes
combined=[]
for cls,res in allres.items():
    x=res.copy(); x.insert(0,"RNA_class",cls)
    combined.append(x)
comb=pd.concat(combined,ignore_index=True)
rob=comb[(comb.pvalue<.05)&(comb.direction_consistency>=.8)].sort_values(["FDR","pvalue"])
rob.to_csv(os.path.join(OUT,"robust_nominal_smallRNA_candidates.tsv"),sep="\t",index=False)

# PCA for each class
for cls,(rs,vs) in CLASSES.items():
    vst=read_sheet(VSD_FILE,vs)
    meta=sample_meta(vst.columns)
    X=vst.T.values.astype(float)
    X=X-X.mean(axis=0,keepdims=True)
    X=np.nan_to_num(X)
    U,S,VT=np.linalg.svd(X,full_matrices=False)
    sc=U[:,:2]*S[:2]
    expl=(S**2)/np.sum(S**2)
    pca=pd.DataFrame({"sample":vst.columns,"PC1":sc[:,0],"PC2":sc[:,1]})
    pca=pca.merge(meta,on="sample")
    pca.to_csv(os.path.join(OUT,f"{cls}_PCA_scores.tsv"),sep="\t",index=False)
    plt.figure(figsize=(7,5))
    for g in ["CONTROL","CYTOKINE"]:
        q=pca[pca["group"]==g]
        plt.scatter(q.PC1,q.PC2,label=g,s=55)
    plt.xlabel(f"PC1 ({expl[0]*100:.1f}%)")
    plt.ylabel(f"PC2 ({expl[1]*100:.1f}%)")
    plt.title(f"{cls}: pancreatic-islet EV small RNA")
    plt.legend(); plt.tight_layout()
    plt.savefig(os.path.join(OUT,f"{cls}_PCA.png"),dpi=220); plt.close()

# Volcano plots
for cls,res in allres.items():
    v=res.copy()
    v["mlog10FDR"]=-np.log10(v.FDR.clip(lower=1e-300))
    plt.figure(figsize=(7,5))
    plt.scatter(v.mean_paired_effect,v.mlog10FDR,s=14,alpha=.5)
    plt.axhline(-np.log10(.05),linewidth=1)
    plt.xlabel("Mean paired VSD effect (cytokine - control)")
    plt.ylabel("-log10 FDR")
    plt.title(f"{cls}: paired cytokine effect in islet EVs")
    plt.tight_layout()
    plt.savefig(os.path.join(OUT,f"{cls}_volcano.png"),dpi=220); plt.close()

# Excel user-facing package
with pd.ExcelWriter(os.path.join(OUT,"GSE139932_smallRNA_paired_summary.xlsx"),engine="openpyxl") as w:
    summary.to_excel(w,"Summary",index=False)
    mir.head(1000).to_excel(w,"miRNA",index=False)
    allres["piRNA"].head(1000).to_excel(w,"piRNA",index=False)
    allres["snoRNA"].head(1000).to_excel(w,"snoRNA",index=False)
    allres["tRNA"].head(1000).to_excel(w,"tRNA",index=False)
    rob.head(2000).to_excel(w,"Robust_candidates",index=False)

print("\n==============================================")
print("GSE139932 SMALL-RNA PAIRED ANALYSIS COMPLETE")
print("==============================================")
print(summary.to_string(index=False))
print("\nResults:",os.path.abspath(OUT))
print("Zip this folder and upload it here.")
