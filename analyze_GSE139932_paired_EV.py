import os, re, sys, subprocess, importlib.util
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt

RAW_FILE = "GSE139932_Rawcounts_mRNAs_and_lncRNAs.xlsx"
VSD_FILE = "GSE139932_vsdcounts_mRNAs_and_lncRNAs.xlsx"
OUTDIR = "results_GSE139932_paired_EV"
os.makedirs(OUTDIR, exist_ok=True)

GENESETS = {
 "CYTOKINE_CHEMOKINE":["IL1A","IL1B","IL6","IL10","IL18","TNF","IFNB1","TGFB1","CCL2","CCL3","CCL4","CCL5","CXCL1","CXCL2","CXCL3","CXCL9","CXCL10"],
 "INFLAMMASOME":["NLRP3","PYCARD","CASP1","CASP4","CASP5","GSDMD","AIM2","NLRC4","IL1B","IL18"],
 "INTERFERON":["IFNB1","STAT1","STAT2","IRF3","IRF7","ISG15","IFIT1","IFIT2","IFIT3","MX1","MX2","OAS1","OAS2","OAS3"],
 "NFKB":["NFKB1","NFKB2","RELA","RELB","NFKBIA","NFKBIE","TNFAIP3","TRAF1","TRAF2","TRAF6","ICAM1","TNF","IL1B"],
 "SASP":["IL1A","IL1B","IL6","CCL2","CCL5","CXCL1","CXCL2","CXCL3","MMP3","MMP9","MMP10","SERPINE1","IGFBP3","IGFBP4","IGFBP7","GDF15"],
 "SENESCENCE":["CDKN1A","CDKN2A","TP53","RB1","SERPINE1","GLB1","GDF15","IGFBP7"],
 "OXIDATIVE_STRESS":["NFE2L2","KEAP1","HMOX1","NQO1","SOD1","SOD2","CAT","GPX1","GPX4","GCLC","GCLM","TXN","TXNRD1","PRDX1","PRDX2","PRDX3","NOX1","NOX4"],
 "PRIOR_EV_CORE":["CASP4","IFIT2","IL1A","IL1B","NFKBIA","NLRP3","OAS1","RELB","TNFAIP3","CCL3","CCL5","CXCL1","CXCL2","IFIT3","IGFBP3","ISG15","MMP9","TNF","CDKN1A","NFKB1","OAS2","OAS3","STAT1"]
}

def bh(p):
    p=np.asarray(p,float); p=np.where(np.isfinite(p),p,1.0); n=len(p)
    o=np.argsort(p); r=p[o]; q=r*n/np.arange(1,n+1)
    q=np.minimum.accumulate(q[::-1])[::-1]; q=np.minimum(q,1)
    z=np.empty(n); z[o]=q; return z

def inspect_excel(path):
    x=pd.ExcelFile(path)
    print(path, "sheets:", x.sheet_names)
    for s in x.sheet_names:
        d=pd.read_excel(path,sheet_name=s,nrows=5)
        print(" sheet",s,"columns:",list(d.columns)[:20])
    return x.sheet_names

def load_best_sheet(path):
    xl=pd.ExcelFile(path)
    best=None
    for s in xl.sheet_names:
        d=pd.read_excel(path,sheet_name=s)
        if best is None or (d.shape[0]*d.shape[1] > best.shape[0]*best.shape[1]):
            best=d
    return best

def identify_feature_col(df):
    candidates=["gene","genes","gene_symbol","symbol","Gene","Gene.symbol","external_gene_name",
                "ensembl_gene_id","gene_id","ID","id"]
    for c in candidates:
        if c in df.columns: return c
    return df.columns[0]

def classify_samples(cols):
    info=[]
    for c in cols:
        s=str(c)
        lo=s.lower()
        # Broad labels for cytokine treated vs control
        if any(k in lo for k in ["cytok","treated","treat","il1","ifn","stim"]):
            group="CYTOKINE"
        elif any(k in lo for k in ["ctrl","control","untreated","unstim","vehicle"]):
            group="CONTROL"
        else:
            group=None
        nums=re.findall(r'\d+',s)
        donor=nums[0] if nums else None
        info.append([c,group,donor])
    return pd.DataFrame(info,columns=["sample","group","donor"])

def paired_feature_tests(expr, meta):
    rows=[]
    ct=meta[meta.group=="CYTOKINE"]; co=meta[meta.group=="CONTROL"]
    donors=sorted(set(ct.donor.dropna()) & set(co.donor.dropna()))
    for feat in expr.index:
        diffs=[]; cvals=[]; tvals=[]
        for d in donors:
            a=ct.loc[ct.donor==d,"sample"].tolist()
            b=co.loc[co.donor==d,"sample"].tolist()
            if a and b:
                tv=float(np.nanmean(expr.loc[feat,a].astype(float)))
                cv=float(np.nanmean(expr.loc[feat,b].astype(float)))
                diffs.append(tv-cv); tvals.append(tv); cvals.append(cv)
        if len(diffs)>=3:
            tt,p=stats.ttest_rel(tvals,cvals,nan_policy="omit")
            rows.append([feat,len(diffs),np.mean(diffs),p,np.mean(tvals),np.mean(cvals)])
    out=pd.DataFrame(rows,columns=["feature","n_pairs","effect_treated_minus_control","pvalue","mean_treated","mean_control"])
    if len(out): out["FDR"]=bh(out.pvalue)
    return out.sort_values(["FDR","pvalue"]) if len(out) else out

print("[1/8] Inspecting workbooks...")
inspect_excel(RAW_FILE); inspect_excel(VSD_FILE)

raw=load_best_sheet(RAW_FILE)
vsd=load_best_sheet(VSD_FILE)
rf=identify_feature_col(raw); vf=identify_feature_col(vsd)
print("Raw feature column:",rf,"shape",raw.shape)
print("VSD feature column:",vf,"shape",vsd.shape)

raw=raw.set_index(rf)
vsd=vsd.set_index(vf)
raw=raw.apply(pd.to_numeric,errors="coerce")
vsd=vsd.apply(pd.to_numeric,errors="coerce")
raw=raw.loc[:,raw.notna().sum()>0]
vsd=vsd.loc[:,vsd.notna().sum()>0]

meta=classify_samples(vsd.columns)
print("\n[2/8] Inferred sample metadata:")
print(meta.to_string(index=False))
meta.to_csv(os.path.join(OUTDIR,"inferred_sample_metadata.tsv"),sep="\t",index=False)

if meta.group.notna().sum()<6 or set(meta.group.dropna())!={"CYTOKINE","CONTROL"}:
    print("\nERROR: sample names were not safely recognized.")
    print("Upload/paste the printed columns so grouping can be fixed without guessing.")
    sys.exit(2)

# If donor IDs were not inferable but exactly 5+5, pair by within-group order only as fallback warning
if len(set(meta[meta.group=="CYTOKINE"].donor.dropna()) & set(meta[meta.group=="CONTROL"].donor.dropna())) < 3:
    ct=meta.index[meta.group=="CYTOKINE"].tolist()
    co=meta.index[meta.group=="CONTROL"].tolist()
    if len(ct)==len(co):
        print("WARNING: donor IDs not encoded clearly; pairing samples by within-group order.")
        for i,(a,b) in enumerate(zip(ct,co),1):
            meta.loc[a,"donor"]=str(i); meta.loc[b,"donor"]=str(i)
    else:
        sys.exit("Could not infer donor pairing safely.")

print("\n[3/8] Paired differential analysis on VSD values...")
de=paired_feature_tests(vsd,meta)
de.to_csv(os.path.join(OUTDIR,"paired_VSD_differential_results.tsv"),sep="\t",index=False)
print("Features tested:",len(de),"FDR<0.05:",int((de.FDR<0.05).sum()) if len(de) else 0)

# Extract a usable symbol from feature labels; supports symbols, ENSG|SYMBOL, SYMBOL|...
def symbol_from_feature(x):
    s=str(x)
    parts=re.split(r'[|;,\s]+',s)
    for p in parts:
        if re.fullmatch(r'[A-Za-z][A-Za-z0-9\-\.]{1,20}',p) and not p.upper().startswith(("ENSG","ENST")):
            return p.upper()
    return s.upper()

de["gene_symbol"]=de["feature"].map(symbol_from_feature)
de.to_csv(os.path.join(OUTDIR,"paired_VSD_differential_results_with_symbols.tsv"),sep="\t",index=False)

print("\n[4/8] Fixed inflammatory/EV gene-set analysis...")
# collapse VSD to symbol
tmp=vsd.copy()
tmp["gene_symbol"]=[symbol_from_feature(x) for x in tmp.index]
gexpr=tmp.groupby("gene_symbol").mean(numeric_only=True)
z=gexpr.sub(gexpr.mean(axis=1),axis=0)
z=z.div(gexpr.std(axis=1).replace(0,np.nan),axis=0)

score_rows=[]
for _,r in meta.dropna(subset=["group","donor"]).iterrows():
    row={"sample":r["sample"],"group":r["group"],"donor":r["donor"]}
    for name,genes in GENESETS.items():
        av=[g for g in genes if g in z.index]
        row[name]=z.loc[av,r["sample"]].mean() if av else np.nan
        row[name+"_n"]=len(av)
    score_rows.append(row)
scores=pd.DataFrame(score_rows)
scores.to_csv(os.path.join(OUTDIR,"EV_signature_scores_by_sample.tsv"),sep="\t",index=False)

tests=[]
for name in GENESETS:
    sub=scores[["donor","group",name]].dropna()
    piv=sub.pivot_table(index="donor",columns="group",values=name,aggfunc="mean")
    if {"CYTOKINE","CONTROL"}.issubset(piv.columns) and len(piv)>=3:
        t,p=stats.ttest_rel(piv["CYTOKINE"],piv["CONTROL"])
        tests.append([name,int(scores[name+"_n"].max()),len(piv),
                      float((piv["CYTOKINE"]-piv["CONTROL"]).mean()),t,p])
pt=pd.DataFrame(tests,columns=["gene_set","genes_available","n_pairs","score_change","t_stat","pvalue"])
if len(pt): pt["FDR"]=bh(pt.pvalue)
pt=pt.sort_values(["FDR","pvalue"]) if len(pt) else pt
pt.to_csv(os.path.join(OUTDIR,"EV_signature_paired_tests.tsv"),sep="\t",index=False)
print(pt.to_string(index=False))

print("\n[5/8] Cytokine/inflammatory candidate table...")
focusgenes=sorted(set(sum(GENESETS.values(),[])))
focus=de[de.gene_symbol.isin(focusgenes)].copy()
focus["gene_sets"]=focus.gene_symbol.apply(lambda g:";".join(k for k,v in GENESETS.items() if g in v))
focus.to_csv(os.path.join(OUTDIR,"focused_inflammatory_EV_genes.tsv"),sep="\t",index=False)

print("\n[6/8] lncRNA-enriched candidates...")
# heuristic: preserve features whose labels suggest lncRNA/antisense/LINC
lnc=de[de.feature.astype(str).str.contains(r'LINC|lnc|AS1|AS2|antisense',case=False,regex=True)].copy()
lnc.to_csv(os.path.join(OUTDIR,"lncRNA_paired_candidates.tsv"),sep="\t",index=False)

print("\n[7/8] Figures...")
if len(pt):
    d=pt.sort_values("score_change")
    plt.figure(figsize=(9,6))
    plt.barh(d.gene_set,d.score_change)
    plt.axvline(0,linewidth=1)
    plt.xlabel("Paired EV signature change: cytokine - control")
    plt.title("Pancreatic-islet EV response to IL-1β + IFN-γ")
    plt.tight_layout()
    plt.savefig(os.path.join(OUTDIR,"EV_signature_changes.png"),dpi=220)
    plt.close()

if len(de):
    v=de.copy()
    v["mlog10FDR"]=-np.log10(v.FDR.clip(lower=1e-300))
    plt.figure(figsize=(8,6))
    plt.scatter(v.effect_treated_minus_control,v.mlog10FDR,s=10,alpha=.4)
    plt.axhline(-np.log10(.05),linewidth=1)
    plt.xlabel("Paired VSD effect: cytokine - control")
    plt.ylabel("-log10 FDR")
    plt.title("Cytokine-induced remodeling of pancreatic-islet EV RNA")
    plt.tight_layout()
    plt.savefig(os.path.join(OUTDIR,"paired_EV_volcano.png"),dpi=220)
    plt.close()

print("\n[8/8] Excel package...")
summary=pd.DataFrame([
 ["features_tested",len(de)],
 ["FDR05_features",int((de.FDR<.05).sum()) if len(de) else 0],
 ["nominal_P05_features",int((de.pvalue<.05).sum()) if len(de) else 0],
 ["focused_inflammatory_features",len(focus)],
 ["lncRNA_candidates",len(lnc)]
],columns=["metric","value"])
try:
    with pd.ExcelWriter(os.path.join(OUTDIR,"GSE139932_paired_EV_summary.xlsx"),engine="openpyxl") as w:
        summary.to_excel(w,"Summary",index=False)
        meta.to_excel(w,"Sample_metadata",index=False)
        pt.to_excel(w,"Signature_tests",index=False)
        focus.head(1000).to_excel(w,"Inflammatory_genes",index=False)
        de.head(3000).to_excel(w,"Top_all_features",index=False)
        lnc.head(1000).to_excel(w,"lncRNA_candidates",index=False)
except Exception as e:
    print("Excel export failed:",e)

print("\n================================================")
print("GSE139932 PAIRED EV ANALYSIS COMPLETE")
print("================================================")
print("Results:",os.path.abspath(OUTDIR))
print("Please ZIP this folder and upload it here.")
