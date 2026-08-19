import os, re
import numpy as np
import pandas as pd
from scipy import stats

VSD_FILE="Supplementary Table S8 - vsd counts of small noncoding RNAs.xlsx"
PREV="results_GSE139932_smallRNA_paired"
OUT="results_GSE139932_smallRNA_fourthpass"
os.makedirs(OUT,exist_ok=True)

def bh(p):
    p=np.asarray(p,float); p=np.where(np.isfinite(p),p,1.0); n=len(p)
    o=np.argsort(p); q=p[o]*n/np.arange(1,n+1); q=np.minimum.accumulate(q[::-1])[::-1]
    z=np.empty(n); z[o]=np.minimum(q,1); return z

def read_vsd():
    d=pd.read_excel(VSD_FILE,sheet_name="S8d. tRNA vsd counts",header=1)
    d=d.dropna(axis=1,how="all").dropna(axis=0,how="all")
    d=d.rename(columns={d.columns[0]:"feature"}).set_index("feature")
    return d.apply(pd.to_numeric,errors="coerce")

def metadata(cols):
    x=[]
    for c in cols:
        s=str(c); g="CYTOKINE" if "cyto" in s.lower() else "CONTROL"
        m=re.search(r"SAMN(\d+)",s,re.I); x.append((s,g,m.group(1)))
    return pd.DataFrame(x,columns=["sample","group","donor"])

def parse(s):
    m=re.match(r"tRNA-([A-Za-z]+)-([A-Za-z]{3})-(.+)",str(s),re.I)
    return (m.group(1).title(),m.group(2).upper(),f"tRNA-{m.group(1).title()}-{m.group(2).upper()}") if m else ("Unparsed","UNK",str(s))

def paired(expr,md):
    donors=sorted(md.donor.unique()); rows=[]
    for f in expr.index:
        a=[]; b=[]
        for d in donors:
            c=md.loc[(md.donor==d)&(md["group"]=="CONTROL"),"sample"].iloc[0]
            t=md.loc[(md.donor==d)&(md["group"]=="CYTOKINE"),"sample"].iloc[0]
            a.append(float(expr.loc[f,c])); b.append(float(expr.loc[f,t]))
        dif=np.array(b)-np.array(a); _,p=stats.ttest_rel(b,a)
        eff=dif.mean(); cons=np.mean(np.sign(dif)==np.sign(eff)) if eff else np.nan
        rows.append((f,eff,np.median(dif),cons,p,np.mean(b),np.mean(a)))
    z=pd.DataFrame(rows,columns=["feature","mean_paired_effect","median_paired_effect","direction_consistency","pvalue","mean_cytokine","mean_control"])
    z["FDR"]=bh(z.pvalue); return z.sort_values(["FDR","pvalue"])

v=read_vsd(); md=metadata(v.columns)
ann=pd.DataFrame([parse(x) for x in v.index],index=v.index,columns=["amino_acid","anticodon","family"])
ann.index.name="feature"; ann.reset_index().to_csv(os.path.join(OUT,"tRNA_VSD_feature_annotation.tsv"),sep="\t",index=False)

# Collapse VSD values by mean across loci. This avoids the prior bug of using the first numeric raw-count column as the feature name.
vf=v.copy(); vf["family"]=ann["family"]; fam=vf.groupby("family").mean(numeric_only=True)
va=v.copy(); va["amino_acid"]=ann["amino_acid"]; aa=va.groupby("amino_acid").mean(numeric_only=True)

fr=paired(fam,md); ar=paired(aa,md)
fr.to_csv(os.path.join(OUT,"tRNA_family_paired_VSD.tsv"),sep="\t",index=False)
ar.to_csv(os.path.join(OUT,"tRNA_amino_acid_paired_VSD.tsv"),sep="\t",index=False)

locus=pd.read_csv(os.path.join(PREV,"tRNA_paired_results.tsv"),sep="\t")
x=pd.DataFrame([parse(s) for s in locus.feature],columns=["amino_acid","anticodon","family"])
locus=pd.concat([locus,x],axis=1)
locus.to_csv(os.path.join(OUT,"tRNA_locus_results_annotated.tsv"),sep="\t",index=False)

with pd.ExcelWriter(os.path.join(OUT,"GSE139932_tRNA_corrected_family_analysis.xlsx"),engine="openpyxl") as w:
    fr.to_excel(w,sheet_name="Anticodon_families",index=False)
    ar.to_excel(w,sheet_name="Amino_acid_families",index=False)
    locus[locus.FDR<.05].to_excel(w,sheet_name="FDR05_loci",index=False)
    ann.reset_index().to_excel(w,sheet_name="Feature_annotation",index=False)

print("CORRECTED FAMILY ANALYSIS COMPLETE")
print("VSD features:",len(v),"parsed:",int((ann.amino_acid!="Unparsed").sum()))
print("Anticodon families:",len(fr),"FDR<0.05:",int((fr.FDR<.05).sum()))
print("Amino-acid families:",len(ar),"FDR<0.05:",int((ar.FDR<.05).sum()))
print("\nTop anticodon families:")
print(fr.head(15).to_string(index=False))
print("\nOutput:",os.path.abspath(OUT))
