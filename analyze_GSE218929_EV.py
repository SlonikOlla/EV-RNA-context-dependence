import os, re, gzip, glob, warnings
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')
RAW_GLOB = 'GSM*_T2D*.txt.gz'
OUTDIR = 'results_GSE218929'
os.makedirs(OUTDIR, exist_ok=True)

TIER_A = ['CASP4','IFIT2','IL1A','IL1B','NFKBIA','NLRP3','OAS1','RELB','TNFAIP3']
TIER_B_10K = ['CCL3','CCL5','CXCL1','CXCL2','CXCL8','IFIT3','IGFBP3','ISG15','MMP9','TNF']
TIER_B_SEC = ['CDKN1A','NFKB1','OAS2','OAS3','STAT1']
GENESETS = {
'TIER_A_CORE':TIER_A,'TIER_B_10K':TIER_B_10K,'TIER_B_SEC':TIER_B_SEC,
'CYTOKINE_CHEMOKINE':['IL1A','IL1B','IL6','IL10','IL18','TNF','IFNB1','TGFB1','CCL2','CCL3','CCL4','CCL5','CXCL1','CXCL2','CXCL3','CXCL8','CXCL9','CXCL10'],
'INFLAMMASOME':['NLRP3','PYCARD','CASP1','CASP4','CASP5','GSDMD','AIM2','NLRC4','IL1B','IL18'],
'INTERFERON':['IFNB1','STAT1','STAT2','IRF3','IRF7','ISG15','IFIT1','IFIT2','IFIT3','MX1','MX2','OAS1','OAS2','OAS3'],
'NFKB':['NFKB1','NFKB2','RELA','RELB','NFKBIA','NFKBIE','TNFAIP3','TRAF1','TRAF2','TRAF6','ICAM1','CXCL8','TNF','IL1B'],
'SASP':['IL1A','IL1B','IL6','CXCL8','CCL2','CCL5','CXCL1','CXCL2','CXCL3','MMP1','MMP3','MMP9','MMP10','SERPINE1','IGFBP3','IGFBP4','IGFBP7'],
'SENESCENCE':['CDKN1A','CDKN2A','TP53','RB1','SERPINE1','GLB1','GDF15','IGFBP7'],
'OXIDATIVE_STRESS':['NFE2L2','KEAP1','HMOX1','NQO1','SOD1','SOD2','CAT','GPX1','GPX4','GCLC','GCLM','TXN','TXNRD1','PRDX1','PRDX2','PRDX3','NOX1','NOX4']}

def bh(p):
    p=np.asarray(p,float); p=np.where(np.isfinite(p),p,1.0); n=len(p)
    order=np.argsort(p); ranked=p[order]; q=ranked*n/np.arange(1,n+1)
    q=np.minimum.accumulate(q[::-1])[::-1]; q=np.minimum(q,1.0)
    out=np.empty(n); out[order]=q; return out

def parse_agilent(path):
    rows=[]
    with gzip.open(path,'rt',encoding='utf-8',errors='replace') as fh:
        header=None
        for line in fh:
            parts=line.rstrip('\n').split('\t')
            if parts and parts[0]=='FEATURES': header=parts; continue
            if header is None or not parts or parts[0] != 'DATA' or len(parts)!=len(header): continue
            r=dict(zip(header,parts))
            if r.get('ControlType')!='0': continue
            try: sig=float(r.get('gProcessedSignal','nan'))
            except: sig=np.nan
            try: wabg=int(float(r.get('gIsWellAboveBG','0')))
            except: wabg=0
            rows.append((r.get('ProbeName',''),r.get('SystematicName',''),sig,wabg))
    df=pd.DataFrame(rows,columns=['ProbeName','SystematicName','gProcessedSignal','gIsWellAboveBG'])
    sysname=df.groupby('ProbeName')['SystematicName'].agg(lambda x:x.mode().iloc[0] if not x.mode().empty else x.iloc[0])
    agg=df.groupby('ProbeName').agg(gProcessedSignal=('gProcessedSignal','median'),gIsWellAboveBG=('gIsWellAboveBG','max'))
    agg['SystematicName']=sysname
    return agg.reset_index()

def qnorm(df):
    x=df.values.astype(float)
    sorted_x=np.sort(x,axis=0); mean_sorted=np.nanmean(sorted_x,axis=1)
    out=np.empty_like(x)
    for j in range(x.shape[1]):
        ranks=stats.rankdata(x[:,j],method='average')-1
        lo=np.floor(ranks).astype(int); hi=np.ceil(ranks).astype(int); f=ranks-lo
        out[:,j]=mean_sorted[lo]*(1-f)+mean_sorted[hi]*f
    return pd.DataFrame(out,index=df.index,columns=df.columns)

def pclass(x):
    x=str(x)
    if x.startswith('NM_'): return 'mRNA_RefSeq'
    if x.startswith('NR_'): return 'ncRNA_RefSeq'
    if x.startswith('ENST'): return 'Ensembl_transcript'
    if x.lower().startswith('lnc-'): return 'lncRNA_named'
    if x.startswith('CUST_'): return 'custom_probe'
    if x.startswith(('XR_','XM_')): return 'predicted_transcript'
    return 'other'

def map_symbols(names):
    try:
        import mygene
    except:
        print('mygene not installed; continuing without transcript->symbol mapping.')
        return {}
    ids=sorted(set(str(x) for x in names if str(x).startswith(('NM_','NR_','XM_','XR_','ENST'))))
    print('Mapping',len(ids),'transcript IDs with MyGene...')
    mg=mygene.MyGeneInfo(); out={}
    for st in range(0,len(ids),1000):
        batch=ids[st:st+1000]
        try:
            rr=mg.querymany(batch,scopes='refseq,ensembl.transcript',fields='symbol',species='human',as_dataframe=False,verbose=False)
        except Exception as e:
            print('MyGene query failed:',e); break
        for r in rr:
            if r.get('query') and r.get('symbol'): out[str(r['query'])]=str(r['symbol'])
    return out

def excel(path,sheets):
    try:
        with pd.ExcelWriter(path,engine='openpyxl') as w:
            for n,d in sheets.items(): d.to_excel(w,sheet_name=n[:31],index=False)
    except Exception as e:
        print('Excel writing failed:',e,'; install openpyxl if needed.')

print('[1/10] Parsing arrays')
files=sorted(glob.glob(RAW_GLOB))
if len(files)!=24: raise RuntimeError(f'Expected 24 files, found {len(files)}')
meta=[]; tabs={}; probe_info={}
for i,path in enumerate(files,1):
    fn=os.path.basename(path); sample=re.sub(r'\.txt\.gz$','',fn); group='T2DN' if '_T2DN-' in fn else 'T2DM'
    print(f'{i:02d}/24 {sample}')
    df=parse_agilent(path); tabs[sample]=df.set_index('ProbeName')
    for _,r in df[['ProbeName','SystematicName']].iterrows(): probe_info.setdefault(r['ProbeName'],r['SystematicName'])
    meta.append({'sample':sample,'GSM':fn.split('_')[0],'group':group,'n_noncontrol_probes':len(df),'n_well_above_bg':int(df.gIsWellAboveBG.sum()),'fraction_well_above_bg':float(df.gIsWellAboveBG.mean()),'median_signal':float(df.gProcessedSignal.median())})
meta=pd.DataFrame(meta); meta.to_csv(os.path.join(OUTDIR,'sample_QC.tsv'),sep='\t',index=False)
print(meta[['sample','group','n_well_above_bg','fraction_well_above_bg','median_signal']].to_string(index=False))

print('[2/10] Common probe matrix')
common=sorted(set.intersection(*(set(t.index) for t in tabs.values())))
raw=pd.DataFrame(index=common); detect=pd.DataFrame(index=common)
for s,t in tabs.items(): raw[s]=t.loc[common,'gProcessedSignal']; detect[s]=t.loc[common,'gIsWellAboveBG']
pi=pd.DataFrame({'ProbeName':common,'SystematicName':[probe_info.get(p,'') for p in common]})
pi['probe_class']=pi.SystematicName.apply(pclass); pi=pi.set_index('ProbeName')

print('[3/10] Log2 + quantile normalization')
log2=np.log2(raw.clip(lower=1.0)); qn=qnorm(log2); keep=detect.sum(axis=1)>=6; expr=qn.loc[keep]
print('Retained probes:',len(expr))
meta_i=meta.set_index('sample')
# PCA
var=expr.var(axis=1).sort_values(ascending=False); idx=var.head(min(5000,len(var))).index
X=expr.loc[idx].T.values; X-=X.mean(axis=0,keepdims=True); U,S,VT=np.linalg.svd(X,full_matrices=False); scores=U[:,:2]*S[:2]; expl=(S**2)/np.sum(S**2)
pca=pd.DataFrame({'sample':expr.columns,'PC1':scores[:,0],'PC2':scores[:,1],'group':[meta_i.loc[s,'group'] for s in expr.columns]})
pca.to_csv(os.path.join(OUTDIR,'PCA_scores.tsv'),sep='\t',index=False)
plt.figure(figsize=(7,6))
for g in ['T2DM','T2DN']:
    d=pca[pca.group==g]; plt.scatter(d.PC1,d.PC2,label=g,s=60)
plt.xlabel(f'PC1 ({expl[0]*100:.1f}%)'); plt.ylabel(f'PC2 ({expl[1]*100:.1f}%)'); plt.legend(); plt.title('PCA normalized urinary-EV arrays'); plt.tight_layout(); plt.savefig(os.path.join(OUTDIR,'QC_PCA.png'),dpi=220); plt.close()

print('[4/10] Differential analysis')
t2dn=[c for c in expr.columns if meta_i.loc[c,'group']=='T2DN']; t2dm=[c for c in expr.columns if meta_i.loc[c,'group']=='T2DM']
rows=[]
for p in expr.index:
    a=expr.loc[p,t2dn].values; b=expr.loc[p,t2dm].values; lfc=a.mean()-b.mean(); t,pv=stats.ttest_ind(a,b,equal_var=False)
    rows.append([p,pi.loc[p,'SystematicName'],pi.loc[p,'probe_class'],lfc,pv,a.mean(),b.mean(),int(detect.loc[p,t2dn].sum()),int(detect.loc[p,t2dm].sum())])
de=pd.DataFrame(rows,columns=['ProbeName','SystematicName','probe_class','log2FC_T2DN_vs_T2DM','pvalue','mean_T2DN','mean_T2DM','detected_T2DN_n','detected_T2DM_n'])
de['FDR']=bh(de.pvalue); de['significant_FDR05']=de.FDR<0.05; de['abs_log2FC']=de.log2FC_T2DN_vs_T2DM.abs(); de=de.sort_values(['FDR','pvalue'])
print('FDR<0.05:',int((de.FDR<0.05).sum()))
plt.figure(figsize=(8,6)); plt.scatter(de.log2FC_T2DN_vs_T2DM,-np.log10(de.FDR.clip(lower=1e-300)),s=8,alpha=.35); plt.axhline(-np.log10(.05),linewidth=1); plt.axvline(1,linewidth=1); plt.axvline(-1,linewidth=1); plt.xlabel('log2FC T2DN vs T2DM'); plt.ylabel('-log10 FDR'); plt.title('Urinary EV transcriptome'); plt.tight_layout(); plt.savefig(os.path.join(OUTDIR,'volcano_T2DN_vs_T2DM.png'),dpi=220); plt.close()

print('[5/10] Transcript-to-gene mapping')
mapping=map_symbols(de.SystematicName.tolist()); de['gene_symbol']=de.SystematicName.map(mapping)
mapdf=pd.DataFrame(sorted(mapping.items()),columns=['SystematicName','gene_symbol']); mapdf.to_csv(os.path.join(OUTDIR,'transcript_to_gene_symbol.tsv'),sep='\t',index=False)

def infer_lnc(x):
    m=re.match(r'lnc-([A-Za-z0-9_.-]+)-\d+:\d+',str(x)); return m.group(1) if m else np.nan
de['display_gene']=de.gene_symbol; mask=de.display_gene.isna(); de.loc[mask,'display_gene']=de.loc[mask,'SystematicName'].apply(infer_lnc)

gene_de=(de.dropna(subset=['gene_symbol']).groupby('gene_symbol',as_index=False).agg(n_probes=('ProbeName','nunique'),median_log2FC=('log2FC_T2DN_vs_T2DM','median'),mean_log2FC=('log2FC_T2DN_vs_T2DM','mean'),min_pvalue=('pvalue','min'),min_probe_FDR=('FDR','min'),mean_T2DN=('mean_T2DN','mean'),mean_T2DM=('mean_T2DM','mean')))
gene_de['descriptive_rank_FDR']=bh(gene_de.min_pvalue); gene_de=gene_de.sort_values(['descriptive_rank_FDR','min_pvalue'])

print('[6/10] Fixed inflammatory signatures')
targets=sorted(set(g for vv in GENESETS.values() for g in vv)); focus=de[de.gene_symbol.isin(targets)].copy(); focus['gene_sets']=focus.gene_symbol.apply(lambda g:';'.join(k for k,v in GENESETS.items() if g in v)); focus=focus.sort_values(['gene_symbol','FDR','pvalue'])
best=(focus.sort_values(['gene_symbol','FDR','pvalue']).groupby('gene_symbol',as_index=False).first()) if len(focus) else focus.copy()

print('[7/10] Pathway scores')
probe_to_gene=de.set_index('ProbeName').gene_symbol.to_dict(); tmp=expr.loc[[p for p in expr.index if pd.notna(probe_to_gene.get(p))]].copy(); tmp['gene_symbol']=[probe_to_gene[p] for p in tmp.index]; gene_expr=tmp.groupby('gene_symbol').mean(numeric_only=True)
z=gene_expr.sub(gene_expr.mean(axis=1),axis=0); z=z.div(gene_expr.std(axis=1).replace(0,np.nan),axis=0)
score_rows=[]
for s in expr.columns:
    r={'sample':s,'group':meta_i.loc[s,'group']}
    for name,genes in GENESETS.items():
        av=[g for g in genes if g in z.index]; r[name]=z.loc[av,s].mean() if av else np.nan; r[name+'_nGenes']=len(av)
    score_rows.append(r)
scores=pd.DataFrame(score_rows)
trs=[]
for name in GENESETS:
    a=scores.loc[scores.group=='T2DN',name].dropna().values; b=scores.loc[scores.group=='T2DM',name].dropna().values
    if len(a)>=3 and len(b)>=3:
        t,pv=stats.ttest_ind(a,b,equal_var=False); trs.append([name,int(scores[name+'_nGenes'].max()),a.mean()-b.mean(),t,pv,a.mean(),b.mean()])
score_tests=pd.DataFrame(trs,columns=['gene_set','genes_available','score_change_T2DN_vs_T2DM','t_stat','pvalue','mean_T2DN','mean_T2DM'])
if len(score_tests): score_tests['FDR']=bh(score_tests.pvalue); score_tests=score_tests.sort_values(['FDR','pvalue'])

print('[8/10] Probe-class summary')
class_summary=de.groupby('probe_class').agg(probes_tested=('ProbeName','size'),FDR05=('significant_FDR05','sum'),median_abs_log2FC=('abs_log2FC','median'),median_log2FC=('log2FC_T2DN_vs_T2DM','median')).reset_index()

print('[9/10] Top-hit heatmap')
top=de[(de.FDR<0.05)&(de.abs_log2FC>=0.5)].copy(); top=top.sort_values(['FDR','abs_log2FC'],ascending=[True,False]) if len(top) else de.head(200).copy(); hp=top.head(50).ProbeName.tolist()
if hp:
    H=expr.loc[hp]; H=H.sub(H.mean(axis=1),axis=0); H=H.div(H.std(axis=1).replace(0,np.nan),axis=0); di=de.set_index('ProbeName')
    labels=[di.loc[p,'display_gene'] if pd.notna(di.loc[p,'display_gene']) else di.loc[p,'SystematicName'] for p in hp]
    plt.figure(figsize=(12,max(7,len(hp)*.18))); plt.imshow(H.values,aspect='auto',vmin=-2.5,vmax=2.5); plt.yticks(np.arange(len(hp)),labels,fontsize=7); plt.xticks(np.arange(len(H.columns)),['DN' if meta_i.loc[c,'group']=='T2DN' else 'DM' for c in H.columns],rotation=90,fontsize=7); plt.colorbar(label='Probe z-score'); plt.title('Top urinary-EV differential features'); plt.tight_layout(); plt.savefig(os.path.join(OUTDIR,'heatmap_top50.png'),dpi=220); plt.close()

print('[10/10] Writing outputs')
de.to_csv(os.path.join(OUTDIR,'all_probe_results_with_gene_symbols.tsv.gz'),sep='\t',index=False,compression='gzip'); gene_de.to_csv(os.path.join(OUTDIR,'gene_level_descriptive_results.tsv'),sep='\t',index=False); focus.to_csv(os.path.join(OUTDIR,'inflammatory_signature_probe_results.tsv'),sep='\t',index=False); best.to_csv(os.path.join(OUTDIR,'inflammatory_signature_best_probe_per_gene.tsv'),sep='\t',index=False); scores.to_csv(os.path.join(OUTDIR,'pathway_scores_by_sample.tsv'),sep='\t',index=False); score_tests.to_csv(os.path.join(OUTDIR,'pathway_score_tests.tsv'),sep='\t',index=False); class_summary.to_csv(os.path.join(OUTDIR,'probe_class_summary.tsv'),sep='\t',index=False); top.head(1000).to_csv(os.path.join(OUTDIR,'top_differential_probes.tsv'),sep='\t',index=False)
summary=pd.DataFrame([['Samples_T2DN',len(t2dn)],['Samples_T2DM',len(t2dm)],['Common_noncontrol_probes',len(common)],['Probes_after_detection_filter',len(expr)],['Differential_probes_FDR05',int((de.FDR<0.05).sum())],['Differential_probes_FDR05_up',int(((de.FDR<0.05)&(de.log2FC_T2DN_vs_T2DM>0)).sum())],['Differential_probes_FDR05_down',int(((de.FDR<0.05)&(de.log2FC_T2DN_vs_T2DM<0)).sum())],['Mapped_gene_symbols',int(de.gene_symbol.notna().sum())]],columns=['metric','value'])
excel(os.path.join(OUTDIR,'GSE218929_analysis_summary.xlsx'),{'Summary':summary,'Sample_QC':meta,'PCA':pca,'Pathway_tests':score_tests,'Inflammatory_best':best,'Probe_class_summary':class_summary,'Top_hits':top.head(500),'Gene_level':gene_de.head(5000)})
print('COMPLETE. Zip results_GSE218929 and upload it here.')
