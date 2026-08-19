import os, re, gzip, math, time
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"C:\IGOR\Papers\Exosomes"
OUT = os.path.join(BASE, "EV_Manuscript_Revision_Key_Analyses")
os.makedirs(OUT, exist_ok=True)

STRESS_MATRIX = os.path.join(
    BASE, "Cross_Dataset_EV_Stress_State_Integration",
    "canonical_miRNA_stress_state_matrix.tsv"
)

HG_MIR = os.path.join(
    BASE, "High_Glucose_Macrophage_EV",
    "results_GSE162958_162961_integrated",
    "HG_vs_LG_EV_miRNA.tsv"
)

ISLET_MIR = os.path.join(
    BASE, "Pancreatic_Islet_EV",
    "results_GSE139932_smallRNA_paired",
    "miRNA_ranked_with_consistency.tsv"
)

GSE218_PROBES = os.path.join(
    BASE, "Diabetes_Human_EV",
    "results_GSE218929_robustness",
    "QC_adjusted_detected_both_groups.tsv.gz"
)

GSE218_ORIG_PATHWAY = os.path.join(
    BASE, "Diabetes_Human_EV",
    "results_GSE218929",
    "pathway_score_tests.tsv"
)

def bh(p):
    p = np.asarray(p, dtype=float)
    p = np.where(np.isfinite(p), p, 1.0)
    n = len(p)
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n+1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.minimum(q, 1.0)
    out = np.empty(n); out[order] = q
    return out

def read_tsv(path):
    if not os.path.exists(path):
        print("MISSING:", path)
        return None
    return pd.read_csv(path, sep="\t", compression="infer")

def norm_mir(x):
    s = str(x).strip().lower()
    s = s.replace("hsa-", "").replace("mmu-", "").replace("_","-")
    return s

def corr_stats(x, y):
    z = pd.DataFrame({"x":x, "y":y}).apply(pd.to_numeric, errors="coerce").dropna()
    if len(z) < 3:
        return np.nan, np.nan, np.nan, len(z)
    pear = z["x"].corr(z["y"], method="pearson")
    spear = z["x"].corr(z["y"], method="spearman")
    same = float((np.sign(z["x"]) == np.sign(z["y"])).mean())
    return pear, spear, same, len(z)

def permute_pair(x, y, n_perm=10000, seed=1):
    rng = np.random.default_rng(seed)
    z = pd.DataFrame({"x":x, "y":y}).apply(pd.to_numeric, errors="coerce").dropna()
    n = len(z)
    if n < 3:
        return None
    obs_pear, obs_spear, obs_same, _ = corr_stats(z["x"], z["y"])
    yv = z["y"].values.copy()
    null_pear = np.empty(n_perm)
    null_spear = np.empty(n_perm)
    null_same = np.empty(n_perm)
    for i in range(n_perm):
        yp = rng.permutation(yv)
        null_pear[i] = np.corrcoef(z["x"].values, yp)[0,1]
        null_spear[i] = pd.Series(z["x"].values).corr(pd.Series(yp), method="spearman")
        null_same[i] = (np.sign(z["x"].values) == np.sign(yp)).mean()
    p_pear = (np.sum(np.abs(null_pear) >= abs(obs_pear)) + 1) / (n_perm + 1)
    p_spear = (np.sum(np.abs(null_spear) >= abs(obs_spear)) + 1) / (n_perm + 1)
    p_same = (np.sum(np.abs(null_same - 0.5) >= abs(obs_same - 0.5)) + 1) / (n_perm + 1)
    try:
        k = int(round(obs_same * n))
        p_binom = stats.binomtest(k, n, 0.5, alternative="two-sided").pvalue
    except Exception:
        p_binom = np.nan
    return {
        "n_shared": n,
        "pearson_r": obs_pear,
        "spearman_rho": obs_spear,
        "same_direction_fraction": obs_same,
        "permutation_p_pearson_abs": p_pear,
        "permutation_p_spearman_abs": p_spear,
        "permutation_p_same_direction_vs_0p5": p_same,
        "binomial_p_same_direction_vs_0p5": p_binom,
        "null_pearson_mean": float(np.nanmean(null_pear)),
        "null_spearman_mean": float(np.nanmean(null_spear)),
        "null_same_direction_mean": float(np.nanmean(null_same))
    }

print("[1/6] Permutation/null tests for cross-context miRNA concordance...")
stress = read_tsv(STRESS_MATRIX)
if stress is None:
    raise SystemExit("Need canonical_miRNA_stress_state_matrix.tsv first.")

pairs = [
    ("senescence", "islet", "senescence_effect", "islet_effect"),
    ("senescence", "HG", "senescence_effect", "HG_effect"),
    ("islet", "HG", "islet_effect", "HG_effect"),
]
perm_rows = []
for a,b,ca,cb in pairs:
    if ca in stress.columns and cb in stress.columns:
        res = permute_pair(stress[ca], stress[cb], n_perm=10000, seed=17)
        if res:
            res.update({"comparison":f"{a}_vs_{b}", "effect_A":ca, "effect_B":cb})
            perm_rows.append(res)
perm = pd.DataFrame(perm_rows)
perm.to_csv(os.path.join(OUT, "miRNA_concordance_permutation_tests.tsv"), sep="\t", index=False)

print("[2/6] miRBase mature-sequence sensitivity for human/mouse miRNA comparison...")
# Downloads miRBase mature.fa if possible. The script tries several current/common URL forms.
def download_mirbase(dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 100000:
        return True, "existing"
    try:
        import requests
    except Exception as e:
        return False, "requests not installed"
    urls = [
        "https://www.mirbase.org/download/mature.fa.gz",
        "https://mirbase.org/download/mature.fa.gz",
        "https://www.mirbase.org/download/mature.fa",
        "https://mirbase.org/download/mature.fa",
        "https://www.mirbase.org/ftp/CURRENT/mature.fa.gz",
        "https://mirbase.org/ftp/CURRENT/mature.fa.gz",
        "https://www.mirbase.org/ftp/22.1/mature.fa.gz",
        "https://mirbase.org/ftp/22.1/mature.fa.gz",
    ]
    for url in urls:
        try:
            r = requests.get(url, timeout=60, headers={"User-Agent":"EV-miRNA-reanalysis/1.0"})
            if r.status_code == 200 and len(r.content) > 100000:
                data = r.content
                if url.endswith(".gz"):
                    try:
                        data = gzip.decompress(data)
                    except Exception:
                        pass
                if data[:1] == b">":
                    with open(dest, "wb") as f:
                        f.write(data)
                    return True, url
        except Exception as e:
            last = str(e)
    return False, "download failed; manually place mature.fa in output folder"

def parse_mirbase(path):
    rec = {}
    name = None
    seq = []
    with open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    rec[name] = "".join(seq).upper().replace("U","T")
                parts = line[1:].split()
                name = parts[0].strip()
                seq = []
            else:
                seq.append(re.sub("[^ACGTUacgtu]", "", line))
        if name is not None:
            rec[name] = "".join(seq).upper().replace("U","T")
    return rec

mature = os.path.join(OUT, "mature.fa")
ok, source = download_mirbase(mature)
seq_sensitivity = pd.DataFrame()
seq_overlap = pd.DataFrame()

if ok:
    seqs = parse_mirbase(mature)
    hg = read_tsv(HG_MIR)
    isl = read_tsv(ISLET_MIR)
    if hg is not None and isl is not None:
        hg = hg.copy(); isl = isl.copy()
        hg["norm_name"] = hg["miRNA"].map(norm_mir)
        isl["norm_name"] = isl["feature"].map(norm_mir)
        j = isl.merge(hg, on="norm_name", how="inner", suffixes=("_islet","_HG"))
        def seq_for(species, norm):
            return seqs.get(species + "-" + norm, "")
        j["hsa_seq"] = j["norm_name"].apply(lambda x: seq_for("hsa", x))
        j["mmu_seq"] = j["norm_name"].apply(lambda x: seq_for("mmu", x))
        j["both_sequences_found"] = (j["hsa_seq"]!="") & (j["mmu_seq"]!="")
        j["sequence_identical"] = j["both_sequences_found"] & (j["hsa_seq"] == j["mmu_seq"])
        # columns may be named differently after merge
        islet_eff_col = "mean_paired_effect"
        hg_eff_col = "log2FC"
        j["same_direction"] = np.sign(pd.to_numeric(j[islet_eff_col], errors="coerce")) == np.sign(pd.to_numeric(j[hg_eff_col], errors="coerce"))
        j.to_csv(os.path.join(OUT, "islet_HG_miRNA_sequence_overlap_miRBase.tsv"), sep="\t", index=False)
        rows = []
        for label, sub in [
            ("all_name_matched", j),
            ("both_sequences_found", j[j["both_sequences_found"]]),
            ("sequence_identical_mature", j[j["sequence_identical"]]),
            ("sequence_nonidentical_mature", j[j["both_sequences_found"] & ~j["sequence_identical"]])
        ]:
            res = permute_pair(sub[islet_eff_col], sub[hg_eff_col], n_perm=10000, seed=23)
            if res:
                res["subset"] = label
                rows.append(res)
        seq_sensitivity = pd.DataFrame(rows)
        seq_sensitivity["miRBase_source"] = source
        seq_sensitivity.to_csv(os.path.join(OUT, "sequence_identical_miRNA_sensitivity.tsv"), sep="\t", index=False)
else:
    pd.DataFrame([{"miRBase_download_status":source}]).to_csv(
        os.path.join(OUT, "sequence_identical_miRNA_sensitivity_NOT_RUN.tsv"),
        sep="\t", index=False
    )

print("[3/6] QC-adjusted GSE218929 pathway/module effect analysis...")
GENESETS = {
    "CYTOKINE_CHEMOKINE":["IL1A","IL1B","IL6","TNF","CXCL8","CXCL10","CCL2","CCL3","CCL4","CCL5","CXCL1","CXCL2"],
    "INFLAMMASOME":["NLRP3","PYCARD","CASP1","CASP4","CASP5","GSDMD","AIM2","NLRC4","IL1B","IL18"],
    "INTERFERON":["IFIT1","IFIT2","IFIT3","ISG15","MX1","MX2","OAS1","OAS2","OAS3","STAT1","STAT2","IRF7"],
    "NFKB":["NFKB1","NFKB2","RELA","RELB","NFKBIA","TNFAIP3","TRAF1","TRAF2","TRAF6","ICAM1"],
    "SASP":["IL1A","IL1B","IL6","CCL2","CCL5","CXCL8","MMP3","MMP9","SERPINE1","IGFBP3","IGFBP7","GDF15"],
    "SENESCENCE":["CDKN1A","CDKN2A","TP53","RB1","SERPINE1","GLB1","GDF15","IGFBP7"],
    "OXIDATIVE_STRESS":["NFE2L2","KEAP1","HMOX1","NQO1","SOD1","SOD2","CAT","GPX1","GPX4","GCLC","GCLM","TXN","TXNRD1","PRDX1","PRDX2","PRDX3","NOX1","NOX4"],
    "TIER_A_MACROPHAGE_EV":["CASP4","IFIT2","IL1A","IL1B","NFKBIA","NLRP3","OAS1","RELB","TNFAIP3"],
    "FIBROSIS_ECM":["TGFB1","COL1A1","COL3A1","FN1","MMP2","MMP9","SERPINE1","CTGF","TIMP1","TIMP2"],
    "METABOLIC_STRESS":["HIF1A","SLC2A1","HK2","LDHA","PPARG","PPARA","SREBF1","HMOX1","GDF15"]
}
g218 = read_tsv(GSE218_PROBES)
path_rows = []
if g218 is not None:
    d = g218.dropna(subset=["gene_symbol"]).copy()
    d["gene_symbol"] = d["gene_symbol"].astype(str).str.upper()
    d["QC_adjusted_log2FC"] = pd.to_numeric(d["QC_adjusted_log2FC"], errors="coerce")
    d["pvalue"] = pd.to_numeric(d["pvalue"], errors="coerce")
    # best probe per gene by pvalue, but retain all detected genes.
    d = d.sort_values(["gene_symbol","pvalue"]).groupby("gene_symbol", as_index=False).first()
    for name, genes in GENESETS.items():
        sub = d[d["gene_symbol"].isin([g.upper() for g in genes])].dropna(subset=["QC_adjusted_log2FC"])
        if len(sub) >= 1:
            vals = sub["QC_adjusted_log2FC"].values
            if len(vals) >= 2:
                t,p = stats.ttest_1samp(vals, 0.0)
                sign_p = stats.binomtest(int((vals>0).sum()), len(vals), 0.5).pvalue
            else:
                t,p,sign_p = np.nan, np.nan, np.nan
            path_rows.append({
                "module":name,
                "genes_available":len(sub),
                "mean_QC_adjusted_log2FC":float(np.mean(vals)),
                "median_QC_adjusted_log2FC":float(np.median(vals)),
                "positive_fraction":float((vals>0).mean()),
                "one_sample_t_pvalue":p,
                "sign_test_pvalue":sign_p,
                "genes_present":";".join(sub["gene_symbol"].tolist())
            })
path218 = pd.DataFrame(path_rows)
if len(path218):
    path218["FDR_ttest"] = bh(path218["one_sample_t_pvalue"])
    path218["FDR_sign_test"] = bh(path218["sign_test_pvalue"])
path218.to_csv(os.path.join(OUT, "GSE218929_QC_adjusted_module_gene_effects.tsv"), sep="\t", index=False)

orig_path = read_tsv(GSE218_ORIG_PATHWAY)
if orig_path is not None:
    orig_path.to_csv(os.path.join(OUT, "GSE218929_original_sample_score_pathways_for_comparison.tsv"), sep="\t", index=False)

print("[4/6] Dataset/sample/method table for manuscript...")
dataset_table = pd.DataFrame([
    ["GSE180708","primary","human","THP-1-derived macrophage","LPS priming; inflammasome/TLR activators","10K and SEC EV fractions","EV RNA-seq","multiple contrasts; batch-adjusted module scores","Defines reproducible macrophage inflammatory EV-RNA state"],
    ["GSE180707","primary","human","recipient THP-1 macrophage model","exposure to EVs from GSE180708 conditions","recipient cells, not EV cargo","RNA-seq","recipient genotype and EV condition contrasts","Tests transcriptional response to inflammatory EV preparations"],
    ["GSE139932","primary","human","pancreatic islets","IL-1β + IFN-γ","islet EVs","paired EV long RNA and small RNA","5 paired long-RNA donors; 10 paired small-RNA donors","Tests cytokine-stressed endocrine EV cargo"],
    ["GSE162958","primary","mouse","bone-marrow-derived macrophages","high glucose vs low glucose","macrophage EVs","EV miRNA","4 vs 4 EV miRNA comparison","Tests metabolic/high-glucose EV miRNA cargo"],
    ["GSE162961","primary","mouse","recipient macrophages","exposure to high-glucose vs low-glucose EVs","recipient cells, not EV cargo","RNA-seq","recipient transcriptome module analysis","Tests downstream effects of metabolic EVs"],
    ["GSE218929","supportive","human","urinary EVs from T2D subjects","diabetic nephropathy vs T2D without nephropathy","urinary EVs","whole-transcriptome array","12 vs 12; QC-adjusted gene and module analyses","Human disease context; supportive, not discovery-level"],
    ["GSE311038","supportive/limitation","human","endothelial cells","replicative senescence","cellular RNA and EV RNA","RNA-seq","EV layer sparse; no robust FDR validation","Demonstrates technical sparsity limitation for some public EV RNA datasets"],
    ["GSE128927","exploratory only / excluded from primary claims","human","prostate stromal cells","bleomycin-associated senescence","EV small RNA","small RNA-seq","3 vs 3; sequence-collapsed exploratory analysis","Associated article retracted in 2026; do not use as primary evidence"]
], columns=["accession","role","species","cell_or_sample_source","perturbation_or_comparison","EV_or_sample_layer","RNA_platform","design_summary","reason_for_inclusion"])
dataset_table.to_csv(os.path.join(OUT, "dataset_sample_method_table.tsv"), sep="\t", index=False)

print("[5/6] Revision decision log and manuscript recommendations...")
decision_log = pd.DataFrame([
    ["Primary title","Stress remodels extracellular-vesicle RNA without a conserved molecular signature across biological contexts","Sharper than current title; centers main test."],
    ["Primary result order","within-context remodeling -> RNA-level divergence -> functional-level partial convergence -> recipient effects -> limitations","Makes the manuscript hypothesis-driven."],
    ["GSE128927","Move out of main text/figures; mention only as excluded/exploratory sensitivity because associated article was retracted","Avoids a reviewer distraction."],
    ["Tier-A signature label","Rename to 'within-system macrophage inflammatory EV-RNA core'","Avoids implying universal signature."],
    ["GSE218929","Use pathway/module support, not individual-gene validation","No individual target survives FDR; module framing matches paper logic."],
    ["Critical limitation","State that stress and cell-of-origin cannot be independently decomposed","Already supported by identifiability analysis."]
], columns=["item","recommendation","reason"])
decision_log.to_csv(os.path.join(OUT, "manuscript_revision_decision_log.tsv"), sep="\t", index=False)

print("[6/6] Excel package...")
with pd.ExcelWriter(os.path.join(OUT, "EV_Manuscript_Revision_Key_Analyses.xlsx"), engine="openpyxl") as w:
    perm.to_excel(w, sheet_name="miRNA_permutation_tests", index=False)
    if len(seq_sensitivity):
        seq_sensitivity.to_excel(w, sheet_name="sequence_identical_miRNA", index=False)
    if len(path218):
        path218.to_excel(w, sheet_name="GSE218929_QC_modules", index=False)
    if orig_path is not None:
        orig_path.to_excel(w, sheet_name="GSE218929_original_paths", index=False)
    dataset_table.to_excel(w, sheet_name="Dataset_table", index=False)
    decision_log.to_excel(w, sheet_name="Revision_decisions", index=False)

print("\n================================================")
print("MANUSCRIPT REVISION KEY ANALYSES COMPLETE")
print("================================================")
print("Permutation tests:")
print(perm.to_string(index=False) if len(perm) else "None")
if len(seq_sensitivity):
    print("\nSequence-identical miRNA sensitivity:")
    print(seq_sensitivity.to_string(index=False))
else:
    print("\nSequence-identical miRNA sensitivity did not run; see NOT_RUN file.")
print("\nGSE218929 QC-adjusted modules:")
print(path218.to_string(index=False) if len(path218) else "None")
print("\nOutput:", OUT)
print("Zip this folder and upload it.")
