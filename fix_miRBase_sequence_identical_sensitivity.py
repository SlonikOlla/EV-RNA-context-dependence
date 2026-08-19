import os, re, gzip
import numpy as np
import pandas as pd
from scipy import stats

BASE = r"C:\IGOR\Papers\Exosomes"
REV = os.path.join(BASE, "EV_Manuscript_Revision_Key_Analyses")
OUT = os.path.join(BASE, "EV_Manuscript_Revision_miRBase_FIXED")
os.makedirs(OUT, exist_ok=True)

MATURE = os.path.join(REV, "mature.fa")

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

def read_tsv(path):
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    return pd.read_csv(path, sep="\t", compression="infer")

def normalize_species_mir_name(x):
    """
    Canonicalize mature miRNA names for case-insensitive matching while
    preserving species prefix separately.
    Examples:
      hsa-miR-146a-5p -> hsa-mir-146a-5p
      mmu-miR-146a-5p -> mmu-mir-146a-5p
    """
    s = str(x).strip().replace("_","-")
    s = re.sub(r"\s+", "", s)
    return s.lower()

def strip_species(x):
    s = normalize_species_mir_name(x)
    s = re.sub(r"^(hsa|mmu)-", "", s)
    return s

def parse_mature_fasta(path):
    recs = {}
    name = None
    seq = []
    with open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    recs[normalize_species_mir_name(name)] = "".join(seq).upper().replace("U","T")
                name = line[1:].split()[0]
                seq = []
            else:
                seq.append(re.sub(r"[^ACGTUacgtu]", "", line))
        if name is not None:
            recs[normalize_species_mir_name(name)] = "".join(seq).upper().replace("U","T")
    return recs

def corr_stats(x, y):
    z = pd.DataFrame({"x":x, "y":y}).apply(pd.to_numeric, errors="coerce").dropna()
    if len(z) < 3:
        return np.nan, np.nan, np.nan, len(z)
    pear = z["x"].corr(z["y"], method="pearson")
    spear = z["x"].corr(z["y"], method="spearman")
    same = float((np.sign(z["x"]) == np.sign(z["y"])).mean())
    return pear, spear, same, len(z)

def permute_pair(x, y, n_perm=10000, seed=31):
    rng = np.random.default_rng(seed)
    z = pd.DataFrame({"x":x, "y":y}).apply(pd.to_numeric, errors="coerce").dropna()
    n = len(z)
    if n < 3:
        return None
    obs_pear, obs_spear, obs_same, _ = corr_stats(z["x"], z["y"])
    xv = z["x"].to_numpy()
    yv = z["y"].to_numpy()
    null_pear = np.empty(n_perm)
    null_spear = np.empty(n_perm)
    null_same = np.empty(n_perm)
    xs = pd.Series(xv)
    for i in range(n_perm):
        yp = rng.permutation(yv)
        null_pear[i] = np.corrcoef(xv, yp)[0,1]
        null_spear[i] = xs.corr(pd.Series(yp), method="spearman")
        null_same[i] = np.mean(np.sign(xv) == np.sign(yp))

    def empirical(obs, null, center=0):
        return (np.sum(np.abs(null-center) >= abs(obs-center)) + 1) / (len(null)+1)

    k = int(np.sum(np.sign(xv) == np.sign(yv)))
    binom_p = stats.binomtest(k, n, 0.5, alternative="two-sided").pvalue

    return {
        "n_shared": n,
        "pearson_r": obs_pear,
        "spearman_rho": obs_spear,
        "same_direction_fraction": obs_same,
        "binomial_p_same_direction_vs_0p5": binom_p,
        "permutation_p_pearson_abs": empirical(obs_pear, null_pear, 0),
        "permutation_p_spearman_abs": empirical(obs_spear, null_spear, 0),
        "permutation_p_same_direction_vs_0p5": empirical(obs_same, null_same, 0.5),
        "null_pearson_mean": float(np.nanmean(null_pear)),
        "null_spearman_mean": float(np.nanmean(null_spear)),
        "null_same_direction_mean": float(np.nanmean(null_same))
    }

print("[1/5] Checking miRBase mature.fa...")
if not os.path.exists(MATURE):
    raise SystemExit(
        "mature.fa is missing. Expected:\n"
        + MATURE
        + "\nCopy the mature.fa from EV_Manuscript_Revision_Key_Analyses into that folder."
    )

seqs = parse_mature_fasta(MATURE)
print("miRBase mature sequences loaded:", len(seqs))

print("[2/5] Loading islet and high-glucose miRNA result tables...")
isl = read_tsv(ISLET_MIR).copy()
hg = read_tsv(HG_MIR).copy()

isl["key"] = isl["feature"].map(strip_species)
hg["key"] = hg["miRNA"].map(strip_species)

# one row per mature name per dataset
isl = isl.sort_values(["key","pvalue"]).groupby("key", as_index=False).first()
hg = hg.sort_values(["key","pvalue"]).groupby("key", as_index=False).first()

j = isl.merge(hg, on="key", how="inner", suffixes=("_islet","_HG"))

print("Name-matched human/mouse miRNAs:", len(j))

print("[3/5] Exact species-specific sequence lookup...")
def species_seq(species, key):
    return seqs.get(f"{species}-{key}", "")

j["hsa_mature_seq"] = j["key"].apply(lambda x: species_seq("hsa", x))
j["mmu_mature_seq"] = j["key"].apply(lambda x: species_seq("mmu", x))
j["hsa_sequence_found"] = j["hsa_mature_seq"] != ""
j["mmu_sequence_found"] = j["mmu_mature_seq"] != ""
j["both_sequences_found"] = j["hsa_sequence_found"] & j["mmu_sequence_found"]
j["sequence_identical"] = j["both_sequences_found"] & (j["hsa_mature_seq"] == j["mmu_mature_seq"])

j["sequence_status"] = np.select(
    [
        j["sequence_identical"],
        j["both_sequences_found"] & ~j["sequence_identical"],
        j["hsa_sequence_found"] & ~j["mmu_sequence_found"],
        ~j["hsa_sequence_found"] & j["mmu_sequence_found"]
    ],
    [
        "sequence_identical",
        "both_found_nonidentical",
        "human_only_found",
        "mouse_only_found"
    ],
    default="neither_found"
)

j["same_direction"] = (
    np.sign(pd.to_numeric(j["mean_paired_effect"], errors="coerce"))
    ==
    np.sign(pd.to_numeric(j["log2FC"], errors="coerce"))
)

j.to_csv(
    os.path.join(OUT, "islet_HG_miRNA_sequence_mapping_FIXED.tsv"),
    sep="\t", index=False
)

print("[4/5] Sensitivity statistics...")
rows = []
subsets = [
    ("all_name_matched", j),
    ("both_sequences_found", j[j["both_sequences_found"]]),
    ("sequence_identical_mature", j[j["sequence_identical"]]),
    ("both_found_nonidentical", j[j["both_sequences_found"] & ~j["sequence_identical"]]),
]

for label, sub in subsets:
    res = permute_pair(sub["mean_paired_effect"], sub["log2FC"], n_perm=10000, seed=31)
    if res:
        res["subset"] = label
        rows.append(res)

stats_df = pd.DataFrame(rows)
stats_df.to_csv(
    os.path.join(OUT, "sequence_identical_miRNA_sensitivity_FIXED.tsv"),
    sep="\t", index=False
)

status = (
    j.groupby("sequence_status")
     .size()
     .reset_index(name="n_miRNAs")
     .sort_values("n_miRNAs", ascending=False)
)
status.to_csv(
    os.path.join(OUT, "miRBase_sequence_mapping_status.tsv"),
    sep="\t", index=False
)

# list sequence-identical mature miRNAs explicitly
ident = j[j["sequence_identical"]].copy()
ident.to_csv(
    os.path.join(OUT, "sequence_identical_mature_miRNAs.tsv"),
    sep="\t", index=False
)

print("[5/5] Excel package...")
with pd.ExcelWriter(
    os.path.join(OUT, "miRBase_sequence_identical_sensitivity_FIXED.xlsx"),
    engine="openpyxl"
) as w:
    status.to_excel(w, sheet_name="Mapping_status", index=False)
    stats_df.to_excel(w, sheet_name="Sensitivity_stats", index=False)
    ident.to_excel(w, sheet_name="Sequence_identical", index=False)
    j.to_excel(w, sheet_name="All_name_matched", index=False)

print("\n================================================")
print("CORRECTED miRBase SEQUENCE SENSITIVITY COMPLETE")
print("================================================")
print("\nMapping status:")
print(status.to_string(index=False))
print("\nSensitivity statistics:")
print(stats_df.to_string(index=False) if len(stats_df) else "No subsets with >=3 miRNAs.")
print("\nOutput:", OUT)
print("Zip this folder and upload it.")
