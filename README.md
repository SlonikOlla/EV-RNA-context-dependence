# Context dependence of stress-associated extracellular-vesicle RNA

Reproducibility package for the manuscript:

**Strong within-context but weak cross-context conservation of stress-associated extracellular-vesicle RNA**

## Study overview

This repository supports a harmonized reanalysis of public extracellular-vesicle (EV) RNA and recipient-cell transcriptomic datasets. The central question is whether stress-associated EV-RNA remodeling is conserved across biological contexts.

The main result is a contrast between strong **within-context reproducibility** and weak **cross-context portability**. In the inflammatory macrophage system, gene-level EV-RNA effects were strongly correlated across related perturbations and EV fractions. By contrast, 179 miRNAs shared between cytokine-stressed human pancreatic-islet EVs and high-glucose mouse macrophage EVs showed essentially no cross-context correlation. Restricting the comparison to 114 mature miRNAs with identical human and mouse sequences did not restore concordance.

## Public datasets

| GEO accession | Role | Biological context |
|---|---|---|
| GSE180708 | Primary | Human macrophage EV RNA after inflammatory/inflammasome/TLR stimulation |
| GSE180707 | Primary | Recipient macrophage transcription after exposure to inflammatory EV preparations |
| GSE139932 | Primary | Human pancreatic-islet EV RNA after IL-1β + IFN-γ |
| GSE162958 | Primary | Mouse macrophage EV miRNA after high vs low glucose |
| GSE162961 | Primary/supportive | Recipient macrophage response to high-glucose vs low-glucose EVs |
| GSE218929 | Supportive | Human urinary EV transcriptome in diabetic nephropathy |
| GSE311038 | Supportive/limitation | Replicative-senescence endothelial-cell EV RNA |

GSE128927 was examined during exploratory work but is **excluded from the primary manuscript claims and from this reproducibility package** because its associated publication was retracted in 2026.

Raw/public source datasets are not redistributed here. Retrieve them from NCBI GEO using the accessions above.

## Repository structure

- `scripts/` — analysis and integration scripts used in the project
- `results/key_tables/` — reduced derived tables supporting the main manuscript claims
- `figures/` — editable PowerPoint source for manuscript figures
- `docs/` — JEV-formatted manuscript snapshot
- `DATASET_MANIFEST.tsv` — dataset roles and source accessions
- `requirements.txt` — principal Python dependencies
- `CITATION.cff` — repository citation metadata
- `CHECKSUMS.sha256` — SHA-256 checksums for archived files

## Key derived outputs

Important tables include:

- `core_inflammatory_EV_signature.tsv` — nine-gene within-system macrophage inflammatory EV-RNA core
- `miRNA_concordance_permutation_tests.tsv` — permutation analysis for the 179-miRNA cross-context comparison
- `sequence_identical_mature_miRNAs.tsv` — the 114 sequence-identical mature human/mouse miRNAs
- `sequence_identical_miRNA_sensitivity_FIXED.tsv` — sensitivity statistics for sequence-identical miRNAs
- `experimental_design_audit.tsv` and `stress_cell_identifiability.tsv` — design/identifiability audit
- `functional_module_similarity.tsv` — functional-module comparison
- `GSE218929_QC_adjusted_module_gene_effects.tsv` — supportive human disease-context analysis

## Main analytical logic

1. Quantify reproducibility of gene-level EV-RNA effects within the inflammatory macrophage system.
2. Harmonize mature miRNA identities across cytokine-stressed human islet EVs and high-glucose mouse macrophage EVs.
3. Compare cross-context effect sizes using Pearson and Spearman correlations and directional concordance.
4. Generate 10,000 random-permutation null distributions and binomial tests.
5. Repeat the cross-species comparison after restricting to mature miRNAs with identical human/mouse sequences.
6. Keep EV-cargo analyses distinct from recipient-cell transcriptional responses.
7. Audit whether available datasets permit independent estimation of stress and cell-of-origin effects.

## Reproduction notes

The public studies differ in organism, cell source, EV preparation, RNA platform, and availability of raw versus processed data. Consequently, this repository documents a harmonized reanalysis rather than claiming that every accession can be reprocessed from raw reads through one identical pipeline.

Several scripts expect project-local input paths. Before running them, edit the input/output path constants at the top of the relevant script to match your local directory. The manuscript-level integration scripts operate on derived tables produced by the dataset-specific analyses.

For the mature-miRNA sequence sensitivity analysis, obtain the mature miRNA FASTA from miRBase and provide it at the path expected by `fix_miRBase_sequence_identical_sensitivity.py`. External database files are not redistributed in this repository.

## Interpretation boundary

Recipient-cell transcription after EV-preparation exposure is analyzed as a biologically related but distinct molecular layer. It is **not** treated as evidence that EV RNA entered recipient cells or caused the observed transcriptional response.

## License

Code is released under the MIT License. Derived tables are provided for research reproducibility; original public data remain subject to the terms of their source repositories.

## Citation

Please use `CITATION.cff`. After journal publication, update the `preferred-citation` block with the final article DOI.

## Versioning and archiving

Recommended first archival release: `v1.0.0`. After making the GitHub repository public, connect it to Zenodo and create a GitHub release so that Zenodo can issue a persistent DOI.
