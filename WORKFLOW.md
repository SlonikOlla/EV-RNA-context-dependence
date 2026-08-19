# Suggested execution order

The scripts reflect the actual staged reanalysis and are not a single monolithic pipeline.

1. `analyze_GSE139932_paired_EV.py`
2. `analyze_GSE139932_smallRNA_paired_FIXED.py`
3. `analyze_GSE139932_tRNA_fourthpass_FIXED.py`
4. `analyze_GSE162958_162961_integrated.py` and/or `analyze_GSE162958_162961_metabolic_v2.py`
5. `analyze_GSE218929_EV.py`
6. `integrate_EV_stress_datasets.py`
7. `integrate_EV_stress_states.py`
8. `integrate_EV_functional_modules.py`
9. `integrate_EV_three_systems_v2.py`
10. `integrate_EV_three_systems_FINAL.py`
11. `analyze_EV_stress_vs_cell_origin.py`
12. `revise_EV_manuscript_key_analyses.py`
13. `fix_miRBase_sequence_identical_sensitivity.py`

## Important

These scripts were developed iteratively against public processed files and derived tables. Inspect and update path constants before execution. Preserve the separation between EV-cargo analyses and recipient-cell-response analyses.

The final manuscript-level claims should be checked against the reduced tables in `results/key_tables/`.
