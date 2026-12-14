# Four-Cohort Reproduction Configurations (`reproducibility/`)

All four real-data cohorts reported in the SpaRWalk manuscript use a single frozen default parameter set locked on the independent 5-patient pure-forward biophysical benchmark (Figure 2; code commit `764b99f`, packaged identically in `SpaRWalk`):

- `alpha = 0.3` (RWR restart probability)
- `beta = 0.6` (fold-change scaling factor)
- `tau = 0.3` (one-sided soft-cap bound on `delta_E`)
- `k = 6` (first-order hexagonal spatial neighborhood)
- `bridge_top_k_tfs = 3` (automatic OmniPath bridge top-3 transcription regulators)
- `receptor_expr_min = 0.1`, `block_efficiency = 0.8`, `receptor_block_efficiency = 0`

## Files

- `default_params_v4.env`: Shared frozen default algorithm and GRNBoost2 parameters.
- `cohorts_manifest.tsv`: Summary table of public accessions, platforms, targets, modes, seed strategies, and samples for all four cohorts.
- `cohorts/NP137_endometrial.env`: Anti-Netrin-1 endometrial cancer (`GSE225691`, `NTN1`, `ligand_neutralization`, auto bridge top-3 TF).
- `cohorts/MTAB_melanoma.env`: Anti-ADORA2A melanoma (`E-MTAB-15430`, `ADORA2A`, `receptor_inhibition`, auto bridge top-3 TF).
- `cohorts/NSCLC_EGFR_osimertinib.env`: Osimertinib-treated human NSCLC (`GSE288758`, `EGFR`, `receptor_inhibition`, auto bridge top-3 TF).
- `cohorts/Murine_CT26_KRAS_G12C.env`: Murine CT26 KRAS-G12C colorectal cancer (`GSE295967` / `GSE295965`, `KRAS`, `intracellular_inhibition`, manual 6 MAPK downstream TFs `ELK1,ELK4,ETS1,ETS2,MYC,FOSL1` in `Tumor cells`).
- `run_cohort_sparwalk.R`: Generic command-line runner invoking the `SpaRWalk` R package with `default_params_v4.env` + any cohort `.env` file.

## Example Usage

```bash
# 1. Build cell-type-specific GRNs (Steps 1a–1b) using SpaRWalk::export_celltype_expression()
#    and SpaRWalk::run_grnboost2() (20 runs, seed = 20261104, min_cells = 10).
#
# 2. Run SpaRWalk on a preprocessed sample RDS (containing st_spatial, st_expression,
#    sc_avg_log, and sc_st_decon):
Rscript reproducibility/run_cohort_sparwalk.R \
  --cohort-env reproducibility/cohorts/NP137_endometrial.env \
  --input-rds /path/to/P034_pre_input.rds \
  --prior-dir /path/to/prior_db \
  --grn-importance-dir /path/to/P034_step1b_importance \
  --sample-id P034_pre \
  --out-dir results/NP137_P034
```
