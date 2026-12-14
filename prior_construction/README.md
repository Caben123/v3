# Prior Database Construction Scripts (`prior_construction/`)

This directory contains the exact R scripts used to construct and validate the three curated prior databases employed by SpaRWalk across all four real-data cohorts in the manuscript:

| Prior Database | Output File(s) | Scale | Build Script |
|---|---|---|---|
| **Curated LR Union** | `lr_union_v3.tsv` | **4,785** ligand–receptor axes (single-gene and multimeric complexes) | `build_curated_lr_union_v3.R` |
| **Global Signaling Bridge** | `bridge_union_v3_edges.tsv`, `bridge_union_v3_nodes.tsv` | **148,258** directed edges / **19,211** nodes | `prepare_bridge_sources_v3.R` -> `build_curated_bridge_union_v3.R` -> `validate_bridge_schema_v3.R` |
| **Full-GRN Union** | `grn_union_v3.tsv` (core + NicheNet supplement) | **161,579** directed TF–target edges (50,914 core + 110,665 supplement) | `build_curated_grn_union_v3.R` |

## Execution Order

1. **Curated LR Union** (`build_curated_lr_union_v3.R`):
   Integrates CellChatDB, NicheNet, OmniPath, and CellPhoneDB ligand–receptor annotations with explicit multimeric complex expansion (`+`-delimited subunits).
2. **Global Signaling Bridge** (`prepare_bridge_sources_v3.R` -> `build_curated_bridge_union_v3.R` -> `validate_bridge_schema_v3.R`):
   Prepares OmniPath, Wang signaling network, and NicheNet ligand–signaling sources, scales edge confidences from OmniPath curation effort, assembles the unified directed bridge graph (`bridge_union_v3_edges.tsv` and `bridge_union_v3_nodes.tsv`), and validates schema integrity.
3. **Full-GRN Union** (`build_curated_grn_union_v3.R`):
   Combines CollecTRI and DoRothEA (A–C) core transcriptional regulatory interactions (`grn_core_v3.tsv`, 50,914 edges) with NicheNet TF–target regulatory interactions (`grn_nichenet_supplement_v3.tsv`, 110,665 edges) into `grn_union_v3.tsv` (161,579 edges).

## Pre-built Prior Files

The complete Curated LR Union (4,785 axes) and Global Signaling Bridge edge list (148,258 edges) are distributed as machine-readable **Supplementary Table S3** in the [GitHub Releases](https://github.com/Caben123/v3/releases) (`SpaRWalk_Supplementary_Tables_S3_S8.zip`).
