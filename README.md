# MapMet2

_This repository is under development._

MapMet2 is the `R`-based single-cell analysis of neuroblastoma (NB)
**bone-marrow (BM)** samples imaged by multi-modal imaging (IMC + IF). It covers
normal control BM and patient BM at four timepoints:

| timepoint | meaning | metadata code (`Timepoint`) |
|-----------|---------|-----------------------------|
| `control` | normal (non-NB) BM, as used in MapMetSC | `NA`, `control = "yes"` |
| `DE`      | diagnosis | `DE` |
| `T1`      | treatment timepoint 1 | `RE1` |
| `T2`      | treatment timepoint 2 | `RE2` |
| `REL`     | relapse | `REL` |

BM samples are cytospins of BM aspirates, so the analysis is purely single-cell:
there is no spatial analysis. MapMet2 is adapted from
[MapMetSC](https://github.com/TaschnerMandlGroup/MapMetSC) (Lazic et al.), which
analyses the diagnostic primary tumors; both build on data processed with
[MapMetIP](https://github.com/TaschnerMandlGroup/MapMetIP).

## Pipeline

| step | script | output |
|------|--------|--------|
| 1 | `analysis/01_read_data.Rmd` — read the BM images and metadata; patient cohort overview (also a larger version with the patient IDs under the columns and the sample IDs, e.g. `11-136`, in the BM-sample tiles: `cohort_overview_with_IDs.pdf`); age per BM sample type: the age / date columns of the metadata, the age at diagnosis of the patients sampled at each BM sample type and the age at sampling (from the metadata if `sample_spec_metadata` has an `age*` column, otherwise estimated as `age_at_diag` + 12 × (sample-ID year − year of the patient's DE sample), ± 12 months) | `rds/spe_01_read_data.rds`, `tables/01_read_data/age_per_sample.csv` |
| 2 | `analysis/02_QC_1.Rmd` — exclude cells lost between IF and IMC | `rds/spe_02_QC_1.rds` |
| 3 | `analysis/03_QC_2.Rmd` — exclude segmentation artifacts | `rds/spe_03_QC_2.rds` |
| 4 | `analysis/04_phenotyping.Rmd` — UMAP, phenograph clustering (k = 15 / 30 / 45 / 60), label transfer from MapMetSC, two-pass cluster annotation; the granulocyte metacluster split into myeloblast / myelocyte / band cell / neutrophil on nuclear roundness (raw `solidity` ≥ 0.97 / 0.93–0.97 / 0.83–0.93 / < 0.83, as MapMetSC; solidity histograms with the thresholds, also per BM sample type next to all other cells to spot a timepoint effect); annotation vs transferred labels heatmaps; cell counts per cell type and sample (table and heatmaps) | `rds/spe_04_phenotyping.rds`, `tables/04_phenotyping/celltype_counts_per_sample.csv`, `granulocyte_maturity_states.csv`, `tumor_cells_per_sample.csv`, figures |
| 5.1 | `analysis/05.1_BM_cellularcomm.Rmd` — BM samples clustered (CLR, Euclidean, Ward.D2) on the composition of all cell types, of the immune cell types, of the T-cell types, of the metaclusters or of the immune metaclusters (five reports, `<variant>` = `all` / `immune` / `tcell` / `metacluster` / `immune_metacluster`), twice: **across timepoints** (`across_timepoints/`: the NB-patient samples of all timepoints together, no normal control BM; cut into cellular communities, at least 2, set per variant or chosen by bootstrap stability (`"auto"`), with silhouette / gap / stability diagnostics; stacked figure in community order) and **within each timepoint** (`within_timepoint/`: each BM sample type, control BM included, clustered on its own; stacked figure grouped by BM sample type) | `rds/communities/communities_BM_<variant>.rds`, `tables/05.1_BM_cellularcomm/<variant>/across_timepoints/communities_BM_<variant>.csv`, `tables/05.1_BM_cellularcomm/<variant>/sample_metadata_<variant>.csv` (per sample: ROIs, cells, metadata, community), figures |
| 5.2 | `analysis/05.2_BM_DA.Rmd` — differential abundance (diffcyt `testDA_voom`, as MapMetSC; patient as `block_id` where patients have several samples) at metacluster / all / tumor / immune cell-type level: DE, T1, T2 vs control; T1 vs DE, T2 vs DE, T2 vs T1 and REL vs DE, each both unpaired (all samples, `plots/05.2_BM_DA/unpaired/`) and paired only (patients sampled at both timepoints, `paired_only/`); MNA vs nMNA at DE and at T2; every pair of 05.1 communities (`community_variant`); overview dot plots with the two designs side by side; plus per-cell-type abundance by BM sample type (also annotated with the BH-adjusted p-values of the timepoint comparisons as brackets, per design: `unpaired|paired_only/abundance_by_timepoint_DA_<level>.pdf`, and all cell types on a common 0–100% scale, 5 panels per row), per-patient trajectories of the relapse patients with an earlier BM sample, and the % of B cells vs age at diagnosis / at sampling (from 01) per BM sample type | `tables/05.2_BM_DA/DA_BM_results.csv`, figures |
| 5.3 | `analysis/05.3_BM_infiltration.Rmd` — within each patient BM sample type (DE, T1, T2, REL), the composition of the **non-tumor** cells (% of each cell type / metacluster among the non-tumor cells) along the tumor infiltration as a continuous axis (% cells in the `tumor` metacluster, log scale `log10(% + 0.1)`): per-cluster scatter panels with Spearman rho (BH-adjusted), a rho heatmap and an overview dot plot (color = rho, size / outline = q) | `tables/05.3_BM_infiltration/` (`samples_tumor_infiltration.csv`, `spearman_composition_vs_infiltration.csv`), figures |
| 6.1 | `analysis/06.1_correlation_Fetahu.Rmd` — SingleR against NB-BM scRNA-seq ([Fetahu et al.](https://doi.org/10.1038/s41467-023-39210-0)) | figures |
| 6.2 | `analysis/06.2_correlation_Lee.Rmd` — SingleR against healthy-BM scRNA-seq ([Lee et al.](https://doi.org/10.3389/fimmu.2023.1127879)) | figures |
| 7 | `analysis/07_generate_images.Rmd` — marker / cell-type / metacluster images of selected BM images; cluster investigation: the REL ROI with the most cells of k = 15 cluster 39 (before the GMM split, `inv_*` settings in `run_analysis.R`) and a collage of 10 of its cells × 6 markers; 10 random cells of a chosen cell type (`ct_inv_*`, default PDL1+ neuroblast-like Tu), one image per cell with every channel in grayscale, and every ROI with cells of that type, whole (every channel in grayscale, those cells outlined in red, counts in the header, including how many ROIs the sample has in the dataset and how many of them contain that type; also as a per-sample table); granulocyte maturity states (`gran_*`): example cells of the 04 solidity classes myeloblast / myelocyte / band cell / neutrophil — a gallery of 10 random cells per state (DNA in grayscale with the cell mask and its convex hull, a DNA / CD15 / MPO / CD45 merge, and the mask alone), a solidity ladder (48 cells at evenly spaced solidity values, sorted, state as a coloured bar) and the gallery per BM sample type (5 cells per state), in `plots/07_generate_images/granulocyte_maturity/` | figures, `granulocyte_example_cells.csv` |
| 8 | `analysis/08_solidity_by_celltype.Rmd` — solidity (nuclear roundness) per BM sample type for every metacluster and every cell type (granulocyte maturity states pooled): histograms with the granulocyte thresholds and the median per BM sample type (one page per metacluster / cell type, and all metaclusters side by side); overview heatmaps of the shift of the median vs control (DE, T1, T2, REL) and vs DE (T1, T2, REL), measured on the sample medians (samples with ≥ 20 cells of the group) with a Wilcoxon test (BH), rows ordered by the T1 / T2 shift, and the 15 strongest shifts per level; investigation of the cell types with a significant drop at T1 / T2 (`inv_*` params; reference metacluster T cells): per-sample medians with the samples of a patient connected and paired tests, solidity at equal cell size and spacing and the shift after adjusting for area and nearest-neighbour distance, markers correlated with solidity and changed at T1 / T2, and solidity vs tumor infiltration at DE | `tables/08_solidity_by_celltype/` (`solidity_by_timepoint_per_<level>.csv`, `solidity_shift_per_<level>.csv`), figures |

Shared colors and the timepoint labels are defined once in
`analysis/00_MapMet_color_code.R`; the bubble-plot helper is `code/bubbleplot.R` (each bubble plot is saved as `<name>.pdf` with linear cell-count barplots, where up to 3 dominant bars go above an axis break with their counts written on them; the `<name>_log.pdf` version with log10(count + 1) barplots is no longer drawn by default, `ncells_scale = c("break", "log")` brings it back).
Every UMAP plot shows the same random subset of at most `umap_max_cells` cells
(default 50,000, set in `run_analysis.R`); the UMAP embedding itself is
computed on all cells, once, and then reused from `R_intermediary/umap_BM.rds`. The number of communities per
5.1 variant (`n_communities`: default `"auto"`, or a number), the 5.1 variant whose
communities 5.2 compares (`community_variant`) and the minimum cells per sample
for 5.1 and 5.2 (`min_cells_sample`, default 100) are set in `run_analysis.R` too.
**Optional tumor label-transfer variant** (`tumor_transfer_variant <- TRUE` in `run_analysis.R`; set it to `FALSE` to drop it, nothing else changes): cells of the `tumor` metacluster whose MapMetSC label transfer is also a tumor type take the transferred tumor label (`spe$celltype_tumor_transfer`; all other cells keep their annotation). 04 writes its UMAP and bubble plot to `plots/04_phenotyping/tumor_transfer/`; 05.1 (`all` cell types only) and 05.2 are rendered again on it into `plots|tables/05.1_BM_cellularcomm_tumor_transfer/` and `plots|tables/05.2_BM_DA_tumor_transfer/` (reports `05.1_BM_cellularcomm_all_tumor_transfer.html`, `05.2_BM_DA_tumor_transfer.html`).

Each script reads the object written by the previous step, so the steps run in
order. Rendered HTML goes to `docs/`, objects, figures (`plots/<step>/`) and CSV tables (`tables/<step>/`) to
the output folder.

### Compared with MapMetSC

* BM samples only (`read_steinbock(pattern = "_BM_")`), all timepoints plus the
  controls; `RE1`/`RE2` are displayed as `T1`/`T2`.
* Not carried over: the adrenal-gland (AD) reference pipeline and its
  correlation step, the spatial analysis, the cell–cell communication analysis
  (05.2 DA compares BM sample groups instead of primary-tumor MNA / communities).
* Cellular communities (05.1) cluster the patient BM samples on **all**, the
  **immune** or the **T-cell** types, or on the (immune) **metaclusters** (MapMetSC: primary tumors on the tumor cell types), with the BM sample type
  (control / DE / T1 / T2 / REL) as an extra metadata track; each BM sample
  type, control BM included, is also clustered on its own.
* QC thresholds are the BM ones of MapMetSC.
* Frozen intermediaries (`kept_cells_BM.rds`, `pg_clusters_BM_k<k>.rds`,
  `umap_BM.rds`) are created
  by the pipeline itself on its first run (see
  [`data/R_intermediary/README.md`](data/R_intermediary/README.md)).
* The cluster → cell type annotation is new for MapMet2 (two-pass, below), with
  a SingleR label transfer from MapMetSC's annotated object as cross-check and
  backup.

## Data

MapMet2 uses the same data as MapMetSC. Download and extract the
MapMetIP-processed single-cell data from Zenodo
[(MapMetIP_ProcessedDataset.zip)](https://doi.org/10.5281/zenodo.13220634):

```bash
wget -P <path/to/extract/directory> https://zenodo.org/records/13220635/files/MapMetIP_ProcessedDataset.zip
unzip <path/to/extract/directory>/MapMetIP_ProcessedDataset.zip -d <path/to/extract/directory>
```

The scripts expect, as for MapMetSC:

```
/mnt/data
├── input_all             # MapMetIP_ProcessedDataset (intensities-*, regionprops, masks, img) + NB_Panel.csv
│                         #   and Supplementary_Tables/20260526_Suppl_Table1.xlsx (inside or next to it)
├── public_datasets       # Fetahu/, Lee/ and protein2gene.csv
└── output_mapmet2        # created automatically: rds/ (spe_*.rds; communities/), plots/, tables/, annotation/, R_intermediary/
```

All paths can be set with environment variables (read by `run_analysis.R` and by
each Rmd's `params`):

| variable | default | meaning |
|----------|---------|---------|
| `MAPMET2_INPUT` | `/mnt/data/input_all` | MapMetIP_ProcessedDataset folder |
| `MAPMET2_PUBLIC` | `/mnt/data/public_datasets` | public scRNA-seq references |
| `MAPMET2_OUTPUT` | `/mnt/data/output_mapmet2` | MapMet2 output — keep it separate from MapMetSC's output (same `spe_*.rds` names) |
| `MAPMET2_REFERENCE` | *(empty)* | MapMetSC's annotated `spe_04_phenotyping.rds`, used for the label transfer; empty = skip |
| `MAPMET2_INTERMEDIARY` | *(empty)* | extra folder searched first for frozen intermediaries / the filled annotation |
| `MAPMET2_ANNOTATION` | *(empty)* | path of the filled cluster annotation (default: the workbook in `<output>/annotation/`, see below) |
| `MAPMET2_ANNOTATION_FALLBACK` | `none` | `transfer` = use the SingleR-transferred MapMetSC labels when no filled annotation exists |
| `MAPMET2_START_FROM` | `start_from` in `run_analysis.R` (`01`) | first step to render (`01`–`08`); overrides the `start_from` default of `run_analysis.R` when set; earlier steps are skipped and their saved `spe_*.rds` objects reused, e.g. `04` to redo only the phenotyping / annotation (`MAPMET2_START_FROM=04 sbatch run_mapmet2_slurm.sh`) |

## Usage

Clone the repository and build the Apptainer image (see
[`apptainer/README.md`](apptainer/README.md); a GitHub Actions workflow can build
it too):

```bash
git clone https://github.com/ArthurDondi/MapMet2.git
cd MapMet2
./apptainer/build.sh                       # -> ./mapmet2.sif
```

Render the pipeline headless:

```bash
apptainer exec --bind <path/to/singlecelldata>:/mnt/data \
    --env MAPMET2_REFERENCE=/mnt/data/output/spe_04_phenotyping.rds \
    mapmet2.sif Rscript run_analysis.R
```

or on a SLURM cluster (edit the CONFIG block first):

```bash
mkdir -p logs
sbatch run_mapmet2_slurm.sh
```

A `Dockerfile` is provided for local RStudio use; the Apptainer image is the
tested route.

### Two-pass cell-type annotation

1. **First run.** `run_analysis.R` renders steps 1–4. On this first run:
   * `02_QC_1` freezes the kept-cell list (lost-cell clusters chosen by an
     IMC-DNA heuristic, shown in its heatmap);
   * `04_phenotyping` clusters the cells with phenograph for k = 15, 30, 45 and
     60 (`k_values` in `run_analysis.R`), freezes each clustering and writes
     `<output>/annotation/cluster_annotation_BM_template.xlsx`. Its first tab
     `annotation` is empty; then come one tab per k (`k15`, `k30`, ...) with the
     clusters of that k: cell counts and percentages per timepoint, plus the most
     frequent transferred MapMetSC label when `MAPMET2_REFERENCE` is set;
   * steps 5–7 are skipped.
2. **Check and annotate.** Inspect the bubble plots and heatmaps in
   `<output>/plots/02_QC_1/` and `<output>/plots/04_phenotyping/`.
   * Which lost-cell clusters were excluded is recorded in
     `<output>/tables/02_QC_1/<date>_lost_cell_clusters.csv` (one row per QC
     cluster: cells, mean IMC DNA and DAPI, flagged by the heuristic, cells
     excluded), in the job's `.err` log (`[02_QC_1] lost-cell exclusion ...`) and
     in `docs/02_QC_1.html`.
   * If the lost-cell heuristic picked the wrong cluster(s), set
     `lost_cell_clusters` in `run_analysis.R` and delete
     `R_intermediary/pg_clusters_BM_k*.rds`.
   * Compare the k values (UMAPs, bubble plots and heatmaps per k in
     `<output>/plots/04_phenotyping/`) and fill in `celltype` and `metacluster`
     for every cluster in the tab of the k you choose. Use the MapMetSC
     metacluster names where they apply; `tumor` and `other` are used by the
     correlation steps.
   * Copy the rows of the chosen k (with the `k` and `cluster` columns) into the
     **first tab** of `cluster_annotation_BM_template.xlsx` itself. Later runs
     never overwrite it (delete it to regenerate it).
3. **GMM subclustering (optional).** As in MapMetSC, mixed clusters are split
   in the `gmm-subclustering` chunk of `analysis/04_phenotyping.Rmd`
   (`subcluster_map` / `marker_map`; currently k = 15 cluster 39 on MPO, CD15,
   GD2 and CD56 and cluster 32 on CD14 and CD274, the second components getting
   the next free k = 15 numbers). **Pooled splits** (`pooled_map`) retrieve a
   population spread over several clusters: their cells are pooled and split by
   one GMM, and the component with the highest mean of the `positive` marker
   gets a new cluster number; currently the CD11c+ cells of k = 15 clusters 9,
   32 and 52 (the two parts of 32's CD14 / CD274 split) and 2, split on CD11c, form the next free number (53 if
   the raw clusters go up to 50). Its CD11c histograms per source cluster, the
   cells moved (`tables/04_phenotyping/gmm_pooled_splits.csv`) and a heatmap are
   in 04. In the workbook only the new cluster is added to annotate; the source
   clusters keep their annotation (comment `CD11c+ cells moved to ... - check`).
   The next run writes
   `<output>/annotation/cluster_annotation_BM_template_subclustering.xlsx`: a
   new first tab `annotations_after_subclustering` with the k = 15 clusters
   after the split (clusters that were not split carry over their annotation
   from the `annotation` tab; the split cluster and the new subcluster are
   empty), followed by all tabs of the first workbook. 04 stops until that
   first tab is complete; fill it and run again. It is the tab used from then
   on. A split added later (a new entry in `subcluster_map`) is added to that
   tab on the next run: the rows of the newly split cluster and of its new
   subcluster are emptied for re-annotation, every other row is kept, and the
   previous workbook is saved as `..._subclustering_backup_<date_time>.xlsx`.
4. **Final run.** Run `run_analysis.R` again: the frozen intermediaries are
   reused, the annotation is applied and steps 4–7 complete.

To skip the manual annotation, run with `MAPMET2_ANNOTATION_FALLBACK=transfer`
(requires `MAPMET2_REFERENCE`): the transferred MapMetSC cell types are then used.

## Acknowledgements

The analysis code is adapted from [MapMetSC](https://github.com/TaschnerMandlGroup/MapMetSC)
by [Daria Lazic](https://github.com/LazDaria),
[Sara Wernig-Zorc](https://github.com/sarawernig) and
[Simon Gutwein](https://github.com/SimonBon/).
