# seqtools
Dockerized and command-line tools for RNA-seq: alignment, DESeq2 differential expression, and downstream plots and pathway enrichment.

| Folder | What it does |
|---|---|
| `rnatools/` | STAR alignment (Docker) |
| `deseq2/` | DESeq2 (Docker), plus the downstream R scripts in `deseq2/build/src/` |
| `ggpubr/` | RStudio/ggpubr Docker image for plotting |

## To run STAR aligner
1. In rnatools/build folder, modify run_data.sh
```
-v /w5home/bmoore/sequencing:/mnt/sequencing # <your data directory>:<data directory on docker> (mounts volume dir to docker)
--fastq_dir /mnt/sequencing/01.RawData # where your fastqs are located
--reference_genome_dir /mnt/sequencing/Homo_sapiens_CRCh38 # where your reference genome is located: need gtf and primary fasta file
--output_dir /mnt/sequencing/02.alignment # directory to put the alignment output
--resume # flag to resume if stopped before alignment is finished
```
2. Run run_data.sh
```
source run_data.sh
```

## Input files for DESeq2 and the downstream scripts
All inputs are CSV files. Condition names must match exactly between the design and contrasts files (the scripts trim stray spaces, but not other typos).

- **counts**: genes as rows (Ensembl IDs in the first column), samples as columns
  ```
  ,mysample1,mysample2,mysample3,...
  ENSG00000000003,495,987,484,...
  ```
- **design**: one row per sample, with `sample` and `condition` columns. Sample names must match the counts column names
  ```
  sample,condition
  mysample1,my_control_condition
  mysample4,my_treatment_condition
  ```
- **contrasts**: one comparison per row, `treatment,control`, using values from the design `condition` column
  ```
  treatment,control
  my_treatment_condition,my_control_condition
  ```
Example files are in `deseq2/example_data/`.

## To run DESeq2
### With Docker
1. In deseq2 folder, modify run_deseq.sh file with options:
```
-v /w5home/bmoore/data/:/mnt/data # <your data directory>:<data directory on docker> (mounts volume dir to docker)
--design /mnt/data/design.csv # design matrix with sample and condition columns
--counts /mnt/data/counts.csv # counts file from mapping with genes as rows and samples as columns
--contrasts /mnt/data/contrasts.csv # what to compare with columns treatment and control (same values as the design condition column)
--output_dir /mnt/data/ # where you want output to go: same as data directory on docker
```
2. Run run_deseq.sh
```
source run_deseq.sh
```

#### Downstream scripts in Docker
`stewartlab/deseq2:v3`, which `:latest` also points to, has the packages for **every** script in `src/`, not just `deseq2.r`. The entrypoint is still `deseq2.r`, so it works as a drop-in for `run_deseq.sh`.

It is built by `Dockerfile.v3`, which adds the downstream packages on top of the earlier minimal image (pinned by digest, so nothing is reinstalled from scratch and a later push of `:latest` does not change the build). The original `Dockerfile`, which builds that minimal image from scratch, is unchanged. Rebuild from `deseq2/build/`:
```
docker build -f Dockerfile.v3 -t stewartlab/deseq2:v3 .
docker tag stewartlab/deseq2:v3 stewartlab/deseq2:latest     # if it should become the default
```
Run a script other than `deseq2.r` by overriding the entrypoint, e.g.:
```
docker run --rm -v /path/to/project:/mnt/data --entrypoint Rscript stewartlab/deseq2:v3 \
    /src/decoupler.R --deseq /mnt/data/01.DEseq2 --networks collectri \
    --out /mnt/data/04.tf_activity/decoupler
```
Scripts that query web services (`gprofiler.r`, `decoupler.R` with `collectri`) need internet access from the container.

### Without Docker
```
Rscript deseq2/build/src/deseq2.r \
    --counts counts.csv --design design.csv --contrasts contrasts.csv \
    --output_dir results/01.DEseq2 \
    --shrink ashr
```
Outputs in `--output_dir`:
- `normalized_counts.csv`: DESeq2 size-factor normalized counts for all samples
- `<treatment>_vs_<control>.csv`: one file per contrast with `baseMean`, `log2FoldChange`, `lfcSE`, `stat`, `pvalue`, `padj` and the normalized counts of the two groups. Gene symbols are in `gene.x`, Ensembl IDs in `Row.names`
- with `--shrink` (`ashr` default, `apeglm`, `normal` or `none`): extra `log2FoldChange_shrunk` and `lfcSE_shrunk` columns. Shrunken fold changes pull noisy low-count genes toward 0, which makes them better for ranking and plotting. `log2FoldChange`, `stat` and `padj` are not changed

## Running downstream steps separately
Every script is in `deseq2/build/src/` and is run with `Rscript <script> [options]`. Run any script with `--help` to see all of its options. The examples below assume DESeq2 output is in `results/01.DEseq2/`.

Each script also records how it was run, using the shared helper `run_info.R`, which must stay in the same folder as the scripts:
- `parameters.csv`: the script path, run time, working directory and every option used
- `sessionInfo.txt`: R and package versions

`deseq2.r` and `normalize.r` write these into their output folder. The other scripts prefix them with their output name (e.g. `PCA_vst_parameters.csv`, `treatment_vs_control_GO_sessionInfo.txt`), so several runs can share a folder.

A typical order:
1. `deseq2.r`: DE results and normalized counts
2. `normalize.r`: VST values (for PCA / heatmaps), optionally with a design formula
3. `pca.R`, `plotVolcano.R`, `plotHeatmap.R`, `plotScatter.R`: QC and result plots
4. `get_de_genes.R`: up/down gene lists
5. `gsea.R` (GSEA / ORA), `gprofiler.r` (g:Profiler GO enrichment), `gsva.R` (per-sample pathway scores)
6. `decoupler.R`: transcription factor / regulon activity per contrast (in the `stewartlab/deseq2:v3` image, or its own conda environment, see below)

### Normalized counts and VST (`normalize.r`)
Writes `normalized_counts.csv`, `vst_normalized_counts.csv`, `parameters.csv` and `sessionInfo.txt` into `--data_dir`, which is also where the input files are read from.
```
Rscript normalize.r --data_dir results/01.DEseq2 --counts counts.csv
# with a design (used by the VST; normalized counts do not depend on it):
Rscript normalize.r --data_dir results/01.DEseq2 --counts counts.csv \
    --metadata samples.csv --design "~ format + celltype + format:celltype"
```
- `--counts` / `--metadata` are file names inside `--data_dir`
- `--design` defaults to `~1`. Any other design needs `--metadata`: a CSV with a `sample` column plus one column per design variable

**Which file to use:** VST values are on a log2-like scale and are best for PCA, clustering and heatmaps. Scripts that filter on counts or model counts (`gsva.R`, `pca.R --mode norm`) expect `normalized_counts.csv`, not the VST file.

### PCA (`pca.R`)
```
Rscript pca.R --data results/01.DEseq2/vst_normalized_counts.csv --design design.csv \
    --mode vst --out results/02.plots/PCA_vst
Rscript pca.R --data results/01.DEseq2/normalized_counts.csv --design design.csv \
    --mode norm --out results/02.plots/PCA_norm.pdf
```
- `--mode vst` (recommended): top `--ntop` (500) most variable genes, no scaling, as `DESeq2::plotPCA`
- `--mode norm`: genes with count > 10 in at least 3 samples, `log2(x + 10)`, scaled PCA
- Only the samples in `--design` are used, so one counts file can be plotted for a subset of samples
- `--color_by` / `--shape_by`: any design column (default `condition`). `--label`: a design column or `none`
- Outputs: the plot, `<out>_coords.csv` (PC1–PC5 per sample) and `<out>_variance.txt`

### Volcano plot (`plotVolcano.R`)
```
Rscript plotVolcano.R --data results/01.DEseq2/treatment_vs_control.csv \
    --output results/02.plots/treatment_vs_control_volcano.png \
    --padj_cutoff 0.05 --l2fc_cutoff 1.5 --n_labels 15 --label_by padj
```
- Genes with `|log2FoldChange| >= --l2fc_cutoff` and `padj <= --padj_cutoff` are colored
- `--n_labels`: number of genes labelled on each side (default 10; `0` = none, `-1` = all significant). `--label_by padj` or `lfc` picks which ones
- Duplicate gene names keep the row with the lowest padj. Genes with `padj = 0` are drawn at the smallest non-zero padj

### Heatmap (`plotHeatmap.R`)
```
Rscript plotHeatmap.R --data heatmap_data.csv --output results/02.plots/heatmap.png \
    --log2 TRUE --subtract_row_means TRUE --cluster_rows TRUE --hide_row_names FALSE \
    --legend_title "Relative Expression"
```
- `--data`: a `gene` column plus one column per sample (DESeq2 statistic columns such as `log2FoldChange` and `padj` are dropped, so a contrast file can be used directly). `--gene_set`: optional CSV of genes to keep
- Color scale: `--min/--mid/--max` and `--min_color/--mid_color/--max_color`

### Scatter plot (`plotScatter.R`)
```
Rscript plotScatter.R --data scatter_data.csv --output results/02.plots/scatter.png --title "A vs B"
```
Plots the 2nd column (x) against the 3rd column (y) of `--data` and reports the Pearson correlation. Useful for comparing log2 fold changes of two contrasts.

### Up / down gene lists (`get_de_genes.R`)
Splits a DESeq2 result into up- and down-regulated genes, in the format `gsea.R` reads.
```
Rscript get_de_genes.R --deseq results/01.DEseq2/treatment_vs_control.csv --lfc 1 --pval 0.05
```
- Up: `log2FoldChange >= --lfc`, down: `log2FoldChange <= -lfc`, both with `padj < --pval` (use `--p_column pvalue` for raw p-values)
- Outputs (next to the input, or at `--out`): `<prefix>_up.csv`, `<prefix>_down.csv`, `<prefix>_de_genes.csv` (both, for ORA) and `<prefix>_universe.csv` (all genes, the ORA background)
- Adds `gene`, `gene_symbol` and `gene_id` columns (from the DESeq2 `gene.x` / `Row.names` columns)

### GSEA and over-representation analysis (`gsea.R`)
Uses fgsea with your GMT gene sets (e.g. MSigDB GO or KEGG) and always also runs Reactome.

`--gene_sets` is a CSV listing GMT files, with header `gmt`:
```
gmt
/path/to/GO_ontology/c5.go.bp.v2024.1.Hs.symbols.gmt
/path/to/GO_ontology/c5.go.cc.v2024.1.Hs.symbols.gmt
/path/to/GO_ontology/c5.go.mf.v2024.1.Hs.symbols.gmt
```

GSEA on the full ranked gene list (the `_universe.csv` from `get_de_genes.R`, which has the gene symbol columns `gsea.R` needs):
```
Rscript gsea.R --deseq treatment_vs_control_universe.csv \
    --gene_sets gene_sets_GO.csv --out results/03.enrich/treatment_vs_control
```
ORA of the up/down genes from `get_de_genes.R` (add `--ora_only` to skip GSEA):
```
Rscript gsea.R --deseq treatment_vs_control_de_genes.csv \
    --universe treatment_vs_control_universe.csv \
    --gene_sets gene_sets_GO.csv --out results/03.enrich/treatment_vs_control --ora_only
```
- `--deseq` / `--universe` need a `gene_symbol` or `gene` column. For raw `deseq2.r` output, run `get_de_genes.R` first and use its `_universe.csv` for GSEA
- `--rank_by`: column used to rank genes for GSEA. `stat` (default) balances effect size and confidence. `log2FoldChange_shrunk` ranks by effect size (needs `deseq2.r --shrink`). Don't use raw `log2FoldChange` or p-values: unshrunk fold changes are dominated by low-count genes, and p-values have no direction
- Output names: gene set results are `<out>_<label>_gsea*` / `_ora*`, where the label comes from the GMT file names (`c5.go.*` → `GO`, `*kegg*` → `KEGG`, both → `GO_KEGG`; override with `--gene_set_label`). Reactome results are `<out>_reactome_gsea*` / `_ora*`
- Each run writes the full table, a collapsed table of non-redundant pathways, and bar plots (plus a GSEA table plot)

### g:Profiler GO enrichment (`gprofiler.r`)
Queries the g:Profiler web service (needs internet) and reduces redundant GO terms with rrvgo.
```
Rscript gprofiler.r --genes genes.txt --genes_only T --organism hsapiens \
    --output_dir results/03.enrich --title "treatment vs control (up)"
```
- `--genes`: either a one-gene-per-line text file with `--genes_only T`, or a whitespace-delimited table with gene names as row names and `log2FoldChange` / `padj` columns, filtered with `--lfc` and `--padj` (a negative `--lfc` selects down-regulated genes)
- Custom gene sets: upload a GMT once with `Rscript gprofiler_upload_gmt.R --gmt my_sets.gmt` and pass the returned `gp__...` ID as `--organism`
- `--file2`: a second gene list plotted on the opposite side of the bar plots (e.g. up vs down)

### GSVA / ssGSEA (`gsva.R`)
Per-sample pathway scores, with optional limma tests between conditions.
```
Rscript gsva.R --data results/01.DEseq2/normalized_counts.csv --gene_set gene_sets_GO.csv \
    --design design.csv --contrasts contrasts.csv --out results/03.enrich/gsva_GO
```
- `--data` must be **normalized counts**, not VST: it filters on count > `--min_count` and uses a Poisson kernel
- `--method gsva` (default) or `ssgsea`. `--gene_set` takes one GMT or a CSV of GMTs
- Outputs: `<out>_gsva_scores.csv`, one limma table per contrast, and sample / condition / contrast heatmaps (`--top` or `--filter` picks the gene sets shown)

### TF and regulon activity (`decoupler.R`)
Infers transcription factor (or any gene-set) activity for each DESeq2 contrast with [decoupleR](https://saezlab.github.io/decoupleR/). It does not build a network from the bulk data: it scores a known network (a prior) against each contrast, so it works with few replicates and with public DE results.

How it scores: for each contrast and each source (a TF or regulon), a univariate linear model (ULM) is fit across all genes, `gene statistic ~ weight of the gene in the source's targets`. Weights are +1 (activated target), -1 (repressed target) or 0 (not a target). The activity score is the t-value of the slope. Positive means the targets move the way the network predicts (activated targets up, repressed targets down) in the first group of the contrast vs the second. P-values are BH-adjusted within each network and contrast.

Run it in the `stewartlab/deseq2:v3` Docker image (see [above](#downstream-scripts-in-docker)) or in the `decoupler` conda environment (see [Requirements](#requirements-without-docker)):
```
conda activate decoupler
Rscript decoupler.R --deseq results/01.DEseq2 --pattern "_vs_.*\.csv$" \
    --networks collectri --out results/04.tf_activity/decoupler
```
With a custom network as well (e.g. SCENIC regulons), and listing contrast files directly:
```
Rscript decoupler.R \
    --deseq results/01.DEseq2/treatmentA_vs_control.csv,results/01.DEseq2/treatmentB_vs_control.csv \
    --networks collectri,my_regulons.tsv --out results/04.tf_activity/decoupler
```
- `--deseq`: contrast CSVs (comma-separated) or a folder; with a folder, `--pattern` (regex, default `_vs_.*\.csv$`) picks the files. Each file needs a gene symbol column (`gene`, `gene.x` or `gene_symbol`) and the `--stat` column. The contrast name is the file name without `.csv`
- `--stat`: gene-level statistic, default `stat` (the DESeq2 Wald statistic: fold change weighted by its uncertainty). Rows with no statistic are dropped; duplicated symbols keep the row with the largest |statistic|
- `--networks`: comma-separated list of
  - `collectri`: the CollecTRI signed human TF-target network (Müller-Dott et al. 2023), downloaded with OmnipathR (needs internet)
  - a `.tsv` / `.txt` (tab) or `.csv` file with columns `source`, `target` and optionally `weight` (default 1). Use weight 1 for gene sets with no sign, such as SCENIC regulons, which are activating by construction. The network's label in output names is the file name
- `--minsize` (default 5): sources with fewer targets in the data are skipped. `--top` (default 25; 0 = all): sources shown in the heatmap and per side in the bar plots. `--padj` (default 0.05): significance threshold in the plots
- Outputs, per network `<net>`:
  - `<out>_<net>_activities.csv`: source, contrast, score, p_value, padj, n_targets
  - `<out>_<net>_heatmap.pdf`: scores, sources x contrasts (`*` padj < 0.05, `**` < 0.01, `***` < 0.001)
  - `<out>_<net>_barplots.pdf`: top sources per contrast
  - `<out>_parameters.csv`, `<out>_sessionInfo.txt`
- Read scores as evidence that a TF's known targets shifted, not as a measure of the TF's own expression or binding. A TF can score high with unchanged mRNA (e.g. activated by phosphorylation)

### Running the whole pipeline (`main.py`)
`main.py` runs DESeq2, filtering, g:Profiler and the plots in one go:
```
python deseq2/build/src/main.py --counts counts.csv --design design.csv --contrasts contrasts.csv \
    --gmt my_sets.gmt -o results/
```
It **deletes the contents** of its output subfolders before each run. Running the scripts separately (above) gives more control.

## Requirements (without Docker)
The downstream scripts need R 4.4 with Bioconductor 3.20. They were tested with the versions below.

1. Create a conda environment with R and the build tools:
   ```
   conda create -n deseq2 -c conda-forge r-base=4.4 r-biocmanager r-optparse \
       compilers make libxml2 libcurl openssl zlib
   conda activate deseq2
   ```
2. Install the R packages (inside the activated environment):
   ```
   Rscript -e 'BiocManager::install(c(
       "DESeq2", "apeglm", "AnnotationDbi", "org.Hs.eg.db", "fgsea", "reactome.db",
       "GSVA", "limma", "ComplexHeatmap", "rrvgo"), update = FALSE, ask = FALSE)'
   Rscript -e 'install.packages(c(
       "ashr", "data.table", "ggplot2", "ggrepel", "ggpubr", "circlize", "gprofiler2",
       "devEMF", "dplyr", "tidyr", "tibble", "reshape2"), repos = "https://cloud.r-project.org")'
   ```
   Activate the environment before installing. Running `Rscript` from the environment without activating it leaves `make` off the `PATH`, and packages that compile code fail with `make: command not found`.
3. Optional: `org.Dr.eg.db` / `org.Mm.eg.db` for zebrafish / mouse in `gprofiler.r`.
4. `main.py` needs Python 3 (standard library only).
5. Outside Docker, `decoupler.R` runs in its own conda environment. Bioconda has no OmnipathR build for R 4.4, and installing it into the R 4.4 environment through conda would upgrade most of its packages, so this environment uses R 4.5. (Inside an R 4.4 / Bioconductor 3.20 install, `BiocManager::install(c("decoupleR", "OmnipathR"))` also works; that is what the v3 Docker image does.)
   ```
   conda create -n decoupler -c conda-forge -c bioconda r-base=4.5 \
       bioconductor-decoupler bioconductor-omnipathr bioconductor-complexheatmap \
       r-optparse r-dplyr r-tidyr r-readr r-ggplot2 r-circlize
   ```

| Package | Tested version | Used by |
|---|---|---|
| R | 4.4.3 | all |
| DESeq2 | 1.46.0 | deseq2.r, normalize.r |
| apeglm / ashr | 1.28.0 / 2.2.63 | deseq2.r `--shrink` |
| AnnotationDbi / org.Hs.eg.db | 1.68.0 / 3.20.0 | deseq2.r, normalize.r, gsea.R, gsva.R |
| fgsea / reactome.db / data.table | 1.32.2 / 1.89.0 / 1.17.0 | gsea.R |
| GSVA / limma | 2.0.7 / 3.62.2 | gsva.R |
| ComplexHeatmap / circlize | 2.22.0 / 0.4.18 | gsva.R, plotHeatmap.R |
| ggplot2 / ggrepel / ggpubr | 4.0.5 / 0.9.6 / 0.6.0 | plots |
| gprofiler2 / rrvgo / devEMF | 0.2.3 / 1.18.0 / 4.5.1 | gprofiler.r |
| dplyr / tidyr / tibble / reshape2 | 1.1.4 / 1.3.1 / 3.2.1 / 1.4.4 | gprofiler.r |
| optparse | 1.9.1 | all |
| decoupleR / OmnipathR | 2.12.0 / 3.14.0 (Docker), 2.16.0 / 4.0.4 (conda) | decoupler.R |

`decoupler.R` was tested in both the `stewartlab/deseq2:v3` image (R 4.4.1 / Bioconductor 3.20) and the `decoupler` conda environment (R 4.5), and gives the same scores in each. In OmnipathR 3.14 `decoupleR::get_collectri()` fails before it downloads anything; the script falls back to the OmniPath web API, which returns the same network, and saves it as `<out>_collectri_network.tsv`.
