# GO Enrichment — NRF1 promoter motif & gene ontology

Assignment: **Understanding biological functions from a list of genes**  
Instructions: [`CBB-Projects/gene_onotology_analysis/README.md`](../CBB-Projects/gene_onotology_analysis/README.md)

Search **500 bp upstream promoter** regions for the NRF1 motif **`GCGC[ACGT]{2}GCGC`** (`GCGC..GCGC`), build a gene list, then run **GO Biological Process** enrichment with **clusterProfiler**.

---

## Folder layout

```
GO_Enrichment/
├── README.md                 ← this file
├── codes/
│   ├── make_bed.py           # annotation → TSS BED
│   ├── find_nrf1.py          # motif scan on promoter FASTA
│   └── go_enrichment.R       # GO enrichment + plots
├── result/
│   └── go_results.csv        # enrichment table (after R step)
├── human_gene_annotation.tsv.gz   # input (or symlink from CBB-Projects)
├── hg38.fa                          # human genome (download separately)
├── tss_sorted_clean.bed             # TSS BED (generated)
├── promoter_500bp_fixed.bed         # 500 bp promoters (bedtools slop)
├── promoter_sequences.fa            # extracted DNA (bedtools getfasta)
├── nrf1_genes.txt                   # genes with motif (generated)
└── nrf1_gene_list.txt / nrf1_final_genes.txt   # optional gene lists
```

---

## Required data (two different files)

| File | What it is | Where to get it |
|------|------------|-----------------|
| **`human_gene_annotation.tsv.gz`** | Gene names, TSS, strand, chromosome | `CBB-Projects/gene_onotology_analysis/` |
| **`hg38.fa`** | Full human reference genome (~3 GB uncompressed) | [UCSC hg38.fa.gz](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz) → `gunzip -c data/hg38.fa.gz > hg38.fa` |

Do **not** use `gunzip` on the annotation file to create `hg38.fa` — that file is a table, not the genome.

---

## Environment

Use **conda** (Anaconda is fine; mamba is optional):

```bash
conda create -n go_enrichment python=3.12 -y
conda activate go_enrichment
conda install -y -c bioconda -c conda-forge \
  bedtools samtools emboss \
  r-base r-ggplot2 \
  bioconductor-clusterprofiler bioconductor-org.hs.eg.db bioconductor-enrichplot
```

---

## Pipeline (run from `GO_Enrichment/`)

### 1. TSS BED from annotation

```bash
cd codes
python make_bed.py
cd ..
# → produces tss.bed; rename/sort as needed → tss_sorted_clean.bed
```

`make_bed.py` expects `human_gene_annotation.tsv.gz` in the **current directory** (copy or symlink into `codes/` before running, or run from project root with paths adjusted).

### 2. Strand-aware 500 bp promoters (`bedtools slop`)

Index genome once:

```bash
samtools faidx hg38.fa
cut -f1,2 hg38.fa.fai > hg38.chrom.sizes
```

Extend TSS upstream 500 bp (strand-aware):

```bash
bedtools slop -i tss_sorted_clean.bed -g hg38.chrom.sizes -l 500 -r 0 -s > promoter_500bp_fixed.bed
```

### 3. Extract promoter sequences

```bash
bedtools getfasta -fi hg38.fa -bed promoter_500bp_fixed.bed -name -fo promoter_sequences.fa
```

### 4. NRF1 motif → gene list

```bash
cd codes
python find_nrf1.py
cd ..
# → nrf1_genes.txt in project root (one gene symbol per line)
```

`find_nrf1.py` reads `promoter_sequences.fa` from the working directory.

### 5. GO enrichment (R)

```bash
cd codes
Rscript go_enrichment.R
cd ..
mv codes/go_results.csv codes/go_*.png result/   # optional: keep outputs in result/
```

Produces:

- `go_results.csv` — enriched GO terms  
- `go_dotplot.png`, `go_barplot.png`, `go_cnetplot.png`

---

## Motif

NRF1 recognition sequence: **`GCGC` + any 2 bases + `GCGC`**  
Regex used in code: `GCGC[ACGT]{2}GCGC` (case-insensitive).

---

## Reference

Compare structure with [`referenceSolution/GO_Enrichment/`](../referenceSolution/GO_Enrichment/) (instructor BED/slop workflow). This repo uses your own scripts under `codes/`.

---

## Troubleshooting

| Problem | Fix |
|---------|-----|
| `Permission denied` on push | Log in as the repo owner on GitHub, or use a personal fork. |
| `mamba: command not found` | Use `conda` instead of `mamba`. |
| `hg38.fa` missing / wrong file | Download genome from UCSC; do not decompress the annotation `.gz` as `hg38.fa`. |
| `conda` stuck on “Collecting package metadata” | Wait (first bioconda solve can take 10–20+ minutes) or install packages in smaller batches. |
| R cannot find `nrf1_genes.txt` | Run `find_nrf1.py` from `codes/` with `promoter_sequences.fa` in the parent directory, or copy the file into `codes/`. |
