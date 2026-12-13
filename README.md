<img width="4306" height="123" alt="image" src="https://github.com/user-attachments/assets/9ed1661f-723e-4a5c-99ce-b621742174a9" /># miniTEQuant — MiniTEQuant: Deciphering cell-type and spatial heterogeneity in transcript isoform and transposable element expression from long-read transcriptomics

miniTEQuant is a long-read RNA-seq isoform quantification tool that supports single-cell (SC) and spatial transcriptomics (ST) analyses. It uses a community-based EM algorithm (expectation-maximization) to estimate isoform abundances from long-read alignments. It also provides transposable element (TE) quantification at the per-cell and per-spot level.

## Table of Contents

- [Features](#features)
- [Installation](#installation)
- [Data Preparation](#data-preparation)
- [Quick Start](#quick-start)
- [Subcommand: `quantify`](#subcommand-quantify)
- [Subcommand: `cal_TE`](#subcommand-cal_te)
- [Stereo-seq preprocessing](#stereo-seq-preprocessing)
- [Output Files](#output-files)
- [Full Pipeline Examples](#full-pipeline-examples)
![miniTEQuant Overview](Framework.png) 

## Features

- **Multi-mode support**: single-cell (10x Chromium) and spatial transcriptomics (Visium / Visium HD / Stereo-seq)
- **High-resolution spatial preprocessing** (`spatial_preprocessing`) splits Stereo-seq PacBio HiFi or ONT reads, corrects CIDs and MIDs, and groups CIDs into cells or spots when `--barcode2spot` is supplied.
- **EM-based isoform quantification**: community-based parallel EM on gene-level bipartite graphs
- **UMI deduplication**: exact-match UMI collapsing in SC/ST modes
- **TE quantification**: annotates transcripts by TE overlap and computes TE expression at locus / subfamily / family / class level for per-cell and per-spot data

### Choose a starting point

| Available input | Start here |
|---|---|
| Genome-aligned reads with barcodes and UMIs | [Quick Start](#quick-start) for SC or ST |
| Raw Stereo-seq reads | [Stereo-seq preprocessing](#stereo-seq-preprocessing) |
| Visium HD alignments with CB and UB | [Spatial transcriptomics mode](#spatial-transcriptomics-mode) |
| Isoform count matrix or GTF files alone | [TE quantification inputs](#quantification-inputs) |

## Installation

Run the examples in Bash from the project root. Use the source revision that contains `quantification/main.py`. If the cloned checkout has a different layout, switch to the matching revision before continuing.

```bash
git clone https://github.com/calm109/miniTEQuant.git
cd miniTEQuant
test -f quantification/main.py
conda env create -f environment.yml
conda activate miniTEQuant
python quantification/main.py quantify -h
python quantification/main.py cal_TE -h
```

### Additional dependencies for SC / ST modes

The project environment includes `pysam`. The commands below use separate command-line tools for raw reads. For existing tagged alignments or MEX matrices, skip the steps that produced those inputs.

| Tool | Purpose | When needed |
|------|---------|---------|
| [minimap2](https://lh3.github.io/minimap2/minimap2.html) | Long-read genome alignment | Unaligned reads |
| [samtools](https://www.htslib.org/doc/samtools.html) | Sort and index alignments or read BAM for UMI deduplication | BAM workflows |
| [flexiplex](https://davidsongroup.github.io/flexiplex/) | Barcode discovery and demultiplexing | Compatible 10x libraries |
| [nailpolish](https://davidsongroup.github.io/nailpolish/reference/output-format/) | UMI-based read deduplication and consensus | Optional before alignment |

```bash
# Alignment and BAM handling
conda install -c bioconda minimap2
conda install -c bioconda samtools
# Only for the Flexiplex workflow
conda install -c bioconda -c conda-forge flexiplex
```

 On Linux, save the binary as `nailpolish`, then run the following commands.

```bash
# nailpolish (Linux precompiled binary)
# Run the commands below. They create a `bin` folder in your **home directory** (`~/bin`) and put `nailpolish` there.
wget https://github.com/DavidsonGroup/nailpolish/releases/download/v0.2.3/nailpolish
chmod +x nailpolish
mkdir -p ~/bin && mv nailpolish ~/bin/
echo 'export PATH=~/bin:$PATH' >> ~/.bashrc && source ~/.bashrc
```

If you start a new shell, activate `miniTEQuant` and make sure the required executables are still on `PATH`.

## Data Preparation

### SC / ST preprocessing with Flexiplex and Nailpolish

For compatible 10x 3′ v3 reads, extract barcodes with Flexiplex, then optionally generate consensus reads with Nailpolish. Supply a chemistry-specific whitelist for discovery filtering. If you have a sample barcode list, skip discovery and use that list with `-k`.

```bash
# 1. Barcode discovery (generate whitelist)
gunzip -c reads.fastq.gz | flexiplex -d 10x3v3 -f 0 -p 16 > flexiplex.out
flexiplex-filter flexiplex_barcodes_counts.txt > flexiplex_barcodes_final.txt

# 2. Demultiplexing against the whitelist
# If you already have a barcode whitelist (e.g. a spatial barcode whitelist), skip step 1 (Barcode discovery),
# replace flexiplex_barcodes_final.txt with your own whitelist file,
# and run step 2 (Demultiplexing against the whitelist) directly.
gunzip -c reads.fastq.gz | flexiplex -d 10x3v3 -p 16 -k flexiplex_barcodes_final.txt > demux.fastq

# 3. UMI deduplication and consensus generation
nailpolish index --skip-unmatched demux.fastq
nailpolish summary demux.fastq
nailpolish consensus -t 16 demux.fastq > dedup.fastq
```

For a compatible Visium library, use a plain list of spatial barcode sequences with `-k`. For Visium HD, start from alignments with `CB` and `UB` or use a barcode caller matched to the library. The built-in raw read detector supports Stereo-seq.

### Long-read alignment (all modes)

Use `minimap2` to align long reads to the **reference genome** in spliced mode. Build a `.mmi` index first to speed up repeated runs.

```bash
# ONT cDNA
minimap2 -x splice -d genome.ont.mmi genome.fa
minimap2 -y -ax splice --MD --secondary=no -G 200k -t 16 genome.mmi reads.fastq.gz \
   | samtools view -b | samtools sort -@ 8 -t CB -O SAM -o LR.sam

# PacBio HiFi / Iso-Seq
minimap2 -x splice:hq -d genome.hifi.mmi genome.fa
minimap2 -y --secondary=no -ax splice:hq --MD -t 16 genome.mmi reads.fastq.gz \
    | samtools view -b | samtools sort -@ 8 -t CB -O SAM -o LR.sam
```

Choose one alignment block. `-y` copies FASTQ comments into SAM. For tag mode, check that those comments already contain tab-separated `CB:Z:` and `UB:Z:` fields. Read-name mode uses the final two fields of the read name.

### High-resolution ST preprocessing (Stereo-seq)

For Stereo-seq long-read libraries (PacBio HiFi or ONT), use the built-in `spatial_preprocessing` module. It splits concatenated reads into individual molecules, identifies the CID and MID of each molecule, corrects CIDs against the chip whitelist, corrects MID sequencing errors (pre-alignment, edit distance 1 within each CID), optionally aggregates CIDs into cells / spots (`--barcode2spot`), and writes a FASTQ ready for minimap2. After alignment, `deduplicate_umis.py` collapses MIDs per CID and gene before `quantify`.

```bash
# 1. Split concatenated reads, correct CID / MID
python quantification/spatial_preprocessing/extract_spatial_tags.py \
    -i hifi_reads.fastq.gz \
    -w cid_whitelist.txt \
    --data_type pacbio \
    -o sp_tags_out \
    -t 16
# Optional mapping with CID in column 4 and cell in column 3
# Append --barcode2spot cell_map.tsv:3:2 to the extraction command.

# 2. Align and preserve the CB, UB and XC tags
minimap2 -y --secondary=no -ax splice:hq --MD -t 16 \
    genome.hifi.mmi sp_tags_out/sp_tags.fastq \
    | samtools sort -@ 8 -o LR.sorted.bam -
samtools index LR.sorted.bam

# 3. Post-alignment MID deduplication
python quantification/spatial_preprocessing/deduplicate_umis.py \
    -i LR.sorted.bam -g annotation.gtf -o LR.dedup.sam --umi_ed 4 -t 8

# 4. Quantify (barcodes are read from the CB / UB tags)
python quantification/main.py quantify \
    -gtf annotation.gtf -lrsam LR.dedup.sam \
    --st_mode --no_barcode_in_readname -t 16 -o quant_out
```

**ONT** reads use `--data_type nanopore` and a separate index. See the [Stereo-seq ONT example](#high-resolution-spatial-pipeline-stereo-seq-ont).

In cell / spot mode (`--barcode2spot`), extraction drops molecules whose CID has no mapping. To count individual CIDs, omit the mapping and use the coordinate whitelist.

See [Stereo-seq preprocessing](#stereo-seq-preprocessing) for the arguments and output files, [MID (UMI) handling](#mid-umi-handling) for the three stages and [Full Pipeline Examples](#full-pipeline-examples) for complete scripts.

### TE annotation preparation (for `cal_TE`)

`cal_TE` requires a TE GTF (`-te_gtf`) on the same genome assembly as the transcript GTF. To convert a RepeatMasker `.out` file, run `repeatmasker_to_gtf.py` once.

```bash
python quantification/te_analysis/repeatmasker_to_gtf.py \
    -i repeatmasker.fa.out \
    -o TE_annotation.gtf
```

| Argument | Description |
|---|---|
| `-i` / `--input` (required) | Input RepeatMasker `.out` file path |
| `-o` / `--output` (required) | Output GTF file path for TE annotations |

The converter skips the standard three-line RepeatMasker header and writes one GTF exon per accepted repeat. It records the following attributes.

| GTF attribute | Meaning |
|---|---|
| `gene_id` | Repeat subfamily |
| `transcript_id` | Unique copy name built from the subfamily and a running number |
| `class_id`, `family_id` | Repeat class and family |
| `locus` | Chromosome and coordinates, without the `chr` prefix |
| `consensus_length`, `truncated_proportion` | Consensus length and estimated aligned fraction from the repeat coordinates |

The resulting `TE_annotation.gtf` is the `-te_gtf` input for the [`cal_TE` subcommand](#subcommand-cal_te).

### Code layout

The `quantification/` directory contains the CLI and three packages.

| Path relative to `quantification/` | Role |
|---|---|
| `main.py` | `quantify` and `cal_TE` command entry point |
| `long_read_em/` | Long-read communities and conditional probabilities |
| `per_barcode_em_quantification.py` | Single-cell and spatial isoform counting |
| `spatial_preprocessing/` | Stereo-seq tag extraction and UMI deduplication |
| `te_analysis/` | RepeatMasker conversion, transcript annotation and per-barcode TE counting |

### Reference checks

Use the same transcript annotation for `quantify` and `cal_TE`. Both commands need exon records with transcript and gene IDs. The TE overlap routines compare intervals on the same chromosome and strand.

With an existing TE GTF, check that each TE copy has a distinct `transcript_id`. Reusing one identifier across copies of the same class can combine their overlap records.

## Quick Start

Start with `LR.sam` containing `CB` and `UB` tags. For Stereo-seq reads processed as above, substitute `LR.dedup.sam`. Choose the mode that matches your sample.

### Single-cell mode

```bash
# Step 1–3: demux → dedup → align (see Data Preparation)

# Step 4: isoform quantification
python quantification/main.py quantify \
    -gtf annotation.gtf \
    -lrsam LR.sam \
    --sc_mode \
    --no_barcode_in_readname \
    --cb_tag CB --umi_tag UB \
    -t 16 \
    -o output/sc

# Step 5: TE quantification
python quantification/main.py cal_TE \
    -gtf annotation.gtf \
    -te_gtf TE_annotation.gtf \
    --sc_quant output/sc \
    -t 16 \
    -o output/sc/te
```

The isoform and gene matrices appear under `output/sc/SC_output/`. Per-cell TE counts go to `output/sc/SC_output/TE/`.

### Spatial transcriptomics mode

```bash
# Step 1–3: demux → dedup → align (see Data Preparation)

# Step 4: isoform quantification
python quantification/main.py quantify \
    -gtf annotation.gtf \
    -lrsam LR.sam \
    --st_mode \
    --no_barcode_in_readname \
    -t 16 \
    -o output/st

# Step 5: TE quantification
python quantification/main.py cal_TE \
    -gtf annotation.gtf \
    -te_gtf TE_annotation.gtf \
    --st_quant output/st \
    -t 16 \
    -o output/st/te
```

For Visium HD, optionally add `--barcode_whitelist tissue.txt` and `--tissue_positions tissue_positions.csv` to `quantify`. Only the whitelist filters barcodes. Per-spot TE counts go to `output/st/ST_output/TE/`.

## Subcommand: `quantify`

```text
python quantification/main.py quantify -gtf GTF -lrsam ALIGNMENT \
    -o OUT (--sc_mode | --st_mode) [options]
```

### Required arguments

| Argument | Description |
|---|---|
| `-gtf` / `--gtf_annotation_path` | Path to transcript GTF annotation file |
| `-o` / `--output_path` | Output directory |
| `-lrsam` / `--long_read_sam_path` | Genome-aligned SAM, or BAM with filtering enabled |

### Mode flags (choose exactly one)

| Flag | Description |
|---|---|
| `--sc_mode` | Single-cell mode. Count isoforms and genes per cell. |
| `--st_mode` | Spatial mode. Count per spot, bin, CID or mapped cell. |

### Barcode and UMI options for both modes

| Argument | Default | Description |
|---|---|---|
| `--barcode_in_readname` | `True` | Parse the suffix `_BARCODE_UMI` from the read name. |
| `--no_barcode_in_readname` | off | Read barcode and UMI from SAM tags. |
| `--barcode_separator` | `_` | Separator for the two read-name fields. |
| `--cb_tag` | `CB` | Cell or spot barcode tag in tag mode. |
| `--umi_tag` | `UB` | UMI tag in tag mode. |
| `--umi_dedup_hamming` | `0` | Compatibility option. Nonzero values trigger a warning. Matching remains exact. |

A missing barcode excludes the read. For a tagged barcode without a UMI, the read name becomes the molecule key. Verify both fields before counting.

### General optional arguments

| Argument | Default | Description |
|---|---|---|
| `-t` / `--threads` | `1` | Number of parallel worker processes |
| `--max_em_iterations` | `200` | Maximum EM iterations per cell or spot |
| `--isoform_boundary_tolerance` | `20` | Tolerance (bp) for matching LR read start/end to isoform boundaries |
| `--junction_boundary_tolerance` | `5` | Tolerance (bp) for matching splice junction sites |
| `--read_junction_min_map_length` | `15` | Minimum mapped segment length at a junction, in bp |
| `--multi_mapping_filtering` | `best` | Alignment filtering and sorting, as detailed below |
| `--long_read_em_method` | `LR` | `LR` and `LIQA_modified` select the same implementation. |
| `--long_read_cond_prob_method` | `form_2` | Also accepts `form_1`, `no_read_length` and `no_isoform_specific`. |
| `--read_len_dist_sm_dict_path` | `None` | Optional pickle containing the read-length distribution and Sm factors. |

### Spatial transcriptomics mode arguments

| Argument | Default | Description |
|---|---|---|
| `--barcode_whitelist` | `None` | Plain text, one retained barcode per line. |
| `--tissue_positions` | `None` | Six-column Visium CSV, with or without a header. Reports total and in-tissue counts only. |

The parser strips a trailing hyphen and digits such as `-1` from both input barcodes and whitelist entries. If different samples reuse the same barcode core, quantify them separately. Join coordinates using the normalized barcode.

## Subcommand: `cal_TE`

Annotates transcripts by overlap with transposable elements. Supply an isoform count matrix to compute TE counts per cell or spot. See [TE annotation preparation](#te-annotation-preparation-for-cal_te) for the required TE GTF.

```text
python quantification/main.py cal_TE -gtf GTF -te_gtf TE_GTF -o OUT [options]
```

### Required inputs and worker count

| Argument | Description |
|---|---|
| `-gtf` / `--gtf_annotation_path` | Path to transcript GTF annotation file |
| `-te_gtf` / `--te_gtf_path` | Path to TE GTF annotation file |
| `-o` / `--output_path` | Output directory |
| `-t` / `--threads` (optional) | Worker processes for chromosome groups. Default `1`. |

### TE annotation thresholds

| Argument | Default | Description |
|---|---|---|
| `--first_exon_threshold` | `50.0` | First-exon TE proportion (%) threshold for TE-derived transcript detection |
| `--total_threshold` | `50.0` | Full-transcript TE proportion (%) threshold |
| `--te_overlap_threshold` | `10` | Overlap at or below this many bp yields `Gene-alone`. |
| `--te_ratio_threshold` | `80.0` | Exonic coverage (%) must exceed this value for `TE-alone`. |
| `--te_feature_threshold` | `50` | Overlap must exceed this many bp in a TSS or TES window to trigger the corresponding end feature. |

A transcript enters `TE_derived_transcripts.tsv` when the first-exon or whole-transcript overlap meets its threshold. This subset is separate from the classification rule.

Above the `Gene-alone` cutoff, `TE-alone` requires both the coverage threshold and the TSS threshold to be exceeded. Remaining transcripts are `TE-Gene`.

### Counting options

`--percent_threshold` defaults to `0.5`. An association qualifies when overlap length divided by the individual TE length reaches this fraction. Use `0.5` for 50%, whereas `--total_threshold 50` uses percentage points.

`--output_loci` is enabled by default. The CLI has no option to turn it off. Levels without qualifying features are skipped.

### Quantification inputs

Omit all four options for annotation alone. You can combine inputs to process multiple matrices with the same reference.

| Argument | Description |
|---|---|
| `--sc_quant` | miniTEQuant SC run directory. Writes to `<sc_quant>/SC_output/TE/`. |
| `--st_quant` | miniTEQuant ST run directory. Writes to `<st_quant>/ST_output/TE/`. |
| `--custom_sc_quant` | External cell MEX. Writes to `<output_path>/Custom_SC_TE_output/`. |
| `--custom_st_quant` | External spot MEX. Writes to `<output_path>/Custom_ST_TE_output/`. |

### Matrix layout and transcript matching

All four inputs expect a 10x-style MEX triplet (`barcodes.tsv`, `features.tsv`, `matrix.mtx`). Each file may be plain text or gzip-compressed. The count matrix must have one row per isoform and one column per barcode. Use integer counts, not CPM.

miniTEQuant searches `SC_output/isoform/` or `ST_output/isoform/` for the selected mode, then `isoform/`, then the supplied directory itself.

Matching tries an exact transcript ID from column 1 of `features.tsv`, then ignores a trailing numeric version (so `ENST00000448958` matches `ENST00000448958.2`). It retries the same lookup with column 2 if available.

Check warnings about low ID match rates. Unmatched features contribute to `Gene-alone` classification counts and have no TE-level assignment. Include novel isoforms in the transcript GTF when needed.

### TE quantification from external per-cell results

```bash
python quantification/main.py cal_TE \
    -gtf annotation.gtf \
    -te_gtf TE_annotation.gtf \
    --custom_sc_quant /path/to/other_tool/per_cell_isoform_mex_dir \
    -t 16 \
    -o output/te
```

Custom modes write TE counts beneath `-o`, leaving the input directory untouched.

### Transcript annotation alone

To inspect transcript structure without a count matrix, omit the quantification inputs. This runs the annotation and classification steps only.

```bash
python quantification/main.py cal_TE \
    -gtf annotation.gtf \
    -te_gtf TE_annotation.gtf \
    -t 16 \
    -o output/te
```

The per-transcript structure information is written to `output/te/transcript_quantification_with_TE.tsv`.

### TE annotation columns

| Column | Description |
|---|---|
| `transcript_id` | Transcript ID |
| `gene_id` | Gene ID |
| `transcript_TPM` | Placeholder set to `0.0`. SC and ST counts come from the input matrices. |
| `transcript_length` | Sum of exon lengths (bp) |
| `num_TEs` | Number of distinct TE elements overlapping this transcript |
| `TE_class` | Distinct classes separated by semicolons. |
| `transcript_classification` | TE classification: `Gene-alone`, `TE-alone`, `TE-Gene` |
| `transcript_sub_classification` | Sub-classification for `TE-Gene` transcripts, comma-separated if multiple: `TSS`, `TE-terminating`, `TE-exonization` |
| `first_exon_TE_proportion` | TE proportion in the first exon (%) |
| `total_transcript_TE_proportion` | TE proportion across the full transcript (%) |
| `tss_200_overlap` / `tes_200_overlap` | TE overlap in bp within 200 bases of each end, clipped to the corresponding terminal exon. |
| `locus` / `subfamily` / `family` / `class` | Semicolon-separated TE locus / subfamily / family / class for each overlapping TE |
| `length` / `overlap_length` | Semicolon-separated TE length / overlap length (bp) for each overlapping TE |

**Window coverage limitation.** The current implementation computes both end windows only for transcripts with a recorded first-exon TE overlap. Otherwise both fields default to zero. Check the terminal exon directly before interpreting a zero `tes_200_overlap` as evidence that no TE overlaps it.

## Stereo-seq preprocessing

Use `quantification/spatial_preprocessing/extract_spatial_tags.py` for Stereo-seq long reads (PacBio HiFi or ONT). The detector follows [spl-IsoQuant](https://github.com/algbio/spl-IsoQuant). The module uses `sp_tags` as its default output prefix. Run the following command to list all options.

```bash
python quantification/spatial_preprocessing/extract_spatial_tags.py -h
```

### Stereo-seq read structure

```
PC1 primer → CID (25 nt) → linker → MID (10 nt) → polyT → cDNA → TSO
```

A read can contain several concatenated molecules, in either orientation; both strands are searched.

### Processing steps

1. **Detect each molecule**: polyT → linker (the anchor; no linker, no molecule) → PC1 primer → CID (between primer and linker) → MID (between linker and polyT) → TSO (end of the molecule). Adapters are found by k-mer seeding plus local alignment, so sequencing errors are tolerated.
2. **Correct the CID** by aligning whitelist candidates. The minimum score defaults to the CID length minus three. Set `--min_bc_score` to override it.
3. **Split concatenated reads** (disable with `--no_split`); in multi-molecule reads only molecules closed by a TSO are written.
4. **Correct MIDs** within each CID (edit distance ≤ `--umi_ed`, default 1; see [MID (UMI) handling](#mid-umi-handling)).
5. **Write** the tagged reads, setting `CB` / `UB` according to the quantification unit below.

### Quantification unit: CID or spot

| Mode | `CB` | `UB` | Count matrix columns |
|---|---|---|---|
| default | CID | MID | one per CID (bin1) |
| `--barcode2spot` | cell or spot ID | CID + MID | one per cell / spot |

The mapping format is `FILE[:ID_COL:SPOT_COL]`. Columns start at zero. For a file with the columns `x`, `y`, `CellID`, `CID`, use `--barcode2spot cell_map.tsv:3:2`. The default is `0:1`.

- Molecules whose CID is not in the file (e.g. between cells) are dropped and counted as `Molecules dropped: spatial ID not in barcode2spot` in `sp_tags.stats.tsv`.

### Tag extraction arguments

| Argument | Default | Description |
|---|---|---|
| `-i` / `--input` (required) | — | FASTQ / FASTA (optionally `.gz`) or unaligned BAM |
| `-o` / `--output_dir` (required) | — | Output directory |
| `--platform` | `stereo` | Only the Stereo-seq detector is registered. |
| `--prefix` | `sp_tags` | Output file prefix |
| `-w` / `--whitelist` | — | CID whitelist: `CID [x y]` per line (`.gz` allowed). Strongly recommended; with coordinates, position files are also written |
| `--barcode2spot` | — | CID → cell / spot mapping (see above) |
| `--data_type` | `pacbio` | `pacbio` or `nanopore` (`ont`); `nanopore` uses k-mer 12 for the CID index |
| `--primer` / `--linker` / `--tso` | Stereo-seq defaults | Adapter sequences (5'→3', capture-oligo-first orientation); set only for a different kit |
| `--umi_ed` | `1` | Max edit distance for MID correction within a CID; `0` disables it |
| `--require_good_umi` | off | Require MID length 10 ± 3 nt by default, or 10 ± 4 nt with `--no_split`. |
| `--min_bc_score` | CID length − 3 | Minimum alignment score to accept a whitelist CID |
| `--kmer_size` | `14` (`12` for nanopore) | K-mer size of the whitelist index |
| `--no_split` | off | Report at most one molecule per read. |
| `--name_sep` | `_` | Match `--barcode_separator` for read-name mode. |
| `-t` / `--threads` | `1` | Number of detection processes |
| `--chunk_size` | `10000` | Reads per parallel work unit |
| `--keep_tmp` | off | Keep temporary files. |

### Choosing a whitelist

The chip whitelist corrects CID sequences during tag extraction. The optional mapping file assigns CIDs to spots. After mapping, any `quantify --barcode_whitelist` must contain the final spot names.

A smaller whitelist reduces index memory. If you crop the chip whitelist, check that the coordinates use the same origin as the mapping file.

### Spatial preprocessing files

| File | Description |
|---|---|
| `sp_tags.fastq` | Tagged reads, one per molecule; input to minimap2 |
| `sp_tags.fasta` | Output in place of FASTQ when any input is FASTA |
| `sp_tags.tags.tsv` | Detection records before final filtering and MID correction. This file can include rejected detections. |
| `sp_tags.stats.tsv` | Detection, splitting, correction and filtering counts |
| `sp_tags.spatial_positions.csv` | CID mode with a coordinate whitelist: CID coordinates (`tissue_positions.csv` layout) |
| `sp_tags.spots.tsv` | Counts of CIDs and reads per spot. Missing centroid values appear as `NA`. |
| `sp_tags.spot_positions.csv` | Spot centroids when mapping and whitelist coordinates are both available. |

### Read names and tags

The output name ends in the corrected barcode and UMI. FASTQ comments contain tab-separated SAM fields. Use `minimap2 -y` to preserve them and `quantify --no_barcode_in_readname` to read them.

| Field | Per CID | With `--barcode2spot` |
|---|---|---|
| Read-name suffix | `_<CID>_<MID>` | `_<spot>_<CID><MID>` |
| `CB` | CID | Spot or cell ID |
| `UB` | MID | CID concatenated with MID |
| `CR` and `UR` | Raw CID and raw MID | Raw CID and raw MID |
| `XC` | Absent | Corrected CID |

Keep `XC` during alignment. The deduplication step uses it to recover the CID and remove the CID prefix from `UB` before clustering MIDs.

### Coordinates

Join `sp_tags.spatial_positions.csv` or `sp_tags.spot_positions.csv` to `ST_output/isoform/barcodes.tsv` by barcode. Spot coordinates are the rounded mean of the contributing CID coordinates. Use the exported names if the mapping step sanitized identifiers.

### MID (UMI) handling

| Stage | Tool | Scope | MID matching | Removes reads |
|---|---|---|---|---|
| 1. Correction | `extract_spatial_tags.py` (before alignment) | each CID | edit distance ≤ 1 | no |
| 2. Deduplication | `deduplicate_umis.py` (after alignment) | each CID **and gene** | edit distance ≤ 4 | yes, one read per molecule |
| 3. Counting | `quantify --st_mode` | barcode within an EM community | exact `CB` and `UB` | one count per molecule |

Before alignment, MID correction groups reads by CID only. Keep this step conservative to avoid merging molecules from different genes.

After alignment, the deduplicator prefers the expected antisense strand and selects the gene with the largest overlap. Within each CID and gene it clusters MIDs by abundance. It favors unambiguous assignments, then more exons, more aligned bases and higher MAPQ.

```bash
python quantification/spatial_preprocessing/deduplicate_umis.py \
    -i LR.sorted.bam -g annotation.gtf -o LR.dedup.sam --umi_ed 4 -t 8
```

Input may be unsorted SAM, SAM.gz or BAM. BAM requires `samtools`. The example writes `LR.dedup.umi_dedup.stats.tsv`. Override it with `--stats`. Pass the output SAM to `quantify -lrsam`.

The defaults are `--umi_ed 4`, `--umi_length 10`, `--name_sep _` and `-t 4`. Expected length breaks frequency ties. The deduplicator drops unmapped, secondary and supplementary records.

### ONT reads (Stereo-seq + Nanopore)

| Step | PacBio HiFi | ONT |
|---|---|---|
| CID extraction | `--data_type pacbio` | `--data_type nanopore` (CID k-mer 12) |
| minimap2 | `-ax splice:hq` | `-ax splice -k14` (build the index with `-x splice -k14`) |
| `deduplicate_umis.py` | optional | recommended |

For pre-segmented molecules, consider `--no_split`. For unsegmented Kinnex or MAS-Seq reads, complete the library-specific splitting step first.

## Output Files

### Isoform and gene matrices

`quantify --sc_mode` writes to `SC_output/`. `quantify --st_mode` writes the same file layout to `ST_output/`. In ST mode, a column can represent a spot, bin, CID or mapped cell.

| File in each directory | `isoform/` | `gene/` |
|---|---|---|
| `barcodes.tsv` | One barcode per line | Same barcode order |
| `features.tsv` | Isoform ID, gene ID, `Gene Expression` | Gene ID twice, then `Gene Expression` |
| `matrix.mtx` | Isoform UMI counts | Gene UMI counts |
| `cpm_matrix.mtx` | Isoform counts per million | Gene counts per million |
| `README.txt` | Isoform matrix notes | Gene matrix notes |

The Matrix Market files have features in rows and barcodes in columns. Use the isoform `matrix.mtx` and its two TSV files for TE quantification. A reader that expects cells in rows needs the transpose.

### `cal_TE` output

| Output | Condition | Description |
|---|---|---|
| `transcript_quantification_with_TE.tsv` | Always | TE annotation of parsed transcripts under `-o` |
| `TE_derived_transcripts.tsv` | At least one transcript passes either threshold | Qualifying transcripts and dominant TE information under `-o` |
| `<sc_quant>/SC_output/TE/` | `--sc_quant` | Cell counts in the SC run directory |
| `<st_quant>/ST_output/TE/` | `--st_quant` | Spot counts in the ST run directory |
| `Custom_SC_TE_output/` | `--custom_sc_quant` | External cell counts under `-o` |
| `Custom_ST_TE_output/` | `--custom_st_quant` | External spot counts under `-o` |

### Per-cell and per-spot TE output files

Replace `UNIT` below with `cell` for SC or `spot` for ST. These names apply to miniTEQuant and custom input matrices.

| File | Description |
|---|---|
| `UNIT_transcript_classification_counts.tsv` | Per-cell/spot count breakdown by transcript classification (`Gene-alone` / `TE-alone` / `TE-Gene`) |
| `UNIT_te_class_counts.tsv` | Per-cell/spot counts aggregated to TE class level (LINE, SINE, LTR, ...) |
| `UNIT_te_family_counts.tsv` | Per-cell/spot counts aggregated to TE family level |
| `UNIT_te_subfamily_counts.tsv` | Per-cell/spot counts aggregated to TE subfamily level |
| `UNIT_te_loci_counts.tsv` | Counts per qualifying TE locus, enabled by default |
| `README.txt` | Description of the files in this directory |

### TSV and sparse MEX output

Each TE level uses its own feature count to choose the format. A level with 1–500 features produces a TSV with barcodes in rows and features in columns. Above 500 features the matrix is sparse, with features in rows and barcodes in columns.

For example, an ST run with 501 qualifying TE loci writes the following three files under `ST_output/TE/`.

```text
spot_te_loci_counts_matrix.mtx
spot_te_loci_counts_barcodes.tsv
spot_te_loci_counts_features.tsv
```

### How to interpret the counts

A transcript contributes its full count to every qualifying TE label. A repeated label contributes once at that level. For example, two qualifying loci in the same family each receive the count, while their shared family receives it once.

Summing locus counts can therefore exceed the total molecule count for the barcode. The classification table assigns each isoform to a single transcript class.

## Full Pipeline Examples

Run each example from the project root. Replace the sample and reference filenames. The examples reuse intermediate filenames. Isolate concurrent runs in separate working copies.

### Single-cell pipeline (ONT, 10x 3' v3)

```bash
#!/bin/bash
set -euo pipefail
SAMPLE="sample_name"
RAW_FQ="${SAMPLE}.fastq.gz"
REF="genome.fa"; INDEX="genome.ont.mmi"
GTF="annotation.gtf"; TE_GTF="TE_annotation.gtf"
THREADS=16; OUT_DIR="output/sc"

# Step 1: barcode discovery & demultiplexing
gunzip -c "$RAW_FQ" | flexiplex -d 10x3v3 -f 0 -p $THREADS > flexiplex.out
flexiplex-filter --whitelist 3M-february-2018.txt \
    --outfile barcodes_whitelist.txt flexiplex_barcodes_counts.txt
gunzip -c "$RAW_FQ" | flexiplex -d 10x3v3 -p $THREADS \
    -k barcodes_whitelist.txt > demux.fastq

# Step 2: UMI deduplication
nailpolish index --skip-unmatched demux.fastq
nailpolish summary demux.fastq
nailpolish consensus -t $THREADS demux.fastq > dedup.fastq

# Step 3: alignment
[ -s "$INDEX" ] || minimap2 -x splice -d "$INDEX" "$REF"
minimap2 -y -ax splice --MD --secondary=no -G 200k -t $THREADS \
    "$INDEX" dedup.fastq > LR.sam

# Step 4: isoform quantification
python quantification/main.py quantify \
    -gtf "$GTF" -lrsam LR.sam \
    --sc_mode --no_barcode_in_readname --cb_tag CB --umi_tag UB \
    -t $THREADS -o "$OUT_DIR"

# Step 5: TE quantification
python quantification/main.py cal_TE \
    -gtf "$GTF" -te_gtf "$TE_GTF" \
    --sc_quant "$OUT_DIR" \
    -t $THREADS \
    -o "$OUT_DIR/te"
```

Supply the 10x chemistry whitelist `3M-february-2018.txt` for this discovery example. Check that `dedup.fastq` retains `CB` and `UB` comments before alignment.

### Spatial transcriptomics pipeline (Visium, ONT)

```bash
#!/bin/bash
set -euo pipefail
SAMPLE="sample_name"
RAW_FQ="${SAMPLE}.fastq.gz"
REF="genome.fa"; INDEX="genome.ont.mmi"
GTF="annotation.gtf"; TE_GTF="TE_annotation.gtf"
THREADS=16; OUT_DIR="output/st"

# Step 1. Use a barcode list for this Visium slide.
gunzip -c "$RAW_FQ" | flexiplex -d 10x3v3 -p $THREADS \
    -k slide_barcodes.txt > demux.fastq

# Step 2: UMI deduplication
nailpolish index --skip-unmatched demux.fastq
nailpolish summary demux.fastq
nailpolish consensus -t $THREADS demux.fastq > dedup.fastq

# Step 3: alignment
[ -s "$INDEX" ] || minimap2 -x splice -d "$INDEX" "$REF"
minimap2 -y -ax splice --MD --secondary=no -G 200k -t $THREADS \
    "$INDEX" dedup.fastq > LR.sam

# Step 4: isoform quantification
python quantification/main.py quantify \
    -gtf "$GTF" -lrsam LR.sam \
    --st_mode --no_barcode_in_readname \
    -t $THREADS -o "$OUT_DIR"

# Step 5: TE quantification
python quantification/main.py cal_TE \
    -gtf "$GTF" -te_gtf "$TE_GTF" \
    --st_quant "$OUT_DIR" \
    -t $THREADS \
    -o "$OUT_DIR/te"
```

### Visium HD with tagged alignments

For Visium HD, skip steps 1–3 if matched spatial IDs and UMIs are already in the alignment tags. Use the following command for step 4, then run step 5 with the same output directory.

```bash
python quantification/main.py quantify -gtf annotation.gtf \
    -lrsam hd.sam --st_mode --no_barcode_in_readname \
    --barcode_whitelist tissue.txt --tissue_positions tissue_positions.csv \
    -t 16 -o output/st
```

Both spatial files are optional. For positions, use CSV with the columns `barcode`, `in_tissue`, `array_row`, `array_col`, `pxl_row_in_fullres` and `pxl_col_in_fullres`. Convert Parquet to CSV first.

### High-resolution spatial pipeline (Stereo-seq, PacBio HiFi)

```bash
#!/bin/bash
set -euo pipefail
SAMPLE="sample_name"
RAW_FQ="${SAMPLE}.hifi_reads.fastq.gz"
CID_WHITELIST="chip_cid_whitelist.txt"
REF="genome.fa"; INDEX="genome.hifi.mmi"
GTF="annotation.gtf"; TE_GTF="TE_annotation.gtf"
THREADS=16; OUT_DIR="output/stereo"

# Step 1. Extract and correct CID and MID.
python quantification/spatial_preprocessing/extract_spatial_tags.py \
    -i "$RAW_FQ" -w "$CID_WHITELIST" --data_type pacbio \
    -o sp_tags_out -t $THREADS
# For per-cell counts, add --barcode2spot cid2cell.tsv above.

# Step 2. Align and sort.
[ -s "$INDEX" ] || minimap2 -x splice:hq -d "$INDEX" "$REF"
minimap2 -y -ax splice:hq --MD --secondary=no -t $THREADS \
    "$INDEX" sp_tags_out/sp_tags.fastq \
    | samtools sort -@ 8 -o LR.sorted.bam -

# Step 3. Deduplicate MIDs per CID and gene.
python quantification/spatial_preprocessing/deduplicate_umis.py \
    -i LR.sorted.bam -g "$GTF" -o LR.dedup.sam -t 8

# Step 4. Quantify isoforms.
python quantification/main.py quantify \
    -gtf "$GTF" -lrsam LR.dedup.sam \
    --st_mode --no_barcode_in_readname \
    -t $THREADS -o "$OUT_DIR"

# Step 5: TE quantification
python quantification/main.py cal_TE \
    -gtf "$GTF" -te_gtf "$TE_GTF" \
    --st_quant "$OUT_DIR" \
    -t $THREADS \
    -o "$OUT_DIR/te"
```

For HiFi reads, step 3 is optional. If you skip it, supply `LR.sorted.bam` to `-lrsam` in step 4 with the default filtering mode.

Join `sp_tags_out/sp_tags.spatial_positions.csv` or `sp_tags_out/sp_tags.spot_positions.csv` with `$OUT_DIR/ST_output/isoform/barcodes.tsv` by barcode.

### High-resolution spatial pipeline (Stereo-seq, ONT)

```bash
#!/bin/bash
set -euo pipefail
SAMPLE="sample_name"
RAW_FQ="${SAMPLE}.ont_reads.fastq.gz"
CID_WHITELIST="chip_cid_whitelist.txt"
REF="genome.fa"; INDEX="genome.splice_k14.mmi"
GTF="annotation.gtf"; TE_GTF="TE_annotation.gtf"
THREADS=16; OUT_DIR="output/stereo_ont"

# Step 1. Extract and correct CID and MID.
python quantification/spatial_preprocessing/extract_spatial_tags.py \
    -i "$RAW_FQ" -w "$CID_WHITELIST" --data_type nanopore \
    -o sp_tags_out -t $THREADS
# For per-cell counts, add --barcode2spot cid2cell.tsv above.

# Step 2. Align and sort.
[ -s "$INDEX" ] || minimap2 -x splice -k14 -d "$INDEX" "$REF"
minimap2 -y -ax splice -k14 --MD --secondary=no -t $THREADS \
    "$INDEX" sp_tags_out/sp_tags.fastq \
    | samtools sort -@ 8 -o LR.sorted.bam -

# Step 3. Deduplicate MIDs per CID and gene.
python quantification/spatial_preprocessing/deduplicate_umis.py \
    -i LR.sorted.bam -g "$GTF" -o LR.dedup.sam -t 8

# Step 4. Quantify isoforms.
python quantification/main.py quantify \
    -gtf "$GTF" -lrsam LR.dedup.sam \
    --st_mode --no_barcode_in_readname \
    -t $THREADS -o "$OUT_DIR"

# Step 5: TE quantification
python quantification/main.py cal_TE \
    -gtf "$GTF" -te_gtf "$TE_GTF" \
    --st_quant "$OUT_DIR" \
    -t $THREADS \
    -o "$OUT_DIR/te"
```

The ONT example uses `--data_type nanopore` for tag extraction and a separate `-k14` genome index for alignment. The extraction k-mer length (12) and alignment k-mer length (14) apply to different steps.

### Before running a server script

Point the PacBio and ONT launchers at `$MINITEQUANT/quantification/`. Check that the ONT reads path is set. Set the whitelist, cell map, reference files and output directory. Use a fresh output directory after changing the sample or barcode map.

Confirm that `minimap2` and `samtools` are on `PATH` after activating the environment.
