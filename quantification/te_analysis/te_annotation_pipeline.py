"""Coordinate transcript TE annotation for the cal_TE subcommand.

Parallelism strategy
--------------------
The two computationally heavy steps are:
  • compute_first_exon_te_overlaps()
  • compute_all_exon_te_overlaps()

Both iterate over transcripts independently, so they can be parallelized by
grouping transcripts by chromosome and distributing chromosome groups across
worker processes.  Each worker only receives the TE intervals for its own
chromosomes, keeping pickling overhead small.

When threads=1 (default), everything runs sequentially in the main process —
no subprocess overhead.

Workflow
--------
1. Parse transcript GTF → per-transcript exon structures
2. Parse TE GTF        → TE interval trees per chromosome/strand
3. [parallel] Find first-exon TE overlaps (TSS/TES window analysis)
4. [parallel] Find all-exon TE overlaps
5. Classify each transcript (Gene-alone / TE-Gene / TE-alone)
6. Write  transcript_quantification_with_TE.tsv  and  TE_derived_transcripts.tsv
"""

import os
import multiprocessing as mp
from collections import defaultdict
from pathlib import Path

from .transcript_te_annotation import (
    parse_transcript_gtf,
    parse_te_gtf,
    compute_first_exon_te_overlaps,
    compute_all_exon_te_overlaps,
    write_transcript_te_annotations,
)


# ===========================================================================
# Multiprocessing worker  (must be at module level for spawn-safe pickling)
# ===========================================================================

def _compute_chromosome_te_overlaps(packed):
    """
    Worker function for parallel TE overlap computation.

    Receives a subset of transcripts (belonging to specific chromosomes)
    and the TE interval data for those same chromosomes.
    Returns (first_exon_overlaps, all_exon_overlaps) dicts for the subset.

    Parameters
    ----------
    packed : tuple
        (worker_id, transcript_exons_chunk, te_intervals_plain_chunk)
        • transcript_exons_chunk : dict {tid -> exon_list}
        • te_intervals_plain_chunk : dict {chrom -> {strand -> IntervalTree}}
          (plain dict, NOT defaultdict — lambdas are not picklable)
    """
    worker_id, transcript_exons_chunk, te_plain_chunk = packed

    fe = compute_first_exon_te_overlaps(transcript_exons_chunk, te_plain_chunk)
    ae = compute_all_exon_te_overlaps(transcript_exons_chunk, te_plain_chunk)
    return fe, ae


# ===========================================================================
# Helpers
# ===========================================================================

def _convert_te_intervals_to_dict(te_intervals):
    """
    Convert  defaultdict(lambda: defaultdict(IntervalTree))  to a regular
    nested dict so that it can be pickled by multiprocessing workers.

    The IntervalTree objects themselves are left as-is (they are picklable).
    Only the two outer defaultdict wrappers — which use un-picklable lambdas
    as their default_factory — are converted to plain dicts.
    """
    return {
        chrom: dict(strand_dict)
        for chrom, strand_dict in te_intervals.items()
    }


def _group_transcripts_by_chromosome(transcript_exons):
    """
    Group transcripts by the chromosome of their first exon.

    Returns
    -------
    dict : {chrom -> {tid -> exon_list}}
    """
    by_chrom = defaultdict(dict)
    for tid, exons in transcript_exons.items():
        if exons:
            chrom = exons[0]['chrom']
            by_chrom[chrom][tid] = exons
    return dict(by_chrom)


def _assign_chromosomes_to_workers(chroms, n_workers):
    """
    Assign chromosomes to workers using round-robin so load is roughly
    balanced (human genome chromosomes vary considerably in size, so
    strict round-robin won't be perfectly balanced — but it's fast to
    compute and avoids a dependency on chrom size data).

    Returns
    -------
    list of lists : [[chrom, ...], ...]  — one inner list per worker
    """
    buckets = [[] for _ in range(n_workers)]
    for i, chrom in enumerate(sorted(chroms)):
        buckets[i % n_workers].append(chrom)
    return buckets


def _compute_parallel_te_overlaps(transcript_exons, te_intervals, threads):
    """
    Run compute_first_exon_te_overlaps and compute_all_exon_te_overlaps
    in parallel across  `threads`  worker processes.

    Groups transcripts by chromosome; each worker handles a subset of
    chromosomes and only receives the TE data for those chromosomes.

    Returns
    -------
    first_exon_overlaps, all_exon_overlaps : merged dicts
    """
    te_plain = _convert_te_intervals_to_dict(te_intervals)
    by_chrom = _group_transcripts_by_chromosome(transcript_exons)
    chroms   = sorted(by_chrom.keys())

    effective_workers = min(threads, len(chroms))
    print(f"[cal_TE] Parallel mode: {effective_workers} worker(s) "
          f"for {len(chroms)} chromosomes", flush=True)

    buckets = _assign_chromosomes_to_workers(chroms, effective_workers)

    worker_args = []
    for wid, chrom_list in enumerate(buckets):
        if not chrom_list:
            continue
        # Gather transcripts and TE data for this worker's chromosomes
        chunk_exons = {}
        for chrom in chrom_list:
            chunk_exons.update(by_chrom.get(chrom, {}))
        chunk_te = {chrom: te_plain[chrom]
                    for chrom in chrom_list if chrom in te_plain}
        worker_args.append((wid, chunk_exons, chunk_te))

    if effective_workers == 1:
        # Avoid subprocess overhead when only one worker is needed
        results = [_compute_chromosome_te_overlaps(worker_args[0])]
    else:
        # Use 'spawn' context (Windows-safe; also safe on Linux/Mac)
        ctx = mp.get_context('spawn')
        with ctx.Pool(effective_workers) as pool:
            results = pool.map(_compute_chromosome_te_overlaps, worker_args)

    # Merge results from all workers
    first_exon_overlaps = {}
    all_exon_overlaps   = {}
    for fe, ae in results:
        first_exon_overlaps.update(fe)
        all_exon_overlaps.update(ae)

    return first_exon_overlaps, all_exon_overlaps


# ===========================================================================
# Public API
# ===========================================================================

def run_te_annotation(
    gtf: str,
    te_gtf: str,
    output_dir: str,
    threads: int = 1,
    first_exon_threshold: float = 50.0,
    total_threshold: float = 50.0,
    te_overlap_threshold: int = 10,
    te_ratio_threshold: float = 80.0,
    te_feature_threshold: int = 50,
):
    """
    Run transcript-TE overlap analysis.

    Parameters
    ----------
    gtf : str
        Path to transcript GTF annotation file.
    te_gtf : str
        Path to TE GTF annotation file (created by repeatmasker_to_gtf.py).
    output_dir : str
        Output directory.
        Annotation sets transcript_TPM to zero. Cell and spot counts come from the input matrix.
    threads : int
        Number of parallel worker processes for the TE overlap computation
        (steps 3 & 4).  Transcripts are grouped by chromosome and distributed
        across workers.  threads=1 runs sequentially (no subprocess overhead).
    first_exon_threshold : float
        First-exon TE proportion threshold (%) for TE-derived transcript detection.
    total_threshold : float
        Full-transcript TE proportion threshold (%) for TE-derived transcript detection.
    te_overlap_threshold : int
        Minimum TE overlap length (bp) to distinguish Gene-alone from others.
    te_ratio_threshold : float
        TE proportion in full transcript (%) to identify TE-alone transcripts.
    te_feature_threshold : int
        TE overlap length (bp) within TSS/TES 200 bp window for sub-classification.

    Outputs
    -------
    <output_dir>/transcript_quantification_with_TE.tsv
        Per-transcript TE annotation table (all transcripts in GTF).
    <output_dir>/TE_derived_transcripts.tsv
        Subset of transcripts meeting TE-derived thresholds, with dominant TE info.

    Returns
    -------
    str — path to transcript_quantification_with_TE.tsv
    """
    Path(output_dir).mkdir(parents=True, exist_ok=True)

    print("=" * 60, flush=True)
    print("[cal_TE] Transcript TE annotation", flush=True)
    print("[cal_TE] Annotation uses transcript_TPM=0. Cell and spot counts come from input matrices.", flush=True)
    print(f"[cal_TE] Threads : {threads}", flush=True)
    print("=" * 60, flush=True)

    # ------------------------------------------------------------------
    # Step 1: Parse transcript annotation
    # ------------------------------------------------------------------
    print("\n[cal_TE] Step 1: Parsing transcript annotation...", flush=True)
    transcript_exons, transcript_info = parse_transcript_gtf(gtf)
    print(f"[cal_TE] Transcripts parsed: {len(transcript_exons)}", flush=True)

    # ------------------------------------------------------------------
    # Step 2: Parse TE annotation
    # ------------------------------------------------------------------
    print("\n[cal_TE] Step 2: Parsing TE annotation...", flush=True)
    te_intervals = parse_te_gtf(te_gtf)

    # ------------------------------------------------------------------
    # Steps 3 & 4: TE overlap analysis  (sequential or parallel)
    # ------------------------------------------------------------------
    if threads > 1:
        print(f"\n[cal_TE] Step 3 & 4: TE overlap analysis "
              f"(parallel, {threads} threads)...", flush=True)
        first_exon_overlaps, all_exon_overlaps = _compute_parallel_te_overlaps(
            transcript_exons, te_intervals, threads
        )
    else:
        print("\n[cal_TE] Step 3: Finding first-exon TE overlaps...", flush=True)
        first_exon_overlaps = compute_first_exon_te_overlaps(
            transcript_exons, te_intervals
        )
        print("\n[cal_TE] Step 4: Calculating all-exon TE overlaps...", flush=True)
        all_exon_overlaps = compute_all_exon_te_overlaps(
            transcript_exons, te_intervals
        )

    print(f"[cal_TE] Transcripts with TE overlaps: "
          f"{len(all_exon_overlaps)}", flush=True)

    # ------------------------------------------------------------------
    # Step 5: Generate integrated output
    # ------------------------------------------------------------------
    print("\n[cal_TE] Step 5: Generating integrated output...", flush=True)
    write_transcript_te_annotations(
        first_exon_overlaps=first_exon_overlaps,
        all_exon_overlaps=all_exon_overlaps,
        output_path=output_dir,
        transcript_info=transcript_info,
        first_exon_threshold=first_exon_threshold,
        total_threshold=total_threshold,
        te_overlap_threshold=te_overlap_threshold,
        te_ratio_threshold=te_ratio_threshold,
        te_feature_threshold=te_feature_threshold,
    )

    te_table = os.path.join(output_dir, "transcript_quantification_with_TE.tsv")
    print("\n[cal_TE] Annotation complete.", flush=True)
    print(f"[cal_TE] Main output : {te_table}", flush=True)
    return te_table
