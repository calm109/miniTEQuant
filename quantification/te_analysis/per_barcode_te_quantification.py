"""Quantify TE expression per cell or spot from isoform counts.

The cal_TE command combines transcript_quantification_with_TE.tsv with
the isoform UMI count matrix from an SC, ST or external MEX directory.

Entry point
-----------
    run_per_barcode_te_quantification(te_table_path, quant_dir, output_dir,
                       percent_threshold=0.5, output_loci=True)

Inputs
------
  te_table_path : str
      Path to  transcript_quantification_with_TE.tsv  produced by cal_TE.
  quant_dir     : str
      Directory that contains the isoform-level MEX output from a previous
      miniTEQuant spatial / SC run.  The function searches for barcodes.tsv,
      features.tsv, and matrix.mtx in the following sub-paths (in order):
        <quant_dir>/ST_output/isoform/ (spatial) or SC_output/isoform/ (single-cell)
        <quant_dir>/isoform/
        <quant_dir>/            (direct path)
  output_dir    : str
      Directory for the cell or spot TE output files.
  percent_threshold : float
      Minimum TE-overlap proportion (overlap_length / TE_length) required
      to count a TE as "associated" with an isoform.  Default 0.5 (50 %).
  output_loci   : bool
      Include per-spot or per-cell locus counts (enabled by default).

Outputs (all written to <output_dir>/)
---------------------------------------
  The examples below use spatial filenames. Single-cell files use cell_ in
  place of spot_. Levels with more than 500 features use sparse MEX files.

  spot_transcript_classification_counts.tsv
      Per-spot UMI count breakdown by transcript classification
      (Gene-alone, TE-Gene, TE-alone and sub-types).

  spot_te_class_counts.tsv
      Per-spot UMI counts aggregated by TE class (LINE, SINE, LTR, …).

  spot_te_family_counts.tsv
      Per-spot UMI counts aggregated by TE family.

  spot_te_subfamily_counts.tsv
      Per-spot UMI counts aggregated by TE subfamily.

  spot_te_loci_counts.tsv   [only if output_loci=True]
      Per-spot UMI counts aggregated by individual TE locus.

  README.txt
      Description of output files.

Aggregation logic
-----------------
  For each isoform in the count matrix:
    - Parse the semicolon-separated (locus / subfamily / family / class /
      length / overlap_length) columns from the TE annotation table.
    - For each TE entry:  prop = overlap_length / TE_length
    - If prop >= percent_threshold, the isoform is associated with that TE.
  Per spot:
    - spot_te_class[spot, class] += UMI_count for isoforms associated with class.
    (Each isoform may contribute its UMI count to multiple TE-class columns if
     it overlaps TEs from different classes — "attribute-to-all" policy.)
"""

import gzip
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse
import scipy.io


# ---------------------------------------------------------------------------
# MTX / MEX loading helpers
# ---------------------------------------------------------------------------

def _resolve_mex_file(directory: str, base_name: str):
    """
    Resolve a MEX component file to its actual on-disk path, accepting either
    the plain filename or a gzip-compressed '<base_name>.gz' variant (the
    latter is the default CellRanger/10x output layout).

    Returns the full path if either form exists, else None.
    """
    plain_path = os.path.join(directory, base_name)
    gz_path = plain_path + ".gz"
    if os.path.exists(plain_path):
        return plain_path
    if os.path.exists(gz_path):
        return gz_path
    return None


def _open_text(path: str):
    """Open a text file transparently, decompressing it if it ends in .gz."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def _get_te_output_labels(barcode_label):
    """Return the log tag and counting unit for the selected barcode type."""
    if barcode_label == "spot_barcode":
        return "ST-TE", "spot"
    return "SC-TE", "cell"


def _find_isoform_mex_dir(quant_dir: str, tag: str = "SC-TE") -> str:
    """
    Locate the isoform MEX directory inside quant_dir.
    Tries several common sub-paths produced by miniTEQuant spatial/SC mode.
    Each of barcodes.tsv / features.tsv / matrix.mtx may be plain text or
    gzip-compressed (e.g. barcodes.tsv.gz).
    """
    candidates = [
        os.path.join(quant_dir, "ST_output" if tag == "ST-TE" else "SC_output", "isoform"),
        os.path.join(quant_dir, "isoform"),
        quant_dir,
    ]
    for d in candidates:
        if (_resolve_mex_file(d, "barcodes.tsv") is not None
                and _resolve_mex_file(d, "features.tsv") is not None
                and _resolve_mex_file(d, "matrix.mtx") is not None):
            print(f"[{tag}] Found MEX isoform dir: {d}", flush=True)
            return d
    raise FileNotFoundError(
        f"Cannot find MEX isoform directory under '{quant_dir}'.\n"
        "Expected barcodes.tsv(.gz), features.tsv(.gz), matrix.mtx(.gz) in one of:\n"
        + "\n".join(f"  {d}" for d in candidates)
    )


def load_isoform_count_matrix(quant_dir: str, barcode_label: str = "barcode"):
    """
    Load isoform UMI count matrix from MEX format.
    barcodes.tsv, features.tsv and matrix.mtx may each be plain text or
    gzip-compressed (e.g. barcodes.tsv.gz — the default CellRanger layout).

    Returns
    -------
    count_csr : scipy.sparse.csr_matrix  (n_units x n_isoforms)
    barcodes  : list[str]
    isoforms  : list[str]        column-1 feature ID (used to index the matrix
                                  and all output files, exactly as before)
    isoform_alt_ids : list[str]  column-2 feature ID if the features.tsv has
                                  one, else "" for every row. Some upstream
                                  tools write a placeholder in column 1 (e.g.
                                  'unknown_00000') and the real transcript ID
                                  in column 2, instead of the
                                  '<isoform_id> <gene_id> Gene Expression'
                                  layout miniTEQuant itself writes; this
                                  column is kept alongside so TE-ID matching
                                  can fall back to it (see resolve_isoform_ids_to_transcripts).
    """
    tag, unit = _get_te_output_labels(barcode_label)
    mex_dir = _find_isoform_mex_dir(quant_dir, tag)
    barcodes_path = _resolve_mex_file(mex_dir, "barcodes.tsv")
    features_path = _resolve_mex_file(mex_dir, "features.tsv")
    matrix_path = _resolve_mex_file(mex_dir, "matrix.mtx")

    # --- barcodes ---
    barcodes = []
    with _open_text(barcodes_path) as f:
        for line in f:
            bc = line.strip()
            if bc:
                barcodes.append(bc)

    # --- features (column 1 = feature ID used for indexing; column 2, if
    # present, is kept as an alternate ID for TE-matching fallback) ---
    isoforms = []
    isoform_alt_ids = []
    with _open_text(features_path) as f:
        for line in f:
            parts = line.strip().split("\t")
            if parts and parts[0]:
                isoforms.append(parts[0])
                isoform_alt_ids.append(parts[1] if len(parts) > 1 else "")

    # --- matrix.mtx ---
    # MEX convention: rows = features (isoforms), cols = barcodes, 1-indexed
    # scipy.io.mmread honours the %%MatrixMarket header and returns a coo_matrix
    # in the same orientation (features x barcodes). It also auto-detects gzip
    # compression from the '.gz' suffix, so matrix_path is passed through as-is.
    # We transpose to barcodes x isoforms.
    n_iso = len(isoforms)
    n_units = len(barcodes)

    try:
        mat_raw = scipy.io.mmread(matrix_path)
        # mat_raw shape: (n_iso x n_units) — transpose to (n_units x n_iso)
        count_csr = mat_raw.T.tocsr()
        # Sanity check: sizes must match
        if count_csr.shape != (n_units, n_iso):
            raise ValueError(
                f"Matrix shape {count_csr.shape} does not match "
                f"({n_units} {unit}s x {n_iso} isoforms)"
            )
    except Exception as e:
        raise RuntimeError(f"Failed to load matrix.mtx: {e}") from e

    print(f"[{tag}] Count matrix: {n_units} {unit}s x {n_iso} isoforms, "
          f"{count_csr.nnz} non-zero entries, total counts = {int(count_csr.sum())}",
          flush=True)
    return count_csr, barcodes, isoforms, isoform_alt_ids


# ---------------------------------------------------------------------------
# TE annotation helpers
# ---------------------------------------------------------------------------

def _parse_transcript_te_entries(row, percent_threshold: float):
    """
    Parse semicolon-separated TE fields from a transcript row and return
    a list of entries whose TE-overlap proportion >= percent_threshold.

    Each returned entry is a dict:
      {locus, subfamily, family, class_name, prop}
    """
    entries = []

    def _split(val):
        s = str(val) if not pd.isna(val) else ""
        return s.split(";") if s else []

    loci       = _split(row.get("locus", ""))
    lengths    = _split(row.get("length", ""))
    overlaps   = _split(row.get("overlap_length", ""))
    subfams    = _split(row.get("subfamily", ""))
    families   = _split(row.get("family", ""))
    classes    = _split(row.get("class", ""))

    for i, locus in enumerate(loci):
        if not locus or locus == "nan":
            continue
        try:
            length  = float(lengths[i])  if i < len(lengths)  else 0.0
            overlap = float(overlaps[i]) if i < len(overlaps) else 0.0
            prop    = overlap / length if length > 0 else 0.0
        except (ValueError, ZeroDivisionError):
            prop = 0.0

        if prop < percent_threshold:
            continue

        entries.append({
            "locus":      locus,
            "subfamily":  subfams[i]  if i < len(subfams)  else "Unknown",
            "family":     families[i] if i < len(families) else "Unknown",
            "class_name": classes[i]  if i < len(classes)  else "Unknown",
            "prop":       prop,
        })
    return entries


def _strip_transcript_version(transcript_id) -> str:
    """Strip a trailing Ensembl-style version suffix (e.g. '.2') from an ID."""
    return re.sub(r"\.\d+$", "", str(transcript_id))


def _resolve_transcript_id(candidate, exact_ids, stripped_to_exact):
    """Exact-then-version-stripped lookup of a single candidate ID."""
    if not candidate:
        return None
    if candidate in exact_ids:
        return candidate
    return stripped_to_exact.get(_strip_transcript_version(candidate))


def resolve_isoform_ids_to_transcripts(isoforms, te_df, alt_ids=None):
    """
    Resolve each count-matrix isoform ID to the matching te_df index label.

    Tries an exact match first; if that fails, falls back to comparing
    version-stripped IDs (e.g. 'ENST00000448958' matches 'ENST00000448958.2').
    This handles the common case where the GTF used by cal_TE carries
    versioned transcript IDs but the quantification result (from
    miniTEQuant or an external tool) does not, or vice versa.

    If a primary ID still fails to resolve and `alt_ids` is supplied, the same
    exact-or-stripped lookup is retried against the corresponding alternate
    ID (features.tsv column 2). This rescues MEX matrices whose column 1 is a
    placeholder (e.g. 'unknown_00000') and whose real transcript ID lives in
    column 2, instead of the '<isoform_id> <gene_id> Gene Expression' layout
    miniTEQuant itself writes.

    Parameters
    ----------
    isoforms : list[str]        isoform IDs from the count matrix (column 1)
    te_df    : DataFrame        indexed by transcript_id (TE annotation table)
    alt_ids  : list[str] | None per-isoform alternate ID (column 2), same
                                 length/order as `isoforms`; pass None to skip

    Returns
    -------
    dict  {isoform_id: te_df_index_label_or_None}
    """
    exact_ids = set(te_df.index)
    stripped_to_exact = {}
    for tid in te_df.index:
        stripped_to_exact.setdefault(_strip_transcript_version(tid), tid)

    resolved = {}
    for i, iso in enumerate(isoforms):
        hit = _resolve_transcript_id(iso, exact_ids, stripped_to_exact)
        if hit is None and alt_ids is not None and i < len(alt_ids):
            hit = _resolve_transcript_id(alt_ids[i], exact_ids, stripped_to_exact)
        resolved[iso] = hit
    return resolved


def build_isoform_to_te_matrices(isoforms, te_df, percent_threshold: float, alt_ids=None, tag="SC-TE"):
    """
    Build isoform → TE-level aggregation matrices for efficient sparse
    matrix multiplication.

    For each level (class / family / subfamily / locus), creates a binary
    isoform x TE sparse matrix:  A[i, j] = 1  if isoform i is associated
    with TE-level j (proportion >= threshold).

    Also builds isoform → transcript_classification mapping.

    Isoform IDs are matched against te_df's transcript_id exactly first,
    falling back to a version-stripped comparison (see _strip_transcript_version), and
    then, if `alt_ids` is supplied, against the per-isoform alternate ID (see
    resolve_isoform_ids_to_transcripts) so that neither a version-number mismatch nor a
    placeholder primary column alone causes every isoform to be treated as
    unmatched.

    Returns
    -------
    agg : dict
        Keys: 'classification', 'class', 'family', 'subfamily', 'locus'
        Each value: (scipy.sparse.csr_matrix, list_of_column_labels)
          shape: (n_isoforms x n_levels)
    """
    n_iso = len(isoforms)
    isoform_to_idx = {iso: i for i, iso in enumerate(isoforms)}

    # Index the TE table by transcript_id for fast lookup
    te_df = te_df.copy()
    # drop duplicates, keep first
    te_df = te_df.drop_duplicates(subset="transcript_id", keep="first")
    te_df = te_df.set_index("transcript_id")

    resolved_ids = resolve_isoform_ids_to_transcripts(isoforms, te_df, alt_ids=alt_ids)

    print(f"[{tag}] Building aggregation matrices (threshold={percent_threshold:.2f})...",
          flush=True)

    # Collect unique labels per level
    loci_set    = set()
    subfam_set  = set()
    family_set  = set()
    class_set   = set()

    iso_entries = {}   # isoform_idx -> list of TE entry dicts

    for iso, iso_idx in isoform_to_idx.items():
        te_id = resolved_ids[iso]
        if te_id is None:
            continue
        row = te_df.loc[te_id]
        entries = _parse_transcript_te_entries(row, percent_threshold)
        if entries:
            iso_entries[iso_idx] = entries
            for e in entries:
                if e["locus"]:      loci_set.add(e["locus"])
                if e["subfamily"] not in ("", "Unknown", "nan"):
                    subfam_set.add(e["subfamily"])
                if e["family"] not in ("", "Unknown", "nan"):
                    family_set.add(e["family"])
                if e["class_name"] not in ("", "Unknown", "nan"):
                    class_set.add(e["class_name"])

    # --- classification mapping ---
    all_classifications = sorted(set(
        str(te_df.loc[resolved_ids[iso], "transcript_classification"])
        if resolved_ids[iso] is not None else "Gene-alone"
        for iso in isoforms
    ) | {"Gene-alone"})
    class_label_to_idx = {c: i for i, c in enumerate(all_classifications)}

    class_rows, class_cols = [], []
    for iso_idx, iso in enumerate(isoforms):
        te_id = resolved_ids[iso]
        if te_id is not None:
            cls = str(te_df.loc[te_id, "transcript_classification"])
        else:
            cls = "Gene-alone"
        c_idx = class_label_to_idx.get(cls, class_label_to_idx.get("Gene-alone", 0))
        class_rows.append(iso_idx)
        class_cols.append(c_idx)

    clf_mat = scipy.sparse.csr_matrix(
        (np.ones(n_iso), (class_rows, class_cols)),
        shape=(n_iso, len(all_classifications)),
        dtype=np.float32,
    )

    def _build_mat(id_set, key):
        id_list = sorted(id_set)
        id_to_idx = {t: i for i, t in enumerate(id_list)}
        rows, cols = [], []
        for iso_idx, entries in iso_entries.items():
            seen = set()
            for e in entries:
                te_id = e[key]
                if te_id in id_to_idx and te_id not in seen:
                    rows.append(iso_idx)
                    cols.append(id_to_idx[te_id])
                    seen.add(te_id)
        if not rows:
            return scipy.sparse.csr_matrix((n_iso, len(id_list)), dtype=np.float32), id_list
        mat = scipy.sparse.csr_matrix(
            (np.ones(len(rows), dtype=np.float32), (rows, cols)),
            shape=(n_iso, len(id_list)),
        )
        return mat, id_list

    loci_mat,   loci_ids   = _build_mat(loci_set,   "locus")
    subfam_mat, subfam_ids = _build_mat(subfam_set,  "subfamily")
    family_mat, family_ids = _build_mat(family_set,  "family")
    class_mat,  class_ids  = _build_mat(class_set,   "class_name")

    print(f"[{tag}] Transcript classification labels: {len(all_classifications)}", flush=True)
    print(f"[{tag}] Unique TE classes        : {len(class_ids)}",          flush=True)
    print(f"[{tag}] Unique TE families       : {len(family_ids)}",         flush=True)
    print(f"[{tag}] Unique TE subfamilies    : {len(subfam_ids)}",         flush=True)
    print(f"[{tag}] Unique TE loci           : {len(loci_ids)}",           flush=True)
    print(f"[{tag}] Isoforms with TE hits    : {len(iso_entries)}",        flush=True)

    return {
        "classification": (clf_mat,   all_classifications),
        "class":          (class_mat, class_ids),
        "family":         (family_mat, family_ids),
        "subfamily":      (subfam_mat, subfam_ids),
        "locus":          (loci_mat,   loci_ids),
    }


# ---------------------------------------------------------------------------
# Spot x TE matrix computation
# ---------------------------------------------------------------------------

def compute_per_barcode_te_matrices(count_csr, agg, output_loci: bool = False, barcode_label: str = "barcode"):
    """
    Compute per-unit TE count matrices via sparse matrix multiplication.

    unit_level_matrix = count_csr  @  iso_level_mat
      (n_units x n_iso)            (n_iso x n_levels)
    = (n_units x n_levels)

    Returns dict:  level_name → (scipy.sparse.csr_matrix, column_labels)
    """
    tag, unit = _get_te_output_labels(barcode_label)
    results = {}
    for level, (iso_mat, labels) in agg.items():
        if level == "locus" and not output_loci:
            continue
        if iso_mat.shape[1] == 0:
            continue
        unit_mat = count_csr.dot(iso_mat).tocsr()
        results[level] = (unit_mat, labels)
        print(f"[{tag}] Computed {unit} x {level}: "
              f"{unit_mat.shape[0]} x {unit_mat.shape[1]}", flush=True)
    return results


# ---------------------------------------------------------------------------
# Output writers
# ---------------------------------------------------------------------------

# Matrices with more columns than this threshold are written in MEX / MTX
# format instead of TSV.  TSV is fine for small wide tables (class=18,
# family=59, subfamily=~4K) but becomes prohibitively slow and large at
# locus scale (79K+ columns x 77K+ cells = billions of cells).
_MTX_COL_THRESHOLD = 500


def _write_mex_matrix(output_dir: str, base: str, mat, barcodes: list,
                   features: list, barcode_label: str) -> list:
    """Write the Matrix Market file, feature IDs and barcodes for a MEX matrix.

    Creates three files:
      <base>_barcodes.tsv   — one barcode per line
      <base>_features.tsv   — one feature ID per line
      <base>_matrix.mtx     — sparse coordinate format (feature x barcode)

    Returns list of (filename, description) tuples for the README.
    """
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    bc_path  = os.path.join(output_dir, f"{base}_barcodes.tsv")
    feat_path = os.path.join(output_dir, f"{base}_features.tsv")
    mtx_path  = os.path.join(output_dir, f"{base}_matrix.mtx")

    with open(bc_path, "w") as f:
        f.write("\n".join(barcodes) + "\n")
    with open(feat_path, "w") as f:
        f.write("\n".join(str(x) for x in features) + "\n")

    # Standard MEX convention: rows = features, cols = barcodes
    coo = mat.T.tocoo().astype(int)
    n_feat = len(features)
    n_bc   = len(barcodes)
    with open(mtx_path, "w") as f:
        f.write("%%MatrixMarket matrix coordinate integer general\n")
        f.write(f"%metadata_json: {{\"software_version\": \"miniTEQuant-TE\"}}\n")
        f.write(f"{n_feat} {n_bc} {coo.nnz}\n")
        for r, c, v in zip(coo.row, coo.col, coo.data):
            f.write(f"{r + 1} {c + 1} {int(v)}\n")

    return [
        (f"{base}_barcodes.tsv", f"{n_bc} {barcode_label}s, one per line."),
        (f"{base}_features.tsv", f"{n_feat} feature IDs, one per line."),
        (f"{base}_matrix.mtx",
         f"Sparse MTX: {n_feat} features x {n_bc} {barcode_label}s, "
         f"{coo.nnz} non-zero entries.  "
         "Load with: ReadMtx() in Seurat or scanpy.read_mtx()."),
    ]


def _get_te_output_filenames(unit: str) -> dict:
    return {
        "classification": f"{unit}_transcript_classification_counts.tsv",
        "class":          f"{unit}_te_class_counts.tsv",
        "family":         f"{unit}_te_family_counts.tsv",
        "subfamily":      f"{unit}_te_subfamily_counts.tsv",
        "locus":          f"{unit}_te_loci_counts.tsv",
    }

def _get_te_level_descriptions(unit: str) -> dict:
    return {
        "classification": f"Per-{unit} UMI counts by transcript classification (Gene-alone / TE-Gene / TE-alone).",
        "class":          f"Per-{unit} UMI counts aggregated to TE class level (LINE, SINE, LTR, DNA, ...).",
        "family":         f"Per-{unit} UMI counts aggregated to TE family level.",
        "subfamily":      f"Per-{unit} UMI counts aggregated to TE subfamily level.",
        "locus":          f"Per-{unit} UMI counts aggregated to individual TE locus (may be large).",
    }


def write_per_barcode_te_outputs(
    output_dir: str, unit_matrices: dict, barcodes: list,
    barcode_label: str = "barcode",
):
    """Write TE matrices as TSV or sparse MEX, with a README for the output directory."""
    Path(output_dir).mkdir(parents=True, exist_ok=True)
    tag, unit = _get_te_output_labels(barcode_label)
    filenames    = _get_te_output_filenames(unit)
    descriptions = _get_te_level_descriptions(unit)
    written = []

    for level, (mat, labels) in unit_matrices.items():
        if not labels:
            continue

        n_units, n_cols = mat.shape

        if n_cols > _MTX_COL_THRESHOLD:
            # Large matrix: write as MEX/MTX sparse format to avoid writing
            # billions of cells as text (e.g. 77K cells x 79K loci = 6 B cells).
            base = os.path.splitext(
                filenames.get(level, f"{unit}_{level}_counts.tsv")
            )[0]
            mtx_entries = _write_mex_matrix(
                output_dir, base, mat, barcodes, labels, barcode_label
            )
            written.extend(mtx_entries)
            print(f"[{tag}] Written MTX: {output_dir}/{base}_*  "
                  f"({n_cols} features x {n_units} {unit}s)", flush=True)
        else:
            fname = filenames.get(level, f"{unit}_{level}_counts.tsv")
            fpath = os.path.join(output_dir, fname)
            df = pd.DataFrame(
                mat.toarray().astype(int), index=barcodes, columns=labels
            )
            df.index.name = barcode_label
            try:
                df = df.astype(pd.SparseDtype(int, fill_value=0))
            except Exception:
                pass
            df.to_csv(fpath, sep="\t")
            written.append((fname, f"{descriptions.get(level, '')} "
                                   f"{n_units} {unit}s x {n_cols} columns. "
                                   f"Row index: {barcode_label}. Values: integer UMI counts."))
            print(f"[{tag}] Written: {fpath}  ({n_units} {unit}s x {n_cols} {level})",
                  flush=True)

    # README
    readme_lines = [
        f"miniTEQuant TE {unit} output — per-{unit} TE quantification",
        "=" * 54,
        "",
        "Generated by: miniTEQuant cal_TE",
        "",
        "Files",
        "-----",
    ]
    for fname, desc in written:
        readme_lines += [
            f"  {fname}",
            f"    {desc}",
            "",
        ]
    readme_lines += [
        "Notes",
        "-----",
        "  - UMI counts attributed to all overlapping TE entries of each isoform",
        f"    (attribute-to-all policy; counts may therefore exceed total per-{unit}",
        "    isoform counts when isoforms overlap multiple TE classes/families).",
        "  - Only TEs with overlap_proportion >= percent_threshold are considered.",
        "  - Isoforms present in the GTF but absent from the count matrix are ignored.",
        "",
        "Downstream analysis",
        "-------------------",
        "  Compatible with Seurat, Scanpy, Squidpy, etc.",
        "  Example (Seurat):",
        f"    te_mat <- read.table('{unit}_te_class_counts.tsv', header=TRUE, row.names=1, sep='\\t')",
        "    seu[['TE_class']] <- CreateAssayObject(counts = t(te_mat))",
    ]
    with open(os.path.join(output_dir, "README.txt"), "w") as f:
        f.write("\n".join(readme_lines) + "\n")

    print(f"[{tag}] README.txt written to {output_dir}", flush=True)


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def run_per_barcode_te_quantification(
    te_table_path: str,
    quant_dir: str,
    output_dir: str,
    percent_threshold: float = 0.5,
    output_loci: bool = True,
    barcode_label: str = "barcode",
):
    """
    Main entry point for per-spot and per-cell TE analysis.

    Parameters
    ----------
    te_table_path : str
        Path to  transcript_quantification_with_TE.tsv  from a cal_TE run.
    quant_dir : str
        Directory containing the isoform-level MEX output from a prior
        miniTEQuant quantify --st_mode (or --sc_mode) run.
    output_dir : str
        Output directory for TE metric files.
    percent_threshold : float
        Minimum TE-overlap proportion for associating an isoform with a TE.
    output_loci : bool
        Include per-spot or per-cell locus counts. Wide matrices use sparse MEX.
    barcode_label : str
        Row index label in output TSVs ('barcode', 'spot_barcode', etc.).
    """
    tag, unit = _get_te_output_labels(barcode_label)
    print("\n" + "=" * 60, flush=True)
    print(f"[{tag}] Per-{unit} TE quantification", flush=True)
    print("=" * 60, flush=True)

    # 1. Load TE annotation table
    print(f"[{tag}] Loading TE annotation: {te_table_path}", flush=True)
    te_df = pd.read_csv(te_table_path, sep="\t", low_memory=False)
    print(f"[{tag}] {len(te_df)} transcripts in TE table", flush=True)

    # 2. Load count matrix
    count_csr, barcodes, isoforms, isoform_alt_ids = load_isoform_count_matrix(quant_dir, barcode_label)

    # 2b. Sanity check: isoform ID overlap between the count matrix and the TE
    # annotation table. A low match rate usually means -gtf does not match the
    # annotation that produced this quantification result (e.g. an external
    # tool's novel/discovered transcripts are absent from -gtf). Matching uses
    # the same exact-or-version-stripped resolver as build_isoform_to_te_matrices
    # (see _strip_transcript_version), so a version-number-only mismatch (e.g.
    # 'ENST00000448958' vs 'ENST00000448958.2') no longer reads as 0% here.
    # We first try column 1 alone, then retry with the column-2 fallback (see
    # resolve_isoform_ids_to_transcripts) so the log makes clear which column actually
    # carried the usable transcript IDs.
    te_index = te_df.set_index("transcript_id")
    resolved_primary = resolve_isoform_ids_to_transcripts(isoforms, te_index)
    matched_primary = sum(1 for v in resolved_primary.values() if v is not None)
    resolved_ids = resolve_isoform_ids_to_transcripts(isoforms, te_index, alt_ids=isoform_alt_ids)
    matched = sum(1 for v in resolved_ids.values() if v is not None)
    match_rate = matched / len(isoforms) if isoforms else 0.0
    match_rate_primary = matched_primary / len(isoforms) if isoforms else 0.0

    if matched > matched_primary:
        print(f"[{tag}] Isoform ID match rate vs TE table: {match_rate_primary:.1%} "
              f"({matched_primary}/{len(isoforms)}) using features.tsv column 1 alone; "
              f"rescued to {match_rate:.1%} ({matched}/{len(isoforms)}) after falling "
              "back to column 2 for unmatched rows. This usually means column 1 holds "
              "a placeholder feature ID (e.g. 'unknown_00000') rather than the "
              "transcript ID.", flush=True)
    else:
        print(f"[{tag}] Isoform ID match rate vs TE table: {match_rate:.1%} "
              f"({matched}/{len(isoforms)})", flush=True)

    if match_rate < 0.01:
        raise RuntimeError(
            f"[{tag}] Isoform ID match rate vs TE table is only {match_rate:.1%} "
            f"({matched}/{len(isoforms)}) even after the column-2 fallback. Refusing "
            f"to write per-{unit} TE output, because unmatched isoforms would default "
            "to 'Gene-alone'. "
            "Check that -gtf matches the annotation used to produce the "
            f"count matrix at '{quant_dir}' "
            "(compare a few IDs from its features.tsv against the transcript_id "
            f"column of '{te_table_path}')."
        )
    if match_rate < 0.5:
        print(f"[{tag}][WARNING] Less than half of the isoform IDs in the count "
              "matrix were found in the TE annotation table. TE counts will be "
              "incomplete for the unmatched isoforms. Check that -gtf matches "
              "the annotation used to produce this quantification result "
              "(e.g. novel transcripts from an external tool's discovery mode "
              "will not be found unless -gtf includes them).", flush=True)

    # 3. Build isoform → TE aggregation matrices
    agg = build_isoform_to_te_matrices(
        isoforms, te_df, percent_threshold, alt_ids=isoform_alt_ids, tag=tag
    )

    # 4. Compute barcode x TE matrices
    unit_matrices = compute_per_barcode_te_matrices(
        count_csr, agg, output_loci=output_loci, barcode_label=barcode_label
    )

    # 5. Write outputs
    write_per_barcode_te_outputs(output_dir, unit_matrices, barcodes, barcode_label=barcode_label)

    print(f"\n[{tag}] Done. Results saved in: {output_dir}", flush=True)
