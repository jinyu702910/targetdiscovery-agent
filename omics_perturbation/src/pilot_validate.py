from __future__ import annotations

from collections import Counter
from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

from evidence_models import EvidenceRecord


CODE_VERSION = "pilot-v0.2.0"
MIN_PSEUDOBULK_CELLS = 20
MARKER_GENES = [
    "TNF",
    "IL32",
    "LTB",
    "IL7R",
    "IFITM3",
    "ISG15",
    "JAK1",
    "TYK2",
    "IL23R",
    "ITGA4",
    "CXCL8",
    "S100A8",
    "S100A9",
    "FCGR3A",
]


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def gzip_lines(path: Path) -> list[str]:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        return [line.rstrip("\r\n") for line in handle]


def matrix_market_header(path: Path) -> dict:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        banner = handle.readline().strip()
        for line in handle:
            if line.startswith("%") or not line.strip():
                continue
            rows, cols, nnz = (int(value) for value in line.split()[:3])
            return {"banner": banner, "rows": rows, "cols": cols, "nnz": nnz}
    raise ValueError(f"Matrix Market header not found: {path}")


def find_column(columns: list[str], candidates: list[str]) -> str | None:
    lowered = {str(column).lower(): str(column) for column in columns}
    for candidate in candidates:
        if candidate in lowered:
            return lowered[candidate]
    for column in columns:
        low = str(column).lower()
        if any(candidate in low for candidate in candidates):
            return str(column)
    return None


class Trace:
    def __init__(self, path: Path) -> None:
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.handle = path.open("w", encoding="utf-8")

    def event(self, stage: str, status: str, **details: object) -> None:
        record = {
            "timestamp": utc_now(),
            "stage": stage,
            "status": status,
            "details": details,
        }
        self.handle.write(json.dumps(record, ensure_ascii=False) + "\n")
        self.handle.flush()
        print(f"TRACE {stage}: {status}", flush=True)

    def close(self) -> None:
        self.handle.close()


def validate_downloads(root: Path, trace: Trace) -> tuple[pd.DataFrame, dict[str, str]]:
    result_path = root / "logs" / "download_results.json"
    results = json.loads(result_path.read_text(encoding="utf-8"))
    manifest_path = root / "data" / "download_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    pinned_sha = {
        (dataset["accession"], item["name"]): item.get("sha256")
        for dataset in manifest["datasets"]
        for item in dataset["files"]
    }
    rows = []
    sha_by_name = {}
    for item in results:
        path = root / "data" / "raw" / item["accession"] / item["name"]
        actual_size = path.stat().st_size
        actual_sha = sha256_file(path)
        size_ok = actual_size == int(item["size_bytes"])
        reported_sha_ok = actual_sha == item["sha256"]
        expected_sha = pinned_sha.get((item["accession"], item["name"]))
        manifest_sha_ok = expected_sha is not None and actual_sha == expected_sha
        rows.append(
            {
                "accession": item["accession"],
                "role": item["role"],
                "file": item["name"],
                "size_bytes": actual_size,
                "size_ok": size_ok,
                "sha256": actual_sha,
                "reported_sha256_ok": reported_sha_ok,
                "manifest_sha256_ok": manifest_sha_ok,
                "source_url": item["url"],
            }
        )
        sha_by_name[item["name"]] = actual_sha
        if not size_ok or not reported_sha_ok or not manifest_sha_ok:
            raise ValueError(f"Integrity check failed: {path}")
    inventory = pd.DataFrame(rows)
    inventory.to_csv(root / "reports" / "file_inventory.csv", index=False)
    trace.event("download_integrity", "passed", files=len(inventory))
    return inventory, sha_by_name


def disease_pilot(root: Path, sha_by_name: dict[str, str], trace: Trace) -> dict:
    raw = root / "data" / "raw" / "GSE125527"
    metadata_path = raw / "GSE125527_cell_metadata.csv.gz"
    umi_path = raw / "GSE125527_UMI_cell_table_sparse.csv.gz"
    cells_path = raw / "GSE125527_cell_id_colnames.csv.gz"
    genes_path = raw / "GSE125527_gene_id_rownames.csv.gz"

    metadata = pd.read_csv(metadata_path, index_col=0)
    expected_column_numbers = np.arange(1, len(metadata) + 1)
    if not np.array_equal(metadata.index.to_numpy(), expected_column_numbers):
        raise ValueError("GSE125527 metadata row index is not contiguous 1-based")
    metadata.index.name = "matrix_column_1based"
    cell_ids = gzip_lines(cells_path)
    genes = gzip_lines(genes_path)
    if len(metadata) != len(cell_ids):
        raise ValueError("GSE125527 cell metadata and matrix columns differ in length")
    if not np.array_equal(metadata["cell_id"].astype(str).to_numpy(), np.asarray(cell_ids)):
        raise ValueError("GSE125527 cell metadata is not aligned to matrix columns")

    cell_inventory = (
        metadata.groupby(
            ["disease_assignment", "tissue_assignment", "celltype"], dropna=False
        )
        .agg(cells=("cell_id", "size"), donors=("patient_assignment", "nunique"))
        .reset_index()
    )
    cell_inventory.to_csv(
        root / "data" / "derived" / "GSE125527_cell_inventory.csv", index=False
    )

    group_columns = [
        "patient_assignment",
        "disease_assignment",
        "tissue_assignment",
        "celltype",
    ]
    group_frame = metadata[group_columns].astype(str)
    group_labels = pd.MultiIndex.from_frame(group_frame)
    group_codes, unique_groups = pd.factorize(group_labels)
    n_groups = len(unique_groups)
    group_cell_counts = np.bincount(group_codes, minlength=n_groups)

    gene_to_row = {gene: idx + 1 for idx, gene in enumerate(genes)}
    selected = [gene for gene in MARKER_GENES if gene in gene_to_row]
    if not selected:
        raise ValueError("No requested pilot marker genes found")
    lookup = np.full(len(genes) + 1, -1, dtype=np.int16)
    for selected_idx, gene in enumerate(selected):
        lookup[gene_to_row[gene]] = selected_idx

    library_totals = np.zeros(n_groups, dtype=np.float64)
    marker_totals = np.zeros((len(selected), n_groups), dtype=np.float64)
    observed_nnz = 0
    max_row = 0
    max_col = 0
    trace.event(
        "GSE125527_sparse_scan",
        "started",
        cells=len(cell_ids),
        genes=len(genes),
        markers=selected,
    )
    for chunk_index, chunk in enumerate(
        pd.read_csv(
            umi_path,
            chunksize=2_000_000,
            dtype={"row": "int32", "col": "int32", "value": "float64"},
        ),
        1,
    ):
        rows = chunk["row"].to_numpy()
        cols = chunk["col"].to_numpy() - 1
        values = chunk["value"].to_numpy()
        if rows.min() < 1 or cols.min() < 0:
            raise ValueError("GSE125527 sparse coordinates are not positive 1-based values")
        max_row = max(max_row, int(rows.max()))
        max_col = max(max_col, int(cols.max() + 1))
        observed_nnz += len(chunk)
        codes = group_codes[cols]
        library_totals += np.bincount(codes, weights=values, minlength=n_groups)
        marker_index = lookup[rows]
        mask = marker_index >= 0
        if mask.any():
            flat_index = marker_index[mask].astype(np.int64) * n_groups + codes[mask]
            marker_totals += np.bincount(
                flat_index,
                weights=values[mask],
                minlength=len(selected) * n_groups,
            ).reshape(len(selected), n_groups)
        if chunk_index % 10 == 0:
            print(
                f"GSE125527 sparse scan: {observed_nnz:,} non-zero entries",
                flush=True,
            )

    if max_row != len(genes) or max_col != len(cell_ids):
        raise ValueError(
            f"GSE125527 sparse dimensions mismatch: observed {max_row}x{max_col}, "
            f"expected {len(genes)}x{len(cell_ids)}"
        )

    donor_rows = []
    for group_idx, labels in enumerate(unique_groups):
        patient, disease, tissue, celltype = labels
        library = library_totals[group_idx]
        cells_in_group = int(group_cell_counts[group_idx])
        eligible_for_summary = cells_in_group >= MIN_PSEUDOBULK_CELLS
        for marker_idx, gene in enumerate(selected):
            count = marker_totals[marker_idx, group_idx]
            cpm = count / library * 1_000_000 if library else np.nan
            donor_rows.append(
                {
                    "gene_symbol": gene,
                    "patient_assignment": patient,
                    "disease_assignment": disease,
                    "tissue_assignment": tissue,
                    "celltype": celltype,
                    "cells_in_group": cells_in_group,
                    "eligible_for_case_control_summary": eligible_for_summary,
                    "count": count,
                    "library_size": library,
                    "cpm": cpm,
                    "log1p_cpm": np.log1p(cpm) if np.isfinite(cpm) else np.nan,
                }
            )
    donor_df = pd.DataFrame(donor_rows)
    donor_df.to_csv(
        root / "data" / "derived" / "GSE125527_pilot_marker_pseudobulk.csv",
        index=False,
    )

    eligible_donor_df = donor_df.loc[
        donor_df["eligible_for_case_control_summary"]
    ].copy()
    summary = (
        eligible_donor_df.groupby(
            ["gene_symbol", "tissue_assignment", "celltype", "disease_assignment"]
        )
        .agg(
            donors=("patient_assignment", "nunique"),
            mean_cpm=("cpm", "mean"),
            mean_log1p_cpm=("log1p_cpm", "mean"),
        )
        .reset_index()
    )
    pivot = summary.pivot_table(
        index=["gene_symbol", "tissue_assignment", "celltype"],
        columns="disease_assignment",
        values=["donors", "mean_cpm", "mean_log1p_cpm"],
    )
    pivot.columns = ["_".join(map(str, col)).strip("_") for col in pivot.columns]
    pivot = pivot.reset_index()
    if {"mean_cpm_diseased", "mean_cpm_healthy"}.issubset(pivot.columns):
        pivot["pilot_log2fc"] = np.log2(
            (pivot["mean_cpm_diseased"] + 1.0) / (pivot["mean_cpm_healthy"] + 1.0)
        )
    pivot.to_csv(
        root / "data" / "derived" / "GSE125527_pilot_marker_case_control.csv",
        index=False,
    )

    evidence_records = []
    for row in pivot.to_dict(orient="records"):
        effect = row.get("pilot_log2fc")
        if effect is None or not np.isfinite(effect):
            continue
        evidence_records.append(
            {
                "task_id": "pilot-uc-001",
                "tool_run_id": "GSE125527-marker-pseudobulk-001",
                "dataset_id": "GSE125527",
                "disease_id": "EFO_0000729",
                "disease_label": "ulcerative colitis",
                "analysis_type": "disease_case_control",
                "gene_id": None,
                "gene_symbol": row["gene_symbol"],
                "program_id": None,
                "cell_type": row["celltype"],
                "tissue": row["tissue_assignment"],
                "contrast": "diseased_vs_healthy",
                "condition": None,
                "direction": "up" if effect > 0 else "down" if effect < 0 else "unknown",
                "effect_size": float(effect),
                "effect_metric": "pilot_log2fc_of_mean_donor_cpm",
                "p_value": None,
                "fdr": None,
                "evidence_class": "computational_reanalysis",
                "confidence": 0.35,
                "source_uri": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125527",
                "quality_flags": [
                    "pilot_marker_subset_only",
                    "no_formal_statistical_test",
                    "broad_author_celltype",
                    f"donor_groups_below_{MIN_PSEUDOBULK_CELLS}_cells_excluded",
                ],
                "provenance": {
                    "inputs": [
                        {
                            "source_file": path.name,
                            "source_sha256": sha_by_name[path.name],
                        }
                        for path in [metadata_path, umi_path, cells_path, genes_path]
                    ],
                    "code_version": CODE_VERSION,
                },
            }
        )
    evidence_records = [
        EvidenceRecord.model_validate(record).model_dump(mode="json")
        for record in evidence_records
    ]
    evidence_path = root / "data" / "derived" / "evidence_records.pilot.jsonl"
    with evidence_path.open("w", encoding="utf-8") as handle:
        for record in evidence_records:
            handle.write(json.dumps(record, ensure_ascii=False) + "\n")
    if evidence_records:
        pd.json_normalize(evidence_records).to_csv(
            root / "data" / "derived" / "evidence_records.pilot.csv",
            index=False,
        )
        (root / "schemas" / "tool_result.example.json").write_text(
            json.dumps(evidence_records[0], ensure_ascii=False, indent=2),
            encoding="utf-8",
        )

    trace.event(
        "GSE125527_sparse_scan",
        "passed",
        nnz=observed_nnz,
        matrix_rows=max_row,
        matrix_cols=max_col,
        evidence_records=len(evidence_records),
    )
    donor_counts_by_tissue = [
        {
            "disease_assignment": str(disease),
            "tissue_assignment": str(tissue),
            "donors": int(donor_count),
        }
        for (disease, tissue), donor_count in metadata.groupby(
            ["disease_assignment", "tissue_assignment"]
        )["patient_assignment"].nunique().items()
    ]
    return {
        "ready": True,
        "cells": len(cell_ids),
        "genes": len(genes),
        "nnz": observed_nnz,
        "diseased_donors": int(
            metadata.loc[
                metadata["disease_assignment"] == "diseased", "patient_assignment"
            ].nunique()
        ),
        "healthy_donors": int(
            metadata.loc[
                metadata["disease_assignment"] == "healthy", "patient_assignment"
            ].nunique()
        ),
        "donors_by_disease_and_tissue": donor_counts_by_tissue,
        "markers_scanned": selected,
        "evidence_records": len(evidence_records),
        "minimum_cells_per_pseudobulk_group": MIN_PSEUDOBULK_CELLS,
        "donor_groups_total": int(n_groups),
        "donor_groups_excluded_below_minimum": int(
            np.sum(group_cell_counts < MIN_PSEUDOBULK_CELLS)
        ),
    }


def perturbation_inventory(root: Path, trace: Trace) -> dict:
    raw = root / "data" / "raw" / "GSE190604"
    barcodes = gzip_lines(raw / "GSE190604_barcodes.tsv.gz")
    features = gzip_lines(raw / "GSE190604_features.tsv.gz")
    matrix = matrix_market_header(raw / "GSE190604_matrix.mtx.gz")
    feature_rows = [line.split("\t") for line in features]
    if any(len(row) < 3 for row in feature_rows):
        raise ValueError("GSE190604 feature rows do not contain feature types")
    if matrix["rows"] != len(feature_rows) or matrix["cols"] != len(barcodes):
        raise ValueError("GSE190604 Matrix Market dimensions do not match features/barcodes")
    feature_type_counts = dict(Counter(row[2] for row in feature_rows))
    guide_capture_labels = {
        row[1] for row in feature_rows if row[2] == "CRISPR Guide Capture"
    }

    guide_path = raw / "GSE190604_cellranger-guidecalls-aggregated-unfiltered.txt.gz"
    guide = pd.read_csv(guide_path, sep="\t")
    barcode_col = find_column(list(guide.columns), ["cell_barcode", "barcode"])
    guide_col = find_column(
        list(guide.columns), ["feature_call", "guide_identity", "guide", "target"]
    )
    if barcode_col is None or guide_col is None:
        raise ValueError(f"Cannot identify guide-call columns: {list(guide.columns)}")
    barcode_set = set(barcodes)
    guide["barcode_in_matrix"] = guide[barcode_col].astype(str).isin(barcode_set)
    matrix_barcodes_with_guides = len(barcode_set.intersection(set(guide[barcode_col].astype(str))))
    numeric_features = pd.to_numeric(guide.get("num_features"), errors="coerce")
    guide["assignment_type"] = np.select(
        [numeric_features.eq(1), numeric_features.gt(1), numeric_features.eq(0)],
        ["single_guide", "multi_guide", "no_guide"],
        default="unknown",
    )
    feature_text = guide[guide_col].fillna("unknown").astype(str)
    guide["target_gene"] = (
        feature_text.str.split("|", regex=False)
        .str[0]
        .str.replace(r"-\d+$", "", regex=True)
    )
    guide["perturbation_class"] = np.where(
        guide["target_gene"].str.upper().eq("NO-TARGET"), "control", "target"
    )
    single_guide = guide.loc[guide["assignment_type"] == "single_guide"].copy()
    observed_single_guides = set(single_guide[guide_col].astype(str))
    if observed_single_guides != guide_capture_labels:
        raise ValueError(
            "GSE190604 single-guide labels do not exactly match Guide Capture features"
        )
    inventory = (
        single_guide.groupby(
            [guide_col, "target_gene", "perturbation_class"], dropna=False
        )
        .agg(
            cells=(barcode_col, "size"),
            matrix_barcodes=("barcode_in_matrix", "sum"),
        )
        .reset_index()
        .rename(columns={guide_col: "perturbation_label"})
        .sort_values("cells", ascending=False)
    )
    inventory.to_csv(
        root / "data" / "derived" / "GSE190604_guide_inventory.csv", index=False
    )
    target_inventory = (
        single_guide.groupby(
            ["target_gene", "perturbation_class"], dropna=False
        )
        .agg(
            cells=(barcode_col, "size"),
            guides=(guide_col, "nunique"),
            matrix_barcodes=("barcode_in_matrix", "sum"),
        )
        .reset_index()
        .sort_values("cells", ascending=False)
    )
    target_inventory.to_csv(
        root / "data" / "derived" / "GSE190604_target_inventory.csv", index=False
    )
    class_cell_counts = {
        str(key): int(value)
        for key, value in single_guide["perturbation_class"].value_counts().items()
    }
    trace.event(
        "GSE190604_inventory",
        "passed",
        matrix=matrix,
        guide_rows=len(guide),
        assignment_types=guide["assignment_type"].value_counts().to_dict(),
        guides=len(inventory),
        target_genes=int(
            target_inventory["perturbation_class"].eq("target").sum()
        ),
        control_labels=int(
            target_inventory["perturbation_class"].eq("control").sum()
        ),
        feature_types=feature_type_counts,
        guide_feature_set_match=True,
        single_guide_class_cells=class_cell_counts,
        guide_to_matrix_match_fraction=float(guide["barcode_in_matrix"].mean()),
        matrix_barcode_guide_coverage_fraction=matrix_barcodes_with_guides / len(barcode_set),
    )
    return {
        "ready": True,
        "matrix": matrix,
        "barcodes": len(barcodes),
        "features": len(feature_rows),
        "feature_types": feature_type_counts,
        "guide_rows": len(guide),
        "assignment_types": guide["assignment_type"].value_counts().to_dict(),
        "guides": len(inventory),
        "target_genes": int(
            target_inventory["perturbation_class"].eq("target").sum()
        ),
        "control_labels": int(
            target_inventory["perturbation_class"].eq("control").sum()
        ),
        "target_guides": int(inventory["perturbation_class"].eq("target").sum()),
        "control_guides": int(inventory["perturbation_class"].eq("control").sum()),
        "guide_feature_set_match": True,
        "single_guide_class_cells": class_cell_counts,
        "guide_columns": list(guide.columns),
        "guide_to_matrix_match_fraction": float(guide["barcode_in_matrix"].mean()),
        "matrix_barcode_guide_coverage_fraction": matrix_barcodes_with_guides / len(barcode_set),
        "matrix_barcodes_without_guide_call": len(barcode_set)
        - matrix_barcodes_with_guides,
        "quality_flags": [
            "multi_guide_cells_excluded_from_single_guide_inventory",
            "matrix_cells_without_guide_assignment_retained_in_expression_matrix",
        ],
    }


def benchmark_inventory(root: Path, trace: Trace) -> dict:
    raw = root / "data" / "raw" / "GSE133344"
    barcodes = gzip_lines(raw / "GSE133344_filtered_barcodes.tsv.gz")
    genes = gzip_lines(raw / "GSE133344_filtered_genes.tsv.gz")
    matrix = matrix_market_header(raw / "GSE133344_filtered_matrix.mtx.gz")
    if matrix["rows"] != len(genes) or matrix["cols"] != len(barcodes):
        raise ValueError("GSE133344 Matrix Market dimensions do not match genes/barcodes")

    identity_path = raw / "GSE133344_filtered_cell_identities.csv.gz"
    identities = pd.read_csv(identity_path)
    barcode_col = find_column(list(identities.columns), ["cell_barcode", "barcode"])
    condition_col = find_column(
        list(identities.columns),
        ["guide_identity", "perturbation", "condition", "guide"],
    )
    if barcode_col is None or condition_col is None:
        raise ValueError(f"Cannot identify benchmark columns: {list(identities.columns)}")
    barcode_set = set(barcodes)
    identities["barcode_in_matrix"] = identities[barcode_col].astype(str).isin(barcode_set)
    condition_text = identities[condition_col].fillna("unknown").astype(str)
    condition_parts = condition_text.str.split("__", n=1, expand=True)
    identities["condition_label"] = condition_parts[0]
    identities["mirrored_identity"] = condition_parts.shape[1] == 2
    if condition_parts.shape[1] == 2:
        normalized_mirror = condition_parts[1].str.replace(
            r"_\d+$", "", regex=True
        )
        identities["mirrored_identity"] = condition_parts[0].eq(normalized_mirror)
    targets = identities["condition_label"].str.split("_", expand=True)
    well_formed = targets.shape[1] == 2
    if not well_formed:
        raise ValueError("GSE133344 condition labels do not split into two targets")
    identities["target_a"] = targets[0]
    identities["target_b"] = targets[1]
    two_targets_only = targets.notna().sum(axis=1).eq(2)
    control_a = identities["target_a"].str.fullmatch(r"NegCtrl\d+", na=False)
    control_b = identities["target_b"].str.fullmatch(r"NegCtrl\d+", na=False)
    identities["pilot_condition_type"] = np.select(
        [
            ~two_targets_only | ~identities["mirrored_identity"],
            control_a & control_b,
            control_a ^ control_b,
            ~control_a & ~control_b,
        ],
        ["malformed", "control", "single_gene", "combination"],
        default="malformed",
    )
    ordered_targets = np.sort(
        identities[["target_a", "target_b"]].astype(str).to_numpy(), axis=1
    )
    combination_label = pd.Series(
        ordered_targets[:, 0] + "+" + ordered_targets[:, 1],
        index=identities.index,
    )
    single_label = pd.Series(
        np.where(control_a, identities["target_b"], identities["target_a"]),
        index=identities.index,
    )
    identities["biological_condition_label"] = np.select(
        [
            identities["pilot_condition_type"].eq("control"),
            identities["pilot_condition_type"].eq("single_gene"),
            identities["pilot_condition_type"].eq("combination"),
        ],
        ["control", single_label, combination_label],
        default="malformed",
    )
    good_coverage = identities["good_coverage"].astype(bool)
    number_of_cells = pd.to_numeric(identities["number_of_cells"], errors="coerce")
    identities["qc_pass"] = (
        identities["barcode_in_matrix"]
        & identities["mirrored_identity"]
        & two_targets_only
        & good_coverage
        & number_of_cells.eq(1)
    )
    inventory = (
        identities.groupby(
            [
                "condition_label",
                "target_a",
                "target_b",
                "pilot_condition_type",
            ],
            dropna=False,
        )
        .agg(
            all_identity_rows=(barcode_col, "size"),
            matrix_barcodes=("barcode_in_matrix", "sum"),
            good_coverage_rows=("good_coverage", "sum"),
            qc_pass_singlet_cells=("qc_pass", "sum"),
        )
        .reset_index()
        .sort_values("qc_pass_singlet_cells", ascending=False)
    )
    inventory.to_csv(
        root / "data" / "derived" / "GSE133344_condition_inventory.csv", index=False
    )
    biological_inventory = (
        identities.groupby(
            ["biological_condition_label", "pilot_condition_type"],
            dropna=False,
        )
        .agg(
            constructs=("condition_label", "nunique"),
            all_identity_rows=(barcode_col, "size"),
            matrix_barcodes=("barcode_in_matrix", "sum"),
            good_coverage_rows=("good_coverage", "sum"),
            qc_pass_singlet_cells=("qc_pass", "sum"),
        )
        .reset_index()
        .sort_values("qc_pass_singlet_cells", ascending=False)
    )
    biological_inventory.to_csv(
        root
        / "data"
        / "derived"
        / "GSE133344_biological_condition_inventory.csv",
        index=False,
    )
    type_counts = Counter(identities["pilot_condition_type"])
    qc_type_counts = Counter(
        identities.loc[identities["qc_pass"], "pilot_condition_type"]
    )
    identity_barcodes = set(identities[barcode_col].astype(str))
    matrix_barcodes_with_identity = len(barcode_set.intersection(identity_barcodes))
    qc_identity_barcodes = set(
        identities.loc[identities["qc_pass"], barcode_col].astype(str)
    )
    matrix_barcodes_with_qc_identity = len(
        barcode_set.intersection(qc_identity_barcodes)
    )
    good_coverage_counts = {
        str(key): int(value)
        for key, value in identities["good_coverage"].value_counts(dropna=False).items()
    }
    number_of_cells_counts = {
        str(key): int(value)
        for key, value in number_of_cells.value_counts(dropna=False).sort_index().items()
    }
    trace.event(
        "GSE133344_inventory",
        "passed",
        matrix=matrix,
        identity_rows=len(identities),
        raw_identity_labels=int(condition_text.nunique()),
        construct_conditions=len(inventory),
        biological_conditions=len(biological_inventory),
        condition_types=dict(type_counts),
        qc_condition_types=dict(qc_type_counts),
        qc_pass_rows=int(identities["qc_pass"].sum()),
        identity_to_matrix_match_fraction=float(
            identities["barcode_in_matrix"].mean()
        ),
        matrix_barcode_identity_coverage_fraction=(
            matrix_barcodes_with_identity / len(barcode_set)
        ),
        matrix_barcode_qc_identity_coverage_fraction=(
            matrix_barcodes_with_qc_identity / len(barcode_set)
        ),
        good_coverage_counts=good_coverage_counts,
        number_of_cells_counts=number_of_cells_counts,
    )
    return {
        "ready": True,
        "matrix": matrix,
        "barcodes": len(barcodes),
        "genes": len(genes),
        "identity_rows": len(identities),
        "raw_identity_labels": int(condition_text.nunique()),
        "construct_conditions": len(inventory),
        "biological_conditions": len(biological_inventory),
        "identity_columns": list(identities.columns),
        "condition_types": dict(type_counts),
        "qc_condition_types": dict(qc_type_counts),
        "qc_pass_rows": int(identities["qc_pass"].sum()),
        "qc_rule": "good_coverage == true and number_of_cells == 1",
        "identity_to_matrix_match_fraction": float(
            identities["barcode_in_matrix"].mean()
        ),
        "matrix_barcode_identity_coverage_fraction": (
            matrix_barcodes_with_identity / len(barcode_set)
        ),
        "matrix_barcode_qc_identity_coverage_fraction": (
            matrix_barcodes_with_qc_identity / len(barcode_set)
        ),
        "matrix_barcodes_without_identity": len(barcode_set)
        - matrix_barcodes_with_identity,
        "matrix_barcodes_without_qc_identity": len(barcode_set)
        - matrix_barcodes_with_qc_identity,
        "good_coverage_counts": good_coverage_counts,
        "number_of_cells_counts": number_of_cells_counts,
        "quality_flags": [
            "benchmark_only_not_disease_evidence",
            "low_coverage_and_multiplet_rows_excluded_from_qc_inventory",
            "matrix_cells_without_identity_retained_in_expression_matrix",
        ],
    }


def write_evidence_schema(root: Path) -> None:
    schema = EvidenceRecord.model_json_schema()
    schema["$schema"] = "https://json-schema.org/draft/2020-12/schema"
    schema["$id"] = "https://deecamp.local/schemas/evidence_record.schema.json"
    (root / "schemas" / "evidence_record.schema.json").write_text(
        json.dumps(schema, ensure_ascii=False, indent=2), encoding="utf-8"
    )


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("Usage: pilot_validate.py PROJECT_ROOT")
    root = Path(sys.argv[1])
    trace = Trace(root / "logs" / "pilot_trace.jsonl")
    readiness = {
        "generated_at": utc_now(),
        "code_version": CODE_VERSION,
        "status": "running",
    }
    try:
        write_evidence_schema(root)
        _, sha_by_name = validate_downloads(root, trace)
        readiness["disease_case_control"] = disease_pilot(root, sha_by_name, trace)
        readiness["observed_perturbation"] = perturbation_inventory(root, trace)
        readiness["prediction_benchmark"] = benchmark_inventory(root, trace)
        readiness["status"] = "ready_for_handoff"
        trace.event(
            "pilot_pipeline",
            "passed",
            handoff_status=readiness["status"],
        )
    except Exception as exc:
        readiness["status"] = "failed"
        readiness["error"] = f"{type(exc).__name__}: {exc}"
        trace.event("pilot_pipeline", "failed", error=readiness["error"])
        raise
    finally:
        report_path = root / "reports" / "data_chain_readiness.json"
        report_path.write_text(
            json.dumps(readiness, ensure_ascii=False, indent=2), encoding="utf-8"
        )
        trace.close()


if __name__ == "__main__":
    main()
