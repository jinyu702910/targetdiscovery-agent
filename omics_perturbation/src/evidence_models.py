from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field


class SourceFile(BaseModel):
    model_config = ConfigDict(extra="forbid")

    source_file: str
    source_sha256: str = Field(pattern=r"^[a-f0-9]{64}$")


class Provenance(BaseModel):
    model_config = ConfigDict(extra="forbid")

    inputs: list[SourceFile] = Field(min_length=1)
    code_version: str


class EvidenceRecord(BaseModel):
    model_config = ConfigDict(extra="forbid")

    task_id: str = Field(min_length=1)
    tool_run_id: str = Field(min_length=1)
    dataset_id: str = Field(min_length=1)
    disease_id: str | None = None
    disease_label: str | None = None
    analysis_type: Literal[
        "data_inventory",
        "disease_case_control",
        "observed_perturbation",
        "prediction_benchmark",
    ]
    gene_id: str | None = None
    gene_symbol: str | None = None
    program_id: str | None = None
    cell_type: str | None = None
    tissue: str | None = None
    contrast: str | None = None
    condition: str | None = None
    direction: Literal["up", "down", "mixed", "unknown"] | None = None
    effect_size: float | None = None
    effect_metric: str | None = None
    p_value: float | None = Field(default=None, ge=0, le=1)
    fdr: float | None = Field(default=None, ge=0, le=1)
    evidence_class: Literal[
        "experimental",
        "computational_reanalysis",
        "model_prediction",
        "literature",
        "team_inference",
    ]
    confidence: float | None = Field(default=None, ge=0, le=1)
    source_uri: str = Field(min_length=1)
    quality_flags: list[str]
    provenance: Provenance
