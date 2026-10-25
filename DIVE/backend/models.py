"""
DIVE - request schemas.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    Pydantic models for every request body the API accepts. Responses are
    plain JSON built by the analysis modules and passed through
    core.serialize, so that non-finite values survive as nulls rather than
    being coerced into numbers.

Inputs / Outputs:
    Validated request payloads.
"""
from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, Field

ProtectionUnit = Literal["lnP", "log10P", "dG_kJ", "dG_kcal"]
TimeUnit = Literal["sec", "min", "hr"]
UptakeScale = Literal["fraction", "Da"]


class PathBody(BaseModel):
    """A filesystem location the user has pointed the app at."""

    path: str
    max_depth: int = Field(default=2, ge=1, le=6)
    with_summary: bool = True


class RunRef(BaseModel):
    """Reference to a loaded run folder."""

    path: str
    label: str | None = None


class ProfileRequest(RunRef):
    unit: ProtectionUnit = "lnP"
    percentiles: list[float] = Field(default=[10, 25, 50, 75, 90])
    unresolved_iqr: float = Field(default=5.0, ge=0)
    reference_pfact: str | None = Field(
        default=None,
        description="Optional ground-truth .pfact file (NMR, MD or a known profile).",
    )
    exclude_threshold: float | None = Field(
        default=None,
        description="Drop reference residues at or below this ln(P) from the metrics.",
    )


class UptakeRequest(RunRef):
    peptide_rows: list[int] | None = None
    scale: UptakeScale | None = None
    time_unit: TimeUnit = "min"
    dense: bool = True
    t_min: float | None = None
    t_max: float | None = None
    n_points: int = Field(default=240, ge=10, le=2000)
    kint_reference: Literal["3Ala", "PDLA"] | None = None
    source: Literal["best", "average"] = "best"


class EnsembleRequest(RunRef):
    unit: ProtectionUnit = "lnP"
    max_lines: int = Field(default=200, ge=1, le=5000)


class IdentifiabilityRequest(RunRef):
    """The replicate-ensemble analyses; keep_p sets the indistinguishable-set cut."""

    keep_p: float = Field(
        default=0.05, gt=0, lt=1,
        description="Keep runs that beat the best run in at least this share of peptide resamples.",
    )
    runs: Literal["good", "all"] = Field(
        default="good",
        description="Runs that groups, classes, the medoid, median and mean are computed from: "
                    "the indistinguishable runs ('good') or every replicate ('all').",
    )


class ClusterRequest(IdentifiabilityRequest):
    """Whole-run clustering: z-score -> PCA -> HDBSCAN, null test, bootstrap stability."""

    min_cluster_size: int | None = Field(
        default=None, ge=2, le=10000,
        description="HDBSCAN min_cluster_size; default 2 % of the runs, at least 10.")
    pca_variance: float = Field(default=0.80, ge=0.5, le=0.99)
    n_boot: int = Field(default=30, ge=0, le=200, description="Bootstrap repeats (0 = skip).")
    embedding: Literal["pca", "tsne"] = "pca"


class ClusterCentreRequest(ClusterRequest):
    rank: int = Field(default=0, ge=0, description="Cluster rank (0 = biggest).")


class PairRequest(IdentifiabilityRequest):
    res_a: int = Field(ge=1)
    res_b: int = Field(ge=1)


class ResidueRequest(IdentifiabilityRequest):
    residue: int = Field(ge=1)


class SplitHalfRequest(IdentifiabilityRequest):
    n_splits: int = Field(default=20, ge=4, le=100)


class ReferenceRequest(IdentifiabilityRequest):
    reference: str = Field(description="Reference profile: 'residue lnP' per line (may be sparse).")


class ReplicateRequest(RunRef):
    replicate: str
    unit: ProtectionUnit = "lnP"


class EnvelopeRequest(RunRef):
    peptide_row: int = 0
    charge: int = Field(default=1, ge=1, le=10)
    times: list[float] | None = None
    time_unit: TimeUnit = "min"
    source: Literal["best", "average"] = "best"
    kint_reference: Literal["3Ala", "PDLA"] | None = None


class StateSpec(BaseModel):
    """One state in a differential comparison."""

    kind: Literal["run", "dataset"] = "run"
    path: str
    label: str | None = None
    # dataset-only fields
    state: str | None = None
    norm_method: Literal["1", "2", "3"] | None = None
    d2o_perc: float | None = None
    time_unit: TimeUnit = "min"
    drop_last_timepoint: bool | None = None


class DifferentialUptakeRequest(BaseModel):
    states: list[StateSpec] = Field(min_length=2)
    reference: int = 0
    match_mode: Literal["range", "sequence"] = "range"
    time_mode: Literal["strict", "nearest", "interpolate"] = "strict"
    time_tolerance: float = Field(default=0.05, ge=0, le=1)
    scale: UptakeScale | None = None
    allow_mismatch: dict[str, Any] | None = None
    significance: Literal["auto", "hybrid", "threshold"] = "auto"
    confidence: float = Field(default=0.98, gt=0, lt=1)
    alpha: float = Field(default=0.05, gt=0, lt=1)
    threshold: float | None = None
    sum_over_time: bool = True
    time_unit: TimeUnit = "min"
    include_fitted: bool = True


class DifferentialProtectionRequest(BaseModel):
    states: list[StateSpec] = Field(min_length=2)
    reference: int = 0
    unit: ProtectionUnit = "lnP"
    method: Literal["bootstrap", "gaussian"] = "bootstrap"
    n_boot: int = Field(default=2000, ge=100, le=20000)
    ci_level: float = Field(default=0.95, gt=0, lt=1)
    effect_floor: float = Field(default=0.0, ge=0)
    seed: int = 0
    unresolved_iqr: float = Field(default=5.0, ge=0)


class MatrixRequest(BaseModel):
    states: list[StateSpec] = Field(min_length=2)
    unit: ProtectionUnit = "lnP"
    statistic: Literal["mean", "median", "best"] = "mean"


class DynamxRequest(BaseModel):
    path: str
