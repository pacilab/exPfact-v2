"""
DIVE - replicate-resolved reading of DynamX exports.

Part of the exPfact suite. Developed by PACI Lab.
Licensed under the GNU General Public License v2.0 (GPL-2.0).

Description:
    ExPfact's own reader averages over replicates because a fit needs one
    number per peptide and timepoint. Differential HDX-MS needs the spread
    as well: the standard hybrid significance test is built on the
    replicate standard deviation. This module reads a DynamX cluster
    export keeping each acquisition file separate, and falls back to the
    reported SD column when only a state export is available.

Inputs:
    A DynamX cluster or state CSV, a state name and its time unit.

Outputs:
    Per-peptide, per-timepoint uptake with one column per replicate, plus
    the means, standard deviations and replicate counts derived from it.
"""
from __future__ import annotations

import csv as _csv
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from .units import time_to_hours

#: Column names DynamX state exports use for the replicate spread.
_SD_COLUMNS = ("Uptake SD", "Uptake_SD", "SD", "Uptake StdDev")


@dataclass
class Peptide:
    """One peptide as reported by DynamX."""

    index: int          # 1-based, in order of first appearance
    start: int
    end: int
    sequence: str
    max_uptake: float   # theoretical exchangeable amides reported by DynamX
    mhp: float          # monoisotopic mass of the protonated peptide


@dataclass
class ReplicateData:
    """Replicate-resolved uptake for one state."""

    peptides: list[Peptide]
    times_hr: np.ndarray                 # [n_times]
    uptake: np.ndarray                   # [n_pep, n_times, n_rep], Da, NaN padded
    replicate_ids: list[str]             # column labels of the replicate axis
    control_da: np.ndarray               # [n_pep] t0 centroid subtracted
    fd_da: np.ndarray                    # [n_pep] longest-exposure centroid
    theoretical_max: np.ndarray          # [n_pep] DynamX MaxUptake
    source: str
    replicate_kind: str                  # 'acquisitions' | 'reported_sd' | 'none'
    reported_sd: np.ndarray | None = None  # [n_pep, n_times] when kind='reported_sd'

    @property
    def mean(self) -> np.ndarray:
        """Mean uptake over replicates, [n_pep, n_times]."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            return np.nanmean(self.uptake, axis=2)

    @property
    def sd(self) -> np.ndarray:
        """
        Replicate standard deviation, [n_pep, n_times].

        Uses the sample standard deviation (ddof=1), which is the estimator
        the hybrid significance test assumes; a single replicate yields NaN
        rather than a misleading zero.
        """
        if self.replicate_kind == "reported_sd" and self.reported_sd is not None:
            return self.reported_sd
        counts = self.n_replicates
        with warnings.catch_warnings():
            # All-NaN or single-replicate slices are expected; they become NaN.
            warnings.simplefilter("ignore", RuntimeWarning)
            sd = np.nanstd(self.uptake, axis=2, ddof=1)
        return np.where(counts >= 2, sd, np.nan)

    @property
    def n_replicates(self) -> np.ndarray:
        """Count of usable replicates per peptide and timepoint, [n_pep, n_times]."""
        return np.sum(np.isfinite(self.uptake), axis=2)

    def peptide_keys(self) -> list[tuple[int, int]]:
        return [(p.start, p.end) for p in self.peptides]


def _read_rows(csv_path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with open(csv_path, newline="") as fh:
        reader = _csv.DictReader(fh)
        header = [h.strip() for h in (reader.fieldnames or [])]
        rows = [dict(r) for r in reader]
    return header, rows


def _to_float(value: Any, default: float = np.nan) -> float:
    try:
        if value is None or str(value).strip() == "":
            return default
        return float(value)
    except (TypeError, ValueError):
        return default


def is_state_format(csv_path: str | Path) -> bool:
    """True for a DynamX state (aggregated) export, False for a cluster export."""
    header, _ = _read_rows(Path(csv_path))
    cols = set(header)
    return "Uptake" in cols and "Center" not in cols


def list_states(csv_path: str | Path) -> list[str]:
    """Every state name present in a DynamX export."""
    _, rows = _read_rows(Path(csv_path))
    return sorted({str(r.get("State", "")).strip() for r in rows if r.get("State")})


def read_replicates(
    csv_path: str | Path,
    state: str,
    input_time_unit: str = "min",
    drop_last_timepoint: bool = False,
) -> ReplicateData:
    """
    Read a DynamX export for *state*, keeping replicates separate.

    For a cluster export, uptake is computed exactly as ExPfact does
    (``Dt = Center x z - z``) but grouped by acquisition file, and the
    zero-exposure centroid is subtracted as the undeuterated control. For a
    state export, per-replicate values do not exist, so the reported SD
    column is carried through instead when present.

    ``drop_last_timepoint`` removes the longest exposure from the returned
    series, matching the fits that consume it as a fully-deuterated or
    MaxD reference.
    """
    path = Path(csv_path)
    header, rows = _read_rows(path)
    rows = [r for r in rows if str(r.get("State", "")).strip() == str(state)]
    if not rows:
        available = list_states(path)
        raise ValueError(
            f"State {state!r} not found in {path.name}. Available states: {available}"
        )

    state_format = "Uptake" in set(header) and "Center" not in set(header)

    # ── peptide inventory, in order of first appearance (ExPfact's order) ────
    peptides: list[Peptide] = []
    seen: dict[tuple[int, int], int] = {}
    for r in rows:
        key = (int(float(r["Start"])), int(float(r["End"])))
        if key not in seen:
            seen[key] = len(peptides)
            peptides.append(
                Peptide(
                    index=len(peptides) + 1,
                    start=key[0],
                    end=key[1],
                    sequence=str(r.get("Sequence", "")).strip(),
                    max_uptake=_to_float(r.get("MaxUptake")),
                    mhp=_to_float(r.get("MHP")),
                )
            )

    exposures = sorted({_to_float(r.get("Exposure")) for r in rows if r.get("Exposure") is not None})
    exposures = [e for e in exposures if np.isfinite(e)]
    if not exposures:
        raise ValueError(f"No usable Exposure values found in {path.name}")

    n_pep = len(peptides)
    control = np.full(n_pep, np.nan)
    fd = np.full(n_pep, np.nan)
    theoretical = np.array([p.max_uptake for p in peptides], dtype=float)

    if state_format:
        sd_col = next((c for c in _SD_COLUMNS if c in set(header)), None)
        values = np.full((n_pep, len(exposures)), np.nan)
        sd_values = np.full((n_pep, len(exposures)), np.nan)
        for r in rows:
            i = seen[(int(float(r["Start"])), int(float(r["End"])))]
            j = exposures.index(_to_float(r.get("Exposure")))
            values[i, j] = _to_float(r.get("Uptake"))
            if sd_col:
                sd_values[i, j] = _to_float(r.get(sd_col))
        uptake = values[:, :, None]
        replicate_ids = ["state export"]
        kind = "reported_sd" if sd_col else "none"
        reported_sd = sd_values if sd_col else None
        control[:] = values[:, 0]
        fd[:] = values[:, -1]
    else:
        # cluster export: Dt = Center * z - z, grouped by acquisition file
        files = sorted({str(r.get("File", "")).strip() for r in rows})
        file_index = {f: k for k, f in enumerate(files)}
        acc = np.zeros((n_pep, len(exposures), len(files)))
        cnt = np.zeros((n_pep, len(exposures), len(files)))
        for r in rows:
            i = seen[(int(float(r["Start"])), int(float(r["End"])))]
            exposure = _to_float(r.get("Exposure"))
            if exposure not in exposures:
                continue
            j = exposures.index(exposure)
            k = file_index[str(r.get("File", "")).strip()]
            z = _to_float(r.get("z"))
            centre = _to_float(r.get("Center"))
            if not np.isfinite(z) or not np.isfinite(centre):
                continue
            acc[i, j, k] += centre * z - z          # charge states are averaged
            cnt[i, j, k] += 1
        with np.errstate(invalid="ignore", divide="ignore"):
            centroids = np.where(cnt > 0, acc / np.where(cnt == 0, 1, cnt), np.nan)

        # Undeuterated control: mean t0 centroid across all t0 acquisitions,
        # matching read_dynamix's definition so values stay comparable.
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            control = np.nanmean(centroids[:, 0, :], axis=1)
            fd = np.nanmean(centroids[:, -1, :], axis=1)
        uptake = centroids - control[:, None, None]
        replicate_ids = files
        kind = "acquisitions"
        reported_sd = None

    times = time_to_hours(np.asarray(exposures, dtype=float), input_time_unit)

    if drop_last_timepoint and len(exposures) > 1:
        times = times[:-1]
        uptake = uptake[:, :-1, :]
        if reported_sd is not None:
            reported_sd = reported_sd[:, :-1]

    return ReplicateData(
        peptides=peptides,
        times_hr=times,
        uptake=uptake,
        replicate_ids=replicate_ids,
        control_da=control,
        fd_da=fd,
        theoretical_max=theoretical,
        source=f"{path.name} [state={state}]",
        replicate_kind=kind,
        reported_sd=reported_sd,
    )


def normalise(
    data: ReplicateData,
    norm_method: str,
    d2o_perc: float | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Convert replicate uptake to the fractional scale.

    Returns ``(fractional_uptake, denominator)``. Method 1 divides by the
    theoretical MaxUptake scaled by the D2O content of the buffer; method 2
    divides by the empirical fully-deuterated ceiling; method 3 leaves the
    data in daltons and returns a denominator of ones.
    """
    if norm_method == "3" or norm_method is None:
        return data.uptake, np.ones(len(data.peptides))
    if norm_method == "1":
        if d2o_perc is None:
            raise ValueError("D2O percentage is required for normalisation method 1.")
        denom = (float(d2o_perc) / 100.0) * data.theoretical_max
    elif norm_method == "2":
        denom = data.fd_da - data.control_da
    else:
        raise ValueError(f"Unknown normalisation method {norm_method!r}")
    safe = np.where(np.isfinite(denom) & (denom != 0), denom, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        return data.uptake / safe[:, None, None], denom
