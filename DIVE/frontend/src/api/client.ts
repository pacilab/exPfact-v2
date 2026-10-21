/**
 * DIVE - API client.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * A thin typed wrapper over the backend. The one piece of real logic is
 * error handling: an HTTP 409 carries a structured description of why two
 * states cannot be compared, and that has to reach the UI intact so the
 * user can choose a reconciliation rather than just seeing a failure.
 */

import type {
  BackExchangeResponse, BrowseResult, Capabilities, CoverageResponse,
  DifferentialProtectionResponse, DifferentialUptakeResponse, EnsembleResponse,
  EnvelopeResponse, FitQualityResponse, MatrixResponse, ProfileResponse,
  ConflictDetail, RunDetails, ScanResult, StateSpec, UptakeResponse,
  EnsembleOverview, CouplingResponse, StructureResponse, SplitHalfResponse, ReferenceResponse,
  BranchResponse, RunBasis,
} from "./types";

const BASE = "";

/** An error carrying the backend's human-readable detail. */
export class ApiError extends Error {
  constructor(message: string, readonly status: number) {
    super(message);
    this.name = "ApiError";
  }
}

/** States cannot be compared as they stand; the payload says why. */
export class ConflictError extends ApiError {
  constructor(readonly detail: ConflictDetail) {
    super(detail.message, 409);
    this.name = "ConflictError";
  }
}

async function post<T>(path: string, body: unknown): Promise<T> {
  const response = await fetch(`${BASE}${path}`, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  });
  if (response.ok) return (await response.json()) as T;

  let detail: unknown = response.statusText;
  try {
    const parsed = await response.json();
    detail = parsed?.detail ?? parsed;
  } catch {
    /* keep the status text */
  }
  if (response.status === 409 && detail && typeof detail === "object" && "conflicts" in detail) {
    throw new ConflictError(detail as ConflictDetail);
  }
  throw new ApiError(typeof detail === "string" ? detail : JSON.stringify(detail), response.status);
}

async function download(path: string, body: unknown, fallbackName: string): Promise<void> {
  const response = await fetch(`${BASE}${path}`, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(body),
  });
  if (!response.ok) {
    let detail = response.statusText;
    try {
      detail = (await response.json())?.detail ?? detail;
    } catch { /* keep status text */ }
    throw new ApiError(String(detail), response.status);
  }
  const disposition = response.headers.get("Content-Disposition") ?? "";
  const match = /filename="([^"]+)"/.exec(disposition);
  const blob = await response.blob();
  const url = URL.createObjectURL(blob);
  const anchor = document.createElement("a");
  anchor.href = url;
  anchor.download = match ? match[1] : fallbackName;
  document.body.appendChild(anchor);
  anchor.click();
  anchor.remove();
  URL.revokeObjectURL(url);
}

export const api = {
  health: () => fetch(`${BASE}/api/health`).then((r) => r.json() as Promise<Capabilities>),
  browse: (path: string) => post<BrowseResult>("/api/browse", { path }),
  scan: (path: string, maxDepth = 2) =>
    post<ScanResult>("/api/scan", { path, max_depth: maxDepth }),
  run: (path: string) => post<RunDetails>("/api/run", { path }),
  reload: () => post<{ status: string }>("/api/reload", {}),
  dynamxStates: (path: string) =>
    post<{ path: string; states: string[]; format: string }>("/api/dynamx/states", { path }),

  profile: (body: Record<string, unknown>) => post<ProfileResponse>("/api/absolute/profile", body),
  uptake: (body: Record<string, unknown>) => post<UptakeResponse>("/api/absolute/uptake", body),
  fitQuality: (path: string) => post<FitQualityResponse>("/api/absolute/fit-quality", { path }),
  ensemble: (body: Record<string, unknown>) => post<EnsembleResponse>("/api/absolute/ensemble", body),
  coverage: (path: string) => post<CoverageResponse>("/api/absolute/coverage", { path }),
  backExchange: (path: string) => post<BackExchangeResponse>("/api/absolute/back-exchange", { path }),
  envelope: (body: Record<string, unknown>) => post<EnvelopeResponse>("/api/absolute/envelope", body),

  ensembleOverview: (path: string, keepP: number, runs: RunBasis = "good") =>
    post<EnsembleOverview>("/api/ensemble/overview", { path, keep_p: keepP, runs }),
  ensembleCoupling: (path: string, keepP: number, runs: RunBasis = "good") =>
    post<CouplingResponse>("/api/ensemble/coupling", { path, keep_p: keepP, runs }),
  ensembleBranches: (path: string, keepP: number, runs: RunBasis = "good") =>
    post<BranchResponse>("/api/ensemble/branches", { path, keep_p: keepP, runs }),
  ensembleStructure: (path: string, keepP: number, runs: RunBasis = "good") =>
    post<StructureResponse>("/api/ensemble/structure", { path, keep_p: keepP, runs }),
  ensembleSplitHalf: (path: string, keepP: number, nSplits = 20, runs: RunBasis = "good") =>
    post<SplitHalfResponse>("/api/ensemble/split-half", { path, keep_p: keepP, n_splits: nSplits, runs }),
  ensembleReference: (path: string, keepP: number, reference: string, runs: RunBasis = "good") =>
    post<ReferenceResponse>("/api/ensemble/reference", { path, keep_p: keepP, reference, runs }),
  exportCampTable: (path: string, keepP: number, runs: RunBasis = "good") =>
    download("/api/export/group-table.csv", { path, keep_p: keepP, runs },
      runs === "all" ? "group_table_allruns.csv" : "group_table.csv"),
  exportMedoid: (path: string, keepP: number, runs: RunBasis = "good") =>
    download("/api/export/medoid.pfact", { path, keep_p: keepP, runs },
      runs === "all" ? "medoid_allruns.pfact" : "medoid.pfact"),

  differentialUptake: (body: Record<string, unknown>) =>
    post<DifferentialUptakeResponse>("/api/differential/uptake", body),
  differentialProtection: (body: Record<string, unknown>) =>
    post<DifferentialProtectionResponse>("/api/differential/protection", body),
  matrix: (states: StateSpec[], unit: string, statistic: string) =>
    post<MatrixResponse>("/api/differential/matrix", { states, unit, statistic }),

  exportProfileCsv: (body: Record<string, unknown>) =>
    download("/api/export/profile.csv", body, "protection_profile.csv"),
  exportRunReport: (path: string) =>
    download("/api/export/run-report.txt", { path }, "run_report.txt"),
  exportDifferentialUptakeCsv: (body: Record<string, unknown>) =>
    download("/api/export/differential-uptake.csv", body, "differential_uptake.csv"),
  exportDifferentialProtectionCsv: (body: Record<string, unknown>) =>
    download("/api/export/differential-protection.csv", body, "differential_protection.csv"),
};
