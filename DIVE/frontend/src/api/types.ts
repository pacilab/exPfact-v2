/**
 * DIVE - API response shapes.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Numeric arrays use `Nullable` because the backend preserves "not
 * measured" as null rather than coercing it to zero; charts must render
 * those positions as gaps.
 */

export type Nullable = (number | null)[];
export type Nullable2D = (number | null)[][];

export type ProtectionUnit = "lnP" | "log10P" | "dG_kJ" | "dG_kcal";
export type TimeUnit = "sec" | "min" | "hr";
export type UptakeScale = "fraction" | "Da";
export type ResidueStatus = "resolved" | "unresolved" | "uncovered" | "non_exchangeable";

export interface Capabilities {
  project_root: string;
  expfact_python: string;
  cython_forward_model: boolean;
  isotopic_envelopes: boolean;
  status?: string;
  frontend_built?: boolean;
}

export interface BrowseItem {
  name: string;
  path: string;
  kind: "run" | "annealing" | "group";
}

export interface BrowseResult {
  path: string;
  parent: string | null;
  home: string;
  cwd: string;
  items: BrowseItem[];
}

export interface RunSummary {
  prefix: string;
  n_residues: number;
  n_peptides: number;
  n_solutions: number;
  n_replicates: number;
  best_cost: number | null;
  temperature: number | null;
  pH: number | null;
  bx_correct: boolean;
  bx_mode: string | null;
  norm_method: string | null;
  uptake_scale: UptakeScale;
  state: string | null;
  harmonic_factor: number | null;
  n_term_exclude: number | null;
  has_experimental: boolean;
  has_ensemble: boolean;
  n_warnings: number;
}

export interface StageInfo {
  index: number;
  name: string;
  path: string;
  harmonic: number | null;
  perturb_std: number | null;
  replicates: number | null;
  top_percent: number | null;
}

export interface ScanEntry {
  kind: "run" | "annealing" | "group";
  name: string;
  path: string;
  relpath: string;
  n_children: number;
  stages: StageInfo[] | null;
  default_stage: string | null;
  summary: RunSummary | null;
  error: string | null;
}

export interface ScanResult {
  root: string;
  self: ScanEntry;
  entries: ScanEntry[];
}

export interface RunDetails {
  path: string;
  label: string;
  prefix: string;
  settings: Record<string, unknown>;
  warnings: string[];
  n_residues: number;
  n_peptides: number;
  sequence: string | null;
  uptake_scale: UptakeScale;
  temperature: number | null;
  best_replicate: string | null;
  n_replicates: number;
  n_accepted: number;
  has_ensemble: boolean;
  has_back_exchange: boolean;
  has_experimental: boolean;
  experimental: {
    source: string;
    scale: UptakeScale;
    steps: string[];
    n_timepoints: number;
    times_hr: Nullable;
  } | null;
  assignments: number[][] | null;
}

export interface Metrics {
  n_valid: number;
  n_total: number;
  n_excluded_fast: number;
  excluded_positions: number[];
  mae: number | null;
  rmse: number | null;
  r2: number | null;
  pearson: number | null;
  pearson_p: number | null;
  spearman: number | null;
  spearman_p: number | null;
  bias: number | null;
  ttest_p: number | null;
  residuals: number[];
}

export interface ProfileResponse {
  residues: number[];
  sequence: string[] | null;
  unit: ProtectionUnit;
  y_label: string;
  temperature: number | null;
  series: Record<string, Nullable>;
  bands: Record<string, Nullable | number>;
  replicate_sd: Nullable | null;
  identifiability: {
    status: ResidueStatus[];
    iqr: Nullable;
    unresolved_iqr_threshold: number;
    counts: Record<ResidueStatus, number>;
    /** Present when the run kept its replicates: the ensemble classification. */
    classes?: ResidueClass[];
    n_kept?: number;
    n_runs?: number;
    medoid_run?: string;
  };
  band_source: string | null;
  /** Every run, best first (replicates, or all.sp when they were not kept). */
  runs: {
    source: "replicates" | "all.sp";
    profiles: Nullable2D;
    stems: string[];
    costs: number[];
    ranked_by: string;
    best_index: number;
    medoid_index: number | null;
  } | null;
  coverage: boolean[];
  reference?: Nullable;
  reference_error?: string;
  validation?: Record<string, Metrics>;
}

export interface PeptideRow {
  index: number;
  row: number;
  start: number;
  end: number;
  length: number;
  sequence: string | null;
  residual: number | null;
}

export interface UptakeResponse {
  scale: UptakeScale;
  native_scale: UptakeScale;
  y_label: string;
  time_unit: TimeUnit;
  x_label: string;
  rows: number[];
  peptides: PeptideRow[];
  measured_times: Nullable | null;
  measured: Nullable2D | null;
  fitted_times: Nullable | null;
  fitted: Nullable2D | null;
  curve_times: Nullable | null;
  curves: Nullable2D | null;
  source: string;
  notes: string[];
  context: Record<string, unknown> | null;
}

export interface FitQualityResponse {
  peptides: PeptideRow[];
  residuals: Nullable | null;
  worst_peptides: (PeptideRow & { rank: number })[];
  parity: {
    observed: Nullable | null;
    predicted: Nullable | null;
    metrics: Metrics;
    scale: UptakeScale;
  };
  leaderboard: { replicate: string; cost: number }[];
  scores: { replicate: number[]; cost_with_harm: Nullable; cost_no_harm: Nullable } | null;
  best_replicate: string | null;
  n_replicates: number;
  n_accepted: number;
}

export interface EnsembleResponse {
  residues: number[];
  unit: ProtectionUnit;
  y_label: string;
  n_solutions: number;
  shown_rows: number[];
  solutions: Nullable2D;
  costs: number[];
}

export interface CoverageResponse {
  residues: number[];
  sequence: string[] | null;
  redundancy: number[];
  reporting_redundancy: number[];
  n_term_exclude: number;
  peptides: PeptideRow[];
  summary: {
    n_peptides: number;
    coverage_percent: number;
    reporting_coverage_percent: number;
    mean_redundancy: number;
    max_redundancy: number;
    gaps: number[][];
    mean_length: number;
    min_length: number;
    max_length: number;
  };
  length_histogram: { length: number[]; count: number[] };
  cleavage: { n_terminal: Record<string, number>; c_terminal: Record<string, number> };
}

export interface BackExchangeResponse {
  mode: string | null;
  quench_pH: number | null;
  quench_temp: number | null;
  tau_bounds: (number | null)[];
  peptides: PeptideRow[];
  tau_hr?: Nullable;
  n_amides?: Nullable;
  d_max_da?: Nullable;
  bx_percent?: Nullable;
}

export interface EnvelopeFrame {
  time: number;
  time_hr: number;
  intensity: Nullable;
  relative: Nullable;
  centroid_mz: number | null;
  mean_deuterons: number;
}

export interface EnvelopeResponse {
  peptide: {
    row: number;
    start: number;
    end: number;
    sequence: string;
    n_exchangeable: number;
    n_term_exclude: number;
  };
  charge: number;
  mz: Nullable;
  undeuterated: Nullable;
  time_unit: TimeUnit;
  frames: EnvelopeFrame[];
  source: string;
  context: Record<string, unknown>;
}

export interface StateSpec {
  kind: "run" | "dataset";
  path: string;
  label?: string | null;
  state?: string | null;
  norm_method?: "1" | "2" | "3" | null;
  d2o_perc?: number | null;
  time_unit?: TimeUnit;
  drop_last_timepoint?: boolean | null;
}

export interface StateDescriptor {
  key: string;
  label: string;
  kind: string;
  scale: UptakeScale;
  norm_method: string | null;
  bx_correct: boolean;
  replicate_kind: string;
  n_peptides: number;
  n_timepoints: number;
  source: string;
  warnings: string[];
}

export interface SignificanceBlock {
  delta: Nullable | Nullable2D;
  critical: number | Nullable | Nullable2D;
  p_value: (Nullable | Nullable2D) | null;
  significant: boolean[] | boolean[][];
  method: string;
  pooled_sd: number | null;
  dof: number | null;
  n_timepoints_used?: number[];
  replicate_design?: string;
  p_adjusted?: Nullable2D;
}

export interface DiffPeptide {
  key: (string | number)[];
  start: number;
  end: number;
  sequence: string;
  length: number;
}

export interface DifferentialUptakeResponse {
  reference: StateDescriptor;
  states: StateDescriptor[];
  scale: UptakeScale;
  y_label: string;
  time_unit: TimeUnit;
  x_label: string;
  times: number[];
  time_mode: string;
  peptides: DiffPeptide[];
  unique_peptides: Record<string, DiffPeptide[]>;
  match_mode: string;
  significance_method: string;
  confidence: number | null;
  alpha: number | null;
  threshold: number | null;
  sum_over_time: boolean;
  comparisons: {
    state: StateDescriptor;
    label: string;
    summed: SignificanceBlock;
    per_timepoint: SignificanceBlock;
    fitted?: { per_timepoint: Nullable2D; summed: Nullable; scale_note: string };
  }[];
  notes: string[];
}

export interface DifferentialProtectionResponse {
  residues: number[];
  sequence: string[] | null;
  unit: ProtectionUnit;
  y_label: string;
  temperature: number | null;
  reference: { key: string; label: string };
  states: { key: string; label: string }[];
  profiles: Record<string, Nullable>;
  comparisons: {
    label: string;
    state: { key: string; label: string };
    delta: Nullable;
    ci_low: Nullable;
    ci_high: Nullable;
    p_value: Nullable | null;
    significant: boolean[];
    reportable: boolean[];
    unresolved: boolean[];
    uncovered: boolean[];
    method: string;
    n_significant: number;
    n_reportable: number;
  }[];
  effect_floor: number;
  notes: string[];
}

export interface MatrixResponse {
  states: string[];
  residues: number[];
  matrix: Nullable2D;
  unit: ProtectionUnit;
  value_label: string;
  statistic: string;
  temperatures: (number | null)[];
}

export interface ConflictDetail {
  message: string;
  conflicts: { field: string; message: string; values: Record<string, unknown> }[];
  options: { id: string; label: string; detail: string }[];
}

// ── replicate-ensemble analyses ─────────────────────────────────────────────

export type ResidueClass =
  | "determined" | "split" | "pinned" | "broad" | "uncovered" | "non_exchangeable";

/** Which runs groups, classes, the medoid, median and mean are computed from. */
export type RunBasis = "good" | "all";

export interface Estimator {
  key: string;
  label: string;
  note: string;
  is_run: boolean;
  run: string | null;
  cost: number | null;
  excess_pct: number | null;
  runs_fitting_better: number | null;
  rms_to_medoid: number;
  profile: Nullable;
  p_beat_best?: number;
}

export interface Camp {
  mode: number;
  /** The group's value: the ln P of its most central run (a real run value). */
  centre: number;
  q25: number;
  q75: number;
  share: number;
  n_runs: number;
  at_lower: number;
  at_upper: number;
  /** The bound the group sits on (at least half its runs on it), if any. */
  wall: "lower" | "upper" | null;
  best_cost: number;
  best_run: string;
  medoid_run: string;
  holds_medoid: boolean;
}

export interface ResidueRow {
  residue: number;
  aa: string;
  class: ResidueClass;
  block: number | null;
  n_peptides: number;
  medoid: number | null;
  median?: number;
  q25?: number;
  q75?: number;
  iqr?: number;
  sd?: number;
  at_lower?: number;
  at_upper?: number;
  agreement?: number;
  /** Share of runs in piles too small to be a group. */
  other?: number;
  bound_statement?: string;
  modes: Camp[];
}

export interface CostLandscape {
  cost: number[];
  excess_pct: number[];
  kept_mask: boolean[];
  p_beat_best: number[];
  stems: string[];
  recorded_cost: Nullable | null;
  cost_check: number | null;
  best_cost: number;
  median_cost: number;
  n_runs: number;
  n_kept: number;
  kept_max_excess_pct: number;
  top_quarter_rank: number;
  top_quarter_excess_pct: number;
  within_1pct: number;
  within_5pct: number;
  typical_residual_best: number;
  typical_residual_median: number;
  residual_unit: UptakeScale;
  peaks: { centre: number; share: number }[];
  keep_p: number;
  n_boot: number;
  skipped: string[];
}

export interface EnsembleOverview {
  residues: number[];
  sequence: string | null;
  n_runs: number;
  n_kept: number;
  runs: RunBasis;
  n_basis: number;
  rules: {
    camp_min_share: number; camp_min_sep: number; wall_frac: number;
    agree_frac: number; agree_window: number; bound_tol: number;
  };
  n_peptides: number;
  n_free: number;
  n_blocks: number;
  single_residue_blocks: number;
  keep_p: number;
  bounds: [number, number];
  best_run: string;
  medoid_run: string;
  class_counts: Record<ResidueClass, number>;
  classes: ResidueClass[];
  estimators: Estimator[];
  table: ResidueRow[];
  density: { edges: number[]; centres: number[]; z: Nullable2D };
  band: Record<string, Nullable>;
  cost: CostLandscape;
  spread: {
    median_lnp_sd: number;
    median_lnp_iqr: number;
    lnp_span: number;
    median_prediction_sd: number;
    prediction_unit: UptakeScale;
    per_peptide_prediction_sd: Nullable;
    residue_lnp_sd: Nullable;
  };
  scorer: { available: boolean; error: string | null; residual: number | null; notes: string[] };
}

export interface BranchNode {
  residue: number;
  aa: string;
  mode: number;
  /** Plotted height: the group's value, or the bound for a group sitting on one. */
  value: number;
  centre: number;
  share: number;
  wall: "lower" | "upper" | null;
  class: ResidueClass;
}

export interface BranchFlow {
  from_residue: number;
  from_mode: number;
  to_residue: number;
  to_mode: number;
  share: number;
}

export interface BranchResponse {
  runs: RunBasis;
  n_basis: number;
  min_flow: number;
  bounds: [number, number];
  nodes: BranchNode[];
  flows: BranchFlow[];
  other: Record<string, number>;
}

export interface CouplingResponse {
  residues: number[];
  correlation: Nullable2D;
  compensating_pairs: {
    res_a: number; res_b: number; gap: number; r: number;
    sum_spread_ratio: number; same_block: boolean;
  }[];
  n_compensating_pairs: number;
  coupled_modes: {
    res_a: number; res_b: number; gap: number; cramers_v: number; p_perm: number; locked: boolean;
  }[];
  n_coupled: number;
  n_split: number;
  locked_groups: {
    residues: number[];
    n_possible: number;
    states: { state: string; share: number; values: number[]; best_cost: number }[];
  }[];
  adjacent_median_r: number | null;
}

export interface StructureResponse {
  rows: {
    k: number; observed: number | null; null_mean: number | null; null_max: number | null;
    largest_cluster_share: number;
  }[];
  n_runs: number;
  n_features: number;
  max_observed: number;
  structure_beyond_marginals: boolean;
  components_for_80pct: number;
}

export interface SummaryStat { mean: number; sd: number; values: number[] }

export interface SplitHalfResponse {
  n_splits: number;
  half_size: number;
  scale_two_random_runs: number;
  profile_rms: Record<"best" | "medoid" | "mean", SummaryStat | null>;
  same_camp: Record<"best" | "medoid", SummaryStat | null>;
  camp_share_change_mean: SummaryStat | null;
  camp_share_change_max: SummaryStat | null;
  main_camp_same: SummaryStat | null;
  n_split_residues: number;
  mean_kept_per_half: number;
}

export interface ReferenceResponse {
  reference: Nullable;
  floor: number | null;
  n_measured: number;
  n_quantitative: number;
  n_censored: number;
  censored_mask: boolean[];
  quantitative_mask: boolean[];
  band_p5: Nullable;
  band_p95: Nullable;
  band_coverage: number;
  inside_mode: number;
  inside_mode_mask: boolean[];
  reference_sd: number | null;
  estimators: {
    key: string; label: string; is_run: boolean; excess_pct: number | null; n: number;
    pearson?: number; spearman?: number; mae?: number; rmse?: number; bias?: number;
    profile_sd?: number; censored_found?: number;
  }[];
}
