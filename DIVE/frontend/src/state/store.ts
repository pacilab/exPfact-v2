/**
 * DIVE - application state.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Display settings (units, time axis, residue window) are global rather
 * than per-chart: one control row scopes every panel, so two charts on
 * screen are always in the same units. Series colours are bound to a
 * dataset's identity at the moment it is added, so removing one dataset
 * never repaints the others.
 *
 * The residue under the reader's attention is global too: hovering a
 * residue in any residue-axis chart, or in the sequence ribbon, marks it
 * in every other chart on screen; clicking pins it and opens the
 * inspector.
 */

import { create } from "zustand";
import type { Mode } from "../lib/theme";
import type {
  ProtectionUnit, RunBasis, RunDetails, StateSpec, TimeUnit, UptakeScale,
} from "../api/types";

export type ViewName = "workspace" | "absolute" | "ensemble" | "differential";

export type AbsoluteSection =
  | "profile" | "uptake" | "quality" | "coverage" | "bx" | "envelope";

export type EnsembleSection =
  | "summary" | "residues" | "coupling" | "reproducibility" | "reference";

export interface Dataset {
  /** Stable identity: the run folder path, or "<csv>::<state>" for a raw export. */
  id: string;
  label: string;
  kind: "run" | "dataset";
  /** Fixed categorical slot, assigned once when the dataset is added. */
  colorIndex: number;
  spec: StateSpec;
  details?: RunDetails;
  warnings: string[];
}

export interface Display {
  protectionUnit: ProtectionUnit;
  uptakeScale: UptakeScale | "native";
  timeUnit: TimeUnit;
  logTime: boolean;
  residueRange: [number, number] | null;
  showTables: boolean;
}

interface AppState {
  mode: Mode;
  view: ViewName;
  datasets: Dataset[];
  activeId: string | null;
  comparisonIds: string[];
  referenceId: string | null;
  display: Display;
  nextColorIndex: number;
  absoluteSection: AbsoluteSection;
  ensembleSection: EnsembleSection;
  /** Residue under the pointer (1-based), shared by every residue-axis chart. */
  focusResidue: number | null;
  /** Which chart the focus came from; that chart shows its own hover instead. */
  focusSource: string | null;
  /** Residue opened in the inspector. */
  pinnedResidue: number | null;
  /** Bootstrap share a run must reach to count as indistinguishable from the best. */
  keepP: number;
  /** Runs the ensemble groups, classes, medoid, median and mean are computed from. */
  ensembleRuns: RunBasis;
  /** Reference profile path per dataset (NMR, MD or a known answer). */
  references: Record<string, string>;
  paletteOpen: boolean;
  sidebarOpen: boolean;

  setMode: (mode: Mode) => void;
  toggleMode: () => void;
  setView: (view: ViewName) => void;
  addDataset: (dataset: Omit<Dataset, "colorIndex">) => void;
  removeDataset: (id: string) => void;
  renameDataset: (id: string, label: string) => void;
  setActive: (id: string | null) => void;
  toggleComparison: (id: string) => void;
  setComparisonReference: (id: string | null) => void;
  setDisplay: (patch: Partial<Display>) => void;
  setAbsoluteSection: (section: AbsoluteSection) => void;
  setEnsembleSection: (section: EnsembleSection) => void;
  setFocusResidue: (residue: number | null, source?: string | null) => void;
  setPinnedResidue: (residue: number | null) => void;
  setKeepP: (value: number) => void;
  setEnsembleRuns: (value: RunBasis) => void;
  setReference: (id: string, path: string) => void;
  setPaletteOpen: (open: boolean) => void;
  toggleSidebar: () => void;
}

const DEFAULT_DISPLAY: Display = {
  protectionUnit: "lnP",
  uptakeScale: "native",
  timeUnit: "min",
  logTime: true,
  residueRange: null,
  showTables: false,
};

function initialMode(): Mode {
  const stored = localStorage.getItem("dive.mode");
  if (stored === "light" || stored === "dark") return stored;
  return window.matchMedia?.("(prefers-color-scheme: dark)").matches ? "dark" : "light";
}

export const useApp = create<AppState>((set, get) => ({
  mode: initialMode(),
  view: "workspace",
  datasets: [],
  activeId: null,
  comparisonIds: [],
  referenceId: null,
  display: DEFAULT_DISPLAY,
  nextColorIndex: 0,
  absoluteSection: "profile",
  ensembleSection: "summary",
  focusResidue: null,
  focusSource: null,
  pinnedResidue: null,
  keepP: 0.05,
  ensembleRuns: "good",
  references: {},
  paletteOpen: false,
  sidebarOpen: true,

  setMode: (mode) => {
    localStorage.setItem("dive.mode", mode);
    document.documentElement.dataset.theme = mode;
    set({ mode });
  },
  toggleMode: () => get().setMode(get().mode === "light" ? "dark" : "light"),
  setView: (view) => set({ view }),

  addDataset: (dataset) =>
    set((state) => {
      if (state.datasets.some((d) => d.id === dataset.id)) return state;
      const entry: Dataset = { ...dataset, colorIndex: state.nextColorIndex };
      const datasets = [...state.datasets, entry];
      return {
        datasets,
        nextColorIndex: state.nextColorIndex + 1,
        activeId: state.activeId ?? entry.id,
        comparisonIds:
          state.comparisonIds.length < 2
            ? [...state.comparisonIds, entry.id]
            : state.comparisonIds,
        referenceId: state.referenceId ?? entry.id,
      };
    }),

  removeDataset: (id) =>
    set((state) => {
      const datasets = state.datasets.filter((d) => d.id !== id);
      const comparisonIds = state.comparisonIds.filter((c) => c !== id);
      return {
        datasets,
        comparisonIds,
        activeId: state.activeId === id ? (datasets[0]?.id ?? null) : state.activeId,
        referenceId:
          state.referenceId === id ? (comparisonIds[0] ?? null) : state.referenceId,
      };
    }),

  renameDataset: (id, label) =>
    set((state) => ({
      datasets: state.datasets.map((d) => (d.id === id ? { ...d, label } : d)),
    })),

  setActive: (activeId) => set({ activeId, pinnedResidue: null, focusResidue: null }),

  toggleComparison: (id) =>
    set((state) => {
      const present = state.comparisonIds.includes(id);
      const comparisonIds = present
        ? state.comparisonIds.filter((c) => c !== id)
        : [...state.comparisonIds, id];
      let referenceId = state.referenceId;
      if (present && referenceId === id) referenceId = comparisonIds[0] ?? null;
      if (!present && referenceId === null) referenceId = id;
      return { comparisonIds, referenceId };
    }),

  setComparisonReference: (referenceId) => set({ referenceId }),
  setDisplay: (patch) => set((state) => ({ display: { ...state.display, ...patch } })),
  setAbsoluteSection: (absoluteSection) => set({ absoluteSection }),
  setEnsembleSection: (ensembleSection) => set({ ensembleSection }),
  setFocusResidue: (focusResidue, focusSource = null) =>
    set((state) =>
      state.focusResidue === focusResidue && state.focusSource === focusSource
        ? state
        : { focusResidue, focusSource }),
  setPinnedResidue: (pinnedResidue) => set({ pinnedResidue }),
  setKeepP: (keepP) => set({ keepP }),
  setEnsembleRuns: (ensembleRuns) => set({ ensembleRuns }),
  setReference: (id, path) =>
    set((state) => ({ references: { ...state.references, [id]: path } })),
  setPaletteOpen: (paletteOpen) => set({ paletteOpen }),
  toggleSidebar: () => set((state) => ({ sidebarOpen: !state.sidebarOpen })),
}));

/** The dataset currently under absolute analysis. */
export function useActiveDataset(): Dataset | null {
  return useApp((s) => s.datasets.find((d) => d.id === s.activeId) ?? null);
}

/** The datasets selected for comparison, reference first. */
export function useComparisonDatasets(): Dataset[] {
  return useApp((s) => {
    const chosen = s.comparisonIds
      .map((id) => s.datasets.find((d) => d.id === id))
      .filter((d): d is Dataset => Boolean(d));
    const reference = chosen.find((d) => d.id === s.referenceId);
    if (!reference) return chosen;
    return [reference, ...chosen.filter((d) => d.id !== reference.id)];
  });
}
