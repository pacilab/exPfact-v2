/**
 * DIVE - wording for the ensemble's run basis.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Groups, classes, the medoid, median and mean are computed either from the
 * runs the data cannot tell apart from the best ("good") or from every
 * replicate ("all"). Every description names which, so a reader never has
 * to guess what a share is a share of.
 */

import type { RunBasis } from "../api/types";

export function basisPhrase(runs: RunBasis, n: number): string {
  return runs === "good" ? `the ${n} indistinguishable runs` : `all ${n} runs`;
}

export const BASIS_OPTIONS: { value: RunBasis; label: string; title: string }[] = [
  { value: "good", label: "Good runs", title: "Runs the data cannot tell apart from the best (peptide bootstrap)" },
  { value: "all", label: "All runs", title: "Every replicate, however well it fits" },
];
