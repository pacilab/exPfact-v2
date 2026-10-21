/**
 * DIVE - small client-side statistics.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Per-residue summaries of whichever runs the reader has selected, and the
 * agreement between a profile and a reference. Missing values (null) are
 * skipped, never treated as zero.
 */

export type Series = (number | null)[];

/** Per-column mean of the given rows, skipping nulls. */
export function columnMean(rows: Series[]): Series {
  if (!rows.length) return [];
  return rows[0].map((_, j) => {
    let sum = 0;
    let n = 0;
    for (const row of rows) {
      const v = row[j];
      if (v !== null && Number.isFinite(v)) { sum += v; n += 1; }
    }
    return n ? sum / n : null;
  });
}

/** Per-column median of the given rows, skipping nulls. */
export function columnMedian(rows: Series[]): Series {
  if (!rows.length) return [];
  return rows[0].map((_, j) => {
    const vals = rows.map((r) => r[j]).filter((v): v is number => v !== null && Number.isFinite(v));
    if (!vals.length) return null;
    vals.sort((a, b) => a - b);
    const mid = vals.length >> 1;
    return vals.length % 2 ? vals[mid] : 0.5 * (vals[mid - 1] + vals[mid]);
  });
}

function pearson(a: number[], b: number[]): number | null {
  const n = a.length;
  if (n < 3) return null;
  const ma = a.reduce((s, v) => s + v, 0) / n;
  const mb = b.reduce((s, v) => s + v, 0) / n;
  let sab = 0, saa = 0, sbb = 0;
  for (let i = 0; i < n; i += 1) {
    sab += (a[i] - ma) * (b[i] - mb);
    saa += (a[i] - ma) ** 2;
    sbb += (b[i] - mb) ** 2;
  }
  return saa > 0 && sbb > 0 ? sab / Math.sqrt(saa * sbb) : null;
}

/** Average ranks (ties share their mean rank), as Spearman's ρ needs. */
function ranks(values: number[]): number[] {
  const order = values.map((v, i) => [v, i] as const).sort((x, y) => x[0] - y[0]);
  const out = new Array<number>(values.length);
  let i = 0;
  while (i < order.length) {
    let j = i;
    while (j + 1 < order.length && order[j + 1][0] === order[i][0]) j += 1;
    const rank = (i + j) / 2 + 1;
    for (let k = i; k <= j; k += 1) out[order[k][1]] = rank;
    i = j + 1;
  }
  return out;
}

export interface Agreement {
  n: number;
  pearson: number | null;
  spearman: number | null;
  mae: number | null;
  rmse: number | null;
  bias: number | null;
}

/** Agreement of *values* with *reference*, over residues where both exist. */
export function agreement(values: Series, reference: Series): Agreement {
  const a: number[] = [];
  const b: number[] = [];
  values.forEach((v, i) => {
    const r = reference[i];
    if (v !== null && r !== null && Number.isFinite(v) && Number.isFinite(r)) {
      a.push(v);
      b.push(r);
    }
  });
  const n = a.length;
  if (!n) return { n, pearson: null, spearman: null, mae: null, rmse: null, bias: null };
  const diff = a.map((v, i) => v - b[i]);
  return {
    n,
    pearson: pearson(a, b),
    spearman: pearson(ranks(a), ranks(b)),
    mae: diff.reduce((s, d) => s + Math.abs(d), 0) / n,
    rmse: Math.sqrt(diff.reduce((s, d) => s + d * d, 0) / n),
    bias: diff.reduce((s, d) => s + d, 0) / n,
  };
}
