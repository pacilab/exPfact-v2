/**
 * DIVE - how residues trade off against each other.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * A peptide reports the summed uptake of the residues it covers, so the
 * data constrain combinations rather than single residues. Neighbours
 * compensate - a strong negative correlation across runs, with the pair
 * sum far better determined than either value - and the group choices of
 * split residues can lock together into a small set of joint states.
 * Those locked pairs are the real, reportable "clusters" of an ensemble.
 */

import { useMemo } from "react";
import { Plot } from "../Plot";
import { Panel, Notice } from "../Panel";
import { DataTable } from "../DataTable";
import { api } from "../../api/client";
import { useAsync } from "../../lib/useAsync";
import { useApp } from "../../state/store";
import { useResidueLink } from "../../lib/residueLink";
import { baseLayout, divergingScale, plotConfig, TOKENS } from "../../lib/theme";
import { basisPhrase } from "../../lib/runBasis";
import { fmt, pct } from "../../lib/format";
import type { Dataset } from "../../state/store";
import type { CouplingResponse, EnsembleOverview } from "../../api/types";

export function CouplingSection({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const keepP = useApp((s) => s.keepP);
  const mode = useApp((s) => s.mode);
  const tokens = TOKENS[mode];
  const link = useResidueLink("ens-coupling");
  const state = useAsync<CouplingResponse>(
    () => api.ensembleCoupling(dataset.id, keepP, data.runs), [dataset.id, keepP, data.runs],
  );
  const c = state.data;
  const aa = (r: number) => `${data.sequence?.[r - 1] ?? ""}${r}`;

  const heat = useMemo(() => (c ? [{
    type: "heatmap", x: c.residues, y: c.residues, z: c.correlation,
    zmin: -1, zmax: 1, colorscale: divergingScale(tokens),
    colorbar: { thickness: 10, len: 0.8, outlinewidth: 0, tickfont: { size: 10 } },
    hovertemplate: "residues %{x} ↔ %{y}<br>r = %{z:.2f}<extra></extra>",
  }] : []), [c, tokens]);

  const heatLayout = useMemo(() => ({
    ...baseLayout(tokens, { xTitle: "Residue", yTitle: "Residue", showLegend: false }),
    shapes: link.shapes,
    yaxis: { ...(baseLayout(tokens).yaxis as object), scaleanchor: "x", autorange: "reversed", showgrid: false },
    xaxis: { ...(baseLayout(tokens, { xTitle: "Residue" }).xaxis as object), showgrid: false },
  }), [tokens, link.shapes]);

  return (
    <>
      {state.loading && !c ? <div className="loading-line" /> : null}
      {state.error ? <Notice kind="error">{state.error}</Notice> : null}
      {c ? (
        <>
          <div className="verdict">
            <span>
              <span className="display">The data fix sums, not single residues.</span>
              {c.n_compensating_pairs} residue pairs compensate strongly (r ≤ −0.5); for the
              tightest, the pair sum varies about{" "}
              <strong>{c.compensating_pairs[0] ? pct(c.compensating_pairs[0].sum_spread_ratio) : "—"}</strong>{" "}
              as much as it would if the two were independent. {c.n_coupled} pairs of split
              residues have linked group choices, and <strong>{c.locked_groups.length}</strong> locked sets
              are locked into joint states — report those together.
            </span>
          </div>

          {c.locked_groups.length ? (
            <Panel
              title="Locked sets"
              description="Split residues whose groups practically fix each other (Cramér's V ≥ 0.8, permutation p < 0.01). Each joint state fits about equally well."
            >
              <div className="grid grid--3">
                {c.locked_groups.map((g) => (
                  <div key={g.residues.join("-")} className="tile" style={{ boxShadow: "none" }}>
                    <div className="tile__label">Residues {g.residues.map(aa).join(" · ")}</div>
                    <table className="data" style={{ marginTop: 8 }}>
                      <thead>
                        <tr><th>Share</th>{g.residues.map((r) => <th key={r}>{aa(r)}</th>)}<th>Best cost</th></tr>
                      </thead>
                      <tbody>
                        {g.states.map((s) => (
                          <tr key={s.state}>
                            <td className="mono">{pct(s.share)}</td>
                            {s.values.map((v, k) => <td key={k}>{fmt(v)}</td>)}
                            <td>{s.best_cost.toPrecision(4)}</td>
                          </tr>
                        ))}
                      </tbody>
                    </table>
                    <div className="tile__note">{g.states.length} of {g.n_possible} possible joint states observed</div>
                  </div>
                ))}
              </div>
            </Panel>
          ) : null}

          <div className="grid grid--2">
            <Panel
              title="Residue correlation across runs"
              description={`Pearson r between residues over ${basisPhrase(data.runs, data.n_basis)}. Teal off-diagonal cells are compensating pairs (negative r); they cluster near the diagonal because only neighbours share peptides.`}
            >
              <Plot
                data={heat} layout={heatLayout}
                config={plotConfig(`${dataset.label}_residue_correlation`)} height={460}
                onHoverX={link.onHoverX} onClickX={link.onClickX}
              />
            </Panel>
            <Panel title="Compensating pairs" description="Strongest anticorrelations. Ratio: spread of the pair sum relative to independent variation — below 1, the sum is better determined than either value.">
              <DataTable
                columns={[
                  { key: "pair", label: "Pair" }, { key: "r", label: "r", digits: 2 },
                  { key: "ratio", label: "Sum spread ratio", digits: 2 }, { key: "gap", label: "Gap" },
                  { key: "block", label: "Same block" },
                ]}
                rows={c.compensating_pairs.map((p) => ({
                  pair: `${aa(p.res_a)} ↔ ${aa(p.res_b)}`, r: p.r, ratio: p.sum_spread_ratio,
                  gap: p.gap, block: p.same_block,
                }))}
                caption={c.adjacent_median_r !== null ? `Median correlation between sequence neighbours: ${fmt(c.adjacent_median_r)}.` : undefined}
              />
            </Panel>
          </div>

          {c.coupled_modes.length ? (
            <Panel title="Linked group choices" description="Pairs of split residues whose group choices are associated (Cramér's V ≥ 0.3, permutation p < 0.01).">
              <DataTable
                columns={[
                  { key: "pair", label: "Pair" }, { key: "v", label: "Cramér's V", digits: 2 },
                  { key: "p", label: "p (permutation)", digits: 3 }, { key: "gap", label: "Gap" },
                  { key: "locked", label: "Locked" },
                ]}
                rows={c.coupled_modes.map((m) => ({
                  pair: `${aa(m.res_a)} ↔ ${aa(m.res_b)}`, v: m.cramers_v, p: m.p_perm, gap: m.gap, locked: m.locked,
                }))}
              />
            </Panel>
          ) : null}
        </>
      ) : null}
    </>
  );
}
