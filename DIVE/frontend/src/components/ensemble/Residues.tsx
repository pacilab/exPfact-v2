/**
 * DIVE - per-residue groups.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * The density map shows, for every residue, where the indistinguishable
 * runs put it - a column that is one bright spot is determined; two spots
 * are two groups; a smear is broad; a spot on the edge is pinned. The group
 * table beneath is the reportable form of the same thing and is the part
 * of the result that a second, independent campaign reproduces. The class
 * map, branching profile and summary profiles (CampFigures) read the same
 * groups three more ways. All of it follows the header's run basis.
 */

import { useMemo, useState } from "react";
import { Plot } from "../Plot";
import { Panel } from "../Panel";
import { DataTable } from "../DataTable";
import { Select } from "../Controls";
import { api } from "../../api/client";
import { useApp } from "../../state/store";
import { useResidueLink } from "../../lib/residueLink";
import { baseLayout, CLASS_LABEL, plotConfig, sequentialScale, TOKENS } from "../../lib/theme";
import { fmt, pct } from "../../lib/format";
import type { Dataset } from "../../state/store";
import type { EnsembleOverview, ResidueClass } from "../../api/types";
import { basisPhrase } from "../../lib/runBasis";
import { BranchPanel, ClassMapPanel, SummaryProfilesPanel } from "./CampFigures";

export function ResiduesSection({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  return (
    <>
      <ClassMapPanel dataset={dataset} data={data} />
      <BranchPanel dataset={dataset} data={data} />
      <SummaryProfilesPanel dataset={dataset} data={data} />
      <DensityMapPanel dataset={dataset} data={data} />
      <CampTablePanel dataset={dataset} data={data} />
    </>
  );
}

function DensityMapPanel({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const mode = useApp((s) => s.mode);
  const tokens = TOKENS[mode];
  const link = useResidueLink("ens-density");

  const traces = useMemo(() => {
    const camps: { x: number[]; y: number[]; size: number[]; text: string[] } = { x: [], y: [], size: [], text: [] };
    data.table.forEach((r) => {
      if (r.modes.length < 2) return;
      r.modes.forEach((m) => {
        camps.x.push(r.residue);
        camps.y.push(m.centre);
        camps.size.push(6 + 16 * Math.sqrt(m.share));
        camps.text.push(`${r.aa}${r.residue} group ${m.mode + 1}: ${m.centre.toFixed(2)} (${(m.share * 100).toFixed(0)}% of runs)`);
      });
    });
    const medoid = data.estimators.find((e) => e.key === "medoid")!;
    return [
      {
        type: "heatmap", x: data.residues, y: data.density.centres, z: data.density.z,
        colorscale: sequentialScale(tokens), showscale: false, zmin: 0, zmax: 1,
        hovertemplate: "residue %{x}<br>ln P %{y:.1f}<br>relative density %{z:.2f}<extra></extra>",
        xgap: 1,
      },
      {
        x: data.residues, y: medoid.profile.map((v, i) =>
          data.classes[i] === "uncovered" || data.classes[i] === "non_exchangeable" ? null : v),
        type: "scatter", mode: "lines", name: "medoid",
        line: { color: tokens.accentWarm, width: 1.6 }, hoverinfo: "skip",
      },
      {
        x: camps.x, y: camps.y, text: camps.text, type: "scatter", mode: "markers",
        name: "group centre (size = share)",
        marker: { size: camps.size, color: "rgba(0,0,0,0)", line: { color: tokens.textPrimary, width: 1.4 } },
        hovertemplate: "%{text}<extra></extra>",
      },
    ];
  }, [data, tokens]);

  const layout = useMemo(() => ({
    ...baseLayout(tokens, { xTitle: "Residue", yTitle: "ln P", hovermode: "closest" }),
    shapes: link.shapes,
    xaxis: { ...(baseLayout(tokens, { xTitle: "Residue" }).xaxis as object), showgrid: false },
    yaxis: { ...(baseLayout(tokens, { yTitle: "ln P" }).yaxis as object), showgrid: false },
  }), [tokens, link.shapes]);

  return (
    <Panel
      title="Where the runs put each residue"
      description={
        <>
          Density of ln P across {basisPhrase(data.runs, data.n_basis)}, normalised per
          residue. One bright spot is a determined residue; two are two groups (rings,
          sized by share); a spot at the edge is pinned to a bound. The coral line is the
          medoid. Click a column to inspect it.
        </>
      }
    >
      <Plot
        data={traces}
        layout={layout}
        config={plotConfig(`${dataset.label}_residue_density`)}
        height={420}
        onHoverX={link.onHoverX}
        onClickX={link.onClickX}
      />
    </Panel>
  );
}

function CampTablePanel({ dataset, data }: { dataset: Dataset; data: EnsembleOverview }) {
  const keepP = useApp((s) => s.keepP);
  const pinned = useApp((s) => s.pinnedResidue);
  const setPinned = useApp((s) => s.setPinnedResidue);
  const [filter, setFilter] = useState<"all" | ResidueClass>("all");

  const rows = useMemo(() => data.table
    .filter((r) => r.class !== "non_exchangeable" && (filter === "all" || r.class === filter))
    .map((r) => ({
      residue: `${r.aa}${r.residue}`,
      _residue: r.residue,
      cls: CLASS_LABEL[r.class],
      report: r.class === "pinned"
        ? r.bound_statement ?? ""
        : r.modes.length > 1
          ? [...r.modes].sort((a, b) => b.share - a.share).map((m) => `${fmt(m.centre)} (${pct(m.share)})`).join("  ·  ")
          : r.modes.length === 1 ? `${fmt(r.modes[0].centre)}  [${fmt(r.modes[0].q25)}–${fmt(r.modes[0].q75)}]` : "—",
      other: r.other === undefined ? null : r.other * 100,
      medoid: r.medoid,
      iqr: r.iqr ?? null,
      agreement: r.agreement === undefined ? null : r.agreement * 100,
      peptides: r.n_peptides,
      block: r.block === null ? null : r.block + 1,
    })), [data, filter]);

  return (
    <Panel
      title="Group table"
      description={
        <>
          The reportable per-residue result, from {basisPhrase(data.runs, data.n_basis)}.
          Determined residues get a value with its interquartile range; split residues every
          group (its medoid run's value) with its share of runs; pinned residues a bound.
          Other = runs in piles too small to be a group. Click a row to inspect it.
        </>
      }
      actions={
        <>
          <Select
            value={filter}
            onChange={setFilter}
            options={[
              { value: "all", label: "All residues" },
              { value: "determined", label: "Determined" },
              { value: "split", label: "Split" },
              { value: "pinned", label: "Pinned" },
              { value: "broad", label: "Undetermined" },
              { value: "uncovered", label: "Uncovered" },
            ]}
          />
          <button className="btn btn--sm" onClick={() => void api.exportCampTable(dataset.id, keepP, data.runs)}>CSV</button>
        </>
      }
    >
      <DataTable
        columns={[
          { key: "residue", label: "Residue" },
          { key: "cls", label: "Class" },
          { key: "report", label: "Report (ln P)" },
          { key: "medoid", label: "Medoid", digits: 2 },
          { key: "iqr", label: "IQR", digits: 2 },
          { key: "agreement", label: "Agreement %", digits: 0 },
          { key: "other", label: "Other %", digits: 0 },
          { key: "peptides", label: "Peptides" },
          { key: "block", label: "Block" },
        ]}
        rows={rows}
        maxRows={1000}
        selectedRow={rows.findIndex((r) => r._residue === pinned)}
        onRowClick={(i) => setPinned(rows[i]._residue)}
        caption="Agreement: share of runs within ±1 ln unit of the main group's value (≥ 70% = determined). Other: runs in no group. Blocks: runs of residues seen by exactly the same peptides."
      />
    </Panel>
  );
}
