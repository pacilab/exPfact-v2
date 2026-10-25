/**
 * DIVE - the global filter row.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * One row above everything it scopes. Every panel below renders against
 * these settings, so two charts on screen are never in different units.
 */

import { Segmented, Toggle } from "./Controls";
import { useApp } from "../state/store";
import type { ProtectionUnit, TimeUnit, UptakeScale } from "../api/types";

export function DisplayControls({
  showUptake = true, showProtection = true, showTime = true, extra,
}: {
  showUptake?: boolean;
  showProtection?: boolean;
  showTime?: boolean;
  extra?: React.ReactNode;
}) {
  const { display, setDisplay } = useApp();

  return (
    <div className="filters">
      {showProtection ? (
        <Segmented<ProtectionUnit>
          label="Protection"
          value={display.protectionUnit}
          onChange={(protectionUnit) => setDisplay({ protectionUnit })}
          options={[
            { value: "lnP", label: "ln(P)" },
            { value: "log10P", label: "log₁₀(P)" },
            { value: "dG_kJ", label: "ΔG kJ", title: "Free energy, from each run's own fitted temperature" },
            { value: "dG_kcal", label: "ΔG kcal" },
          ]}
        />
      ) : null}

      {showUptake ? (
        <Segmented<UptakeScale | "native">
          label="Uptake"
          value={display.uptakeScale}
          onChange={(uptakeScale) => setDisplay({ uptakeScale })}
          options={[
            { value: "native", label: "As fitted", title: "Whatever scale the run was fitted on" },
            { value: "Da", label: "Daltons" },
            { value: "fraction", label: "Fraction" },
          ]}
        />
      ) : null}

      {showTime ? (
        <>
          <Segmented<TimeUnit>
            label="Time"
            value={display.timeUnit}
            onChange={(timeUnit) => setDisplay({ timeUnit })}
            options={[
              { value: "sec", label: "s" },
              { value: "min", label: "min" },
              { value: "hr", label: "hr" },
            ]}
          />
          <div className="field">
            <label>Time axis</label>
            <Toggle
              checked={display.logTime}
              onChange={(logTime) => setDisplay({ logTime })}
              label="logarithmic"
            />
          </div>
        </>
      ) : null}

      {extra}

      <div className="filters__spacer" />

      <div className="field">
        <label>Values</label>
        <Toggle
          checked={display.showTables}
          onChange={(showTables) => setDisplay({ showTables })}
          label="show tables"
        />
      </div>
    </div>
  );
}
