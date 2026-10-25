/**
 * DIVE - form controls.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Small labelled inputs used by the single filter row and the panel
 * option strips. Hit targets are kept above the 24px minimum.
 */

import type { ReactNode } from "react";

export function Segmented<T extends string>({
  value, options, onChange, label,
}: {
  value: T;
  options: { value: T; label: string; title?: string }[];
  onChange: (value: T) => void;
  label?: string;
}) {
  return (
    <div className="field">
      {label ? <label>{label}</label> : null}
      <div className="segmented" role="group" aria-label={label}>
        {options.map((option) => (
          <button
            key={option.value}
            type="button"
            title={option.title}
            aria-pressed={value === option.value}
            onClick={() => onChange(option.value)}
          >
            {option.label}
          </button>
        ))}
      </div>
    </div>
  );
}

export function Select<T extends string>({
  value, options, onChange, label, disabled,
}: {
  value: T;
  options: { value: T; label: string }[];
  onChange: (value: T) => void;
  label?: string;
  disabled?: boolean;
}) {
  return (
    <div className="field">
      {label ? <label>{label}</label> : null}
      <select
        className="input"
        value={value}
        disabled={disabled}
        onChange={(event) => onChange(event.target.value as T)}
      >
        {options.map((option) => (
          <option key={option.value} value={option.value}>{option.label}</option>
        ))}
      </select>
    </div>
  );
}

export function NumberField({
  value, onChange, label, step = 1, min, max, width = 96, disabled, suffix,
}: {
  value: number | null;
  onChange: (value: number | null) => void;
  label?: string;
  step?: number;
  min?: number;
  max?: number;
  width?: number;
  disabled?: boolean;
  suffix?: string;
}) {
  return (
    <div className="field" style={{ width }}>
      {label ? <label>{label}{suffix ? ` (${suffix})` : ""}</label> : null}
      <input
        className="input"
        type="number"
        value={value ?? ""}
        step={step}
        min={min}
        max={max}
        disabled={disabled}
        onChange={(event) => {
          const raw = event.target.value;
          onChange(raw === "" ? null : Number(raw));
        }}
      />
    </div>
  );
}

export function TextField({
  value, onChange, label, placeholder, width,
}: {
  value: string;
  onChange: (value: string) => void;
  label?: string;
  placeholder?: string;
  width?: number | string;
}) {
  return (
    <div className="field" style={{ width, flex: width ? undefined : 1 }}>
      {label ? <label>{label}</label> : null}
      <input
        className="input"
        value={value}
        placeholder={placeholder}
        onChange={(event) => onChange(event.target.value)}
      />
    </div>
  );
}

export function Toggle({
  checked, onChange, label,
}: { checked: boolean; onChange: (value: boolean) => void; label: ReactNode }) {
  return (
    <label className="check">
      <input type="checkbox" checked={checked} onChange={(e) => onChange(e.target.checked)} />
      <span>{label}</span>
    </label>
  );
}
