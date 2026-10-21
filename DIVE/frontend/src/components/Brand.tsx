/**
 * DIVE - identity mark and interface icons.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * The mark is a drop of heavy water in section: three isobaths descending
 * through it and a single deuteron at depth. The icons share one stroke
 * weight and grid so the rail reads as a single instrument panel.
 */

import type { SVGProps } from "react";

export function DiveMark(props: SVGProps<SVGSVGElement>) {
  return (
    <svg viewBox="0 0 32 32" aria-hidden="true" {...props}>
      <defs>
        <linearGradient id="dive-drop" x1="0" y1="0" x2="0" y2="1">
          <stop offset="0" stopColor="#7fdcd8" />
          <stop offset="1" stopColor="#0e7c86" />
        </linearGradient>
        <clipPath id="dive-clip">
          <path d="M16 2.5c5.4 6.6 9.5 11.6 9.5 16.6A9.5 9.5 0 0 1 6.5 19.1C6.5 14.1 10.6 9.1 16 2.5Z" />
        </clipPath>
      </defs>
      <path
        d="M16 2.5c5.4 6.6 9.5 11.6 9.5 16.6A9.5 9.5 0 0 1 6.5 19.1C6.5 14.1 10.6 9.1 16 2.5Z"
        fill="none" stroke="url(#dive-drop)" strokeWidth="1.8"
      />
      <g clipPath="url(#dive-clip)" fill="none" stroke="#3cc2c0" strokeWidth="1.3" strokeLinecap="round">
        <path d="M4 15.2c3-1.6 5 1.4 8 0s5-1.6 8 0 5 1.4 8 0" opacity="0.45" />
        <path d="M4 19.4c3-1.6 5 1.4 8 0s5-1.6 8 0 5 1.4 8 0" opacity="0.7" />
        <path d="M4 23.6c3-1.6 5 1.4 8 0s5-1.6 8 0 5 1.4 8 0" />
      </g>
      <circle cx="19.6" cy="11.4" r="1.9" fill="#f08a62" />
    </svg>
  );
}

type IconName =
  | "workspace" | "profile" | "ensemble" | "differential" | "search" | "sun" | "moon"
  | "panel" | "download" | "close" | "chevronLeft" | "chevronRight" | "table" | "keyboard";

const PATHS: Record<IconName, string> = {
  workspace: "M3 7l9-4 9 4-9 4-9-4Zm0 5l9 4 9-4M3 17l9 4 9-4",
  profile: "M3 20h18M4 16l4-6 4 3 4-8 4 5",
  ensemble: "M3 15c3-4 5 1 9-3s6 0 9-3M3 18c3-3 5 1 9-2s6 1 9-2M3 12c3-5 5 0 9-4s6-1 9-4",
  differential: "M12 3v18M5 8h4M7 6v4M15 16h4",
  search: "M11 18a7 7 0 1 1 0-14 7 7 0 0 1 0 14Zm5-2 5 5",
  sun: "M12 17a5 5 0 1 0 0-10 5 5 0 0 0 0 10Zm0-15v2m0 16v2M4.9 4.9l1.4 1.4m11.4 11.4 1.4 1.4M2 12h2m16 0h2M4.9 19.1l1.4-1.4M17.7 6.3l1.4-1.4",
  moon: "M20 14.5A8 8 0 0 1 9.5 4a8 8 0 1 0 10.5 10.5Z",
  panel: "M4 4h16v16H4zM10 4v16",
  download: "M12 4v11m0 0-4-4m4 4 4-4M5 19h14",
  close: "M6 6l12 12M18 6 6 18",
  chevronLeft: "M15 6l-6 6 6 6",
  chevronRight: "M9 6l6 6-6 6",
  table: "M4 5h16v14H4zM4 10h16M4 15h16M10 5v14",
  keyboard: "M3 7h18v10H3zM7 11h.01M11 11h.01M15 11h.01M7 14h10",
};

export function Icon({ name, ...props }: { name: IconName } & SVGProps<SVGSVGElement>) {
  return (
    <svg
      viewBox="0 0 24 24" fill="none" stroke="currentColor" strokeWidth="1.7"
      strokeLinecap="round" strokeLinejoin="round" aria-hidden="true" {...props}
    >
      <path d={PATHS[name]} />
    </svg>
  );
}
