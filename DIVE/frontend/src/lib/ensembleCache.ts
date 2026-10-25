/**
 * DIVE - shared ensemble overview.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * The overview feeds the ensemble view, the sequence ribbon and the
 * residue inspector at once. One promise per (run, keep threshold) is
 * shared between them, so opening the inspector never refetches what the
 * page already holds. The run basis (good runs or all runs) is part of the key.
 */

import { useEffect, useState } from "react";
import { api, ApiError } from "../api/client";
import type { EnsembleOverview, RunBasis } from "../api/types";

const cache = new Map<string, Promise<EnsembleOverview>>();

export function fetchOverview(path: string, keepP: number, runs: RunBasis = "good"): Promise<EnsembleOverview> {
  const key = `${path}::${keepP}::${runs}`;
  let hit = cache.get(key);
  if (!hit) {
    hit = api.ensembleOverview(path, keepP, runs);
    hit.catch(() => cache.delete(key));
    cache.set(key, hit);
  }
  return hit;
}

export function clearOverviewCache(): void {
  cache.clear();
}

export function useEnsembleOverview(path: string | null, keepP: number, runs: RunBasis = "good") {
  const [state, setState] = useState<{
    data: EnsembleOverview | null; error: string | null; loading: boolean;
  }>({ data: null, error: null, loading: Boolean(path) });

  useEffect(() => {
    if (!path) {
      setState({ data: null, error: null, loading: false });
      return undefined;
    }
    let live = true;
    setState((s) => ({ ...s, loading: true, error: null }));
    fetchOverview(path, keepP, runs)
      .then((data) => { if (live) setState({ data, error: null, loading: false }); })
      .catch((exc: unknown) => {
        if (live) {
          setState({
            data: null,
            error: exc instanceof ApiError ? exc.message : String(exc),
            loading: false,
          });
        }
      });
    return () => { live = false; };
  }, [path, keepP, runs]);

  return state;
}
