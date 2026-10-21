/**
 * DIVE - request hook.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * Keeps the previous result on screen while a new one loads, so changing
 * a unit or a threshold dims the chart rather than replacing it with a
 * skeleton and jumping the layout. Stale responses are discarded.
 */

import { useEffect, useRef, useState } from "react";
import { ApiError, ConflictError } from "../api/client";
import type { ConflictDetail } from "../api/types";

export interface AsyncState<T> {
  data: T | null;
  error: string | null;
  conflict: ConflictDetail | null;
  loading: boolean;
}

export function useAsync<T>(
  factory: (() => Promise<T>) | null,
  deps: unknown[],
): AsyncState<T> {
  const [state, setState] = useState<AsyncState<T>>({
    data: null, error: null, conflict: null, loading: Boolean(factory),
  });
  const token = useRef(0);

  useEffect(() => {
    if (!factory) {
      setState({ data: null, error: null, conflict: null, loading: false });
      return;
    }
    const current = ++token.current;
    setState((previous) => ({ ...previous, loading: true, error: null, conflict: null }));
    factory()
      .then((data) => {
        if (token.current === current) {
          setState({ data, error: null, conflict: null, loading: false });
        }
      })
      .catch((exc: unknown) => {
        if (token.current !== current) return;
        if (exc instanceof ConflictError) {
          setState({ data: null, error: null, conflict: exc.detail, loading: false });
        } else {
          setState({
            data: null,
            error: exc instanceof ApiError ? exc.message : String(exc),
            conflict: null,
            loading: false,
          });
        }
      });
  }, deps); // eslint-disable-line react-hooks/exhaustive-deps

  return state;
}
