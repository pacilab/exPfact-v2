/**
 * DIVE - error boundary.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 *
 * A failure in one analysis must not blank the application and lose the
 * user's loaded datasets. The boundary reports what went wrong and offers
 * a retry, leaving the workspace intact.
 */

import { Component, type ErrorInfo, type ReactNode } from "react";

interface Props {
  children: ReactNode;
  /** Changing this value resets the boundary — used to retry on view change. */
  resetKey?: unknown;
}

interface State {
  error: Error | null;
}

export class ErrorBoundary extends Component<Props, State> {
  state: State = { error: null };

  static getDerivedStateFromError(error: Error): State {
    return { error };
  }

  componentDidCatch(error: Error, info: ErrorInfo): void {
    console.error("DIVE view failed:", error, info.componentStack);
  }

  componentDidUpdate(previous: Props): void {
    if (previous.resetKey !== this.props.resetKey && this.state.error) {
      this.setState({ error: null });
    }
  }

  render(): ReactNode {
    const { error } = this.state;
    if (!error) return this.props.children;
    return (
      <div className="empty">
        <h3>This view could not be rendered</h3>
        <p className="small muted">{error.message}</p>
        <button className="btn" onClick={() => this.setState({ error: null })}>
          Try again
        </button>
        <p className="tiny dim" style={{ marginTop: 10 }}>
          Your loaded datasets are unaffected — switch views or adjust the options above.
        </p>
      </div>
    );
  }
}
