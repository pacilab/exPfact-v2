/**
 * DIVE - browser entry point.
 *
 * Part of the exPfact suite. Developed by PACI Lab.
 * Licensed under the GNU General Public License v2.0 (GPL-2.0).
 */

import { StrictMode } from "react";
import { createRoot } from "react-dom/client";
import { App } from "./App";
import "@fontsource-variable/fraunces/full.css";
import "@fontsource/ibm-plex-sans/400.css";
import "@fontsource/ibm-plex-sans/500.css";
import "@fontsource/ibm-plex-sans/600.css";
import "@fontsource/ibm-plex-sans/400-italic.css";
import "@fontsource-variable/jetbrains-mono";
import "./styles.css";

const root = document.getElementById("root");
if (!root) throw new Error("DIVE could not find its mount point.");

createRoot(root).render(
  <StrictMode>
    <App />
  </StrictMode>,
);
