// Temporary build config used only by the jsdom smoke test: emits a single
// classic script so it can be evaluated outside a module loader.
import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";
import { fileURLToPath } from "node:url";

const ROOT = fileURLToPath(new URL("..", import.meta.url));

export default defineConfig({
  root: ROOT,
  plugins: [react()],
  build: {
    outDir: "dist-smoke", emptyOutDir: true,
    chunkSizeWarningLimit: 8000,
    rollupOptions: {
      input: "src/main.tsx",
      output: { format: "iife", entryFileNames: "app.js", inlineDynamicImports: true },
    },
  },
});
