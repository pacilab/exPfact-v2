# ExPfact 2 Flet GUI: pre-production review

**Scope:** everything under `fletApp/` (about 12,500 lines across 45 Python files): the app shell, services, the seven pages, the dialogs and the in-process DIVE module (`ui/dive/*`). I read its bridge into `DIVE/backend` and `python/` only far enough to check how the GUI depends on them.
**Date:** 2026-10-13
**Method:** I read every file in `fletApp/` and checked each suspected bug against the code it calls (`python/exPfact.py`, `python/regularizationAnnealing.py`, `python/MD2Pfact.py`, the DIVE backend caches and Flet 1.0.3's dialog stack). I also ran the existing tests and pyflakes.

- `pytest tests/`: **12 passed**. These are the only tests, and they cover `services/progress.py` only.
- `pyflakes`: clean apart from two intentional side-effect imports.

Every finding has a `file:line` anchor. Findings marked **(plausible)** follow from the code, but I did not reproduce them in a running window.

---

## 1. Verdict

The app is well structured. Pages are thin, the services are separated from the UI, and the DIVE port reuses the backend instead of re-implementing numbers. The UX is also careful: debounced loading, generation counters against stale results, and hidden charts that skip redraws.

It is **not ready for production yet**. These are the four release blockers:

1. **"Stop" does not stop the computation.** It kills only the top-level script. Pool workers and, for annealing, a whole child `exPfact.py` stage keep running (§2.1).
2. **The app cannot be packaged as it stands.**
   - It launches scripts with `sys.executable`.
   - It writes its config into the install tree.
   - It relies on the source layout (`../python`, `../DIVE/backend`).
   - Neither `fletApp/` nor `DIVE/` is under version control: `git ls-files fletApp` returns 0 files (§3.1).
3. **Several async paths catch only one exception type.** Any other exception leaves a spinner or progress loop running forever and the Run button disabled (§2.5).
4. **Settings are lost or overwritten silently.** This happens when both GUIs run, when `settings.json` is corrupt, and on every keystroke on the Settings page, which also resets the Fit page's optimizer (§2.2, §2.3).

---

## 2. Bugs

Severity: **High** means wrong results, lost work or runaway processes. **Medium** means broken features or misleading UI. **Low** means cosmetic or an edge case.

### 2.1 High: Stop / cancel leaves the computation running

- **Where:** `services/runner.py:163` (`stop()`), plus `python/exPfact.py:755` (`multiprocessing.Pool`) and `python/regularizationAnnealing.py:183` (`subprocess.run(exPfact.py …)`).
- **What happens:** `stop()` sends `SIGTERM` to the direct child only.
  - **Plain fit:** the parent dies without running its `atexit` hooks. The Pool workers are orphaned and finish their current replicate, which can take minutes per replicate.
  - **Annealing run:** the direct child is the annealing driver. The `exPfact.py` stage it spawned, with its own Pool, keeps running to the end and keeps writing `stage<k>/` files.
- **What the user sees:** "Process stopped by user". All cores stay busy, and the next run competes with the ghost run for CPU and for the same output files.
- **Also:**
  - There is no `kill()` escalation if `SIGTERM` is ignored.
  - Closing the window during a run has no confirmation and no cleanup, so the whole run continues headless.
- **Fix:**
  - Start the child with `start_new_session=True` (POSIX) and stop it with `os.killpg(pgid, SIGTERM)`, then `SIGKILL` after a timeout.
  - On Windows, use `CREATE_NEW_PROCESS_GROUP` or a Job Object.
  - Add a window-close handler (`page.window.prevent_close` + `on_event`) that asks to confirm and then kills the process group.

### 2.2 High: Editing any setting resets the Fit page's optimizer and tolerance

- **Where:** `ui/pages/settings_page.py:355-358, 442-467` → `ui/app.py:322-329` → `ui/pages/fit.py:340-344`.
- **What happens:** `NumberField.on_change` fires on every valid keystroke, and each one calls `SettingsPage._save()`. That save:
  - rewrites `settings.json`,
  - runs `makedirs` and `os.chdir`,
  - calls every page's `on_settings_changed`.

  `FitPage.on_settings_changed` then sets the method back to the *default* optimizer, and `_method_changed` overwrites `--tol`.
- **Scenario:** The user sets `trust-constr` with tol `1e-12` on the Fit page, then types `-1` into the lower ln P bound. The Fit page silently switches back to `L-BFGS-B` with tol `1e-6`, and the next fit runs with parameters the user did not choose.
- **Fix:**
  - Save on blur/submit, or debounce.
  - Only push the default into the Fit page when the *default optimizer* setting itself changed.
  - Never reset the tolerance as a side effect.

### 2.3 High: `settings.json` is lost or overwritten silently

- **Where:** `services/settings.py:43-57`.
- **What happens:**
  1. **Corrupt file:** a JSON error is swallowed with `except: pass`, so the defaults load. The first `ui_set` (theme toggle, rail toggle, inspector drag) then **overwrites** the user's file with the defaults. No message appears and no backup is kept.
  2. **Both GUIs running:** each GUI keeps its own in-memory copy and rewrites the *whole* file on every change. Any Flet UI preference write, such as resizing the inspector or toggling the rail, reverts settings that the PyQt GUI changed in the meantime.
  3. **Unsafe writes:** writes are not atomic. A crash or full disk mid-write truncates the file, which then triggers case 1.
  4. **Wrong JSON type:** a top-level JSON list or a string `results_dir` raises an uncaught `TypeError`/`ValueError` at start-up, and the app does not open.
- **Fix:**
  - Re-read and merge before writing.
  - Write to a temp file and `os.replace` it.
  - On parse failure, back up to `settings.json.bak` and warn the user.
  - Validate the types per key.

### 2.4 High: Back-exchange toggle leaves normalization stuck at 3

- **Where:** `ui/pages/fit.py:253-267`.
- **What happens:** Turning BX on forces `norm = "3"` and saves the old value in `self._norm_before_bx`, but nothing ever reads it back (it is the only reference in the code base). Turning BX off re-enables the dropdown but leaves it at 3.
- **Scenario:** The user has normalization 1 with 85 % D₂O, toggles BX on, then off. The form now reads "raw Da", shows the raw-Da warning, and the D₂O field is hidden. If the user clicks "Run anyway", exPfact refuses the run. The user has to rediscover what changed.
- **Fix:** restore `self.norm.value = self._norm_before_bx` when BX is switched off, and show the D₂O field again if needed.

### 2.5 High: Async loaders catch only `DiveError`, so other errors hang the UI

- **Where:**
  - `ui/dive/ensemble.py:240-248` (`_Section._guard`)
  - `ui/dive/absolute.py:53-62` (`_Panel._load_guarded`)
  - `ui/dive/ensemble.py:881-900` (split-half `_run`)
  - `ui/dive/clusters.py:150-153`
  - `ui/dive/differential.py:243-283`
- **What happens:** These paths catch only `api.DiveError` (plus `RuntimeError`). `api.call()` converts `HTTPException`/`ValueError`, but some functions call the backend directly and do not go through it: `ensemble_split_half`, `ensemble_clusters` and `ensemble_average` (`ui/dive/api.py:207`). They convert only `RunLoadError`/`ReplicateError`. Any other exception (`ValueError` from HDBSCAN or PCA, `IndexError`, `KeyError`, `MemoryError`) escapes, and:
  - **Clusters:** `self._loading` stays `True`, so `_poll()` loops every 0.5 s forever. The run button stays disabled.
  - **Split-half:** `self._splitting` stays `True`, so `_poll_split()` loops forever. The run button stays disabled.
  - **Differential:** `_uptake_body()` calls `float(self.conf.value …)`, and `NumberField.value` raises `ValueError` on invalid text. This happens *inside* the `try`, which only catches `DiveError`, so the "loading" bar never goes away.
  - **Results view:** `_load_quality` (`ui/dive/results.py:152`) swallows `DiveError` silently, so the user gets no message when fit quality cannot load.
- **Fix:**
  - Catch `Exception` in every guard, log it with its traceback and show `notice(str(exc), "error")`.
  - Clear the loading flags in `finally:`.
  - Route every backend call through `_call`.

### 2.6 Medium: Dialog buttons can close the toast instead of the dialog

- **Where:** `ui/app.py:356-367` (toast) and `ui/app.py:425-431` (dialog `finish`).
- **What happens:** In Flet 1.0.3, a `SnackBar` is a `DialogControl` on the same stack, and `page.pop_dialog()` closes the *topmost* open entry (`flet/controls/base_page.py:427`).
- **Scenario:** A script finishes and shows a toast while a confirm/prompt/Save dialog is open. Clicking "Cancel" or "Save" resolves the future but closes the toast. The dialog stays on screen while the code continues, and the next click on it does nothing.
- **Fix:** close the specific dialog (`dlg.open = False; dlg.update()`) instead of `pop_dialog()`.

### 2.7 Medium: Dialogs that hold edits can be dismissed by an outside click

- **Where:** `ui/app.py:440` (`modal=False` for every dialog).
- **What happens:** Clicking outside the dialog discards the edits without a prompt. This affects the annealing stage editor, the Dexp NaN-filling grid (which can hold many manual edits) and the peptide-exclusion list.
- **Fix:** use `modal=True` for editing dialogs, and confirm before discarding unsaved changes.

### 2.8 Medium: Peptide exclusions carry over to a different dataset

- **Where:** `ui/pages/fit.py:639-640`.
- **What happens:** The exclusion list is filtered only by `i <= n_peptides`. Loading another CSV, another state or another `.dexp` with as many or more peptides keeps the old indices, which now point at *different* peptides.
- **Effect:** `--exclude` is then sent for the new dataset. The label does say "Excluding N peptides", but nothing tells the user that the exclusions came from a previous dataset.
- **Fix:** clear the exclusions, or ask the user, when the dataset identity changes (path + state), not only when the count changes.

### 2.9 Medium: Annealing runs share one config file and one set of stage folders

- **Where:** `ui/dialogs.py:196-200`.
- **What happens:** `reg_annealing_config.json` is always written to `<results_dir>/reg_annealing_config.json` with `base_dir = results_dir`.
  - Every new configuration overwrites the previous one, so an earlier run's `*_settings.txt` now points at a config that no longer matches it.
  - All annealing runs write into the same `results_dir/stage1..N/`, mixing runs with different prefixes. DIVE then treats `results_dir` itself as one annealing run.
- **Fix:** write the config and stages into a per-run folder, for example `results_dir/<prefix>_anneal/`.

### 2.10 Medium: The Outputs panel misses files on large runs

- **Where:** `ui/outputs.py:32-55`.
- **What happens:**
  - `files_since()` stops after 400 matches in `os.scandir` order, and only *then* sorts images first. A 500-replicate fit writes more than 1,000 files, so the PNG summary figures are often cut and the gallery shows "0 figures".
  - It walks the whole `results_dir` on the UI thread.
  - It lists every file modified since the start, including files written by other tools.
  - The path test `path.startswith(results_dir)` also matches sibling folders such as `results2/`.
- **Fix:**
  - Collect images and other files separately, each with its own limit.
  - Scan in `asyncio.to_thread`.
  - Scope the scan to the run's output prefix or folder.
  - Use `os.path.commonpath` for the path test.

### 2.11 Medium: (plausible) Long output lines from scripts break the runner

- **Where:** `services/runner.py:123, 132`.
- **What happens:** `StreamReader.readline()` has a 64 KiB limit. A longer line raises `ValueError`, which the code treats as "Could not start …". `proc.wait()` is then never awaited, the pipe is no longer drained (so the child can block on a full pipe), and the result is reported as "Process crashed."
- **Realistic trigger:** `MD2Pfact.py --json-output` prints its whole result as one JSON line, about 45 bytes per residue, so the limit is hit at about 1,400 residues (large or multi-chain systems). Progress bars that print `\r` without a newline can also trigger it.
- **Fix:** pass `limit=` to `create_subprocess_exec`, or read in chunks and split manually. Always await and reap the process in `finally`.

### 2.12 Medium: Script JSON is parsed from the first `{` to the last `}` of all output

- **Where:** `services/runner.py:53`.
- **What happens:** Any earlier line that contains a brace, such as a printed dict or a warning with `{}`, makes the slice invalid JSON. The run then reports success with `json=None`, and MD → Pfact shows nothing.
- **Fix:** have the scripts print a marker line (`@@JSON@@ {...}`) or write the JSON to a temp file whose path is passed in.

### 2.13 Medium: File validation does not stop a run

- **Where:** `ui/widgets.py:158-164`.
- **What happens:** `FileField` shows "File not found", but no page checks it before running. The pages that pass empty or missing paths straight to the scripts are:
  - Pfact → Dpred
  - Isotopes
  - Clustering
  - Cross validation (`--seq ""`)

  The failure only shows up as a script traceback in the console.
- **Fix:** add a shared `validate(required=[...])` step before `run_script`, which checks presence, existence and the `NumberField.valid` state.

### 2.14 Medium: Settings that depend on each other are not cross-checked

The form checks each field on its own, but not pairs or combinations:

- **τ bounds:** τ lower > τ upper is accepted (`ui/pages/fit.py:162-165, 1009`).
- **Peptide length:** min peptide length > max is accepted (`ui/pages/utilities.py:239-240`).
- **DynamX state format:** a state-format CSV can be fitted although the overview's own note says that `exPfact.py` reads only cluster format (`services/dataset.py:128-130`). The run is not blocked or warned about.
- **Tolerance precision:** `--tol` is formatted with `.1e` (`ui/pages/fit.py:980`), so `1.25e-7` is sent as `1.2e-07` without telling the user.

### 2.15 Medium: Exceptions in event handlers are not handled

These exceptions reach Flet's default handler, so the user sees nothing:

- `FitPage._open_fill_from_overview`: `read_dexp` is not in a `try` (`ui/pages/fit.py:545-547`).
- `DexpFill._fill`: PCHIP and kinetic fill errors are not caught, and the fill runs synchronously on the UI thread (`ui/dialogs.py:394-428`).
- `SettingsPage._save`: `os.makedirs` raises `OSError` on a read-only path.
- Split-half and cluster option parsing (`int(self.n_splits.value)`) raises `ValueError` on invalid input.
- Chart export (`ui/dive/chart.py:197-208`, `ui/dive/ensemble.py:582-607`) catches only `OSError`, so builder errors are lost.

**Fix:** add a page-level `on_error`/global exception hook that logs the error and shows an alert, as well as local `try` blocks.

### 2.16 Low: (plausible) Shared matplotlib state races across threads

- **Where:** `services/plots.py:63`.
- **What happens:** `_fig()` sets global `matplotlib.rcParams` from worker threads (`asyncio.to_thread`). DIVE charts use `rc_context` on the main thread. `_LOCK` serializes only `plots.py` calls, so a Fit-page plot rendering in a worker can change fonts or colours while a DIVE chart is drawn. The global settings also persist after each call.
- **Fix:** pass styles per artist or per figure, or use `rc_context` inside `_fig` under the same lock as every other draw.

### 2.17 Low: Other small bugs

| Where | Issue |
|---|---|
| `ui/dive/workspace.py:237-250` | Adding a DynamX state that is already loaded (for example with a different normalization) is silently ignored, but the app still shows "Added DynamX state …". |
| `ui/pages/fit.py:490-505`, `ui/dive/workspace.py:217` | No generation check when reading states. A slow read of the previous CSV can replace the states of the current one. |
| `ui/app.py:247` | If a run starts within 1 s of the previous one finishing, two `_tick` loops run at once. |
| `services/runner.py:132` and 347 | A spawn failure is reported as "Process crashed." |
| `ui/dialogs.py:437-441` | "Save & use" in the Dexp fill dialog overwrites an existing `<stem>_interpolated.Dexp` without asking. |
| `ui/dialogs.py` (`annealing_config`) | Changing the stage count without clicking "Update" saves the old table. |
| `ui/dive/differential.py:226` | `float(self.conf.value or 98)`: a valid value of 0 is replaced by the default. |
| `ui/dive/coupling.py:482` | Clicking a residue triggers a full bootstrap clustering (`n_boot=30`) the first time, with no progress shown. |
| `ui/app.py:213-219` | Ctrl+Enter starts a run even while a dialog is open. |
| `services/plots.py` (`md_profile`) | The fixed `ylim(-1, 21)` clips values outside that range. |
| `ui/theme.py:build_theme(dark)` | The `dark` argument is ignored. |

---

## 3. Production-readiness improvements

### 3.1 Packaging and distribution (blockers)

- **Version control:** `fletApp/` and `DIVE/` are untracked (`git status`: `?? ./`, `?? ../DIVE/`). Commit them, and add `.gitignore` entries for `logs/`, `.pytest_cache/` and `__pycache__/`.
- **`sys.executable`:** in a frozen app built with `flet build` or PyInstaller, this is the app binary, not Python (`services/runner.py:115`).
  - Ship a bundled interpreter and pass its path explicitly, or
  - turn the scripts into entry points and run them with `-m`, or
  - run them in-process in a `ProcessPoolExecutor`.
- **Layout assumptions:** `services/paths.py` assumes `fletApp/../python` and `ui/dive/api.py:26-37` assumes `../DIVE/backend`.
- **Module names:** the backend's generic top-level names (`models`, `routers`, `core`) go at the front of `sys.path`, where they can clash with installed packages. Package them (`dive_backend.*`, `expfact_core.*`) and install them properly.
- **Config location:** config and the default results folder are resolved against the project root (`services/settings.py:36-41`), which is read-only in an installed app. Use `platformdirs` (user config / user documents). Also make start-up survive a missing or unwritable `results_dir` (`ui/app.py:53-54` raises before any UI exists).
- **Windows and macOS:**
  - `open_folder` and `_open` use only `xdg-open`/`open`. Windows needs `os.startfile`.
  - Process-group handling (§2.1) must be platform-specific.
  - `os.sched_setaffinity` in `python/exPfact.py` is Linux-only.
- **Dependencies:** pin the full dependency set (`flet`, `flet-charts`, `matplotlib`, `numpy`, `fastapi`, `pydantic`, `hdbscan`/`scikit-learn`) in a lock file. The code relies on private internals that can break on upgrade:
  - Flet's `page.session.index`, `c._i` and `_MatplotlibChart__started`
  - matplotlib's `leg._loc` and `leg._ncols`
- **Run state:** the app calls `os.chdir(results_dir)` once per process (`ui/app.py:54, 324`), so relative paths in every module depend on global state. Pass `cwd` explicitly and drop the `chdir`.

### 3.2 Logging, diagnostics, support

- The GUI has no application log. `logging.exception` in `ui/dive/state.py` goes to stderr, which is lost in a desktop build. `python/logger.py` writes `logs/` relative to whatever the current directory is. Changes:
  - Configure a rotating file handler in `settings.logs_dir` at start-up.
  - Set `page.on_error`; it is only set in `dev/preview.py`.
  - Install `sys.excepthook` and a handler for exceptions in asyncio tasks.
- Add **Help → About** with the app version, git commit, Python and Flet versions and the settings path, plus a "Copy diagnostics" button.
- Write each run's exact command line, environment and versions next to its outputs (as `*_gui_run.json`) for reproducibility.

### 3.3 Process and job management

- Allow one job queue instead of one hard slot, or at least show which page owns the running job.
- Persist job state. Today, closing the app mid-run loses the console, and a running fit is not reattached on restart.
- Disable editing the results directory while a job runs. `chdir` during a run makes the Outputs panel scan the wrong folder.

### 3.4 Performance

- Move blocking work off the UI loop:
  - `read_dexp` in `_dexp_changed` and `_open_fill_from_overview`
  - `DexpFill._fill` (kinetic fits)
  - Outputs scanning and thumbnail reads
  - Chart export at 600 dpi (`print_figure`, `_export_class_map`)
- **Dexp grid:** the dialog creates one `Container` per cell (300 peptides × 12 times = 3,600 controls plus handlers) and repaints all of them after every fill. Virtualize it (a `ListView` per row, or render a heat-map image and edit through a side form).
- **Fit-page redraws:** every peptide-slider release re-renders the full uptake-curve figure, which has N lines. Render the background once and overlay the selection, or use the interactive `Chart` from DIVE.
- **Backend caches:** the DIVE caches (`core/loaders.py`, `replicates.py`, `identifiability.py`, `clustering.py`) and `DiveState._overview_cache` grow without limit and have no locks. Concurrent `to_thread` calls for the same run compute the same analysis twice. Add LRU bounds and per-key locks (in-flight futures), as `DiveState.overview` already does.

### 3.5 Security and multi-user (web mode)

- In `--web` mode, a browser FilePicker returns no `path` (`ui/app.py:351`), so every Browse button does nothing. `get_directory_path` is not supported on the web either.
- Several things are process-global and would leak between browser sessions: `os.chdir`, the palette (`services/palettes._current`), the DIVE backend caches and `Settings`.
- Web mode also exposes reading arbitrary local files and running scripts to anyone who can reach the port.

Either drop `--web` from the documented usage, or treat it as a separate deployment with uploads, per-session working directories, authentication and binding to localhost.

### 3.6 Testing

- Only `services/progress.py` is tested. Add tests for:
  - `FitPage.build_args`, a golden test of argument parity with the PyQt `ExpfactTab` for every combination of BX, annealing, init and exclusion settings
  - `dataset.summarize` and the loaders
  - the `runner` (JSON extraction, cancel, long lines, exit codes)
  - `Settings` (merge, corruption, atomic writes)
  - `safe_file_name`
- Add a headless smoke test that mounts `App` with `dev/preview.py`-style fixtures and switches every page and DIVE tab.
- Run CI on Linux, Windows and macOS with pyflakes/ruff, and add type checking (mypy/pyright). The code already has type hints.

### 3.7 UX polish

- Mark required fields, and disable Run until the form is valid, with a short reason shown next to the button.
- Change "Save" on the Settings page to explicit Apply/Revert, or save on blur. The current per-keystroke autosave (§2.2) also creates many disk writes.
- Add an "unsaved changes" guard to the dialogs (§2.7), and an undo for "Clear all" in `PathList`.
- Remember the last-used values per page (paths, temperature, pH) across sessions, the way the PyQt GUI users expect.
- Some colours are still hard-coded (`#E67700`, `#2F9E44`, `#c93a3a`, …) and do not follow the colour-blind palettes. Route them through `palettes`/theme tokens.
- Accessibility: allow keyboard navigation through the peptide explorer and the DIVE tabs, and give icon-only buttons semantic labels.

### 3.8 Code quality

- Make the private helpers that other modules use part of the public API: `app._dialog` (used across dialogs, fit and differential) and `_safe_update` (imported almost everywhere).
- The `PH_TIP` constant is repeated in three pages, and the DynamX form (CSV, state, norm, D₂O, unit) is built in four places: the Fit page, Utilities/DynamX, Utilities/CV and the DIVE workspace. Extract a shared `DynamxForm` widget so validation and fixes such as §2.4 apply everywhere.
- Delete the unused `_norm_before_bx`, or use it (§2.4).
- Replace `print`-style console classification (`_looks_like_error`, which also marks lines like "fit error: 0.12" as red) with structured script output, or prefix markers on the lines.

---

## 4. Suggested release checklist

1. Fix §2.1 to §2.5 (process kill, settings reset and loss, BX normalization, hanging async errors).
2. Commit `fletApp/` and `DIVE/`, and decide the packaging route (§3.1). Prove it with a fresh-machine install on each target OS.
3. Add the application log, a global error handler and the About/diagnostics view (§3.2).
4. Fix the dialog stack and dismissal behaviour (§2.6, §2.7) and the Outputs truncation (§2.10).
5. Add the `build_args` parity tests and the runner/settings tests, and get CI green on all target platforms (§3.6).
6. Do a manual end-to-end pass on the three real proteins:
   - fit with and without BX
   - an annealing run, including Stop in the middle of a stage
   - loading the results in DIVE and running clusters and split-half
   - exporting figures and CSVs
