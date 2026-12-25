// The named scenarios `capture.mjs` can reproduce.
//
// A scenario is data, not a script. Everything a reviewer needs in order to
// judge whether the image shows the right thing — which dataset, which clicks,
// which region, where the pointer is — is visible in one object, and the same
// object is what regenerates the image later. Adding a figure to the
// documentation means adding an entry here, never hand-cropping a screenshot.
//
// FIELDS
//   id          Stable handle used on the command line and in `captures.json`.
//   topic       Directory under `docs/_static/screenshots/`.
//   name        File stem. The emitted file is `<topic>/<name>.<format>`.
//   describes   One sentence. Becomes the `:alt:` text, so it must describe
//               what is visible, not what the reader should conclude.
//   dataset     Dataset id in `cellucid-datasets/anndata/datasets.json`.
//   query       Extra launch parameters, merged into the URL.
//   ordinaryVisit  true: open the site with no address of its own, as a person
//               does; it begins with the empty viewer.
//   steps       Ordered actions. See `applyStep` in `capture.mjs` for the
//               vocabulary; `{ act: type, params }` dispatches one action
//               and waits for the page to be idle, `{ computed: method }`
//               waits for a ready Compute result, and
//               `{ run: page => ... }` is the escape hatch.
//   shot        { mode: 'window' }
//               { mode: 'element', selector, padding }
//               { mode: 'region', selectors: [...], padding }
//   cursor      { on, at, dx, dy, state } — a real hover plus a drawn pointer.
//   rings       [{ on, label }] — optional highlight, off unless asked for.
//   settle      { attempts, gapMs }. Captures run under reduced motion, so
//               the application's movers hold still (the velocity overlay is
//               a still picture of the flow) and every image settles.
//   Steps can also hold the page's `performance.now()` across a measured
//               duration: { clock: 'hold' }, { clock: 'advance', ms },
//               { clock: 'release' } (`installHoldableClock` in capture.mjs).
//               { reload: true } opens the same page again in this browser,
//               through startup as the first opening went.
//   viewport    { width, height, touch } — another window than 1440x1000,
//               for a subject taller than the default window.
//   emitWidth   Override the width rule. Never larger than the native capture.
//   format      'png' (default) or 'webp'. WebP is for images a page places
//               with its own `<img>` markup (the home page); every `{figure}`
//               is PNG.
//   quality     WebP only: the encoder quality in (0, 1], fixed per scenario.
//   servedAs    Show the application under this origin instead of the run's
//               own (the browser asks the run's server for it): the
//               Google and Microsoft sign-in steps exist only on the origins
//               those providers registered, `http://127.0.0.1:8765`.
//   entry       async urls => address. Open this address (a Viewer URL
//               `cellucid serve` or `cellucid_view()` printed) instead of the
//               run's application with its sample catalog.
//   drawsFewerCells  true: level of detail or culling is on in the picture
//               on purpose. Any other picture taken with one on is refused.
//   awaitStartup false: do not wait for startup to finish; the subject is a startup still under way.
//   fixedTime   An ISO time the page's `Date` reads throughout, for an image
//               that prints the time of day; timers keep real time.
//   requires    What the scenario runs besides the browser, by name (see
//               `REQUIREMENTS`): 'format-fixtures', 'cellucid-serve',
//               'python-viewer', 'r-viewer'. Checked before the first
//               capture; a helper run without its declaration is refused.
//
// SIZE RULE (enforced in `capture.mjs`, restated here because this is the file
// people edit): the emitted width is the captured region's CSS width times two,
// capped at 1440. Do not set `emitWidth` to make an image "look right" on one
// page — the figures on a page are sized by what they contain, and a panel that
// is 246 CSS px wide is a 492 px file.
//
// READY SIGNALS that are known to work on this application:
//   PANCREAS_READY     both of the two below; every pancreas scenario starts here
//   #filter-count      "Showing all 3,696 cells"   — data loaded and counted
//   html[data-startup-phase="ready"]                — the sample's published
//                      default session has been applied and the viewer runs
//   #stats             "Points: … • Field: … • Centroids: …"  — coloring live
//   #legend            present once a field paints a legend
// `#dataset-cells` is NOT a ready signal: it abbreviates to "4K".
//
// The field selectors are rebuilt once the obs field list arrives, which
// is after `#filter-count` settles. Always put `{ waitForStable:
// '#categorical-field' }` before selecting a field; without it the selection is
// silently discarded and the image shows "Field: None".
//
// The sidebar accordions are `<details class="accordion-section">`. On first
// load these are open — session, state, coloring-filtering,
// highlighted-cells, page-analysis — and these are closed: agents,
// visualization, navigation, compare-views, community-annotation,
// cinematic-camera, figure-export, shortcuts, benchmark. A control inside a
// closed section is not visible, so a step that uses one opens its section
// first. Use `openSection` / `closeSection` (or `onlySections(...)`, which
// closes every section the page holds but the ones it names) rather than
// clicking a summary, so a scenario is idempotent. The State section redraws
// its history after each step a scenario takes, so an element crop below it
// moves unless it is closed: crop a section with `onlySections`.

import { OVERLAY_ROOT_ID, paintOverlay } from './overlay.mjs';

// ---------------------------------------------------------------------------
// Programs a scenario runs besides the browser.
//
// A scenario names what it needs from outside the browser in `requires`;
// `capture.mjs` checks every requirement of the scenarios it was asked for
// before the first capture (`checkRequirements`), and names what is missing.
// Each helper that starts a program asks for it with `requirement(name)`,
// which refuses one its scenario did not declare, so a declaration cannot go
// missing unnoticed. Before this, a missing `Rscript` surfaced as a Python
// traceback deep inside the first scenario that needed a format fixture, and
// every later one failed with the same cached error.
// ---------------------------------------------------------------------------

/** Each program: the variable that names it, else the name on the PATH. */
const PROGRAMS = Object.freeze({
  python: Object.freeze({ variable: 'CELLUCID_DOCS_PYTHON', fallback: 'python3' }),
  rscript: Object.freeze({ variable: 'CELLUCID_DOCS_RSCRIPT', fallback: 'Rscript' }),
  cellucid: Object.freeze({ variable: 'CELLUCID_CLI', fallback: 'cellucid' }),
});

/**
 * What each requirement needs: a program, the Python modules or R packages
 * it must load, and whether the cellucid package it runs must be this
 * workspace's own (`sameTree`: the version of `cellucid-python` or
 * `cellucid-r` beside these docs; the viewer the app connects to must be the
 * tree's, see `00_capture_tooling_and_conventions.md`).
 */
const REQUIREMENTS = Object.freeze({
  // `fixtures/build-format-fixtures.py` and its R half (`formatFixture`).
  'format-fixtures': Object.freeze([
    { program: 'python', modules: ['anndata', 'h5py', 'numpy', 'pandas', 'scipy'] },
    { program: 'rscript', packages: ['Matrix', 'SeuratObject'] },
  ]),
  // `cellucid serve` (`serveSampleStore`, `startPythonServe`).
  'cellucid-serve': Object.freeze([{ program: 'cellucid', sameTree: true }]),
  // A Python `AnnDataViewer` driven from Python (`startPythonViewer`).
  'python-viewer': Object.freeze([
    { program: 'python', modules: ['anndata', 'numpy', 'cellucid'], sameTree: true },
  ]),
  // `cellucid_view()` driven from R (`startRViewer`).
  'r-viewer': Object.freeze([
    { program: 'rscript', packages: ['SeuratObject', 'httpuv', 'cellucid'], sameTree: true },
  ]),
});

/** The requirements the scenario being captured declared; null outside a capture. */
let declaredRequirements = null;

/** Paths `checkRequirements` resolved, by program. */
const resolvedPrograms = new Map();

/**
 * Mark the start of a scenario's capture: `requirement` checks against its
 * `requires` from now on.
 *
 * @param {Object} scenario
 */
export function beginScenarioRequirements(scenario) {
  declaredRequirements = new Set(scenario.requires ?? []);
}

/**
 * The programs of one requirement, by program name, for a helper that is
 * about to run them. Refused when the scenario being captured did not
 * declare the requirement.
 *
 * @param {string} name - a key of `REQUIREMENTS`
 * @returns {Record<string, string>} program name -> command
 */
function requirement(name) {
  const needs = REQUIREMENTS[name];
  if (needs === undefined) throw new Error(`Unknown requirement "${name}".`);
  if (declaredRequirements !== null && !declaredRequirements.has(name)) {
    throw new Error(
      `This scenario runs ${needs.map(need => need.program).join(' and ')} ` +
        `("${name}") but does not declare it: add requires: ['${name}'] so ` +
        'capture.mjs checks it before the first capture.'
    );
  }
  return Object.fromEntries(needs.map(({ program }) => [program, programCommand(program)]));
}

function programCommand(program) {
  const { variable, fallback } = PROGRAMS[program];
  return resolvedPrograms.get(program) ?? process.env[variable] ?? fallback;
}

/**
 * The executable a command names: itself when it is a path, else the first
 * match on the PATH; null when there is none.
 *
 * @param {string} command
 * @returns {Promise<string|null>}
 */
async function findExecutable(command) {
  const { access, constants } = await import('node:fs/promises');
  const { delimiter, isAbsolute, join, resolve, sep } = await import('node:path');
  const candidates = command.includes(sep) || command.includes('/')
    ? [isAbsolute(command) ? command : resolve(command)]
    : (process.env.PATH ?? '').split(delimiter).filter(Boolean).map(dir => join(dir, command));
  for (const candidate of candidates) {
    try {
      await access(candidate, constants.X_OK);
      return candidate;
    } catch {
      // Not here.
    }
  }
  return null;
}

/** The version of the workspace's own package for `program`, or null when its tree is absent. */
async function treeVersionOf(program) {
  const { readFile } = await import('node:fs/promises');
  const { dirname, resolve } = await import('node:path');
  const { fileURLToPath } = await import('node:url');
  const here = dirname(fileURLToPath(import.meta.url));
  try {
    if (program === 'rscript') {
      const description = await readFile(resolve(here, '..', '..', '..', '..', 'cellucid-r', 'DESCRIPTION'), 'utf8');
      return /^Version:\s*(\S+)/m.exec(description)?.[1] ?? null;
    }
    const pyproject = await readFile(resolve(here, '..', '..', '..', 'pyproject.toml'), 'utf8');
    return /^version\s*=\s*"([^"]+)"/m.exec(pyproject)?.[1] ?? null;
  } catch {
    return null;
  }
}

/**
 * Run a program's probe: load what the scenarios need of it, and print the
 * version of its cellucid package when that is asked for.
 *
 * @returns {Promise<{ok: true, version: string|null}|{ok: false, problem: string}>}
 */
async function probeProgram(program, executable, { modules, packages, version }) {
  const { execFile } = await import('node:child_process');
  let args;
  if (program === 'python') {
    args = ['-c', [
      'import importlib, sys',
      'missing = []',
      'for name in sys.argv[1:]:',
      '    try:',
      '        importlib.import_module(name)',
      '    except Exception as error:',
      '        missing.append(f"{name} ({type(error).__name__}: {error})")',
      'if missing:',
      '    sys.exit("cannot import " + "; ".join(missing))',
      'if "cellucid" in sys.argv[1:]:',
      '    import cellucid',
      '    print(cellucid.__version__)',
    ].join('\n'), ...modules];
  } else if (program === 'rscript') {
    const libraries = process.env.CELLUCID_DOCS_R_LIBS ?? '';
    const wanted = `c(${packages.map(name => JSON.stringify(name)).join(', ')})`;
    args = ['-e', [
      `if (nzchar(${JSON.stringify(libraries)})) .libPaths(c(${JSON.stringify(libraries)}, .libPaths()))`,
      `missing <- Filter(function(name) !requireNamespace(name, quietly = TRUE), ${wanted})`,
      'if (length(missing) > 0) { cat("cannot load", paste(missing, collapse = ", "), "\\n", file = stderr()); quit(status = 1) }',
      version ? 'cat(as.character(packageVersion("cellucid")), "\\n")' : 'invisible(NULL)',
    ].join('\n')];
  } else {
    args = ['--version'];
  }
  return new Promise(resolve => {
    execFile(executable, args, { timeout: 120_000, maxBuffer: 1 << 20 }, (error, stdout, stderr) => {
      if (error) {
        const said = `${stderr}`.trim().split('\n').slice(-3).join(' ') || error.message;
        resolve({ ok: false, problem: said });
        return;
      }
      const printed = `${stdout}`.trim().split(/\s+/).at(-1) ?? '';
      resolve({ ok: true, version: version ? printed : null });
    });
  });
}

/**
 * Check every requirement the given scenarios declare, before any capture:
 * each program is found (its variable, else its name on the PATH), loads what
 * the requirement needs of it, and, where the viewer has to be this tree's,
 * runs this tree's cellucid version. Throws one error naming every
 * requirement that is not met, what is missing, and the scenarios it stops.
 *
 * @param {Array<Object>} scenarios
 * @returns {Promise<string[]>} one line per requirement met, for the run's header
 */
export async function checkRequirements(scenarios) {
  /** requirement name -> the scenarios that declare it */
  const declared = new Map();
  for (const scenario of scenarios) {
    for (const name of scenario.requires ?? []) {
      if (REQUIREMENTS[name] === undefined) {
        throw new Error(
          `${scenario.id}: unknown requirement "${name}"; expected one of ` +
            `${Object.keys(REQUIREMENTS).join(', ')}.`
        );
      }
      declared.set(name, [...(declared.get(name) ?? []), scenario.id]);
    }
  }
  const problems = [];
  const met = [];
  const executables = new Map();
  for (const [name, ids] of declared) {
    const stops = `stops ${ids.slice(0, 3).join(', ')}` +
      (ids.length > 3 ? ` and ${ids.length - 3} more` : '');
    const said = [];
    for (const need of REQUIREMENTS[name]) {
      const { program } = need;
      const { variable, fallback } = PROGRAMS[program];
      const command = process.env[variable] ?? fallback;
      if (!executables.has(program)) executables.set(program, await findExecutable(command));
      const executable = executables.get(program);
      if (executable === null) {
        problems.push(
          `${name}: no ${process.env[variable] === undefined
            ? `"${fallback}" on the PATH (or set ${variable})`
            : `program at ${variable}=${command}`}; ${stops}.`
        );
        continue;
      }
      const probed = await probeProgram(program, executable, {
        modules: need.modules ?? [], packages: need.packages ?? [], version: need.sameTree === true,
      });
      if (!probed.ok) {
        problems.push(`${name}: ${executable}: ${probed.problem}; ${stops}.`);
        continue;
      }
      if (need.sameTree === true) {
        const tree = await treeVersionOf(program);
        if (tree !== null && probed.version !== tree) {
          problems.push(
            `${name}: ${executable} runs Cellucid ${probed.version}, this tree is ${tree} ` +
              (program === 'rscript'
                ? '(install this tree\'s cellucid-r: .environments/bootstrap.sh r-current, or name its library in CELLUCID_DOCS_R_LIBS)'
                : '(install this tree: pip install -e cellucid-python)') +
              `; ${stops}.`
          );
          continue;
        }
      }
      resolvedPrograms.set(program, executable);
      said.push(`${executable}${probed.version ? ` (Cellucid ${probed.version})` : ''}`);
    }
    if (said.length === REQUIREMENTS[name].length) met.push(`${name}: ${said.join(', ')}`);
  }
  if (problems.length > 0) {
    throw new Error(
      `The selected scenarios need programs this machine does not provide:\n  ${problems.join('\n  ')}`
    );
  }
  return met;
}

// The point count is published before startup has finished: the sample's
// published default session (`startup.step('session', …)` in the web app's
// `main.js`) is applied *after* it, and that restore sets the navigation mode,
// the open accordions and the camera. A step taken in between is undone when
// the restore lands — `core-navigation-freefly` chose Free-fly and then timed
// out waiting for its controls in one run of three, and the annotation panel
// crops resolved to an empty region because Session and Visualization were
// re-opened above them. The root element's `data-startup-phase` reaches
// `ready` only after that restore, so waiting for it is what makes "ready"
// mean ready.
const sampleReady = (cells, waiting = {}) => ({
  run: async page => {
    await page.waitForFunction(
      counted => document.querySelector('#filter-count')?.textContent?.includes(counted) === true
        && document.documentElement.dataset.startupPhase === 'ready',
      `Showing all ${cells} cells`,
      waiting
    );
    await waitForReadsSettled(page);
  },
});
const PANCREAS_READY = sampleReady('3,696');
const FAILED_CARD = '#notification-center .notification[data-type="error"]';
/** What a job card's (i) opened: at the end of the page while it is open. */
const JOB_FACTS = '.info-tooltip:not([hidden]):has(.job-card-facts)';

/**
 * A failed job's card with its (i) open. The card's one line gives the reason
 * only as far as it fits; all of it is behind the (i), whose text is in the
 * page while it is closed, so `text` is waited for only once it shows.
 *
 * @param {string} text - words of the reason
 */
const failureReason = text => ({
  run: async page => {
    await page.locator(`${FAILED_CARD} .job-card-head .info-btn`).click({ timeout: 120_000 });
    await page.locator(JOB_FACTS, { hasText: text }).waitFor({ state: 'visible' });
  },
});

/** The crop of `failureReason`: the card and what its (i) opened. */
const FAILURE_SHOT = { mode: 'region', selectors: [FAILED_CARD, JOB_FACTS], padding: 10 };

/** The sidebar closed, or open, as its button says. */
const SIDEBAR_CLOSED = { waitFor: '#sidebar-toggle[aria-expanded="false"]' };
const SIDEBAR_OPEN = { waitFor: '#sidebar-toggle[aria-expanded="true"]' };
/** The Session section open and the sidebar at its top: the logo, Find, then Session. */
const SESSION_AT_TOP = {
  run: page => page.evaluate(() => {
    document.getElementById('session-section').open = true;
    document.querySelector('#sidebar .sidebar-scroll').scrollTop = 0;
  }),
};
/**
 * Show the dataset's UMAP of one dimension in the selected view, with the
 * line Map of Coloring & filtering: its buttons 2D and 3D, or its menu for
 * the 1D one. The switch is done when the line and the view's navigation
 * both say so, which is what is waited for. A section opened for it is
 * closed again.
 *
 * @param {1|2|3} dimension
 */
const showMap = dimension => ({
  run: async page => {
    const section = page.locator('#coloring-filtering-section');
    const wasOpen = await section.evaluate(element => element.open);
    if (!wasOpen) await section.evaluate(element => { element.open = true; });
    if (dimension === 1) {
      await page.selectOption('#view-representation-select', { label: 'UMAP · 1D' });
    } else {
      const button = page.locator(`#map-${dimension}d`);
      await button.waitFor({ state: 'visible' });
      if (await button.getAttribute('aria-pressed') !== 'true') await button.click();
    }
    await page.waitForFunction(([shown, navigation]) => {
      const menu = document.querySelector('#view-representation-select');
      const pressed = document.querySelector('#map-dimensions:not([hidden]) [aria-pressed="true"]');
      const says = pressed?.textContent ?? menu.selectedOptions[0]?.textContent.split(' · ').at(-1);
      return says === `${shown}D` && !menu.disabled
        && document.querySelector('#navigation-mode')?.value === navigation;
    }, [dimension, dimension === 3 ? 'orbit' : 'planar']);
    if (!wasOpen) await section.evaluate(element => { element.open = false; });
  },
});
/** Suo's cells as the app writes them: the one place of this file that follows a rebuild of the sample. */
const SUO_CELLS = '560,646';
const SUO_READY = sampleReady(SUO_CELLS, { timeout: 300_000 });

/**
 * Wait until the Dataset box's read line has settled.
 *
 * It counts what is read ("Reading… 81 KB read in 25 requests") and settles
 * 1.5 s after the last bytes; a frame taken before that shows a count that
 * depends on timing. Every step that reads (the first views, a field
 * colored) is followed by this: the overview colored by clusters after the
 * sample was ready shows a count still growing. A
 * scenario that holds the page's long timers (`holdLongTimersInPage`) also
 * holds that 1.5 s window, so its line stays as it was; such a scenario does
 * not show the Dataset box.
 *
 * @param {import('playwright').Page} page
 */
function waitForReadsSettled(page) {
  return page.waitForFunction(() => {
    if (window.__captureHoldsLongTimers === true) return true;
    const line = document.getElementById('dataset-read');
    return line === null || line.hidden || !/Reading/.test(line.textContent);
  }, undefined, { timeout: 120_000 });
}

/** `waitForReadsSettled` as a step: after a step that reads. */
const READS_SETTLED = { run: waitForReadsSettled };

// Every notification raised so far has expired and left the DOM.
//
// Loading the sample raises its own — the restored default session, the
// opening of its AnnData store, every field that gets colored — and each expires on its
// own four- or five-second timer. Left alone they do two kinds of damage: in a
// window capture they appear or not depending on how fast the host ran the
// steps, so the same scenario produces different bytes; and under a
// `#notification-center` crop they drain while the frames settle, so the
// `column-reverse` stack changes height under the crop and
// `assertCropStillFramed` fails it. Waiting for an empty center removes the
// churn instead of racing it. An ERROR carries no timer, so a scenario whose
// subject is an error must drain *before* raising it.
const NOTIFICATIONS_DRAINED = {
  run: page => page.waitForFunction(
    () => {
      const center = document.querySelector('#notification-center');
      if (center === null) return false;
      // Beside an open dialog the center keeps its line for earlier messages, unseen while there is none.
      const line = center.querySelector(':scope > .notification-overflow');
      return center.childElementCount === (line === null ? 0 : 1) && line?.checkVisibility({ visibilityProperty: true }) !== true;
    },
    undefined,
    { timeout: 60_000 }
  ),
};

// The viewer has drawn everything it owes and stopped (its frame loop's own
// stop condition). After the velocity overlay is turned on this is the still
// picture drawn: its spawn table built and the flow traced once (captures
// run under reduced motion), not the frames before the table landed, which
// look the same twice in a row while it builds.
const VIEWER_SETTLED = {
  run: page => page.waitForFunction(
    () => window._cellucidViewer?.getFrameScheduleState().settled === true,
    undefined,
    { timeout: 60_000 }
  ),
};

/**
 * Open one of the Session panel's collapsible sections, as a person does:
 * a click on its header (`#reading-toggle` for Subsampling,
 * `#data-mapping-toggle` for Data mapping), only while it is collapsed. Both
 * start collapsed, and whether one is open is this browser's preference
 * (`localStorage`), so a capture opens what it photographs instead of
 * relying on an earlier one.
 *
 * @param {string} toggle - The section header's selector
 */
function expandSessionSection(toggle) {
  return {
    run: async page => {
      const header = page.locator(toggle);
      if ((await header.getAttribute('aria-expanded')) !== 'true') await header.click();
      await page.waitForSelector(`${toggle}[aria-expanded="true"]`);
    },
  };
}

/**
 * Stop the clock that is about to delete a timed notification.
 *
 * A SUCCESS or INFO notification dismisses itself four seconds after it is
 * shown (`DEFAULT_DURATIONS_MS` in the web app's `notification-center.js`).
 * Resolving the crop costs about a second on a loaded machine and each
 * screenshot about seven hundred milliseconds, so a capture of one races its
 * subject's lifetime, and the outcome depends on the capture host's load —
 * the same scenario captured cleanly at load average 4 and failed at load
 * average 15 with no code changed.
 *
 * So the deadline is removed rather than raced: timers of a second or longer
 * scheduled from this point on are pushed past the end of the capture. Nothing
 * is dropped and no callback is skipped; they simply do not come due while the
 * shutter is open. Shorter timers — yields, the 300 ms exit removal — run
 * normally, so the work that raises the notification is not stalled. It is the
 * same kind of intervention as the seeded `Math.random`, the pinned time zone
 * and Playwright's `animations: 'disabled'`; nothing about the notification's
 * content, wording or appearance is touched, and `assertCropStillFramed` still
 * proves the real element was in frame.
 *
 * @param {import('@playwright/test').Page} page
 */
function holdNotificationTimers(page) {
  return page.evaluate(holdLongTimersInPage);
}

/**
 * The page-side half of `holdNotificationTimers`. Serialized into the browser,
 * so it closes over nothing. A scenario whose subject is raised during
 * startup, before any step can run, installs it with `addInitScript` instead.
 */
function holdLongTimersInPage() {
  window.__captureHoldsLongTimers = true;
  const realSetTimeout = window.setTimeout;
  const CAPTURE_HORIZON_MS = 600_000;
  window.setTimeout = function (handler, delay, ...args) {
    const requested = Number(delay) || 0;
    return realSetTimeout.call(
      window,
      handler,
      requested >= 1000 ? Math.max(requested, CAPTURE_HORIZON_MS) : requested,
      ...args
    );
  };
}

/** @type {ReadonlyArray<Object>} */
export const SCENARIOS = Object.freeze([
  // --- benchmarking_performance -------------------------------------------
  // The Performance Benchmark accordion is the only interface the benchmarking
  // section documents. Opening it starts live performance monitoring
  // (`activateBenchmarkingPanel` in the web app's `main.js`), which un-hides
  // `#benchmark-stats` and fills it with the FPS, frame time and Timing
  // Details min / p95 / max of whatever is loaded — here, the docs page's own
  // render loop on the capture host. That readout is a measurement of the
  // machine, not of Cellucid (see the note under this scenario), and it also
  // grows the panel about a second after it opens, which pushes Copy
  // Situation Report and Analyze Performance out of the published frame. So
  // the scenario hides the readout with a style rule rather than racing it:
  // the image shows every control and no number. The metric names live in a
  // table in `n_benchmarking_performance/05_benchmark_tools.md`. Collapsing
  // every other section (`onlySections`) is what keeps the accordion inside
  // the 1000 px viewport, so the element crop is never silently clamped.

  {
    id: 'benchmark-panel-controls',
    topic: 'benchmarking_performance',
    name: 'benchmark-panel-controls',
    describes:
      'The Benchmark panel before any run: Synthetic data with six presets '
      + 'from 500K to 40M, Point count, Pattern and Embeddings, the Load '
      + 'synthetic data button, and Diagnostics with Analyze performance and '
      + 'Copy situation report; the live performance readout is omitted.',
    dataset: 'pancreas',
    steps: [
      PANCREAS_READY,
      onlySections('#benchmark-section'),
      // `!important` outranks the inline `display: block` the monitor sets.
      {
        run: page => page.addStyleTag({
          content: '#benchmark-stats { display: none !important; }',
        }),
      },
      { waitFor: '#bottleneck-analyze-btn' },
      { scrollIntoView: '#benchmark-section' },
    ],
    shot: { mode: 'element', selector: '#benchmark-section', padding: 6 },
  },

  // There is deliberately NO scenario for the metric grid after a run. It was
  // written, captured, and withdrawn: `.benchmark-stats` shows a live FPS and
  // frame time, so the image carries a measurement, and a measurement taken in
  // headless Chromium on a shared machine is a number about the capture host,
  // not about Cellucid. The trial run emitted "FPS 2 / 547.37 ms" at 100,000
  // points. Publishing that would read as a performance claim. The metric
  // *names* are documented as a table in
  // `n_benchmarking_performance/05_benchmark_tools.md`, which is verifiable
  // against `index.html` and does not rot with the host's load average.

  // --- developer: no scenario for the UI modules map -------------------------
  // `p_developer_docs/08_ui_modules_map.md` maps module file -> what it owns
  // as prose tables, and that page stays tables: the sidebar with its
  // accordions expanded is several thousand CSS pixels tall, a scenario's
  // viewport is 1000 tall unless it names a taller `viewport` (`resolveClip`
  // clamps into it, so a crop would lose everything below the fold), and ring
  // labels render as a fixed 22 px circular badge, so file paths cannot go on
  // the image without a numbered key on the page. A table is also verifiable
  // against the source and translates.

  // ==========================================================================
  // a_orientation · c_core_interactions · d_fields_coloring_legends ·
  // e_filtering
  //
  // All on `pancreas`: 3,696 cells, 3,753 genes, categorical
  // `clusters_coarse` / `clusters` / `cell_type`, continuous `S_score` /
  // `G2M_score`, and `X_pca` as its latent space for the outlier filter. It is the
  // smallest published sample that carries all four filter surfaces, so a
  // reader can reproduce any of these frames in under a minute.
  //
  // The obs selects carry the field's index in `obsData.fields` as its option
  // value — 0 S_score, 1 G2M_score, 2 clusters_coarse, 3 clusters,
  // 4 cell_type — and the legend sorts categories alphabetically, so
  // `clusters` renders as Alpha, Beta, Delta, Ductal, Epsilon, Ngn3 high EP,
  // Ngn3 low EP, Pre-endocrine.
  ...buildFilteringScenarios(),

  // Community annotation and sessions. Appended as one builder for the same
  // reason as the block above: it can be reviewed and re-run without touching a
  // line another unit owns. The annotation scenarios run entirely against the
  // synthetic Worker in `community-annotation-mock.mjs` — no GitHub account is
  // used and no repository is written to.
  ...buildAnnotationAndSessionScenarios(),

  // The analysis panel. Same reason for the separate builder: the five figures
  // here share one long prelude — a dataset, a categorical field, and one
  // confirmed highlight page — and nothing in it is owned by a sibling unit.
  ...buildAnalysisScenarios(),

  // The local-file refusals on b_data_loading. Separate builder for the same
  // reason as the blocks above, and because these are the only scenarios that
  // hand the application a file from disk rather than driving its controls.
  ...buildDataLoadingRefusalScenarios(),

  // The Session panel on b_data_loading: the Dataset box, Open… and the Link
  // or server bar. Separate builder for the same reason as the blocks above;
  // every link points at a loopback host of this run, never the internet, so
  // a capture is reproducible offline.
  ...buildDataLinkScenarios(),

  // Opening every format, the opening itself (progress, a choice, a
  // failure), the Google Drive and OneDrive sign-in lines, and the viewers
  // `cellucid serve` and `cellucid_view()` open. Separate builder because these
  // are the only scenarios that build their own files and start servers.
  ...buildFormatAndViewerScenarios(),

  // Orientation, 2D navigation, connectivity, the camera path, the vector
  // field overlay, figure export and the benchmark: the figures of those pages.
  ...buildViewAndExportScenarios(),

  // f_highlighting_selection. Separate builder for the same reason as the
  // blocks above: every figure there is one stage of the same few real
  // gestures on the same 2D view, so they share one prelude and one set of
  // fixed gesture coordinates that nothing else in this file uses.
  ...buildHighlightingScenarios(),

  // Multiview (Grid compare). Separate builder for the same reason as the
  // blocks above: every figure here is the same two-panel grid — the live view
  // plus one kept snapshot under locked cameras — and they share one prelude,
  // one zoom gesture and one layout assertion that nothing else uses.
  ...buildMultiviewScenarios(),

  // The documentation home page. Separate builder because these are the only
  // scenarios that emit WebP at named widths, in a light and a dark variant of
  // each scene, for a page that places them with its own `<img>` markup.
  ...buildHomeScenarios(),

  // The phone layout (a_orientation/02_system_requirements): a 390x844 touch
  // screen, at or under the 720 px width where the sidebar becomes a
  // full-screen sheet. The only scenarios with their own viewport.
  ...buildPhoneScenarios(),

  // Compute: the tutorials from counts, along a trajectory and refining an
  // atlas, the methods page, the PAGA graph overlay and its figure. Separate
  // builder because these are the only scenarios that compute: each reaches
  // its state through the action layer, on the PBMC, Pancreas and Suo
  // samples, and opens a folder of this computer for the save into it.
  ...buildComputeScenarios(),
]);

// ---------------------------------------------------------------------------
// Orientation, core interactions, fields/legends and filtering.
//
// Kept in one hoisted builder rather than inline so this block can be appended
// to, and reviewed, without touching a line any sibling unit owns.
// ---------------------------------------------------------------------------

/** @returns {Array<Object>} */
function buildFilteringScenarios() {
  const READY = PANCREAS_READY;

  // The field selectors are rebuilt when the obs field list arrives,
  // which is after the point count settles; selecting before that is silently
  // discarded. `waitForStable` is what makes these two lines truthful.
  const clusters = [
    { waitForStable: '#categorical-field' },
    { select: '#categorical-field', label: 'clusters' },
    { waitForText: '#stats', text: 'Field: clusters (category)' },
    { waitFor: '#legend' },
  ];
  // The Filters row of the clusters field's hidden categories. Its id ends in
  // the field's index in the app's field list, which is the app's to order
  // (`filter-manager.js`), so the row is named by its kind: in these
  // scenarios clusters is the only field that hides categories.
  const CLUSTERS_HIDING_ROW = '#active-filters [data-filter-id^="obs-category-"]';
  /** Coloring & filtering from its line Map on, and Navigation below it, the only two sections open. */
  const MAP_AND_NAVIGATION = [
    {
      run: page => page.evaluate(() => {
        for (const section of document.querySelectorAll('details.accordion-section')) {
          section.open = ['coloring-filtering-section', 'navigation-section'].includes(section.id);
        }
      }),
    },
    { waitFor: '#map-controls:not([hidden])' },
    { run: page => page.locator('#coloring-filtering-section').evaluate(element => element.scrollIntoView({ block: 'start' })) },
  ];
  const sScore = [
    { waitForStable: '#continuous-field' },
    { select: '#continuous-field', label: 'S_score' },
    { waitForText: '#stats', text: 'Field: S_score (continuous)' },
    { waitFor: '#legend' },
  ];
  const ins1 = [
    { waitForStable: '#gene-expression-search' },
    { fill: '#gene-expression-search', value: 'Ins1' },
    { waitFor: '#gene-expression-dropdown .dropdown-item' },
    {
      run: page =>
        page.locator('#gene-expression-dropdown .dropdown-item').first().click(),
    },
    { waitForText: '#stats', text: 'Field: Ins1 (continuous)' },
    { waitFor: '#legend' },
  ];

  /**
   * The pointer on one categorical legend row: a row shows its count, its
   * pencil and its bin only while the pointer is on it or it holds the focus.
   */
  const onLegendRow = label => ({
    on: `#legend .legend-item:has(input[aria-label="Show category ${label}"])`,
    at: 'center',
    state: 'hover',
  });
  /** Uncheck one categorical legend row by its visible label, and leave it: the row that holds the focus shows its count. */
  const hide = label => ({
    run: async page => {
      const box = page.locator(`#legend input[aria-label="Show category ${label}"]`);
      await box.uncheck();
      await box.blur();
    },
  });

  /** Move a range input to an exact value and let the app commit it. */
  const setRange = (selector, value, nth = 0) => ({
    run: async page => {
      const input = page.locator(selector).nth(nth);
      await input.fill(String(value));
      await input.dispatchEvent('change');
      await page.waitForTimeout(500);
    },
  });

  /**
   * A window in Density ink, on Suo (over half a million cells, so the ink has crowds
   * to add up) shown in 2D on its UMAP: the field colored, the theme set,
   * the Shader quality chosen, then the strength and the mix as asked, each
   * read back where it shows, with the Visualization panel's Render mode,
   * Shader quality and the ink's rows at the top of the sidebar.
   */
  const densityInk = ({ field, theme = 'light', mix = null, strength = null, ...scenario }) => ({
    topic: 'web_app',
    dataset: 'suo',
    ...(theme === 'dark' ? { theme } : {}),
    steps: [
      SUO_READY,
      { act: 'view.embedding.set', params: { view: 'View 1', embedding: { key: 'X_umap_2d', columns: [0, 1] } } },
      { act: 'color.by', params: { field } },
      // A gene's zeros in gray beneath the ink, so the mix is of the cells
      // that express it, and its colors spanned over the counts 95% of them
      // have (1 to 26 for CD14, which every build of Suo publishes), so the
      // crowds hold low and high cells together and the two mixes differ.
      ...(field.source === 'var' ? [
        { act: 'color.continuous.zero-gray', params: { field, enabled: true } },
        { act: 'color.continuous.rescale', params: { field, enabled: true } },
        { act: 'color.continuous.range', params: { field, min: 1, max: 26 } },
      ] : []),
      READS_SETTLED,
      onlySections('#visualization-section'),
      ...(theme === 'dark' ? [
        { waitForStable: '#theme-select' },
        { select: '#theme-select', value: 'dark' },
        { run: page => page.waitForFunction(() => document.documentElement.dataset.theme === 'dark') },
        ] : []),
      { waitForStable: '#hp-shader-quality' },
      { select: '#hp-shader-quality', value: 'ink' },
      { waitFor: '#ink-controls:not([hidden])' },
      ...(strength === null ? [] : [
        setRange('#hp-ink-strength', strength.position),
        { run: page => page.locator('#hp-ink-strength').blur() },
        { waitForText: '#hp-ink-strength-display', text: strength.reads },
      ]),
      ...(mix === null ? [] : [
        { waitFor: '#ink-mix-row:not([hidden])' },
        { select: '#hp-ink-mix', value: mix },
      ]),
      { run: page => page.locator('#render-mode').evaluate(select => select.closest('.control-block').scrollIntoView({ block: 'start' })) },
      VIEWER_SETTLED,
      NOTIFICATIONS_DRAINED,
    ],
    shot: { mode: 'window' },
    settle: { attempts: 30, gapMs: 300 },
    ...scenario,
  });

  const MIN_SLIDER = '#legend .legend-filter input[type="range"]';
  /**
   * Move the legend's Minimum slider `percent` of the way along its track.
   * Its steps are the web app's `SLIDER_STEPS` (`legend/range-bounds.js`),
   * 1,000, not 100: a raw value is not a percentage, so the track's own `max`
   * is read and the figure does not depend on that count.
   */
  const setMinimumAt = percent => ({
    run: async page => {
      const max = Number(await page.locator(MIN_SLIDER).first().getAttribute('max'));
      await setRange(MIN_SLIDER, Math.round((max * percent) / 100)).run(page);
    },
  });
  const settle = { attempts: 20, gapMs: 200 };

  return [
    // ---------------------------------------------------------------- filtering
    {
      id: 'filtering-panel-unfiltered',
      topic: 'filtering',
      name: 'panel-clusters-unfiltered',
      describes:
        'The Coloring & filtering panel with the clusters field selected: '
        + 'the line Map, Color by with its three field selectors, the Legend '
        + 'heading with Show all and Hide all, Show centroids, Show labels, '
        + 'Palette, Order and Small groups on top above the eight-category '
        + 'legend, the Outlier filter at 100 percent below it, Show cell '
        + 'info, and Filters reading Showing all 3,696 cells above No filters '
        + 'active.',
      dataset: 'pancreas',
      steps: [READY, ...clusters, { scrollIntoView: '#coloring-filtering-section' }],
      shot: { mode: 'element', selector: '#coloring-filtering-section', padding: 6 },
      settle,
    },
    {
      id: 'filtering-active-filters-empty',
      topic: 'filtering',
      name: 'active-filters-empty',
      describes:
        'The Filters block with its (i), reading Showing all 3,696 cells above '
        + 'the words No filters active.',
      dataset: 'pancreas',
      steps: [READY, ...clusters, { scrollIntoView: '#active-filters-container' }],
      shot: { mode: 'element', selector: '#active-filters-container', padding: 8 },
      settle,
    },
    {
      id: 'filtering-scope-tooltip',
      topic: 'filtering',
      name: 'active-filters-scope-tooltip',
      describes:
        'The (i) of the Filters block pressed, and the information box it '
        + 'opens: every filter hiding cells in the selected view, from the '
        + 'legend, the range sliders and the outlier filter, that unticking one '
        + 'pauses it and removing it drops it, that filters belong to the view '
        + 'they were set in, and Learn more links.',
      dataset: 'pancreas',
      steps: [
        READY,
        ...clusters,
        { scrollIntoView: '#active-filters-container' },
        { click: '#active-filter-scope-btn' },
        { waitFor: '#active-filter-scope-tooltip' },
      ],
      shot: {
        mode: 'region',
        selectors: ['#active-filters-container', '#active-filter-scope-tooltip'],
        padding: 8,
      },
      cursor: { on: '#active-filter-scope-btn', at: 'center', state: 'press' },
      settle,
    },
    {
      id: 'filtering-window-all-visible',
      topic: 'filtering',
      name: 'window-clusters-all-visible',
      describes:
        'The whole application window with the Pancreas embedding colored by '
        + 'clusters, every legend row checked, and the Filters block reading '
        + 'Showing all 3,696 cells above No filters active.',
      dataset: 'pancreas',
      steps: [READY, { closeSection: '#session-section' }, { closeSection: '#state-section' }, ...clusters, { scrollIntoView: '#active-filters-container' }, NOTIFICATIONS_DRAINED],
      shot: { mode: 'window' },
      settle,
    },
    {
      id: 'filtering-window-categories-hidden',
      topic: 'filtering',
      name: 'window-clusters-three-hidden',
      describes:
        'The same window after unchecking Ductal, Ngn3 high EP and Ngn3 low EP:'
        + ' those points are absent from the canvas, their legend rows are '
        + 'unchecked, the row under the pointer reads 0 / 916 cells, and the '
        + 'Filters block reads Showing 1,876 of 3,696 cells above one clusters row.',
      dataset: 'pancreas',
      steps: [
        READY,
        { closeSection: '#session-section' }, { closeSection: '#state-section' },
        ...clusters,
        { scrollIntoView: '#legend' },
        hide('Ductal'),
        hide('Ngn3 low EP'),
        hide('Ngn3 high EP'),
        { scrollIntoView: '#active-filters-container' },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      cursor: onLegendRow('Ductal'),
      settle,
    },
    {
      id: 'filtering-active-filters-one-row',
      topic: 'filtering',
      name: 'active-filters-one-row',
      describes:
        'The Filters block reading Showing 1,876 of 3,696 cells above one '
        + 'row: a ticked checkbox, the text clusters: hiding… cut off with an '
        + 'ellipsis, the cell count 1,876, and a remove cross at its right.',
      dataset: 'pancreas',
      steps: [
        READY,
        ...clusters,
        { scrollIntoView: '#legend' },
        hide('Ductal'),
        hide('Ngn3 low EP'),
        hide('Ngn3 high EP'),
        { scrollIntoView: '#active-filters-container' },
      ],
      shot: { mode: 'element', selector: '#active-filters-container', padding: 8 },
      settle,
    },
    {
      id: 'filtering-type-category-visibility',
      topic: 'filtering',
      name: 'type-category-visibility',
      describes:
        'The categorical legend for clusters: Show all, Hide all, Palette and Order above eight'
        + ' rows of a checkbox, a color swatch and a label, three of them (Ductal, '
        + 'Ngn3 low EP, Ngn3 high EP) unchecked; the Ductal row, under the pointer, '
        + 'reads 0 / 916 cells beside its rename pencil and delete bin.',
      dataset: 'pancreas',
      steps: [
        READY,
        ...clusters,
        { scrollIntoView: '#legend' },
        hide('Ductal'),
        hide('Ngn3 low EP'),
        hide('Ngn3 high EP'),
        { scrollIntoView: '#legend' },
      ],
      shot: { mode: 'element', selector: '#display-options-container', padding: 6 },
      cursor: onLegendRow('Ductal'),
      settle,
    },
    {
      id: 'filtering-type-numeric-range',
      topic: 'filtering',
      name: 'type-numeric-range',
      describes:
        'The Visible range block of the continuous S_score legend with Live '
        + 'filtering switched off: Minimum and Maximum sliders with their values,'
        + ' and the Filter button beside Reset enabled, with the pointer on '
        + 'Filter.',
      dataset: 'pancreas',
      steps: [
        READY,
        ...sScore,
        { scrollIntoView: '#legend' },
        { click: '#legend .legend-filter button.switch' },
        { waitFor: '#legend .legend-filter button.switch[aria-checked="false"]' },
        { waitFor: '#legend .legend-filter .btn-primary:not([disabled])' },
      ],
      shot: { mode: 'element', selector: '#legend .legend-filter', padding: 6 },
      cursor: { on: '#legend .legend-filter .btn-primary', at: 'center', state: 'hover' },
      settle,
    },
    {
      id: 'filtering-window-continuous-range',
      topic: 'filtering',
      name: 'window-continuous-range-applied',
      describes:
        'The whole window colored by S_score with the Minimum slider raised: '
        + 'only the higher-scoring cells are drawn, and the Filters block reads a'
        + ' reduced count above one S_score range row.',
      dataset: 'pancreas',
      steps: [
        READY,
        { closeSection: '#session-section' }, { closeSection: '#state-section' },
        ...sScore,
        { scrollIntoView: '#legend' },
        setMinimumAt(20),
        { scrollIntoView: '#active-filters-container' },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      settle,
    },
    {
      id: 'filtering-outlier-slider-95',
      topic: 'filtering',
      name: 'outlier-slider-95',
      describes:
        'The Outlier filter with its (i), its slider moved left of the end stop'
        + ' and its readout showing 95 percent, with the pointer on the slider.',
      dataset: 'pancreas',
      steps: [
        READY,
        ...clusters,
        { scrollIntoView: '#outlier-filter-container' },
        setRange('#outlier-filter', 95),
      ],
      shot: { mode: 'element', selector: '#outlier-filter-container', padding: 8 },
      cursor: { on: '#outlier-filter', at: 'right', dx: -40, state: 'hover' },
      settle,
    },
    {
      id: 'filtering-window-outlier-100',
      topic: 'filtering',
      name: 'window-outlier-100-off',
      describes:
        'The whole window colored by clusters with the Outlier filter at its '
        + 'default 100 percent: scattered cells sit between and around the '
        + 'clusters, and the Filters block reads Showing all 3,696 cells.',
      dataset: 'pancreas',
      steps: [READY, { closeSection: '#session-section' }, { closeSection: '#state-section' }, ...clusters, { scrollIntoView: '#outlier-filter-container' }, NOTIFICATIONS_DRAINED],
      shot: { mode: 'window' },
      settle,
    },
    {
      id: 'filtering-window-outlier-95',
      topic: 'filtering',
      name: 'window-outlier-95-applied',
      describes:
        'The same window with the Outlier filter at 95 percent: fewer '
        + 'scattered cells between the clusters, and the Filters block reading '
        + 'Showing 3,506 of 3,696 cells above one clusters: outlier ≤ 95% row.',
      dataset: 'pancreas',
      steps: [
        READY,
        { closeSection: '#session-section' }, { closeSection: '#state-section' },
        ...clusters,
        { scrollIntoView: '#outlier-filter-container' },
        setRange('#outlier-filter', 95),
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      cursor: { on: '#outlier-filter', at: 'right', dx: -40, state: 'hover' },
      settle,
    },
    {
      id: 'filtering-active-filters-three-rows',
      topic: 'filtering',
      name: 'active-filters-three-rows',
      describes:
        'The Filters block reading Showing 768 of 3,696 cells above three '
        + 'rows of different kinds: S_score: from -0.146 and … hiding Ductal, '
        + 'Ep…, cut off with an ellipsis, each followed by the cell count '
        + '768, and clusters: outlier ≤ 95% with no count.',
      dataset: 'pancreas',
      steps: [
        READY,
        ...sScore,
        { scrollIntoView: '#legend' },
        setMinimumAt(15),
        ...clusters,
        { scrollIntoView: '#legend' },
        hide('Ductal'),
        hide('Epsilon'),
        { scrollIntoView: '#outlier-filter-container' },
        setRange('#outlier-filter', 95),
        { scrollIntoView: '#active-filters-container' },
      ],
      shot: { mode: 'element', selector: '#active-filters-container', padding: 8 },
      settle,
    },
    {
      id: 'filtering-active-filters-row-disabled',
      topic: 'filtering',
      name: 'active-filters-row-disabled',
      describes:
        'The same three-row Filters list with the clusters hiding row unchecked'
        + ' under the pointer: that row is grayed and struck through while the '
        + 'other two stay black, and the count line above has risen.',
      dataset: 'pancreas',
      steps: [
        READY,
        ...sScore,
        { scrollIntoView: '#legend' },
        setMinimumAt(15),
        ...clusters,
        { scrollIntoView: '#legend' },
        hide('Ductal'),
        hide('Epsilon'),
        { scrollIntoView: '#outlier-filter-container' },
        setRange('#outlier-filter', 95),
        { scrollIntoView: '#active-filters-container' },
        {
          run: page =>
            page.uncheck(`${CLUSTERS_HIDING_ROW} input[type="checkbox"]`),
        },
        { waitFor: `${CLUSTERS_HIDING_ROW}[data-disabled="true"]` },
      ],
      shot: { mode: 'element', selector: '#active-filters-container', padding: 8 },
      cursor: {
        on: `${CLUSTERS_HIDING_ROW} input[type="checkbox"]`,
        at: 'center',
        state: 'hover',
      },
      settle,
    },
    {
      id: 'filtering-active-filters-remove',
      topic: 'filtering',
      name: 'active-filters-remove-button',
      describes:
        'A one-row Filters list with the pointer resting on the remove cross at'
        + ' the right edge of the row.',
      dataset: 'pancreas',
      steps: [
        READY,
        ...clusters,
        { scrollIntoView: '#legend' },
        hide('Ductal'),
        hide('Epsilon'),
        { scrollIntoView: '#active-filters-container' },
      ],
      shot: { mode: 'element', selector: '#active-filters-container', padding: 8 },
      cursor: {
        on: `${CLUSTERS_HIDING_ROW} .list-item-remove`,
        at: 'center',
        state: 'hover',
      },
      settle,
    },
    {
      id: 'filtering-window-zero-visible',
      topic: 'filtering',
      name: 'window-zero-visible-cells',
      describes:
        'The whole window with a completely empty canvas after pressing Hide '
        + 'all in the clusters legend: every row unchecked, and the Filters block '
        + 'reading Showing 0 of 3,696 cells above one clusters hiding row.',
      dataset: 'pancreas',
      steps: [
        READY,
        { closeSection: '#session-section' }, { closeSection: '#state-section' },
        ...clusters,
        { scrollIntoView: '#legend' },
        { run: page => page.locator('#legend-hide-all').click() },
        { waitForText: '#filter-count', text: 'Showing 0 of 3,696 cells' },
        { scrollIntoView: '#active-filters-container' },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      settle,
    },
    {
      id: 'filtering-legend-category-unavailable',
      topic: 'filtering',
      name: 'legend-category-unavailable',
      describes:
        'The clusters legend under a narrow S_score range filter: Alpha, '
        + 'Ductal, Ngn3 high EP and Ngn3 low EP stay ticked, while Beta, Delta, '
        + 'Epsilon and Pre-endocrine are grayed out with disabled checkboxes; '
        + 'the Beta row, under the pointer, reads 0 cells.',
      dataset: 'pancreas',
      steps: [
        READY,
        ...sScore,
        { scrollIntoView: '#legend' },
        setMinimumAt(62),
        ...clusters,
        { scrollIntoView: '#legend' },
      ],
      shot: { mode: 'element', selector: '#legend', padding: 6 },
      cursor: onLegendRow('Beta'),
      settle,
    },
    {
      id: 'filtering-window-gene-range-active',
      topic: 'filtering',
      name: 'window-gene-range-active',
      describes:
        'The whole window colored by the gene Ins1 with the Minimum raised '
        + 'to 1.23, so only the cells at or above it are drawn, and the '
        + 'Filters block reading Showing 329 of 3,696 cells above the row '
        + 'Ins1: from 1.23.',
      dataset: 'pancreas',
      steps: [
        READY,
        { closeSection: '#session-section' }, { closeSection: '#state-section' },
        ...ins1,
        { scrollIntoView: '#legend' },
        setMinimumAt(3),
        { scrollIntoView: '#active-filters-container' },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      settle,
    },

    // ------------------------------------------------- fields, coloring, legends
    {
      id: 'fields-selector-rows',
      topic: 'web_app',
      name: 'field-selectors-three-routes',
      describes:
        'The Color by heading with its (i), above the three field selectors '
        + 'stacked in order — Categorical fields holding clusters, Numeric '
        + 'fields holding None, and an empty Gene expression search box — the '
        + 'Categorical fields row followed by five small icon buttons, the '
        + 'Numeric fields row by five and the gene row by four, with the '
        + 'pointer pressing the first selector.',
      dataset: 'pancreas',
      steps: [READY, ...clusters, { scrollIntoView: '#color-by-controls' }],
      shot: {
        mode: 'region',
        selectors: ['#color-by-controls .control-group-header', '#gene-expression-row'],
        padding: 10,
      },
      cursor: { on: '#categorical-field', at: 'right', dx: -18, state: 'press' },
      settle,
    },
    {
      id: 'fields-legend-categorical',
      topic: 'web_app',
      name: 'legend-categorical-clusters',
      describes:
        'The categorical legend for clusters: Show all, Hide all and Palette'
        + ' above eight rows, each holding a checkbox, a color swatch and a '
        + 'label; the Ductal row, under the pointer, also shows its 916 cells, '
        + 'a rename pencil and a delete bin.',
      dataset: 'pancreas',
      steps: [READY, ...clusters, { scrollIntoView: '#legend' }],
      shot: { mode: 'element', selector: '#display-options-container', padding: 6 },
      cursor: onLegendRow('Ductal'),
      settle,
    },
    {
      id: 'fields-legend-continuous',
      topic: 'web_app',
      name: 'legend-continuous-sscore',
      describes:
        'The continuous legend for S_score: the Color scale (Viridis) bar '
        + 'with its two end values, Log color scale off and Rescale to range '
        + 'on, each with its (i), and below a rule the Visible range block '
        + 'with Live filtering on, Minimum and Maximum sliders, and Reset '
        + '(Filter appears only with Live filtering off).',
      dataset: 'pancreas',
      steps: [READY, ...sScore, { scrollIntoView: '#legend' }],
      shot: { mode: 'element', selector: '#legend', padding: 6 },
      settle,
    },
    {
      id: 'fields-colormap-menu',
      topic: 'web_app',
      name: 'legend-colormap-menu-open',
      describes:
        'The colormap list open under the S_score color bar: seven named '
        + 'gradients, Viridis, Plasma, Inferno, Magma, Cividis, Turbo and '
        + 'Twilight, with Viridis marked as the active one.',
      dataset: 'pancreas',
      steps: [
        READY,
        ...sScore,
        { scrollIntoView: '#legend' },
        { run: page => page.locator('#legend .colorbar-gradient').click() },
        { waitFor: '#legend .colormap-option' },
        { scrollIntoView: '#legend' },
      ],
      shot: { mode: 'region', selectors: ['#legend', '#legend .colormap-menu'], padding: 6 },
      settle,
    },
    {
      id: 'fields-gene-search-open',
      topic: 'web_app',
      name: 'gene-search-dropdown-open',
      describes:
        'The Gene expression search box holding the letters Rp with its list '
        + 'open below, naming the genes that contain them.',
      dataset: 'pancreas',
      steps: [
        READY,
        { waitForStable: '#gene-expression-search' },
        { scrollIntoView: '#gene-expression-row' },
        { fill: '#gene-expression-search', value: 'Rp' },
        { waitFor: '#gene-expression-dropdown .dropdown-item' },
      ],
      shot: {
        mode: 'region',
        selectors: ['label[for="gene-expression-search"]', '#gene-expression-row', '#gene-expression-dropdown'],
        padding: 8,
      },
      settle,
    },
    {
      id: 'fields-gene-search-no-match',
      topic: 'web_app',
      name: 'gene-search-no-match',
      describes:
        'The Gene expression list after typing a symbol this sample does '
        + 'not publish: No gene matches "CD19", a sentence saying it searched '
        + 'the 3,753 genes of this dataset named by its var index and that '
        + 'another var column (symbols) can name them instead, a Choose gene '
        + 'names… button, and a link Why a gene may be missing.',
      dataset: 'pancreas',
      steps: [
        READY,
        { waitForStable: '#gene-expression-search' },
        { scrollIntoView: '#gene-expression-row' },
        { fill: '#gene-expression-search', value: 'CD19' },
        { waitForText: '#gene-expression-dropdown', text: 'No gene matches' },
      ],
      shot: {
        mode: 'region',
        selectors: ['label[for="gene-expression-search"]', '#gene-expression-row', '#gene-expression-dropdown'],
        padding: 8,
      },
      settle,
    },
    {
      id: 'fields-window-gene-coloring',
      topic: 'web_app',
      name: 'window-color-by-gene-ins1',
      describes:
        'The whole window colored by expression of the gene Ins1 on a log '
        + 'color scale (Viridis) from 1 to 1,260: the beta-cell arm at the '
        + 'upper right bright, the other cells that have the gene dark, the '
        + 'cells with none gray, and the continuous legend in the sidebar.',
      dataset: 'pancreas',
      steps: [READY, { closeSection: '#session-section' }, { closeSection: '#state-section' }, ...ins1, { scrollIntoView: '#legend' }, NOTIFICATIONS_DRAINED],
      shot: { mode: 'window' },
      settle,
    },
    {
      id: 'fields-window-centroids',
      topic: 'web_app',
      name: 'window-centroids-and-labels',
      describes:
        'The Pancreas embedding colored by clusters with Show centroids and '
        + 'Show labels both ticked, so each cluster carries a marker at its '
        + 'center with its category name printed on it.',
      dataset: 'pancreas',
      steps: [
        READY,
        { closeSection: '#session-section' }, { closeSection: '#state-section' },
        ...clusters,
        { scrollIntoView: '#centroid-controls' },
        { run: page => page.check('#toggle-centroid-points') },
        { run: page => page.check('#toggle-centroid-labels') },
        { wait: 1200 },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      settle,
    },

    // ------------------------------------------------------- core interactions
    {
      id: 'core-navigation-orbit',
      topic: 'web_app',
      name: 'navigation-controls-orbit',
      describes:
        'The Navigation block with Mode set to Orbit and the pointer pressing '
        + 'the select: a Keyboard speed slider, Google Earth-style drag and Show '
        + 'orbit anchor.',
      dataset: 'pancreas',
      steps: [
        READY,
        // Alone, so the whole block fits above the sidebar's bottom edge.
        onlySections('#navigation-section'),
        { scrollIntoView: '#navigation-controls' },
        { select: '#navigation-mode', value: 'orbit' },
        { waitFor: '#orbit-controls' },
      ],
      shot: { mode: 'element', selector: '#navigation-controls', padding: 6 },
      cursor: { on: '#navigation-mode', at: 'right', dx: -18, state: 'press' },
      settle,
    },
    {
      id: 'core-navigation-planar',
      topic: 'web_app',
      name: 'navigation-controls-planar',
      describes:
        'The Navigation block with Mode set to Planar: a Keyboard speed slider,'
        + ' Zoom to cursor and Invert axes.',
      dataset: 'pancreas',
      steps: [
        READY,
        // Alone, so the whole block fits above the sidebar's bottom edge.
        onlySections('#navigation-section'),
        { scrollIntoView: '#navigation-controls' },
        { select: '#navigation-mode', value: 'planar' },
        { waitFor: '#planar-controls' },
      ],
      shot: { mode: 'element', selector: '#navigation-controls', padding: 6 },
      settle,
    },
    {
      id: 'core-navigation-freefly',
      topic: 'web_app',
      name: 'navigation-controls-freefly',
      describes:
        'The Navigation block with Mode set to Free-fly: Look sensitivity and '
        + 'Move speed sliders with their readouts, Invert look axes and '
        + 'Projectile shooting, and Capture pointer with its (i).',
      dataset: 'pancreas',
      steps: [
        READY,
        // Alone, so the whole block fits above the sidebar's bottom edge.
        onlySections('#navigation-section'),
        { scrollIntoView: '#navigation-controls' },
        { select: '#navigation-mode', value: 'free' },
        { waitFor: '#freefly-controls' },
      ],
      shot: { mode: 'element', selector: '#navigation-controls', padding: 6 },
      settle,
    },
    {
      id: 'core-window-dimension-3d',
      topic: 'web_app',
      name: 'window-dimension-3d',
      describes:
        'The whole window showing the Pancreas 3D embedding, its cells lit and '
        + 'seen at an angle: in the sidebar the line Map stands on 3D and '
        + 'Navigation\'s Mode on Orbit.',
      dataset: 'pancreas',
      viewport: { width: 1440, height: 1080 },
      steps: [READY, ...clusters, showMap(3), ...MAP_AND_NAVIGATION, NOTIFICATIONS_DRAINED],
      shot: { mode: 'window' },
      settle,
    },
    {
      id: 'core-window-dimension-2d',
      topic: 'web_app',
      name: 'window-dimension-2d',
      describes:
        'The same window after 2D was pressed in the line Map, with the '
        + 'pointer on it: the cells now lie on a plane seen face-on, as flat '
        + 'dots over a dotted backdrop, and Navigation\'s Mode has followed to '
        + 'Planar.',
      dataset: 'pancreas',
      viewport: { width: 1440, height: 1080 },
      steps: [
        READY,
        ...clusters,
        showMap(3),
        showMap(2),
        ...MAP_AND_NAVIGATION,
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      cursor: { on: '#map-2d', state: 'press' },
      settle,
    },
    {
      id: 'core-window-dimension-1d',
      topic: 'web_app',
      name: 'window-dimension-1d',
      describes:
        'The same window after UMAP · 1D was chosen in the picker of the line '
        + 'Map: the cells are spread along one axis, and Navigation\'s Mode '
        + 'reads Planar.',
      dataset: 'pancreas',
      viewport: { width: 1440, height: 1080 },
      steps: [
        READY,
        ...clusters,
        showMap(3),
        showMap(1),
        ...MAP_AND_NAVIGATION,
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      settle,
    },
    {
      id: 'core-render-mode-select',
      topic: 'web_app',
      name: 'render-mode-select',
      describes:
        'The Render mode select reading Points, ringed and with the pointer '
        + 'pressing it, above Shader quality, Point size and the Depth cues '
        + 'sliders (3D lighting, Atmospheric fog, Perspective size scaling).',
      dataset: 'pancreas',
      steps: [READY, { openSection: '#visualization-section' }, { scrollIntoView: '#render-mode' }],
      shot: {
        mode: 'region',
        selectors: ['label[for="render-mode"]', '#depth-controls'],
        padding: 8,
      },
      cursor: { on: '#render-mode', at: 'right', dx: -18, state: 'press' },
      settle,
    },
    {
      // Smoke animates by default, so a capture of it would never settle.
      // Animation speed 0 reads `Still`, and a still smoke view is not
      // redrawn at all once its noise exists (`needsContinuousFrames()` in the
      // web app's `smoke-renderer.js`): two consecutive frames are then the
      // same bytes, which is what the settle loop waits for. The ray-start
      // jitter is a fixed blue-noise tile, not a per-frame offset, so nothing
      // else moves.
      //
      // "Not redrawn" is also true *before* the noise exists: nothing is
      // drawn while it is generated (seconds at 128³), so two blank frames
      // agreed and the image shipped with an empty canvas. The renderer logs
      // each generation it starts and each it finishes ("Generating cloud
      // noise textures..." / "Cloud noise textures ready"); the capture waits
      // until every one it started has finished.
      id: 'core-window-smoke-cloud',
      topic: 'web_app',
      name: 'window-smoke-cloud',
      describes:
        'The whole window in Volumetric smoke cloud mode: the Pancreas cells '
        + 'drawn as a soft cloud tinted with the colors of their clusters, and '
        + 'the sidebar showing Render mode set to Volumetric smoke cloud (beta) '
        + 'with its Beta tag above the Smoke quality, Smoke shape, Smoke lighting'
        + ' and Performance controls, Animation speed at Still.',
      dataset: 'pancreas',
      steps: [
        READY,
        ...clusters,
        { openSection: '#visualization-section' },
        { run: page => {
          smokeNoise.started = 0;
          smokeNoise.ready = 0;
          page.on('console', message => {
            const text = message.text();
            if (text.includes('[SmokeRenderer] Generating cloud noise textures')) smokeNoise.started += 1;
            if (text.includes('[SmokeRenderer] Cloud noise textures ready')) smokeNoise.ready += 1;
          });
        } },
        { select: '#render-mode', value: 'smoke' },
        { waitFor: '#smoke-speed' },
        {
          run: async page => {
            const speed = page.locator('#smoke-speed');
            await speed.fill('0');
            await speed.dispatchEvent('input');
            await speed.blur();
          },
        },
        { waitForText: '#smoke-speed-display', text: 'Still' },
        { run: async page => {
          const deadline = Date.now() + 120_000;
          while (smokeNoise.started === 0 || smokeNoise.ready < smokeNoise.started) {
            if (Date.now() > deadline) {
              throw new Error(`smoke noise: ${smokeNoise.ready} of ${smokeNoise.started} generations finished in 120 s`);
            }
            await page.waitForEvent('console', { timeout: 120_000 }).catch(() => {});
          }
        } },
        { scrollIntoView: '#smoke-controls' },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      settle: { attempts: 40, gapMs: 250 },
    },

    // Density ink: the fifth Shader quality. The Ink strength row shows under
    // it while it is chosen, and the Mix row too while the view is colored by
    // a continuous field; strength and mix are the viewer's, one for every
    // view, so each look is its own window.
    densityInk({
      id: 'core-window-density-ink',
      name: 'window-density-ink',
      describes:
        'The whole window in Density ink: the Suo atlas in 2D, colored by '
        + 'cell type, drawn as ink that adds up where cells crowd, each '
        + 'type\'s ink its color, and the sidebar showing Shader quality at '
        + 'Density ink with the Ink strength slider at 1.00× below it.',
      field: { source: 'obs', key: 'cell_type' },
    }),
    densityInk({
      id: 'core-window-density-ink-dark',
      name: 'window-density-ink-dark',
      describes:
        'The same window in the dark theme: the cell types\' ink glows '
        + 'where the cells crowd on the dark background, and the sidebar '
        + 'shows Shader quality at Density ink with Ink strength at 1.00×.',
      field: { source: 'obs', key: 'cell_type' },
      theme: 'dark',
    }),
    densityInk({
      id: 'core-window-density-ink-mix-values',
      name: 'window-density-ink-mix-values',
      describes:
        'Density ink on the gene CD14 (Gray for zero on, colors spanned '
        + 'over 1 to 26) with Mix at Values: where cells overlap their '
        + 'expression is averaged and the average colored, so every color is '
        + 'on the viridis map; the sidebar shows Ink strength and the Mix '
        + 'select at Values.',
      field: { source: 'var', key: 'CD14' },
      mix: 'values',
    }),
    densityInk({
      id: 'core-window-density-ink-mix-colors',
      name: 'window-density-ink-mix-colors',
      describes:
        'The same CD14 view with Mix at Colors: the cells\' own colors '
        + 'are mixed where they overlap, so where purple and yellow cells '
        + 'crowd the ink is a gray-green no cell has; the sidebar shows the '
        + 'Mix select at Colors.',
      field: { source: 'var', key: 'CD14' },
      mix: 'colors',
    }),
    densityInk({
      id: 'core-window-density-ink-strength-low',
      name: 'window-density-ink-strength-low',
      describes:
        'Density ink on cell type with Ink strength at its lowest, 0.25×: '
        + 'the ink is pale and only the most crowded places are dark.',
      field: { source: 'obs', key: 'cell_type' },
      strength: { position: 0, reads: '0.25×' },
    }),
    densityInk({
      id: 'core-window-density-ink-strength-high',
      name: 'window-density-ink-strength-high',
      describes:
        'Density ink on cell type with Ink strength at its highest, 4.00×: '
        + 'every cell is darker and the crowds saturate.',
      field: { source: 'obs', key: 'cell_type' },
      strength: { position: 100, reads: '4.00×' },
    }),

    // ------------------------------------------------------------- orientation
    {
      id: 'orientation-window-map',
      topic: 'web_app',
      name: 'window-orientation-map',
      describes:
        'The whole application window with the Pancreas sample loaded, the '
        + 'sidebar showing Coloring & filtering with the embedding colored by '
        + 'clusters, and the eight-row legend beside the matching colors on the '
        + 'canvas.',
      dataset: 'pancreas',
      steps: [READY, { closeSection: '#session-section' }, { closeSection: '#state-section' }, ...clusters, { scrollIntoView: '#legend' }, NOTIFICATIONS_DRAINED],
      shot: { mode: 'window' },
      settle,
    },

    // ------------------------------------------------------------ accessibility
    // The Keyboard Shortcuts accordion is the app's own authoritative shortcut
    // list (drawn from `ui/onboarding/shortcut-table.js`, as the generated
    // keyboard-shortcuts page is). Capturing the whole `<details>` keeps its
    // summary in frame, so the reader can see which panel to open, and the
    // sections that are open on first load are collapsed. Its seven groups
    // stand 1,242 px tall, so the window is a taller desktop one: an element
    // crop has to fit the viewport whole.
    //
    // `#shortcuts-section` carries no `data-state-serializer-skip`, so its
    // open/closed state is part of the session UI inventory
    // (`state-serializer/ui-controls.js`) and the built-in sample's published
    // starting state re-closes it. Opening before that lands produces a capture
    // of the collapsed summary and nothing else, so the state has to be waited
    // for first and the panel checked afterwards.
    {
      id: 'accessibility-panel-keyboard-shortcuts',
      topic: 'web_app',
      name: 'keyboard-shortcuts',
      describes:
        'The Keyboard shortcuts panel open in the Cellucid sidebar, one row '
        + 'for each key, in eight groups with an (i) each: General (R, F, H, '
        + '1 2 3, O P G, the arrows to the next or previous panel, ?, Ctrl+K '
        + 'to find, / for the chat, Ctrl+Z to undo the last step, '
        + 'Shift+Ctrl+Z or Ctrl+Y to redo, Esc), Navigation (W A S D and '
        + 'Shift), Zoom (= ] and - [), Free-fly (E Q and Esc), Selection (Alt '
        + 'with a click or a drag, Shift+Alt to add, Ctrl+Alt to subtract, '
        + 'the keys of a box, Esc, and X to clear highlights), History list, '
        + 'Categories, groups and genes, and Moving by keys.',
      dataset: 'pancreas',
      viewport: { width: 1440, height: 1600 },
      steps: [
        READY,
        onlySections('#shortcuts-section'),
        { scrollIntoView: '#shortcuts-section' },
        { run: async page => {
          const open = await page.evaluate(
            () => document.querySelector('#shortcuts-section')?.open ?? null
          );
          if (open !== true) {
            throw new Error(
              '#shortcuts-section closed again after it was opened; something '
              + 'restored the serialized accordion state after this step.'
            );
          }
        } },
      ],
      shot: { mode: 'element', selector: '#shortcuts-section', padding: 6 },
      settle,
    },
  ];
}

// ---------------------------------------------------------------------------
// Community annotation and sessions.
//
// The annotation feature is the only documented surface that signs in to a
// third party. Every scenario below reaches it through the synthetic Worker in
// `./community-annotation-mock.mjs`, installed in `setup` before navigation, so
// the screens are the product's real screens while no account is used and no
// repository is written to. The vote tallies and the consensus arithmetic in
// these images are computed by the application from the mocked annotator files
// on a real Pull — they are not drawn by this tool.
//
// Dataset: `pancreas`, annotatable column `clusters`, target category `Beta`.
// ---------------------------------------------------------------------------

/** @returns {Array<Object>} */
function buildAnnotationAndSessionScenarios() {
  const READY = PANCREAS_READY;

  // The State section and the history of the dataset shown
  // (`app/history/dataset-history.js`, published as `window._cellucidHistories`
  // once the dataset's first history starts). Steps are taken through the
  // page's own dispatcher, as a person's controls take them.
  const CELL_TYPE = { source: 'obs', key: 'cell_type' };
  const HISTORY_READY = {
    run: page => page.waitForFunction(() => window._cellucidHistories?.current()?.active != null),
  };
  const HISTORY_MOVE = move => ({
    run: page => page.evaluate(async how => {
      await window._cellucidHistories.current()[how]();
    }, move),
  });
  // The branch graph's step rows (`ui/modules/state/graph.js`), the opening
  // included: it is virtualised, but a short history draws every row. The
  // history is waited for first (`history.idle()`: no step being dispatched
  // or recorded), then for the panel to have drawn it: the rows, and the
  // status line under the recording switch, drawn in the same frame, counting
  // the steps after the opening ("3 steps"). Counting the rows alone let a
  // crop of the State section be measured before the panel had finished
  // drawing (`sessions-save-restore-01-session-controls` failed with
  // "#state-section moved while the image settled", 277 px tall, then 259).
  const STEP_ROWS = count => ({
    run: async page => {
      await page.evaluate(() => window._cellucidHistories.current().idle());
      await page.waitForFunction(
        n => document.querySelectorAll('#history-graph .hg-row[data-kind="step"]').length === n
          && document.getElementById('history-status')?.textContent
            === `${n - 1} ${n - 1 === 1 ? 'step' : 'steps'}`,
        count
      );
    },
  });
  // The State panel's way to a session file, as a person takes it (the web
  // repository's `tests/browser/helpers/session-buttons.mjs`): Save… › Save
  // file downloads one; Open… › Open a session file… opens the file chooser.
  const clickSaveSession = async page => {
    await page.click('#history-share-btn');
    await page.waitForSelector('#history-share-dialog', { state: 'visible' });
    await page.click('#history-share-save');
  };
  const clickLoadSession = async page => {
    await page.click('#history-load-btn');
    await page.waitForSelector('#saved-states-dialog', { state: 'visible' });
    await page.click('#load-state-btn');
  };
  // The State scenarios scroll to the section, open by default, and leave
  // the sidebar as a person finds it. (Opening or closing a section is no
  // step of the history unless History settings › Panels and theme is on.)
  const STATE_OPEN = [
    READY,
    HISTORY_READY,
    NOTIFICATIONS_DRAINED,
    { scrollIntoView: '#state-section' },
  ];
  const SHOW_STATE = { scrollIntoView: '#state-section' };
  // The History block at the top of the sidebar, so what opens below it (a
  // step's details, the ⋯ menu) is inside the viewport an element crop is
  // clamped to.
  // The history's rows at the top, with the padding of a crop above them: a scroll later closes an open menu.
  const HISTORY_AT_TOP = {
    run: page => page.evaluate(() => {
      const block = document.querySelector('#history-block');
      block.style.scrollMargin = '8px';
      block.scrollIntoView({ block: 'start' });
      block.style.scrollMargin = '';
    }),
  };
  const FIRST_STEPS = [
    { act: 'filter.category.visibility', params: { field: CELL_TYPE, categories: ['Ductal'], visible: false } },
    { act: 'filter.category.cell-count', params: { field: CELL_TYPE, category: 'Beta', count: 300, seed: 0 } },
    { act: 'color.by', params: { field: { source: 'obs', key: 'clusters_coarse' } } },
  ];
  const CA = '#community-annotation-section';
  const PANEL = '#community-annotation-controls';
  const MODAL = '.community-annotation-dialog:not(.community-annotation-details-dialog) .community-annotation-modal';
  const DETAIL = '.community-annotation-voting-detail';

  // Collapsing the sections that are open on first load is what keeps the
  // annotation accordion inside the 1000 px viewport; an element crop is
  // clamped to the viewport, so a panel scrolled out of it crops to nothing.
  const openPanel = [
    READY,
    onlySections(CA),
    { scrollIntoView: PANEL },
  ];

  /** Make `clusters` annotatable and pin the consensus rule under capture. */
  const annotate = (minAnnotators, threshold) => ({
    run: async page => {
      await page.evaluate(async ({ min, th }) => {
        const { getCommunityAnnotationSession } =
          await import('/assets/js/app/community-annotations/session.js');
        const session = getCommunityAnnotationSession();
        session.setFieldAnnotated('clusters', true);
        session.setAnnotatableConsensusSettings('clusters', {
          minAnnotators: min, threshold: th,
        });
      }, { min: minAnnotators, th: threshold });
    },
  });

  /** Pull, so the merged view is built by the product from the mocked files. */
  const pull = [
    { click: `${PANEL} button:has-text("GitHub sync")` },
    { waitFor: MODAL },
    { click: '.community-annotation-dialog:not(.community-annotation-details-dialog) button:has-text("Pull latest")' },
    { waitForText: '.community-annotation-dialog:not(.community-annotation-details-dialog)', text: 'Pulled latest annotations.' },
  ];

  const closeModal = [
    { click: '.community-annotation-dialog:not(.community-annotation-details-dialog) button.app-dialog-close' },
    { waitForHidden: MODAL },
  ];

  const selectClusters = [
    { openSection: '#coloring-filtering-section' },
    { waitForStable: '#categorical-field' },
    { select: '#categorical-field', label: 'clusters' },
    { waitFor: '#legend' },
  ];

  const votingOnBeta = [
    ...selectClusters,
    { click: '[aria-label="Vote on category Beta"]' },
    { waitFor: DETAIL },
  ];

  const mock = options => async ({ page }) => {
    const module = await import('./community-annotation-mock.mjs');
    await module.installGitHubMock({ page, ...options });
  };

  /** The four renderer controls, set to values no default holds. */
  const RENDERER_CHANGES = [
    { select: '#hp-shader-quality', value: 'light' },
    { run: async page => {
      // Adaptive LOD gates the forced-level slider, so it is enabled first.
      await page.setChecked('#hp-lod-enabled', true);
      await page.fill('#hp-lod-force', '4');
      await page.dispatchEvent('#hp-lod-force', 'input');
      await page.setChecked('#hp-frustum-culling', true);
    } },
  ];

  /**
   * Save the current state to a file, reload the application so every control
   * returns to its default, then restore that file through the real Load
   * picker. One scenario, one context: a bundle saved here is not visible to
   * any other scenario.
   */
  //
  // The reload starts the application over, so it is waited for exactly as a
  // fresh scenario is: `PANCREAS_READY` (the sample's own default session has
  // been applied — otherwise "Session fully restored." below can match *that*
  // restore instead of this one) and `NOTIFICATIONS_DRAINED`. With
  // `holdNotifications`, the restore's own notifications are kept on screen
  // for a crop of them; see `holdNotificationTimers`.
  const saveThenRestore = ({ holdNotifications = false } = {}) => ({
    run: async page => {
      const download = page.waitForEvent('download');
      await clickSaveSession(page);
      const file = await download;
      // Saved under the name the page gave it: the loaded history's toast
      // names the file it came from, and Playwright's own download path is a
      // fresh UUID each run.
      const { mkdtemp } = await import('node:fs/promises');
      const { tmpdir } = await import('node:os');
      const { join } = await import('node:path');
      const saved = join(await mkdtemp(join(tmpdir(), 'cellucid-docs-')), file.suggestedFilename());
      await file.saveAs(saved);
      await page.reload({ waitUntil: 'domcontentloaded' });
      await PANCREAS_READY.run(page);
      // What was kept in this browser before the reload may make the dataset
      // opened again offer to continue it (a notification with no timer, so
      // the center never drains while it stands). A person loading a file
      // declines it; the scenario does the same. Whether it is offered is the
      // page's own rule (`offerContinue` in `history/autosave.js`: steps,
      // conversations, notes or a paused draft kept, and not declined
      // before), which the saved-state listing does not expose whole; a guess
      // from the listing's step count is not that rule. Two scenarios timed
      // out in `NOTIFICATIONS_DRAINED` here, a notification with no timer
      // standing. So the offer itself is waited for: it is made as the
      // history starts (`begin` in `history/dataset-history.js`, before
      // startup is ready), while the startup's own notifications are still
      // up, so the center empties only once the offer is declined or when
      // none was made.
      await HISTORY_READY.run(page);
      const startFresh = page.locator('#notification-center button', { hasText: 'Start fresh' });
      await page.waitForFunction(() => {
        const center = document.querySelector('#notification-center');
        return center?.childElementCount === 0
          || [...(center?.querySelectorAll('button') ?? [])].some(button => button.textContent.trim() === 'Start fresh');
      }, undefined, { timeout: 60_000 });
      if (await startFresh.count() > 0) {
        await startFresh.click();
        // The pointer is left over the stack by that click, and while it is
        // there the stack keeps the declined card's place as an empty spacer
        // (`_retire` in `notification-center.js`), so the center never
        // empties until the pointer leaves it, as a person's does.
        await page.mouse.move(0, 0);
      }
      await NOTIFICATIONS_DRAINED.run(page);
      if (holdNotifications) await holdNotificationTimers(page);
      const chooser = page.waitForEvent('filechooser');
      await clickLoadSession(page);
      await (await chooser).setFiles(saved);
      // A completed restore that added histories beside the person's ends in
      // one notice (`SessionSerializer._restore`): titled `Loaded "…" beside
      // yours`, reading "Session fully restored.", with Undo.
      await page.waitForFunction(() => {
        const text = document.querySelector('#notification-center')?.textContent ?? '';
        return text.includes('Session fully restored.') && text.includes('beside yours');
      });
    },
  });

  const mockUsers = async which => {
    const module = await import('./community-annotation-mock.mjs');
    return module[which]();
  };

  return [
    // ------------------------------------------------ 1. the entry point
    {
      id: 'annotation-lifecycle-01-disconnected',
      topic: 'community_annotation',
      name: 'lifecycle-01-disconnected',
      describes:
        'The Community annotation panel before any repository is connected: '
        + 'Repository with its (i), the line Not connected. and a Connect repo '
        + 'button, with the pointer on that button.',
      dataset: 'pancreas',
      setup: mock({ signedIn: false, bindRepo: false }),
      steps: openPanel,
      shot: { mode: 'element', selector: PANEL, padding: 10 },
      cursor: { on: `${PANEL} button:has-text("Connect repo")`, at: 'center', state: 'hover' },
    },

    // ------------------------------------------- 2. wizard step 1, sign in
    {
      id: 'annotation-lifecycle-02-signin',
      topic: 'community_annotation',
      name: 'lifecycle-02-signin',
      describes:
        'Step 1 of 4 of the GitHub sync wizard: a header showing the dataset '
        + 'with GitHub and Repo both not connected, the four steps Sign in, '
        + 'Install app, Choose repository and Sync with Sign in current, the line '
        + '"Cellucid gets no repository access until you install its GitHub App '
        + 'on repositories you choose.", and a Continue with GitHub button.',
      dataset: 'pancreas',
      setup: mock({ signedIn: false, bindRepo: false }),
      steps: [
        ...openPanel,
        { click: `${PANEL} button:has-text("Connect repo")` },
        { waitFor: MODAL },
        { waitForText: MODAL, text: 'Step 1 of 4' },
      ],
      shot: { mode: 'element', selector: MODAL, padding: 0 },
      cursor: {
        on: '.community-annotation-dialog:not(.community-annotation-details-dialog) button:has-text("Continue with GitHub")',
        at: 'center', state: 'hover',
      },
    },

    // -------------------------------------- 3. wizard step 2, install app
    {
      id: 'annotation-lifecycle-03-install-app',
      topic: 'community_annotation',
      name: 'lifecycle-03-install-app',
      describes:
        'Step 2 of 4 of the GitHub sync wizard, Install app: the header shows '
        + 'the dataset, the signed-in GitHub account and Repo not connected; '
        + 'the line "Add repo opens GitHub to choose repositories; then '
        + 'Reload.", Add repo (under the pointer) and Reload, three repository '
        + 'cards marked Public or Private, and "Showing 1–3 of 3 '
        + 'repositories. Page 1 of 1."',
      dataset: 'pancreas',
      setup: mock({ bindRepo: false }),
      steps: [
        ...openPanel,
        { click: `${PANEL} button:has-text("Connect repo"), ${PANEL} button:has-text("Choose repo"), ${PANEL} button:has-text("GitHub sync")` },
        { waitFor: MODAL },
        { waitFor: '.community-annotation-repo-card' },
      ],
      shot: { mode: 'element', selector: MODAL, padding: 0 },
      cursor: {
        on: '.community-annotation-dialog:not(.community-annotation-details-dialog) button:has-text("Add repo")',
        at: 'center', state: 'hover',
      },
    },

    // ---------------------------- 4. wizard step 3, no repository matches
    {
      id: 'annotation-state-no-repository-matches-filter',
      topic: 'community_annotation',
      name: 'state-no-repository-matches-filter',
      describes:
        'Step 3 of 4 of the GitHub sync wizard, Choose repository, with a '
        + 'filter typed that matches no repository and the line No repositories '
        + 'match this filter. under it.',
      dataset: 'pancreas',
      setup: mock({ bindRepo: false, repoCount: 240 }),
      steps: [
        ...openPanel,
        { click: `${PANEL} button:has-text("Connect repo"), ${PANEL} button:has-text("Choose repo"), ${PANEL} button:has-text("GitHub sync")` },
        { waitFor: '.community-annotation-repo-card' },
        { click: '.community-annotation-wizard-next' },
        { waitFor: '[aria-label="Selectable annotation repositories"]' },
        { fill: '[aria-label="Filter repositories"]', value: 'no-such-repository' },
        { waitForText: MODAL, text: 'No repositories match this filter.' },
      ],
      shot: { mode: 'element', selector: MODAL, padding: 0 },
    },

    // ------------------------------------------ 5. wizard step 4, sync
    {
      id: 'annotation-lifecycle-05-sync',
      topic: 'community_annotation',
      name: 'lifecycle-05-sync',
      describes:
        'Step 4 of 4 of the GitHub sync wizard, Sync: the dataset, GitHub '
        + 'account and repository in the header, the line "Pull fetches the '
        + 'latest votes; Publish writes them for everyone.", Pull latest and '
        + 'Publish, an Auto pull checkbox with its interval, and the status line '
        + '"Pulled latest annotations."',
      dataset: 'pancreas',
      setup: async ({ page }) => {
        const module = await import('./community-annotation-mock.mjs');
        await module.installGitHubMock({
          page, users: module.usersConsensus(), config: module.configDocument(),
        });
      },
      steps: [...openPanel, ...pull],
      shot: { mode: 'element', selector: MODAL, padding: 0 },
    },

    // ------------------------------------------ 6. connected status panel
    {
      id: 'annotation-lifecycle-06-connected-status',
      topic: 'community_annotation',
      name: 'lifecycle-06-connected-status',
      describes:
        'The connected Community annotation panel: GitHub sync with the '
        + 'Dataset, GitHub and Repo rows and a GitHub sync… button, a Profile '
        + 'block naming the signed-in user with Edit and Clear, and the '
        + 'collapsed Annotated columns, Consensus column and Snapshot and '
        + 'cache groups.',
      dataset: 'pancreas',
      setup: async ({ page }) => {
        const module = await import('./community-annotation-mock.mjs');
        await module.installGitHubMock({
          page, users: module.usersConsensus(), config: module.configDocument(),
        });
      },
      steps: [...openPanel, ...pull, ...closeModal],
      shot: { mode: 'element', selector: PANEL, padding: 10 },
    },

    // ------------------------------------------- 7. MANAGE ANNOTATION
    {
      id: 'annotation-lifecycle-07-manage-annotation',
      topic: 'community_annotation',
      name: 'lifecycle-07-manage-annotation',
      describes:
        'Annotated columns open in the Community annotation panel: the '
        + 'Categorical fields picker on the voting column clusters with Add, Remove '
        + 'and Close, and its consensus settings with a Threshold slider and a '
        + 'Min annotators field.',
      dataset: 'pancreas',
      setup: async ({ page }) => {
        const module = await import('./community-annotation-mock.mjs');
        await module.installGitHubMock({
          page, users: module.usersConsensus(), config: module.configDocument(),
        });
      },
      steps: [
        ...openPanel, ...pull, ...closeModal,
        annotate(3, 0.5),
        { click: `${PANEL} .disclosure-header:has-text("Annotated columns")` },
        // The consensus settings belong to whichever column is chosen in the
        // picker, so they do not appear until one is chosen.
        { waitForStable: `${PANEL} select[id^="community-annotation-categorical-obs"]` },
        { select: `${PANEL} select[id^="community-annotation-categorical-obs"]`, label: 'clusters' },
        { waitForText: PANEL, text: 'Min annotators' },
        // The open group makes the panel taller than the window, so the
        // crop is the group itself, down to the next group's header.
        { scrollIntoView: `${PANEL} .disclosure-header:has-text("Consensus column")` },
      ],
      shot: {
        mode: 'region',
        // The group's whole box (its header row carries the (i) beside the
        // header), down to the next group's header row.
        selectors: [
          `${PANEL} .disclosure:has(> .disclosure-header-row .disclosure-header:has-text("Annotated columns"))`,
          `${PANEL} .disclosure-header-row:has(.disclosure-header:has-text("Consensus column"))`,
        ],
        padding: 10,
      },
    },

    // ------------------------------------------------ 8. the votable badge
    {
      id: 'annotation-lifecycle-08-votable-badge',
      topic: 'community_annotation',
      name: 'lifecycle-08-votable-badge',
      describes:
        'The Categorical fields select holding clusters, the word voting '
        + 'beside its label, which marks a column open for voting, and the legend '
        + 'beneath it: each category with its consensus label (Beta cell '
        + 'under Beta, a dash under the others) and its up and down vote '
        + 'counts.',
      dataset: 'pancreas',
      setup: async ({ page }) => {
        const module = await import('./community-annotation-mock.mjs');
        await module.installGitHubMock({
          page, users: module.usersConsensus(), config: module.configDocument(),
        });
      },
      steps: [
        ...openPanel, ...pull, ...closeModal,
        annotate(3, 0.5),
        ...selectClusters,
      ],
      shot: { mode: 'region', selectors: ['#color-by-controls .control-group-header', '#categorical-field', '#legend'], padding: 8 },
    },

    // -------------------------------------------------- 9. Pending
    {
      id: 'annotation-lifecycle-09-pending',
      topic: 'community_annotation',
      name: 'lifecycle-09-pending',
      describes:
        'The voting view for the Beta cluster with a banner reading "Pending '
        + '(1 voter)", one suggestion card (Beta cell, its ontology id, marker '
        + 'and evidence, one upvote), and the New suggestion form below.',
      dataset: 'pancreas',
      setup: async ({ page }) => {
        const module = await import('./community-annotation-mock.mjs');
        await module.installGitHubMock({
          page,
          users: module.usersPending(),
          config: module.configDocument({ minAnnotators: 3 }),
        });
      },
      steps: [
        ...openPanel, ...pull, ...closeModal,
        annotate(3, 0.5),
        ...votingOnBeta,
      ],
      shot: { mode: 'element', selector: DETAIL, padding: 0 },
    },

    // ------------------------------------------------- 11. Consensus
    {
      id: 'annotation-lifecycle-11-consensus',
      topic: 'community_annotation',
      name: 'lifecycle-11-consensus',
      describes:
        'The voting view for the Beta cluster with a banner reading '
        + '"Consensus: "Beta cell" (100% • 4 voters)", the suggestion card with '
        + 'its ontology id, marker, evidence and four upvotes, and the New '
        + 'suggestion form below.',
      dataset: 'pancreas',
      setup: async ({ page }) => {
        const module = await import('./community-annotation-mock.mjs');
        await module.installGitHubMock({
          page,
          users: module.usersConsensus(),
          config: module.configDocument({ minAnnotators: 3 }),
        });
      },
      steps: [
        ...openPanel, ...pull, ...closeModal,
        annotate(3, 0.5),
        ...votingOnBeta,
      ],
      shot: { mode: 'element', selector: DETAIL, padding: 0 },
    },

    // -------------------------------------------------- 12. Disputed
    {
      id: 'annotation-lifecycle-12-disputed',
      topic: 'community_annotation',
      name: 'lifecycle-12-disputed',
      describes:
        'The voting view for the Beta cluster with a banner reading '
        + '"Disputed: "Beta (immature), Beta cell" (0% • 4 voters)", two '
        + 'suggestion cards each at net 0 with two upvotes and two downvotes, '
        + 'and the New suggestion form below.',
      dataset: 'pancreas',
      setup: async ({ page }) => {
        const module = await import('./community-annotation-mock.mjs');
        await module.installGitHubMock({
          page,
          users: module.usersDisputed(),
          config: module.configDocument({ minAnnotators: 3 }),
        });
      },
      steps: [
        ...openPanel, ...pull, ...closeModal,
        annotate(3, 0.5),
        ...votingOnBeta,
      ],
      shot: { mode: 'element', selector: DETAIL, padding: 0 },
    },

    // ------------------------------------------ 10. casting a vote (hover)
    {
      id: 'annotation-lifecycle-10-vote',
      topic: 'community_annotation',
      name: 'lifecycle-10-vote',
      describes:
        'One suggestion card showing its label, net score, ontology, marker '
        + 'and evidence lines, its up and down vote buttons, the proposer '
        + 'attribution and the comment box, with the pointer on the upvote '
        + 'button.',
      dataset: 'pancreas',
      setup: async ({ page }) => {
        const module = await import('./community-annotation-mock.mjs');
        await module.installGitHubMock({
          page,
          users: module.usersConsensus(),
          config: module.configDocument({ minAnnotators: 3 }),
        });
      },
      steps: [
        ...openPanel, ...pull, ...closeModal,
        annotate(3, 0.5),
        ...votingOnBeta,
      ],
      shot: {
        mode: 'element',
        selector: '.community-annotation-suggestion-card',
        padding: 8,
      },
      cursor: {
        on: '.community-annotation-suggestion-card .community-annotation-vote-btn',
        at: 'right', dx: -8, state: 'hover',
      },
    },

    // --------------------------------------------- 13. propose a suggestion
    {
      id: 'annotation-lifecycle-13-new-suggestion',
      topic: 'community_annotation',
      name: 'lifecycle-13-new-suggestion',
      describes:
        'The New suggestion form filled in with a label, an ontology id and '
        + 'marker genes, with Search CAP, Search ontology and Search markers '
        + 'buttons beside the fields and Add and Clear buttons below, and the '
        + 'pointer on Add.',
      dataset: 'pancreas',
      setup: async ({ page }) => {
        const module = await import('./community-annotation-mock.mjs');
        await module.installGitHubMock({
          page,
          users: module.usersConsensus(),
          config: module.configDocument({ minAnnotators: 3 }),
        });
      },
      steps: [
        ...openPanel, ...pull, ...closeModal,
        annotate(3, 0.5),
        ...votingOnBeta,
        // The form sits at the foot of the modal's own scroller, below the
        // suggestion list, so it has to be scrolled to before it is fillable.
        { scrollIntoView: '.community-annotation-dialog:not(.community-annotation-details-dialog) [placeholder="Label (required)"] >> nth=-1' },
        { fill: '.community-annotation-dialog:not(.community-annotation-details-dialog) [placeholder="Label (required)"] >> nth=-1', value: 'Delta cell' },
        { fill: '.community-annotation-dialog:not(.community-annotation-details-dialog) [placeholder="Ontology id (optional)"] >> nth=-1', value: 'CL:0000173' },
        { fill: '.community-annotation-dialog:not(.community-annotation-details-dialog) [placeholder="Marker genes (optional)"] >> nth=-1', value: 'Sst, Rbp4' },
        // The whole form, heading included, inside the modal's scroller.
        { run: page => page.locator('.community-annotation-new').last()
          .evaluate(element => element.scrollIntoView({ block: 'center' })) },
      ],
      shot: {
        mode: 'element',
        // The form's box, its heading "New suggestion" included: the heading
        // sits above the form, and a padding that reached it was trimmed back
        // at it as a neighbor's text.
        selector: '.community-annotation-dialog:not(.community-annotation-details-dialog) .control-box:has(> .community-annotation-new) >> nth=-1',
        padding: 8,
      },
      cursor: {
        on: '.community-annotation-new >> nth=-1 >> button:has-text("Add")',
        at: 'center', state: 'hover',
      },
    },

    // ---------------------------------------------------- 17. publish
    {
      id: 'annotation-lifecycle-17-publish',
      topic: 'community_annotation',
      name: 'lifecycle-17-publish',
      describes:
        'The same Sync step after Publish, its status line reading '
        + '"Published." under the Pull latest and Publish buttons.',
      dataset: 'pancreas',
      setup: async ({ page }) => {
        const module = await import('./community-annotation-mock.mjs');
        await module.installGitHubMock({
          page, users: module.usersConsensus(), config: module.configDocument(),
        });
      },
      steps: [
        ...openPanel, ...pull,
        { run: async page => {
          await page.evaluate(async () => {
            const { getCommunityAnnotationSession } =
              await import('/assets/js/app/community-annotations/session.js');
            getCommunityAnnotationSession().setProfile({
              username: 'ghid_4242', githubUserId: 4242, login: 'r-okafor',
              displayName: 'R. Okafor', title: 'Postdoc', orcid: '', linkedin: '',
            });
          });
        } },
        { click: '.community-annotation-dialog:not(.community-annotation-details-dialog) button:has-text("Publish")' },
        { waitForText: '.community-annotation-dialog:not(.community-annotation-details-dialog)', text: 'Published.' },
      ],
      shot: { mode: 'element', selector: MODAL, padding: 0 },
    },

    // ======================================================== sessions
    // A session bundle is a file, so these scenarios drive the real file
    // controls: `Save` produces a download, and `Load` opens a file
    // chooser that Playwright answers. The whole round trip runs inside one
    // scenario, because the tool gives each scenario a fresh browser context
    // and a bundle saved in one context is not visible to another.

    {
      id: 'sessions-save-restore-01-session-controls',
      topic: 'sessions_sharing',
      name: 'save-restore-01-session-controls',
      describes:
        'The State section with the Pancreatic endocrinogenesis sample open: '
        + 'Session with Save… and Open…, and the History with the recording '
        + 'switch, the branch shown and the graph of the steps taken so far, '
        + 'the step shown marked.',
      dataset: 'pancreas',
      steps: [...STATE_OPEN, ...FIRST_STEPS, STEP_ROWS(4), SHOW_STATE],
      shot: { mode: 'element', selector: '#state-section', padding: 8 },
    },

    {
      id: 'sessions-save-restore-02-save-state-action',
      topic: 'sessions_sharing',
      name: 'save-restore-02-save-state-action',
      describes:
        'The Session group of the State section with its (i), Save… and '
        + 'Open… side by side, and the pointer on Save….',
      dataset: 'pancreas',
      steps: [...STATE_OPEN, { scrollIntoView: '#session-state-controls' }],
      shot: { mode: 'element', selector: '#session-state-controls', padding: 10 },
      cursor: { on: '#history-share-btn', at: 'center', state: 'hover' },
    },

    // The State chapter (web_app/m_state_history): the history of the Pancreas
    // sample, made through the page's own actions, so the graph, the
    // branches and the dialogs show a real history.
    {
      id: 'state-history-step-details',
      topic: 'state_history',
      name: 'history-step-details',
      fixedTime: '2026-11-10T12:00:00Z',
      describes:
        'The History block of the State section after three steps, with the '
        + 'second step shown by a double-click: the line under the recording '
        + 'switch and the branch Main reads 3 steps · 1 undone, the step '
        + 'shown is marked in the graph, and its details, opened with ›, say '
        + 'who took it, when and on which branch, its code (keep_cells with '
        + 'the field, category, count and seed), what it changed (Filters) '
        + 'with What changed ›, Show this step’s view, Add note, and Shown, '
        + 'Branch here, Compare… and More….',
      dataset: 'pancreas',
      steps: [
        ...STATE_OPEN, ...FIRST_STEPS, STEP_ROWS(4),
        // A click only selects a row; a double-click shows its step, and its
        // › button opens the details under it.
        { run: page => page.dblclick('#history-graph .hg-row[data-key="s:s2"] .hg-line') },
        { waitFor: '#history-graph .hg-row[data-key="s:s2"][aria-current="step"]' },
        { click: '#history-graph .hg-row[data-key="s:s2"] .hg-details-btn' },
        { waitFor: '#history-graph .hg-row[data-key="s:s2"] .hg-details' },
        HISTORY_AT_TOP,
        { waitForStable: '#history-block', forMs: 1000 },
      ],
      shot: { mode: 'element', selector: '#history-block', padding: 8 },
    },
    {
      id: 'state-history-branches',
      topic: 'state_history',
      name: 'history-branches',
      describes:
        'The State section after two undos and a new step: the branch '
        + 'button reads Branch 1, and the branch picker under it shows the '
        + 'history button, Map, Main (starred as the main branch) and Branch '
        + '1 (from Hid Ductal, the branch shown), each with its ⋯ menu, and '
        + 'Branch from the step shown; below, the graph with Main folded into '
        + 'a stub where Branch 1 leaves it.',
      dataset: 'pancreas',
      steps: [
        ...STATE_OPEN, ...FIRST_STEPS, STEP_ROWS(4),
        HISTORY_MOVE('undo'), HISTORY_MOVE('undo'),
        { act: 'filter.category.visibility', params: { field: CELL_TYPE, categories: ['Alpha'], visible: false } },
        // The branch picker opens from the branch button beside the
        // recording switch.
        { click: '#history-branch-btn' },
        { waitFor: '#history-branches:not([hidden])' },
        // The picker pushes the graph down under the pointer; a row under it
        // shows its hover hint, which is not what this picture is of.
        { run: page => page.mouse.move(0, 0) },
        SHOW_STATE,
        { waitForStable: '#state-section', forMs: 1000 },
      ],
      shot: { mode: 'element', selector: '#state-section', padding: 8 },
    },
    {
      id: 'state-history-menu',
      topic: 'state_history',
      name: 'history-menu',
      describes:
        'The History block with its ⋯ menu open: Play as a tour, Compare '
        + 'two steps…, Branch map…, Recently deleted…, Copy pseudocode, Copy '
        + 'script, Save script (.py), Copy methods, Print report…, Save '
        + 'AnnData with this state…, Replay a saved history…, Start another '
        + 'history…, Show the state at… and Clear history, keep the state….',
      dataset: 'pancreas',
      steps: [
        ...STATE_OPEN, ...FIRST_STEPS, STEP_ROWS(4), HISTORY_AT_TOP,
        { click: '#history-menu-btn' },
        { waitFor: '#history-menu:not([hidden])' },
      ],
      shot: { mode: 'region', selectors: ['#history-block', '#history-menu'], padding: 8 },
    },
    {
      id: 'state-compare-two-steps',
      topic: 'state_history',
      name: 'compare-two-steps',
      describes:
        'The Compare two steps dialog: From and To each name a step, the line '
        + 'under them says the steps are on one line of steps and how many parts '
        + 'of the state differ, and each part that differs is listed with what '
        + 'changed.',
      dataset: 'pancreas',
      steps: [
        ...STATE_OPEN, ...FIRST_STEPS, STEP_ROWS(4),
        { click: '#history-menu-btn' },
        { click: '#history-menu [data-history-command="diff"]' },
        { waitForText: '#history-diff-status', text: 'of the state' },
        { waitForStable: '#history-diff-dialog', forMs: 1000 },
      ],
      shot: { mode: 'element', selector: '#history-diff-dialog', padding: 0 },
    },
    {
      id: 'state-saved-states-dialog',
      topic: 'state_history',
      name: 'saved-states-dialog',
      describes:
        'The Open dialog: under Saved in this browser, a state saved under '
        + 'the name "Without Ductal" and the autosave of the Pancreas '
        + 'history, named by its latest step "Color: clusters_coarse", '
        + 'each with its kind (Named, Auto), size, dataset and steps; Open '
        + 'and Replay here on the named state, Shown on the autosave, which is '
        + 'in use by this tab, and rename and delete buttons; and under From a '
        + 'file, Open a session file… and Replay a session file here….',
      dataset: 'pancreas',
      steps: [
        ...STATE_OPEN, ...FIRST_STEPS, STEP_ROWS(4),
        { run: async page => {
          await page.evaluate(async () => {
            const saved = window._cellucidHistories.savedStates;
            // The autosave writes a moment after each step; the named save is
            // taken once it holds every step.
            const deadline = Date.now() + 30_000;
            for (;;) {
              const list = await saved.list();
              if (list.some(entry => entry.kind === 'autosave' && entry.steps === 3)) break;
              if (Date.now() > deadline) throw new Error('The autosave did not write the three steps.');
              await new Promise(resolve => setTimeout(resolve, 100));
            }
            await saved.saveAs('Without Ductal');
          });
        } },
        { click: '#history-load-btn' },
        { run: page => page.waitForFunction(
          () => document.querySelectorAll('#saved-states-list .saved-state').length === 2
        ) },
        { waitForStable: '#saved-states-dialog', forMs: 1000 },
      ],
      shot: { mode: 'element', selector: '#saved-states-dialog', padding: 0 },
    },
    {
      id: 'state-report-dialog',
      topic: 'state_history',
      name: 'print-report-dialog',
      describes:
        'The Print report dialog: the ticked checkbox Pictures of the steps '
        + 'chosen, the steps of the history with the newest ticked, and Open '
        + 'report.',
      dataset: 'pancreas',
      steps: [
        ...STATE_OPEN, ...FIRST_STEPS, STEP_ROWS(4),
        { click: '#history-menu-btn' },
        { click: '#history-menu [data-history-command="report"]' },
        { waitFor: '#history-report-dialog[open]' },
        { waitForStable: '#history-report-dialog', forMs: 1000 },
      ],
      shot: { mode: 'element', selector: '#history-report-dialog', padding: 0 },
    },
    {
      id: 'state-continue-offer',
      topic: 'state_history',
      name: 'continue-offer',
      fixedTime: '2026-11-10T12:00:00Z',
      describes:
        'The notification Cellucid shows when a dataset whose history this '
        + 'browser kept is opened again: "Continue where you left off? Kept in '
        + 'this browser from … on this dataset: 3 steps.", with Continue and '
        + 'Start fresh.',
      dataset: 'pancreas',
      steps: [
        ...STATE_OPEN, ...FIRST_STEPS, STEP_ROWS(4),
        { run: async page => {
          await page.evaluate(async () => {
            const saved = window._cellucidHistories.savedStates;
            const deadline = Date.now() + 30_000;
            for (;;) {
              const list = await saved.list();
              if (list.some(entry => entry.kind === 'autosave' && entry.steps === 3)) break;
              if (Date.now() > deadline) throw new Error('The autosave did not write the three steps.');
              await new Promise(resolve => setTimeout(resolve, 100));
            }
          });
        } },
        // The same dataset opened again in this browser: its kept history
        // is offered, never put back by itself.
        { reload: true },
        READY,
        { run: page => page.waitForFunction(() => (
          document.querySelector('#notification-center')?.textContent
            ?.includes('Continue where you left off?') === true
        ), undefined, { timeout: 60_000 }) },
        // Only the offer stays (it has no timer); the opening's own
        // notifications expire around it.
        { run: page => page.waitForFunction(
          () => document.querySelector('#notification-center')?.childElementCount === 1,
          undefined, { timeout: 60_000 }
        ) },
        { waitForStable: '#notification-center', forMs: 1000 },
      ],
      shot: { mode: 'element', selector: '#notification-center', padding: 10 },
    },

    {
      id: 'sessions-renderer-controls-default',
      topic: 'sessions_sharing',
      name: 'save-restore-05-renderer-controls-default',
      describes:
        'The Cells and Performance controls at their defaults: Shader quality '
        + 'Full (lighting + fog), Point size, the Depth cues sliders, and under '
        + 'Performance Level of detail (LOD) and Frustum culling unchecked and '
        + 'Antialiasing checked.',
      dataset: 'pancreas',
      steps: [
        READY,
        { openSection: '#visualization-section' },
        { scrollIntoView: '#renderer-controls' },
      ],
      shot: { mode: 'region', selectors: ['#renderer-controls', '#render-performance-controls'], padding: 8 },
    },

    {
      id: 'sessions-renderer-controls-changed',
      topic: 'sessions_sharing',
      name: 'save-restore-06-renderer-controls-changed',
      describes:
        'The same controls changed: Shader quality Light, Level of detail '
        + '(LOD) checked with Force LOD level at 4, and Frustum culling '
        + 'checked.',
      dataset: 'pancreas',
      drawsFewerCells: true,
      steps: [
        READY,
        { openSection: '#visualization-section' },
        { scrollIntoView: '#renderer-controls' },
        ...RENDERER_CHANGES,
      ],
      shot: { mode: 'region', selectors: ['#renderer-controls', '#render-performance-controls'], padding: 8 },
    },

    {
      // The point of this image is that the four values below came back from a
      // file, not from the defaults the app starts at. The scenario therefore
      // changes them, saves, reloads the page, and restores — all in one
      // context, because the saved bundle only exists inside it.
      id: 'sessions-renderer-controls-restored',
      topic: 'sessions_sharing',
      name: 'save-restore-08-renderer-controls-restored',
      describes:
        'The same controls after a saved session was loaded into a fresh '
        + 'page: Shader quality Light, Level of detail (LOD) checked with Force '
        + 'LOD level 4, and Frustum culling checked, as they were saved.',
      dataset: 'pancreas',
      drawsFewerCells: true,
      steps: [
        READY,
        { openSection: '#visualization-section' },
        { scrollIntoView: '#renderer-controls' },
        ...RENDERER_CHANGES,
        saveThenRestore(),
        { openSection: '#visualization-section' },
        { scrollIntoView: '#renderer-controls' },
        { run: async page => {
          const state = await page.evaluate(() => ({
            quality: document.querySelector('#hp-shader-quality').value,
            lod: document.querySelector('#hp-lod-enabled').checked,
            force: document.querySelector('#hp-lod-force').value,
            frustum: document.querySelector('#hp-frustum-culling').checked,
          }));
          // Assert the claim the caption makes. A restored control that came
          // back holding a default would make this image a lie, and a silent
          // one, because the panel looks the same either way.
          const expected = {
            quality: 'light', lod: true, force: '4', frustum: true,
          };
          for (const [key, value] of Object.entries(expected)) {
            if (state[key] !== value) {
              throw new Error(
                `restored renderer control ${key} is ${JSON.stringify(state[key])}, `
                + `expected ${JSON.stringify(value)}`
              );
            }
          }
        } },
      ],
      shot: { mode: 'region', selectors: ['#renderer-controls', '#render-performance-controls'], padding: 8 },
    },

    {
      id: 'sessions-save-confirmation',
      topic: 'sessions_sharing',
      name: 'save-restore-03-save-confirmation',
      describes:
        'A notification reading "Saved Pancreatic endocrinogenesis (scVelo)'
        + '.cellucid-session." after Save… › Save file wrote the session file.',
      dataset: 'pancreas',
      steps: [
        READY,
        { openSection: '#session-section' },
        { scrollIntoView: '#session-state-controls' },
        NOTIFICATIONS_DRAINED,
        { run: async page => {
          await holdNotificationTimers(page);
          const download = page.waitForEvent('download');
          await clickSaveSession(page);
          await download;
          await page.waitForFunction(() => (
            /Saved .+\.cellucid-session\./.test(
              document.querySelector('#notification-center')?.textContent ?? ''
            )
          ));
        } },
      ],
      shot: { mode: 'element', selector: '#notification-center', padding: 10 },
    },

    {
      id: 'sessions-restore-confirmation',
      topic: 'sessions_sharing',
      name: 'save-restore-04-restore-confirmation',
      describes:
        'The one notification a completed load leaves, titled "Load the '
        + 'session file" with an (i) and reading "Session fully restored", '
        + 'with an Undo button.',
      dataset: 'pancreas',
      steps: [
        READY,
        // No RENDERER_CHANGES here: a restored state with LOD on raises "LOD
        // node mappings ready (N ms)" as well, which lands above or below the
        // restore's own notification, and its N is a timing of the capture
        // host.
        // `saveThenRestore` already waits for the one notice a completed
        // restore publishes ("Session fully restored", `Loaded "…" beside
        // yours` behind its (i)).
        { openSection: '#session-section' },
        saveThenRestore({ holdNotifications: true }),
        // Under 1000 ms on purpose: `holdNotificationTimers` defers every
        // in-page timer of a second or more, this step's own included.
        { waitForStable: '#notification-center', forMs: 700 },
      ],
      shot: { mode: 'element', selector: '#notification-center', padding: 10 },
    },

    {
      id: 'sessions-restored-view',
      topic: 'sessions_sharing',
      name: 'save-restore-07-restored-view',
      describes:
        'The whole application window immediately after a session file was '
        + 'loaded, with the dataset drawn in the viewer and the State section '
        + 'showing the loaded history, the step shown marked.',
      dataset: 'pancreas',
      steps: [
        READY,
        HISTORY_READY,
        ...FIRST_STEPS,
        saveThenRestore(),
        // The loaded history puts back which sections were open; the State
        // section is shown with it.
        { closeSection: '#session-section' },
        { closeSection: '#visualization-section' },
        { openSection: '#state-section' },
        { scrollIntoView: '#history-block' },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
    },

    {
      id: 'sessions-official-sample-state-applied',
      topic: 'sessions_sharing',
      name: 'official-01-sample-state-applied',
      describes:
        'The whole application window shortly after the Pancreas built-in '
        + 'sample was chosen, showing the 2D embedding colored by cell type on '
        + 'the Studio (light) background, with the sidebar beside it.',
      dataset: 'pancreas',
      steps: [
        READY,
        { run: async page => {
          // Every claim the caption makes, checked against the running app
          // rather than against the prose that describes the published state.
          const applied = await page.evaluate(() => ({
            shows: document.querySelector('#map-dimensions [aria-pressed="true"]')?.textContent ?? null,
            navigation: document.querySelector('#navigation-mode')?.value ?? null,
            theme: document.querySelector('#theme-select')?.value ?? null,
            background: document.querySelector('#background-select')?.value ?? null,
          }));
          const expected = {
            shows: '2D', navigation: 'planar', theme: 'light', background: 'studio',
          };
          for (const [key, value] of Object.entries(expected)) {
            if (applied[key] !== value) {
              throw new Error(
                `published default state ${key} is ${JSON.stringify(applied[key])}, `
                + `expected ${JSON.stringify(value)}`
              );
            }
          }
        } },
        { openSection: '#session-section' },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
    },

    {
      id: 'sessions-refusal-not-a-session-file',
      topic: 'sessions_sharing',
      name: 'refusal-02-not-a-session-file',
      describes:
        'A Cellucid notification reading "This file is not a Cellucid session '
        + 'file of format 5 (it does not start with CELLUCID_SESSION/5).", with a'
        + ' dismiss button at its right, after a file that is not a session '
        + 'file was chosen in Open….',
      dataset: 'pancreas',
      steps: [
        READY,
        { closeSection: '#session-section' },
        { openSection: '#state-section' },
        { scrollIntoView: '#session-state-controls' },
        // Drained first: triggered while the sample's own notifications were
        // still expiring, the capture failed with "#notification-center moved
        // while the image settled (380x346 became 380x292)", and the run that
        // passed showed two unrelated startup messages under the refusal.
        NOTIFICATIONS_DRAINED,
        { run: async page => {
          // A real file on disk, because the picker is the product's own and a
          // reader reaches this state by choosing the wrong file, not by
          // synthesising one. A 1x1 PNG named like a figure is exactly the
          // mistake the caption describes.
          const { mkdtemp, writeFile } = await import('node:fs/promises');
          const { tmpdir } = await import('node:os');
          const { join } = await import('node:path');
          const directory = await mkdtemp(join(tmpdir(), 'cellucid-docs-'));
          const decoy = join(directory, 'pancreas-figure.png');
          await writeFile(decoy, Buffer.from(
            'iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mP8z8BQ'
            + 'DwAEhQGAhKmMIQAAAABJRU5ErkJggg==',
            'base64'
          ));
          const chooser = page.waitForEvent('filechooser');
          await clickLoadSession(page);
          await (await chooser).setFiles(decoy);
          await page.waitForFunction(() => (
            document.querySelector('#notification-center')?.textContent
              ?.includes('not a Cellucid session file') === true
          ));
        } },
        // The refusal is the restore's own progress row turning into its
        // failure (title, icon and message all change in that transition), so
        // the crop is measured only once the stack has stopped changing. An
        // ERROR notification carries no dismissal timer, so nothing expires
        // after this.
        { waitForStable: '#notification-center', forMs: 1000 },
      ],
      shot: { mode: 'element', selector: '#notification-center', padding: 10 },
    },

    {
      id: 'sessions-refusal-different-dataset',
      topic: 'sessions_sharing',
      name: 'refusal-01-different-dataset',
      requires: ['format-fixtures'],
      describes:
        'The failed job Load the session file with its (i) open: "This '
        + 'session is of other data. It was saved on "Pancreatic '
        + 'endocrinogenesis" (3,696 cells and 3,753 genes), and "Developing '
        + 'human gonad (Garcia)" (219,731 cells and 8,192 genes) is open now. '
        + 'Open "Pancreatic endocrinogenesis", then load the session again."',
      dataset: 'pancreas',
      steps: [
        READY,
        { openSection: '#session-section' },
        { scrollIntoView: '#session-state-controls' },
        // A session records where its dataset came from, and Load opens a
        // sample's, a link's or a server's dataset itself before applying
        // it. A file from this computer is the one source a page cannot open
        // again, so the refusal is reached as a reader reaches it: the session
        // is saved on the Pancreas sample opened as an .h5ad from disk, and
        // loaded while another dataset (the Garcia sample) is open.
        { run: async page => {
          const before = await openFromDisk(page, 'file', await formatFixture('pancreas.h5ad'));
          await datasetReplaced(before).run(page);
          await NOTIFICATIONS_DRAINED.run(page);
          const download = page.waitForEvent('download');
          await clickSaveSession(page);
          const saved = await (await download).path();
          await page.selectOption('#dataset-select', 'dataset:local-demo:garcia');
          await page.waitForFunction(() => (
            document.querySelector('#filter-count')?.textContent
              ?.includes('Showing all 219,731 cells') === true
          ), undefined, { timeout: 180_000 });
          // The switch raises its own download and field notifications, and
          // any work still in flight keeps a progress row in the center, so
          // an empty center is the signal that the new dataset has settled.
          // A fixed pause would let them drain under the crop.
          await NOTIFICATIONS_DRAINED.run(page);
          const chooser = page.waitForEvent('filechooser');
          await clickLoadSession(page);
          await (await chooser).setFiles(saved);
        } },
        failureReason('is of other data'),
      ],
      shot: FAILURE_SHOT,
    },

    // -------------------------------- role cannot be determined (refusal)
    {
      id: 'annotation-state-repository-unreadable',
      topic: 'community_annotation',
      name: 'state-repository-unreadable',
      describes:
        'The whole application window with the Community annotation section '
        + 'back in its disconnected state and a notification explaining that '
        + 'the user\'s role for the repository could not be determined and '
        + 'that the annotation repo was disconnected.',
      dataset: 'pancreas',
      // The refusal is raised during startup — the mock pre-binds the
      // repository, so the role lookup runs before any step can — and it is
      // an ERROR published with an 8-second timer. The image published before
      // this scenario held its timers showed the panel and no notification:
      // the refusal had expired while the frames settled. So the clock is
      // held from the first line of page code, and the startup notifications
      // that therefore also stay are dismissed with their own × buttons,
      // leaving the refusal as the only one, as a reader would.
      setup: async context => {
        await mock({ repoStatus: 404 })(context);
        await context.page.addInitScript(holdLongTimersInPage);
      },
      steps: [
        ...openPanel,
        { waitForText: '#notification-center', text: 'Unable to determine your role' },
        {
          run: async page => {
            const others = page.locator(
              '#notification-center > .notification',
              { hasNotText: 'Unable to determine your role' }
            );
            while ((await others.count()) > 0) {
              await others.first().locator('.notification-dismiss').click();
              await page.waitForTimeout(400);
            }
            await page.waitForFunction(() => {
              const center = document.querySelector('#notification-center');
              return center?.childElementCount === 1
                && center.textContent.includes('Unable to determine your role');
            });
          },
        },
      ],
      shot: { mode: 'window' },
      rings: [{ on: '#community-annotation-controls', label: '1' }],
    },
  ];
}

// ---------------------------------------------------------------------------
// The analysis panel: h_analysis.
//
// Every figure here needs the same three things before the analysis section is
// worth photographing — the pancreas sample, `cell_type` as the active
// categorical field, and one confirmed highlight page — so they are built
// together and share one prelude.
//
// The page is made the way the documentation tells a reader to make it:
// Annotation based highlighting, Alt+click, Confirm. There is no selector for
// a point inside a WebGL canvas, so the seed cell is found by scanning a fixed
// grid of Alt+clicks and reading the panel's own step readout, which is the
// same signal a user reads. A hard-coded pixel would silently photograph the
// wrong cell type the first time the default camera moves; the scan asserts
// the group it found instead, and fails loudly when no click reaches it.
// ---------------------------------------------------------------------------

/**
 * Make `Page 1` out of the 262 `Ngn3 low EP` cells, exactly as a reader would.
 *
 * The scan skips the leftmost 340 CSS px: the sidebar overlays the canvas
 * there, and `#sidebar-toggle` sits at its top-left corner, so a click in that
 * band hides the whole sidebar instead of selecting anything.
 *
 * Alt without a modifier *replaces* the candidate set for a categorical field,
 * but the standing preview changes which cells are pickable, so each miss is
 * cancelled before the next attempt. That keeps every attempt independent and
 * makes the successful one `Step 1`, which is what the page label records.
 *
 * @param {import('@playwright/test').Page} page
 */
async function confirmNgn3LowEndocrineProgenitorPage(page) {
  await stageNgn3LowEndocrineProgenitorStep(page);
  await page.evaluate(() =>
    document.querySelector('#annotation-confirm-btn').click()
  );
  await page.waitForFunction(() => (
    document.querySelector('.highlight-page-tab-count')?.textContent === '262'
  ));
}

/**
 * Stage the 262 `Ngn3 low EP` cells as `Step 1` of Page 1, unconfirmed: the
 * Alt+click scan of `confirmNgn3LowEndocrineProgenitorPage`, stopped before
 * Confirm.
 *
 * @param {import('@playwright/test').Page} page
 */
async function stageNgn3LowEndocrineProgenitorStep(page) {
  const readout = page.locator('#highlight-mode-description');
  const left = 340;
  const columns = 14;
  const rows = 10;
  for (let row = 0; row < rows; row += 1) {
    for (let column = 0; column < columns; column += 1) {
      await page.mouse.move(
        left + ((column + 0.5) * (1440 - left)) / columns,
        ((row + 0.5) * 1000) / rows
      );
      await page.keyboard.down('Alt');
      await page.mouse.down();
      await page.mouse.up();
      await page.keyboard.up('Alt');
      if (/Step 1: 262 cells/.test((await readout.textContent()) ?? '')) {
        await page.mouse.move(4, 995);
        return;
      }
      await page.evaluate(() =>
        document.querySelector('#annotation-cancel-btn')?.click()
      );
    }
  }
  throw new Error(
    'No Alt+click in the scan reached the 262-cell Ngn3 low EP group; the '
      + 'default camera or the sample changed.'
  );
}

/**
 * Open one analysis mode and bring its header to the top of the sidebar.
 *
 * The accordion header is a `<div role="button">` outside the viewport until
 * the sidebar is scrolled, so it is activated through its own click handler
 * rather than through the mouse.
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} mode
 */
async function openAnalysisMode(page, mode) {
  await page.waitForSelector(`#analysis-header-${mode}`, { state: 'attached' });
  await page.evaluate(
    id => document.querySelector(`#analysis-header-${id}`).click(),
    mode
  );
  await page.waitForSelector(`#analysis-panel-${mode}`, { state: 'visible' });
  await scrollAnalysisModeToTop(page, mode);
}

/**
 * @param {import('@playwright/test').Page} page
 * @param {string} mode
 */
async function scrollAnalysisModeToTop(page, mode) {
  await page.evaluate(
    id => document.querySelector(`#analysis-header-${id}`).scrollIntoView({ block: 'start' }),
    mode
  );
}

/**
 * Press a mode's Run button and wait for the result the panel publishes.
 *
 * Differential expression and marker discovery are the two modes that do not
 * auto-run, and both are minutes-scale on a large sample; the wait is given its
 * own budget rather than the context default, so a slow machine reports a real
 * failure instead of a timeout at 45 seconds.
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} mode
 */
async function runAnalysisAndWaitForResult(page, mode) {
  await page.waitForSelector(`#analysis-panel-${mode} .analysis-run-btn:enabled`);
  await page.evaluate(
    id => document.querySelector(`#analysis-panel-${id} .analysis-run-btn`).click(),
    mode
  );
  await page.waitForFunction(
    id => (
      document.querySelector(`#analysis-panel-${id} .analysis-expand-btn`) !== null
        && document.querySelector(`#analysis-panel-${id} .analysis-preview-plot .main-svg`) !== null
    ),
    mode,
    { timeout: 300_000 }
  );
}

/**
 * Take the Duration row out of an expanded result's summary: how long the run
 * took is a measurement of the machine that took the picture, not of Cellucid,
 * and would differ in every capture.
 */
async function hideDuration(page) {
  await page.evaluate(() => {
    const rows = [...document.querySelectorAll(
      '.analysis-modal-content .fact-list > dt'
    )].filter(row => row.textContent === 'Duration');
    if (rows.length !== 1) {
      throw new Error(`expected one Duration row, found ${rows.length}`);
    }
    for (const part of [rows[0], rows[0].nextElementSibling]) part.style.display = 'none';
  });
}

/**
 * Open the expanded view from a mode's own Expand button and wait for its plot.
 *
 * The modal grows into place, and `capture.mjs` measures the crop rectangle
 * once, before the settle loop. A crop read while the overlay is still opening
 * is smaller than the overlay that is eventually drawn, so the image comes out
 * with its own edges cut off — waiting for the plot to exist is not enough, the
 * geometry has to stop moving too.
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} mode
 */
async function expandAnalysisResult(page, mode) {
  // A real pointer click, as a reader makes it: a scripted `.click()` counts
  // as keyboard activation, and the modal would then draw its keyboard focus
  // ring on the close button, which a mouse user never sees. The messages go
  // first: the expanded view would keep them behind a button in its header.
  await NOTIFICATIONS_DRAINED.run(page);
  await page.click(`#analysis-panel-${mode} .analysis-expand-btn`);
  await page.mouse.move(4, 995);
  await page.waitForSelector('.analysis-modal-content', { state: 'visible' });
  await page.waitForFunction(
    () => document.querySelector('.analysis-modal-plot .main-svg') !== null,
    undefined,
    { timeout: 300_000 }
  );
  await page.waitForFunction(async () => {
    const read = () => {
      const box = document.querySelector('.analysis-modal-content')?.getBoundingClientRect();
      return box === undefined ? null : `${box.x},${box.y},${box.width},${box.height}`;
    };
    const first = read();
    if (first === null) return false;
    await new Promise(resolve => setTimeout(resolve, 400));
    return read() === first;
  }, undefined, { polling: 400, timeout: 60_000 });
}

/** @returns {Array<Object>} */
function buildAnalysisScenarios() {
  // Pancreas, `cell_type` active, one confirmed page and its free complement.
  const ANALYSIS_READY = [
    PANCREAS_READY,
    { waitForStable: '#categorical-field' },
    { select: '#categorical-field', label: 'cell_type' },
    { waitForText: '#stats', text: 'Field: cell_type (category)' },
    { run: confirmNgn3LowEndocrineProgenitorPage },
    onlySections('#page-analysis-section'),
  ];

  // `cell_type` across both pages as a bar plot, auto-run, left with its
  // sidebar result on screen.
  const DETAILED_CATEGORICAL_RESULT = [
    ...ANALYSIS_READY,
    { run: page => openAnalysisMode(page, 'detailed') },
    { select: '#detailed-type', value: 'categorical' },
    { waitFor: '#detailed-categorical' },
    { select: '#detailed-categorical', value: 'cell_type' },
    { waitFor: '#analysis-plot-type' },
    { run: page => page.evaluate(() =>
      document.querySelector('#analysis-panel-detailed .analysis-page-tabs .chip[data-page-id="restof__page_1"]').click()
    ) },
    // Both pages among the drawn plot's traces is the only honest signal that
    // the second page reached the analysis rather than only the tab strip.
    // (The plot's legend is not it: a legend that would squeeze the small
    // sidebar plot is left out.)
    { run: page => page.waitForFunction(() => (
      (document.querySelector('#analysis-panel-detailed .js-plotly-plot')?.data ?? [])
        .map(trace => trace.name)
        .join('|') === 'Page 1|Rest of Page 1'
    )) },
    { run: page => scrollAnalysisModeToTop(page, 'detailed') },
  ];

  // Differential expression of Page 1 against its complement, run from the
  // form and left with its sidebar result on screen.
  const DIFFERENTIAL_RESULT = [
    ...ANALYSIS_READY,
    { run: page => openAnalysisMode(page, 'differential') },
    // Page 1 holds cells, so Compare opens on Pages, and the test is
    // Wilcoxon rank-sum: the two groups are the whole choice.
    { waitForStable: '#analysis-panel-differential select[name="pageA"]' },
    { select: '#analysis-panel-differential select[name="pageA"]', value: 'page_1' },
    { waitForStable: '#analysis-panel-differential select[name="pageB"]' },
    { select: '#analysis-panel-differential select[name="pageB"]', value: 'restof__page_1' },
    { run: page => runAnalysisAndWaitForResult(page, 'differential') },
    { run: page => scrollAnalysisModeToTop(page, 'differential') },
  ];

  /**
   * Marker genes on `cell_type` (Group by), shown as the result's **Show**
   * choice: the heatmap a run opens on, or the clustered heatmap with its
   * dendrograms. The test is the form's default, Wilcoxon rank-sum.
   *
   * @param {'heatmap'|'clustered'} show
   * @returns {Array<Object>}
   */
  const markerGenes = show => [
    ...ANALYSIS_READY,
    { run: page => openAnalysisMode(page, 'genesPanel') },
    { waitForStable: '#analysis-panel-genesPanel select[name="groupBy"]' },
    { select: '#analysis-panel-genesPanel select[name="groupBy"]', value: 'cell_type' },
    { run: page => runAnalysisAndWaitForResult(page, 'genesPanel') },
    ...(show === 'heatmap' ? [] : [
      { click: `#analysis-panel-genesPanel .segmented[aria-label="Show"] .segmented-btn[data-value="${show}"]` },
      // The clustered heatmap is drawn once the workers return the trees: the
      // dendrograms' own subplots (x2y2 for the groups, x3y3 for the genes)
      // beside the heatmap are the signal it is on screen.
      { run: page => page.waitForFunction(() => document.querySelector(
        '#analysis-panel-genesPanel .analysis-preview-plot .cartesianlayer .x2y2, '
        + '#analysis-panel-genesPanel .analysis-preview-plot .cartesianlayer .x3y3'
      ) !== null, undefined, { timeout: 120_000 }) },
    ]),
    { run: page => scrollAnalysisModeToTop(page, 'genesPanel') },
  ];

  // Differential expression, Page 1 against its complement, not run yet.
  const DIFFERENTIAL_FORM = [
    ...ANALYSIS_READY,
    { run: page => openAnalysisMode(page, 'differential') },
    { waitForStable: '#analysis-panel-differential select[name="pageA"]' },
    { select: '#analysis-panel-differential select[name="pageA"]', value: 'page_1' },
    { waitForStable: '#analysis-panel-differential select[name="pageB"]' },
    { select: '#analysis-panel-differential select[name="pageB"]', value: 'restof__page_1' },
    { run: page => scrollAnalysisModeToTop(page, 'differential') },
  ];

  /** Choose one variable of a two-step variable control (type, then field). */
  const chooseVariable = (mode, option, type, field) => ({
    run: async page => {
      const root = `#analysis-panel-${mode} [data-option="${option}"]`;
      await page.selectOption(`${root} select >> nth=0`, type);
      await page.waitForFunction(
        selector => document.querySelectorAll(`${selector} select`).length > 1,
        root
      );
      await page.selectOption(`${root} select >> nth=1`, { label: field });
    },
  });

  // Correlation of the two cell-cycle scores across both pages.
  const CORRELATION_RESULT = [
    ...ANALYSIS_READY,
    { run: page => openAnalysisMode(page, 'correlation') },
    chooseVariable('correlation', 'variableX', 'continuous', 'S_score'),
    chooseVariable('correlation', 'variableY', 'continuous', 'G2M_score'),
    // Both pages, colored by cell type: Color by sits under More options.
    { click: '#analysis-panel-correlation .chip[data-page-id="restof__page_1"]' },
    { run: async page => {
      const more = page.locator('#analysis-panel-correlation .disclosure-header', { hasText: 'More options' });
      if ((await more.getAttribute('aria-expanded')) !== 'true') await more.click();
      const display = page.locator('#analysis-panel-correlation .disclosure-header', { hasText: 'Display' });
      if ((await display.count()) > 0 && (await display.first().getAttribute('aria-expanded')) !== 'true') {
        await display.first().click();
      }
      await page.selectOption('#analysis-panel-correlation select[name="colorBy"]', { label: 'cell_type' });
      await page.mouse.move(4, 995);
    } },
    { run: page => runAnalysisAndWaitForResult(page, 'correlation') },
    { run: page => scrollAnalysisModeToTop(page, 'correlation') },
  ];

  /** Type genes into a mode's first gene set, as a paste does. */
  const addGenes = (mode, genes) => ({
    run: async page => {
      const input = page.locator(`#analysis-panel-${mode} .gene-set-input input`).first();
      await input.fill(genes);
      await input.press('Enter');
      await page.waitForFunction(
        ([selector, count]) => document.querySelectorAll(`${selector} .gene-chip`).length >= count,
        [`#analysis-panel-${mode}`, genes.split(/[\s,]+/).filter(Boolean).length]
      );
      // Focus leaves the box as the next click (Run) takes it.
      await input.blur();
    },
  });

  // Gene signature of three beta-cell genes, both pages.
  const SIGNATURE_RESULT = [
    ...ANALYSIS_READY,
    { run: page => openAnalysisMode(page, 'signature') },
    // A mode opens on Page 1 alone; the complement is added for the comparison.
    { click: '#analysis-panel-signature .chip[data-page-id="restof__page_1"]' },
    addGenes('signature', 'Ins1, Ins2, Iapp'),
    { run: page => runAnalysisAndWaitForResult(page, 'signature') },
    { run: page => scrollAnalysisModeToTop(page, 'signature') },
  ];

  // Dot plot of eight pancreatic markers by cluster.
  const DOTPLOT_RESULT = [
    ...ANALYSIS_READY,
    { run: page => openAnalysisMode(page, 'dotplot') },
    { waitForStable: '#analysis-panel-dotplot select[name="groupBy"]' },
    { select: '#analysis-panel-dotplot select[name="groupBy"]', value: 'clusters' },
    addGenes('dotplot', 'Krt19, Sox9, Neurog3, Fev, Ins1, Gcg, Sst, Ghrl'),
    { run: page => runAnalysisAndWaitForResult(page, 'dotplot') },
    { run: page => scrollAnalysisModeToTop(page, 'dotplot') },
  ];

  // Composition of the Kanemaru heart cells by sample, tested between sexes.
  const COMPOSITION_RESULT = [
    { run: page => page.waitForFunction(
      () => document.documentElement.dataset.startupPhase === 'ready',
      undefined,
      { timeout: 180_000 }
    ) },
    onlySections('#page-analysis-section'),
    { run: page => openAnalysisMode(page, 'composition') },
    { waitForStable: '#analysis-panel-composition select[name="cellTypes"]' },
    { select: '#analysis-panel-composition select[name="cellTypes"]', value: 'LVL1' },
    { select: '#analysis-panel-composition select[name="samples"]', value: 'sample_ID' },
    { select: '#analysis-panel-composition select[name="condition"]', value: 'sex' },
    { run: page => runAnalysisAndWaitForResult(page, 'composition') },
    { run: page => scrollAnalysisModeToTop(page, 'composition') },
  ];

  return [
    // ----------------------------------------- Detailed, categorical variable
    {
      id: 'analysis-detailed-categorical-preview',
      topic: 'analysis',
      name: 'detailed-categorical',
      describes:
        'The Detailed panel with Variable set to Categorical fields then '
        + 'cell_type, a Pages block with Page 1 and Rest of Page 1 both '
        + 'selected, a Plot type select reading Bar plot under a pointer, and '
        + 'a grouped bar plot of cell-type counts beneath it whose horizontal '
        + 'axis names all eight categories, the longest two shortened.',
      dataset: 'pancreas',
      steps: DETAILED_CATEGORICAL_RESULT,
      shot: { mode: 'region', selectors: ['#analysis-header-detailed', '#analysis-panel-detailed'], padding: 6 },
      cursor: { on: '#analysis-plot-type', at: 'center', state: 'hover' },
    },

    // ------------------------------------ Differential expression, in the bar
    {
      id: 'analysis-de-sidebar-result',
      topic: 'analysis',
      name: 'de-sidebar-result',
      describes:
        'The sidebar result of a differential expression run: a small '
        + 'volcano plot with the genes up in Page 1 in red on the right, '
        + 'those down in blue on the left and the rest gray, two of its genes '
        + 'named, and the Expand button below it under the pointer.',
      dataset: 'pancreas',
      steps: DIFFERENTIAL_RESULT,
      shot: {
        mode: 'region',
        selectors: [
          '#analysis-panel-differential .analysis-preview-container',
          '#analysis-panel-differential .analysis-expand-btn',
        ],
        padding: 4,
      },
      cursor: {
        on: '#analysis-panel-differential .analysis-expand-btn',
        at: 'center',
        state: 'hover',
      },
    },

    // ------------------------------------ Differential expression, full view
    {
      id: 'analysis-de-volcano-expanded',
      topic: 'analysis',
      name: 'de-volcano-expanded',
      describes:
        'A large modal headed Differential expression: Page 1 vs Rest of '
        + 'Page 1: a volcano plot with six of its genes named ("6 of 15 gene '
        + 'names fit") over a legend reading Up (303), Down (411) and Not '
        + 'significant (3,039), an Export row of PNG, SVG, PDF and CSV '
        + 'buttons above the Plot options on the right, a Summary statistics '
        + 'table bottom-left, and a Statistical analysis table of the top '
        + 'genes bottom-right.',
      dataset: 'pancreas',
      steps: [
        ...DIFFERENTIAL_RESULT,
        { run: page => expandAnalysisResult(page, 'differential') },
      ],
      shot: { mode: 'element', selector: '.analysis-modal-content' },
    },

    // ----------------------------------------------- Marker genes, Ranked
    {
      id: 'analysis-marker-genes-ranked',
      topic: 'analysis',
      name: 'marker-genes-ranked',
      describes:
        'The Marker genes panel grouped by cell_type, with its Run button, '
        + 'and beneath it the result line, the List, Heatmap and Clustered '
        + 'choice on Heatmap, and a heatmap of eight cell-type rows against '
        + 'their top marker genes with a z-score color bar.',
      dataset: 'pancreas',
      steps: markerGenes('heatmap'),
      shot: { mode: 'region', selectors: ['#analysis-header-genesPanel', '#analysis-panel-genesPanel'], padding: 6 },
    },

    // --------------------------------------------- Marker genes, Clustered
    {
      id: 'analysis-marker-genes-clustered',
      topic: 'analysis',
      name: 'marker-genes-clustered',
      describes:
        'A heatmap with cell-type groups down one axis and gene names across '
        + 'the other, dendrograms attached to both axes, and a color bar for '
        + 'the Z-scored expression.',
      dataset: 'pancreas',
      steps: [
        ...markerGenes('clustered'),
        { run: page => expandAnalysisResult(page, 'genesPanel') },
      ],
      shot: { mode: 'element', selector: '.analysis-modal-plot' },
    },

    // ------------------------------------ Marker genes, the whole full view
    {
      id: 'analysis-marker-genes-expanded',
      topic: 'analysis',
      name: 'marker-genes-expanded',
      describes:
        'The expanded Marker genes view of cell_type with a clustered '
        + 'heatmap and dendrograms in the plot area, an Export row of PNG, '
        + 'SVG, PDF and CSV buttons above the plot options, the summary '
        + 'statistics naming the field, method and counts, and the table of '
        + 'top marker genes, with a pointer on the CSV button; the run-time '
        + 'Duration row is omitted.',
      dataset: 'pancreas',
      steps: [
        ...markerGenes('clustered'),
        { run: page => expandAnalysisResult(page, 'genesPanel') },
        { run: hideDuration },
      ],
      shot: { mode: 'element', selector: '.analysis-modal-content' },
      cursor: {
        on: '.analysis-export-toolbar button[title="Download data as CSV"]',
        at: 'center',
        state: 'hover',
      },
    },

    // ------------------------------------------- Detailed, the full view
    {
      id: 'analysis-detailed-expanded',
      topic: 'analysis',
      name: 'detailed-expanded',
      describes:
        'The expanded Detailed modal headed Detailed analysis: cell_type '
        + 'with a grouped bar plot top-left whose horizontal axis prints all '
        + 'eight category names, an Export row and Plot options column on the '
        + 'right, a Summary statistics table bottom-left, and a Statistical '
        + 'analysis panel bottom-right holding a chi-squared card reading '
        + 'N/A, with a pointer on the CSV button.',
      dataset: 'pancreas',
      steps: [
        ...DETAILED_CATEGORICAL_RESULT,
        { run: page => expandAnalysisResult(page, 'detailed') },
      ],
      shot: { mode: 'element', selector: '.analysis-modal-content' },
      cursor: {
        on: '.analysis-export-toolbar button[title="Download data as CSV"]',
        at: 'center',
        state: 'hover',
      },
    },

    // --------------------------- Detailed preview, as the auto-run example
    {
      id: 'analysis-autorun-detailed-preview',
      topic: 'analysis',
      name: 'autorun-vs-run-a',
      describes:
        'The Detailed panel holding a finished result — Variable set to '
        + 'Categorical fields then cell_type, two pages selected, Bar plot '
        + 'chosen and a grouped bar plot drawn beneath — with no Run button '
        + 'anywhere in the panel.',
      dataset: 'pancreas',
      steps: DETAILED_CATEGORICAL_RESULT,
      shot: { mode: 'region', selectors: ['#analysis-header-detailed', '#analysis-panel-detailed'], padding: 6 },
    },

    // ------------------------------------ Volcano thresholds, the A/B pair
    {
      id: 'analysis-volcano-threshold-permissive',
      topic: 'analysis',
      name: 'volcano-threshold-a',
      describes:
        'A volcano plot at a log2 fold-change threshold of 0.5, with broad red '
        + 'and blue clouds of colored points either side of a narrow gray '
        + 'band, and a legend below the axis title counting each color.',
      dataset: 'pancreas',
      steps: [
        ...DIFFERENTIAL_RESULT,
        { run: page => expandAnalysisResult(page, 'differential') },
        { run: page => setVolcanoFoldChangeThreshold(page, 0.5) },
      ],
      shot: { mode: 'element', selector: '.analysis-modal-plot' },
    },
    {
      id: 'analysis-volcano-threshold-strict',
      topic: 'analysis',
      name: 'volcano-threshold-b',
      describes:
        'The same volcano plot at a log2 fold-change threshold of 3, with the '
        + 'threshold lines pushed far apart and almost every point now gray, '
        + 'and a legend below the axis title counting each color.',
      dataset: 'pancreas',
      steps: [
        ...DIFFERENTIAL_RESULT,
        { run: page => expandAnalysisResult(page, 'differential') },
        { run: page => setVolcanoFoldChangeThreshold(page, 3) },
      ],
      shot: { mode: 'element', selector: '.analysis-modal-plot' },
    },

    // ------------------------------------------- the panel, every mode shut
    {
      id: 'analysis-panel-modes',
      topic: 'analysis',
      name: 'analysis-panel-modes',
      describes:
        'The Analysis panel with every analysis collapsed, in four groups: '
        + 'Genes (Marker genes, Differential expression, Enrichment, Compare '
        + 'results, Dot plot, Gene signature), Cells (Samples, Composition, '
        + 'Clones, Communication, Genome heatmap), Explore (Quick, Detailed, '
        + 'Correlation) and Compute (thirteen rows, from Prepare to '
        + 'Computed); each row carries a chevron and an (i), and the rows of '
        + 'the first three groups a copy-window button.',
      dataset: 'pancreas',
      steps: [...ANALYSIS_READY, { scrollIntoView: '#page-analysis-section' }],
      shot: { mode: 'element', selector: '#page-analysis-section', padding: 6 },
    },

    // ------------------------------------ Differential expression, not run
    {
      id: 'analysis-de-form-before-run',
      topic: 'analysis',
      name: 'autorun-vs-run-b',
      describes:
        'The Differential expression form before a run: Compare set to Pages, '
        + 'Group A Page 1 and Group B Rest of Page 1, the Swap A and B link, More'
        + ' options collapsed, and the Run button under the pointer; no result '
        + 'yet.',
      dataset: 'pancreas',
      steps: DIFFERENTIAL_FORM,
      shot: { mode: 'region', selectors: ['#analysis-header-differential', '#analysis-panel-differential'], padding: 6 },
      cursor: { on: '#analysis-panel-differential .analysis-run-btn', at: 'center', state: 'hover' },
    },

    // -------------------------------------- the page chips, Rest of Page 1
    {
      id: 'analysis-rest-of-page-chips',
      topic: 'analysis',
      name: 'rest-of-page-selector',
      describes:
        'The page chips of the Detailed panel: Page 1 with its color swatch '
        + 'and the count 262, and Rest of Page 1 with its own swatch and count, '
        + 'both selected, with the pointer on Rest of Page 1.',
      dataset: 'pancreas',
      steps: DETAILED_CATEGORICAL_RESULT,
      shot: { mode: 'element', selector: '#analysis-panel-detailed .analysis-page-tabs', padding: 6 },
      cursor: {
        on: '#analysis-panel-detailed .analysis-page-tabs .chip[data-page-id="restof__page_1"]',
        at: 'center',
        state: 'hover',
      },
    },

    // ----------------------------------------------- the Expand button
    {
      id: 'analysis-expand-button',
      topic: 'analysis',
      name: 'expand-button',
      describes:
        'A Detailed result in the sidebar: the small bar plot of cell_type for '
        + 'the two pages and, under it, the Expand button with the pointer on it.',
      dataset: 'pancreas',
      steps: DETAILED_CATEGORICAL_RESULT,
      shot: {
        mode: 'region',
        selectors: ['#analysis-panel-detailed .analysis-preview-plot', '#analysis-panel-detailed .analysis-expand-btn'],
        padding: 6,
      },
      cursor: { on: '#analysis-panel-detailed .analysis-expand-btn', at: 'center', state: 'hover' },
    },

    // --------------------------------------- a mode in a floating window
    {
      id: 'analysis-floating-window',
      topic: 'analysis',
      name: 'floating-analysis-window',
      describes:
        'The whole Cellucid window with the Correlation analysis copied into a '
        + 'floating window over the point cloud: its own header with copy, '
        + 'maximize, close and collapse buttons, and its own copy of the '
        + 'Correlation form.',
      dataset: 'pancreas',
      steps: [
        ...ANALYSIS_READY,
        { run: page => page.evaluate(() => document.querySelector(
          '.analysis-mode[data-mode="correlation"] .analysis-mode-copy-btn'
        ).click()) },
        { waitFor: '.analysis-window-panel' },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
    },

    // ------------------------------------------------------------- Quick
    {
      id: 'analysis-quick-insights',
      topic: 'analysis',
      name: 'quick-insights',
      describes:
        'The Quick panel for Page 1, 262 cells: a Composition section with a '
        + 'bar for clusters_coarse and one for clusters, each a single Ngn3 low '
        + 'EP segment named beneath at 100.0%, a Statistics section with the '
        + 'mean, median and standard deviation of S_score and G2M_score, and the '
        + 'collapsed Pages.',
      dataset: 'pancreas',
      steps: [
        ...ANALYSIS_READY,
        { run: page => openAnalysisMode(page, 'simple') },
        { waitFor: '#analysis-panel-simple .insights-section' },
        { run: page => scrollAnalysisModeToTop(page, 'simple') },
      ],
      shot: { mode: 'region', selectors: ['#analysis-header-simple', '#analysis-panel-simple'], padding: 6 },
    },
    {
      id: 'analysis-quick-no-pages',
      topic: 'analysis',
      name: 'analysis-empty-no-pages',
      describes:
        'The Quick panel before any cells were confirmed into a page: one '
        + 'line says to highlight cells first, in Highlighting.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        { waitForStable: '#categorical-field' },
        { select: '#categorical-field', label: 'cell_type' },
        { waitForText: '#stats', text: 'Field: cell_type (category)' },
        onlySections('#page-analysis-section'),
        { run: page => openAnalysisMode(page, 'simple') },
        { wait: 1500 },
        { run: page => scrollAnalysisModeToTop(page, 'simple') },
      ],
      shot: { mode: 'region', selectors: ['#analysis-header-simple', '#analysis-panel-simple'], padding: 6 },
    },

    // -------------------------------------------------------- Correlation
    {
      id: 'analysis-correlation-result',
      topic: 'analysis',
      name: 'correlation-results',
      describes:
        'The Correlation form with Page 1 and Rest of Page 1 selected, X axis '
        + 'S_score and Y axis G2M_score (Numeric fields), More options open on '
        + 'Display with Color by cell_type, and the Run button.',
      dataset: 'pancreas',
      steps: CORRELATION_RESULT,
      shot: {
        mode: 'region',
        selectors: ['#analysis-header-correlation', '#analysis-panel-correlation .analysis-run-btn'],
        padding: 6,
      },
    },
    {
      id: 'analysis-correlation-expanded',
      topic: 'analysis',
      name: 'correlation-expanded',
      describes:
        'The expanded Correlation view of S_score against G2M_score: the '
        + 'scatter with its per-page trend lines, the options beside it, and the '
        + 'summary and statistics tables with r, r², p and n per page.',
      dataset: 'pancreas',
      steps: [...CORRELATION_RESULT, { run: page => expandAnalysisResult(page, 'correlation') }],
      shot: { mode: 'element', selector: '.analysis-modal-content' },
    },

    // --------------------------------------------------- Gene signature
    {
      id: 'analysis-signature-result',
      topic: 'analysis',
      name: 'gene-signature',
      describes:
        'The Gene signature panel with one gene set holding Ins1, Ins2 and Iapp, '
        + 'both pages selected, and the signature score of each page drawn '
        + 'beneath.',
      dataset: 'pancreas',
      steps: SIGNATURE_RESULT,
      shot: { mode: 'region', selectors: ['#analysis-header-signature', '#analysis-panel-signature'], padding: 6 },
    },
    {
      id: 'analysis-signature-expanded',
      topic: 'analysis',
      name: 'gene-signature-expanded',
      describes:
        'The expanded Gene signature view of Ins1, Ins2 and Iapp: the score '
        + 'distribution of each page, the options beside it, a summary table '
        + 'per page and the two-group tests with their effect sizes.',
      dataset: 'pancreas',
      steps: [...SIGNATURE_RESULT, { run: page => expandAnalysisResult(page, 'signature') }],
      shot: { mode: 'element', selector: '.analysis-modal-content' },
    },

    // ---------------------------------------------------------- Dot plot
    {
      id: 'analysis-dotplot-result',
      topic: 'analysis',
      name: 'dotplot-result',
      describes:
        'The Dot plot form with Group by clusters and one gene set, Set 1, '
        + 'holding eight pancreatic markers as chips (Krt19, Sox9, Neurog3, '
        + 'Fev, Ins1, Gcg, Sst, Ghrl), the box to add or paste more, Clear, '
        + 'Add set, Import and Export, More options, the Run button, and '
        + 'under it the line the result opens with: 8 genes and 8 groups.',
      dataset: 'pancreas',
      steps: DOTPLOT_RESULT,
      shot: {
        mode: 'region',
        selectors: [
          '#analysis-header-dotplot',
          '#analysis-panel-dotplot .analysis-run-btn',
          '#analysis-panel-dotplot .analysis-result-line',
        ],
        padding: 6,
      },
    },
    {
      id: 'analysis-dotplot-expanded',
      topic: 'analysis',
      name: 'dotplot-expanded',
      describes:
        'The expanded Dot plot of the eight pancreatic markers across the '
        + 'eight clusters: one row per cluster, dot color the mean expression '
        + 'and dot size the fraction of cells expressing it, with its color '
        + 'bar and size legend, Export, and a summary table below.',
      dataset: 'pancreas',
      steps: [...DOTPLOT_RESULT, { run: page => expandAnalysisResult(page, 'dotplot') }],
      shot: { mode: 'element', selector: '.analysis-modal-content' },
    },

    // ------------------------------------------------------- Composition
    // Kanemaru: 131,636 heart cells from 10 samples of two sexes, so a
    // composition by sample with a condition has replicates to test.
    {
      id: 'analysis-composition-result',
      topic: 'analysis',
      name: 'composition-result',
      describes:
        'The Composition panel on the Kanemaru heart sample with Cell types '
        + 'LVL1, Samples sample_ID and Condition sex, and the stacked bars '
        + 'beneath: one bar per sample, grouped under its condition, split by '
        + 'cell type.',
      dataset: 'kanemaru',
      steps: COMPOSITION_RESULT,
      shot: { mode: 'region', selectors: ['#analysis-header-composition', '#analysis-panel-composition'], padding: 6 },
    },
    {
      id: 'analysis-composition-expanded',
      topic: 'analysis',
      name: 'composition-expanded',
      describes:
        'The expanded Composition view on the Kanemaru heart sample: the '
        + 'stacked bars per sample by sex, the options beside them, and the '
        + 'table of each cell type\'s proportions and test result.',
      dataset: 'kanemaru',
      steps: [...COMPOSITION_RESULT, { run: page => expandAnalysisResult(page, 'composition') }],
      shot: { mode: 'element', selector: '.analysis-modal-content' },
    },

    // ----------------------------- Differential expression, running, cancelled
    // The sample is read from a host of this run that stops answering when
    // Run is pressed, so the job holds at its first step for the photograph;
    // Cancel then ends it as a reader's would.
    {
      id: 'analysis-de-running',
      topic: 'analysis',
      name: 'de-running',
      describes:
        'The Differential expression panel while it runs: the Run button '
        + 'disabled, the line above it saying Testing genes with the share '
        + 'done, and Cancel on the button\'s right end.',
      dataset: 'pancreas',
      query: async () => ({ sampleCatalog: `${await gatedSampleCatalog()}/` }),
      steps: [
        ...DIFFERENTIAL_FORM,
        { run: () => { SAMPLE_CATALOG_GATE.holds = EXPRESSION_VALUES; } },
        { run: page => page.evaluate(() => document.querySelector('#analysis-panel-differential .analysis-run-btn').click()) },
        { waitForText: '#analysis-panel-differential .analysis-run-reason', text: 'Testing genes' },
        { run: page => scrollAnalysisModeToTop(page, 'differential') },
      ],
      shot: { mode: 'region', selectors: ['#analysis-header-differential', '#analysis-panel-differential'], padding: 6 },
      settle: { attempts: 6, gapMs: 300 },
    },
    {
      id: 'analysis-de-canceled',
      topic: 'analysis',
      name: 'de-canceled',
      describes:
        'The Differential expression panel after Cancel: the Run button '
        + 'enabled again, and the line above it saying the run was canceled, '
        + 'and after how long.',
      dataset: 'pancreas',
      query: async () => ({ sampleCatalog: `${await gatedSampleCatalog()}/` }),
      steps: [
        ...DIFFERENTIAL_FORM,
        { run: () => { SAMPLE_CATALOG_GATE.holds = EXPRESSION_VALUES; } },
        // "Canceled after 1.5 s": the page's clock is held from Run to Cancel
        // and moved on by exactly that, so the image prints the same duration
        // however fast the host ran the steps.
        { clock: 'hold' },
        { run: page => page.evaluate(() => document.querySelector('#analysis-panel-differential .analysis-run-btn').click()) },
        { clock: 'advance', ms: 1500 },
        { waitForText: '#analysis-panel-differential .analysis-run-reason', text: 'genes' },
        { click: '#analysis-panel-differential .run-cancel' },
        { clock: 'release' },
        { waitForText: '#analysis-panel-differential .analysis-run-reason', text: 'Canceled' },
        { run: page => scrollAnalysisModeToTop(page, 'differential') },
      ],
      shot: { mode: 'region', selectors: ['#analysis-header-differential', '#analysis-panel-differential'], padding: 6 },
    },

    // ------------------------------ the selection lifecycle, before analysis
    {
      id: 'analysis-life-01-pending-step',
      topic: 'analysis',
      name: 'life-01-confirm-a-selection',
      describes:
        'The Highlighting panel with the Same category tool chosen and a '
        + 'pending step reading "Step 1: 262 cells" with Confirm, undo, redo '
        + 'and Cancel, above Page 1, which still holds no cells. The pointer '
        + 'is on Confirm.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        { waitForStable: '#categorical-field' },
        { select: '#categorical-field', label: 'cell_type' },
        { waitForText: '#stats', text: 'Field: cell_type (category)' },
        { run: stageNgn3LowEndocrineProgenitorStep },
        onlySections('#highlighted-cells-section'),
      ],
      shot: { mode: 'element', selector: '#highlighted-cells-section', padding: 6 },
      cursor: { on: '#annotation-confirm-btn', at: 'right', dx: -12, state: 'hover' },
    },
    {
      id: 'analysis-life-02-page-ready',
      topic: 'analysis',
      name: 'life-02-two-pages-ready',
      describes:
        'The same Highlighting panel after Confirm: Page 1 holds 262 cells, '
        + 'and the list below it reads 262 cells highlighted with CSV, .h5ad '
        + 'and Clear, above the confirmed group, Ngn3 low EP with its count '
        + '262, its checkbox and remove button.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        { waitForStable: '#categorical-field' },
        { select: '#categorical-field', label: 'cell_type' },
        { waitForText: '#stats', text: 'Field: cell_type (category)' },
        { run: confirmNgn3LowEndocrineProgenitorPage },
        onlySections('#highlighted-cells-section'),
        { run: page => page.mouse.move(4, 995) },
      ],
      shot: { mode: 'element', selector: '#highlighted-cells-section', padding: 6 },
    },

    // ------------------------------- Differential expression, its two groups
    {
      id: 'analysis-de-page-selection',
      topic: 'analysis',
      name: 'de-page-selection',
      describes:
        'The top of the Differential expression form: Compare set to Pages, '
        + 'Group A reading Page 1 and Group B reading Rest of Page 1.',
      dataset: 'pancreas',
      steps: DIFFERENTIAL_FORM,
      shot: {
        mode: 'region',
        selectors: [
          '#analysis-panel-differential [data-option="compare"]',
          '#analysis-panel-differential [data-option="pageB"]',
        ],
        padding: 10,
      },
    },
    {
      id: 'analysis-de-fdr-denominator',
      topic: 'analysis',
      name: 'de-fdr-denominator',
      describes:
        'The statistics table of an expanded differential expression result: '
        + 'Genes tested, Not tested, Significant at the adjusted-p and |log2FC| '
        + 'thresholds, Up in A, Down in A, the p-value convention, Multiple '
        + 'testing (Benjamini-Hochberg), the expression matrix and the fold '
        + 'change.',
      dataset: 'pancreas',
      steps: [
        ...DIFFERENTIAL_RESULT,
        { run: page => expandAnalysisResult(page, 'differential') },
        { waitFor: '.analysis-stats-content .fact-list' },
        // The statistics pane is short by default; its splitter is dragged up,
        // as a reader would, until the whole table shows.
        { run: async page => {
          const box = await page.locator('.analysis-modal-resizer-statistics').boundingBox();
          await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2);
          await page.mouse.down();
          await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2 - 300, { steps: 12 });
          await page.mouse.up();
          await page.mouse.move(4, 995);
          await page.waitForTimeout(500);
        } },
        { scrollIntoView: '.analysis-stats-content .fact-list' },
      ],
      shot: { mode: 'element', selector: '.analysis-modal-stats-panel', padding: 0 },
    },

    // -------------------------------------------- the export row, any mode
    {
      id: 'analysis-export-toolbar',
      topic: 'analysis',
      name: 'export-toolbar',
      describes:
        'The export row of an expanded analysis result: an Export label '
        + 'followed by PNG, SVG, PDF and CSV buttons.',
      dataset: 'pancreas',
      steps: [...DETAILED_CATEGORICAL_RESULT, { run: page => expandAnalysisResult(page, 'detailed') }],
      shot: { mode: 'element', selector: '.analysis-modal-content .analysis-options-export-row', padding: 3 },
    },
  ];
}

/**
 * Set the expanded volcano's **Min |log2FC|** filter (the Differential
 * expression display option `minLog2FC`, shown in the expanded view's options).
 *
 * The field is a decimal box (`createDecimalInput` in the web app's
 * `ui/components/controls.js`): a text field that reads a point or a comma
 * the same in every locale, so it is typed into as a person types, and it
 * commits on `change`, which a person's leaving the field sends. The wait is
 * on the counts the legend prints rather than on the field's own value,
 * because the field holds the number that was asked for whether or not the
 * plot ever redrew.
 *
 * @param {import('@playwright/test').Page} page
 * @param {number} threshold
 */
async function setVolcanoFoldChangeThreshold(page, threshold) {
  const before = await page.evaluate(() => (
    [...document.querySelectorAll('.analysis-modal-plot .legend text')]
      .map(node => node.textContent).join('|')
  ));
  const field = page.locator('.analysis-modal-options input[name="minLog2FC"]');
  if (await field.count() !== 1) {
    throw new Error('The expanded volcano has no Min |log2FC| field.');
  }
  await field.fill(String(threshold));
  await field.dispatchEvent('change');
  await page.waitForFunction(previous => (
    [...document.querySelectorAll('.analysis-modal-plot .legend text')]
      .map(node => node.textContent).join('|') !== previous
  ), before, { timeout: 60_000 });
}

// ---------------------------------------------------------------------------
// The local-file refusals on `b_data_loading`.
//
// These are the only scenarios that hand the application a file from disk. The
// CSV renamed `.h5ad` is built here, because building it is the evidence that
// the refusal is the product's own and not a doctored screenshot; the
// current-schema `.h5ad` whose `obsm` holds only `X_pca` is committed beside
// `fixtures/generate-refusal-fixtures.py`, which regenerates it.
//
// Both figures on that page shipped empty — 776 px of background scatter under
// an `:alt:` describing a message that was never in the frame: the refusal was
// then a timed state that deleted itself four seconds after it appeared, and
// the capture was still working when it went. The web app now keeps an ERROR
// until it is dismissed, and `assertCropStillFramed` in `capture.mjs` is why a
// future variant of that failure would fail the run instead of shipping.
// ---------------------------------------------------------------------------

/** @returns {Array<Object>} */
function buildDataLoadingRefusalScenarios() {
  // Two screenshots back to back. Everything the settle loop would otherwise
  // wait for has already been waited for by the steps below — the dataset is
  // loaded and counted, the canvas has stopped drawing, and the notification
  // center is empty until the refusal lands in it — so a long gap buys
  // nothing.
  const REFUSAL_SETTLE = Object.freeze({ attempts: 2, gapMs: 0 });

  // A refusal is reported with `notifications.fail(...)`, which turns the
  // loading row into an ERROR without naming a duration, and an ERROR stays
  // until it is dismissed (`DEFAULT_DURATIONS_MS` in the web app's
  // `notification-center.js`). The subject therefore holds still once it has
  // landed; what does not hold still is everything raised before it, so the
  // center is drained first (see `NOTIFICATIONS_DRAINED`). That is also what
  // makes the figure show one message rather than four.
  //
  // Selecting a file is a `change` on a hidden input, so the Session panel is
  // opened and scrolled to first: the notification is captured, but a reader
  // who reruns this should see the control that raised it.
  const AT_LOCAL_CONTROLS = [
    PANCREAS_READY,
    { openSection: '#session-section' },
    { scrollIntoView: '#user-data-open-btn' },
    NOTIFICATIONS_DRAINED,
  ];

  /**
   * Offer one file to the picker behind **Open… › File…** (it takes an
   * `.h5ad` or a `.zarr.zip`) and wait for the notification text.
   *
   * @param {(directory: string) => Promise<string>} write - writes the fixture
   * @param {string} text - the substring the notification must carry
   */
  const offerH5ad = (write, text) => ({
    run: async page => {
      const { mkdtemp } = await import('node:fs/promises');
      const { tmpdir } = await import('node:os');
      const { join } = await import('node:path');
      const directory = await mkdtemp(join(tmpdir(), 'cellucid-docs-'));
      const fixture = await write(directory);
      await page.locator('#user-data-file-input').setInputFiles(fixture);
      await page.waitForFunction(
        needle => (
          document.querySelector('#notification-center')?.textContent
            ?.includes(needle) === true
        ),
        text,
        { timeout: 120_000 }
      );
    },
  });

  return [
    // -------------------------------------------- a CSV renamed to `.h5ad`
    {
      id: 'loading-refusal-h5ad-wrong-file',
      topic: 'data_loading',
      name: 'fail-h5ad-wrong-file',
      describes:
        'The failed job Opening not-really.h5ad with its (i) open: "The '
        + 'selected file is not a valid HDF5 file, so it cannot be an AnnData '
        + '(.h5ad) file. Save it again with anndata…", then the step it failed '
        + 'at and the details.',
      dataset: 'pancreas',
      steps: [
        ...AT_LOCAL_CONTROLS,
        offerH5ad(
          async directory => {
            // A real CSV, not random bytes. The extension is what the reader
            // got wrong; the leading bytes are what Cellucid checks.
            const { writeFile } = await import('node:fs/promises');
            const { join } = await import('node:path');
            const decoy = join(directory, 'not-really.h5ad');
            await writeFile(
              decoy,
              'cell_id,cell_type\nAAACCTG-1,T cell\nAAACGGG-1,B cell\n',
              'utf8'
            );
            return decoy;
          },
          'not a valid HDF5 file, so it cannot be an AnnData (.h5ad) file'
        ),
        failureReason('not a valid HDF5 file, so it cannot be an AnnData (.h5ad) file'),
      ],
      shot: FAILURE_SHOT,
      settle: REFUSAL_SETTLE,
    },

    // ------------------------------------------ a valid `.h5ad` with no UMAP
    // The file opens on a best guess. The notification stays until it is
    // dismissed, so it is photographed on its own, Show button included.
    {
      id: 'loading-best-guess-notification',
      topic: 'data_loading',
      name: 'best-guess-notification',
      describes:
        'A Cellucid notification reading "This file has no default UMAP '
        + '(X_umap_1d, X_umap_2d, X_umap_3d, X_umap, X_UMAP, X_wnn.umap or X_ref.umap). '
        + 'Showing \'X_pca\' as 2D. Change '
        + 'it under Session › Data mapping.", with a Show button under the '
        + 'text and a dismiss button at its right.',
      dataset: 'pancreas',
      steps: [
        ...AT_LOCAL_CONTROLS,
        offerH5ad(pcaOnlyFixture, 'This file has no default UMAP'),
      ],
      shot: {
        mode: 'element',
        selector: '#notification-center .notification:has(.notification-action)',
        padding: 6,
      },
      settle: REFUSAL_SETTLE,
    },

    // ------------------------------------------------- Open… with its menu open
    // A browser's file dialog picks files or one folder, never both, so the
    // one button asks first. The menu is a sibling list under the button, so
    // the crop spans both.
    {
      id: 'loading-open-menu',
      topic: 'data_loading',
      name: 'choose-local-data-control',
      describes:
        'Close-up of File or folder: the full-width Open… button with its '
        + 'menu open, showing File… (AnnData, Seurat/SCE .rds/.rda, Loom, 10x '
        + '.h5, .h5mu) and Folder… (Zarr, 10x outs, Xenium, MatrixMarket), '
        + 'with the pointer on File….',
      dataset: 'pancreas',
      steps: [
        ...AT_LOCAL_CONTROLS,
        { scrollIntoView: '#user-data-block' },
        { click: '#user-data-open-btn' },
        { waitFor: '#user-data-folder-item' },
      ],
      shot: {
        mode: 'region',
        selectors: ['#user-data-block', '#user-data-open-menu'],
        padding: 6,
      },
      cursor: { on: '#user-data-file-item', at: 'left', dx: 44, state: 'hover' },
      settle: REFUSAL_SETTLE,
    },

    // ---------------------------- the best guess's Show, opening the checklist
    // Data mapping never opens on its own; Show on the best-guess
    // notification is what opens its Embeddings checklist.
    {
      id: 'loading-best-guess-show',
      topic: 'data_loading',
      name: 'best-guess-show-checklist',
      describes:
        'The Data mapping group after Show on the best-guess notification: '
        + 'Embeddings open with its one row, PCA in 2D, on and marked Default and '
        + 'guessed, above the collapsed Genes, Expression values, Neighbor graph, '
        + 'Latent space and Vector fields groups and the Revert and Apply buttons.',
      dataset: 'pancreas',
      steps: [
        ...AT_LOCAL_CONTROLS,
        offerH5ad(pcaOnlyFixture, 'This file has no default UMAP'),
        { click: '#notification-center .notification-action' },
        { waitFor: '#data-mapping-embeddings' },
        { scrollIntoView: '#data-mapping-controls' },
      ],
      shot: { mode: 'element', selector: '#data-mapping-controls', padding: 8 },
      settle: REFUSAL_SETTLE,
    },

    // ------------------------------- the Embeddings list and "Other arrays"
    // Arrays that are off and wider than three columns are listed last,
    // collapsed. Garcia's 24-column `scvi` (its latent space) is one; the
    // capture fails at the waitForText below if the sample's own session
    // turns it on, rather than photographing an empty disclosure.
    {
      id: 'loading-data-mapping-other-arrays',
      topic: 'data_loading',
      name: 'data-mapping-other-arrays',
      describes:
        'The Data mapping group of the Garcia sample with its Embeddings '
        + 'checklist open as one flat list of rows, each with its checkbox, name,'
        + ' dimension and Default mark, and at its end Other arrays (1) open, '
        + 'listing scVI 1,2, which is off, with its width, 24 columns.',
      dataset: 'garcia',
      steps: [
        { run: async page => {
          await page.waitForFunction(() => (
            document.querySelector('#filter-count')?.textContent
              ?.includes('Showing all 219,731 cells') === true
          ), undefined, { timeout: 180_000 });
          await page.waitForFunction(
            () => document.documentElement.dataset.startupPhase === 'ready',
            undefined,
            { timeout: 180_000 }
          );
        } },
        NOTIFICATIONS_DRAINED,
        { openSection: '#session-section' },
        expandSessionSection('#data-mapping-toggle'),
        { run: page => page.locator('#data-mapping-disclosure .disclosure-header').first().click() },
        { waitFor: '#data-mapping-embeddings' },
        { run: page => page.locator('#data-mapping-more .disclosure-header').first().click() },
        { waitForText: '#data-mapping-more', text: '24 columns' },
        { scrollIntoView: '#data-mapping-more' },
      ],
      shot: { mode: 'region', selectors: ['#data-mapping-controls .disclosure-header-row', '#data-mapping-disclosure'], padding: 6 },
      settle: REFUSAL_SETTLE,
    },

    // --------------------------- the outlier filter without a latent space
    // `pca-only.h5ad` holds one two-column array, so nothing in it looks
    // like a latent space: the filter is its label, its (i) and one button.
    {
      id: 'filtering-outlier-no-latent',
      topic: 'filtering',
      name: 'outlier-no-latent',
      describes:
        'The Outlier filter in the legend for a file without a latent space: '
        + 'the label, its (i) and one Choose latent space button, with no '
        + 'slider, and the pointer on the button.',
      dataset: 'pancreas',
      steps: [
        ...AT_LOCAL_CONTROLS,
        offerH5ad(pcaOnlyFixture, 'This file has no default UMAP'),
        { openSection: '#coloring-filtering-section' },
        { waitForStable: '#categorical-field' },
        { select: '#categorical-field', label: 'cell_type' },
        { waitFor: '#outlier-filter-action' },
        { waitForText: '#outlier-filter-action', text: 'Choose latent space' },
        { scrollIntoView: '#outlier-filter-container' },
      ],
      shot: { mode: 'element', selector: '#outlier-filter-container', padding: 8 },
      cursor: { on: '#outlier-filter-action', at: 'right', dx: -16, state: 'hover' },
      settle: REFUSAL_SETTLE,
    },
  ];
}

/**
 * The committed `.h5ad` whose `obsm` holds only a two-column `X_pca`
 * (`fixtures/generate-refusal-fixtures.py`).
 *
 * @returns {Promise<string>}
 */
async function pcaOnlyFixture() {
  const { fileURLToPath } = await import('node:url');
  const { dirname, join } = await import('node:path');
  return join(dirname(fileURLToPath(import.meta.url)), 'fixtures', 'pca-only.h5ad');
}

// ---------------------------------------------------------------------------
// Opening data from a link: b_data_loading/14_open_from_link and the pages
// that show the Session panel.
//
// A catalog link points at the docs catalog host (the published sample
// catalog, `datasets.json` and the AnnData stores it lists, read as a linked
// folder); a single-file link points at the web repository's permissive-CORS
// mirror, which answers range requests the way a bucket or a repository's file
// host does.

function buildDataLinkScenarios() {
  const SETTLE = Object.freeze({ attempts: 2, gapMs: 0 });
  const startupReady = {
    run: page => page.waitForFunction(
      () => document.documentElement.dataset.startupPhase === 'ready',
      undefined,
      { timeout: 120_000 }
    ),
  };
  const AT_ADDRESS_BAR = [
    { openSection: '#session-section' },
    { scrollIntoView: '#data-address-block' },
  ];
  /** An `.h5ad` read in place from the permissive-CORS mirror. */
  /**
   * The Pancreas sample as an `.h5ad`, read in place from a loopback host of
   * this run that answers range requests as a bucket does.
   */
  const linkedFile = async () => {
    const { dirname, basename } = await import('node:path');
    const file = await formatFixture('pancreas.h5ad');
    return { data: `${await serveFolder(dirname(file))}/${basename(file)}` };
  };
  const LINKED_FILE_OPEN = [
    startupReady,
    { run: page => page.waitForFunction(
      () => document.getElementById('dataset-info')?.dataset.state === 'ready'
    ) },
    // The read line counts on while the first views are read; the box is
    // photographed once it says what was read, not "Reading…".
    { run: page => page.waitForFunction(() => {
      const line = document.getElementById('dataset-read');
      return line !== null && !line.hidden && !/Reading/.test(line.textContent);
    }, undefined, { timeout: 120_000 }) },
  ];

  return [
    {
      id: 'loading-session-panel',
      topic: 'data_loading',
      name: 'data-loading-session-panel',
      describes:
        'The Session panel with the Pancreatic endocrinogenesis sample loaded: '
        + 'the Dataset box with its name, cells and genes, format and host, '
        + 'description and a collapsed Details; Open data with the Sample '
        + 'dataset dropdown, My datasets naming the open sample, the Open… '
        + 'button and the Link or server bar; the Stored line; and the '
        + 'collapsed Subsampling and Data mapping sections.',
      dataset: 'pancreas',
      steps: [PANCREAS_READY, NOTIFICATIONS_DRAINED, { openSection: '#session-section' }],
      shot: { mode: 'element', selector: '#session-section', padding: 6 },
    },
    {
      id: 'loading-session-panel-dark',
      topic: 'data_loading',
      name: 'data-loading-session-panel-dark',
      describes:
        'The same Session panel in the dark theme: the Dataset box, Open data '
        + 'with the Sample dataset dropdown, My datasets, Open… and the Link or '
        + 'server bar, the Stored line, and the collapsed Subsampling and Data '
        + 'mapping sections.',
      dataset: 'pancreas',
      theme: 'dark',
      steps: [
        PANCREAS_READY,
        { openSection: '#visualization-section' },
        { select: '#theme-select', value: 'dark' },
        { run: page => page.waitForFunction(() => document.documentElement.dataset.theme === 'dark') },
        NOTIFICATIONS_DRAINED,
        { openSection: '#session-section' },
      ],
      shot: { mode: 'element', selector: '#session-section', padding: 6 },
    },
    {
      id: 'loading-dataset-box-details',
      topic: 'data_loading',
      name: 'dataset-box-details',
      requires: ['format-fixtures'],
      describes:
        'The Dataset box after an .h5ad file was opened from a web address: its '
        + 'name, the cells and genes line, "h5ad file" and the host, how much '
        + 'has been read in how many requests, and Details open, listing '
        + 'File, Format, Size, Read, Cells, Genes, Obs fields, Embeddings and '
        + 'the rest.',
      query: linkedFile,
      steps: [
        ...LINKED_FILE_OPEN,
        NOTIFICATIONS_DRAINED,
        { openSection: '#session-section' },
        { waitFor: '#dataset-read' },
        { click: '#dataset-details .disclosure-header' },
        { waitFor: '#dataset-details-list' },
        { scrollIntoView: '#dataset-facts' },
      ],
      shot: { mode: 'element', selector: '#dataset-facts', padding: 6 },
      settle: SETTLE,
    },
    {
      id: 'loading-link-control-typed',
      topic: 'data_loading',
      name: 'open-from-link-control',
      describes:
        'The Link or server bar with "zenodo:23288289" typed into it, the '
        + 'pointer on its Open button.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...AT_ADDRESS_BAR,
        { fill: '#data-address', value: 'zenodo:23288289' },
      ],
      shot: { mode: 'element', selector: '#data-address-block', padding: 8 },
      cursor: { on: '#data-address-open-btn', state: 'hover' },
    },
    {
      // A catalog of several datasets lists them in the dataset dropdown,
      // whose label then names the catalog's host, so the crop is the whole
      // Open data group: the dropdown above, the Link line below.
      id: 'loading-link-catalog-connected',
      topic: 'data_loading',
      name: 'connect-data-link',
      describes:
        'The Open data group connected to a dataset catalog folder: the '
        + 'dropdown labeled "Dataset from" the catalog\'s host and naming the '
        + 'open dataset, My datasets, Open…, and the Link or server bar '
        + 'holding the address, with one line under it reading Link, the host '
        + 'and a compact Disconnect button.',
      dataset: 'pancreas',
      query: urls => ({ data: `${urls.catalogOrigin}/` }),
      steps: [
        PANCREAS_READY,
        NOTIFICATIONS_DRAINED,
        ...AT_ADDRESS_BAR,
        { waitFor: '#data-link-disconnect-container' },
        { waitForText: 'label[for="dataset-select"]', text: 'Dataset from' },
      ],
      shot: { mode: 'element', selector: '#open-data-controls', padding: 8 },
      settle: SETTLE,
    },
    {
      // `cellucid serve` on the Pancreas sample's own store, on a free
      // loopback port, opened by typing its address. The server is the
      // product's own; it is stopped when the capture process exits.
      id: 'loading-address-server-connected',
      topic: 'data_loading',
      name: 'connect-remote-server',
      requires: ['cellucid-serve'],
      describes:
        'The Link or server bar holding the address of a Cellucid '
        + 'server on this computer, with one line under it reading Server, the '
        + 'server\'s address and a compact Disconnect button.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        NOTIFICATIONS_DRAINED,
        ...AT_ADDRESS_BAR,
        { run: async page => {
          const address = await serveSampleStore('pancreas.zarr');
          await page.fill('#data-address', address);
          await page.click('#data-address-open-btn');
          await page.waitForSelector('#remote-disconnect-container', { state: 'visible', timeout: 120_000 });
        } },
        { run: page => page.mouse.move(4, 995) },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'element', selector: '#data-address-block', padding: 8 },
      settle: SETTLE,
    },
    {
      id: 'loading-link-refusal-unrecognised',
      topic: 'data_loading',
      name: 'fail-data-link-unrecognised',
      describes:
        'A Cellucid notification reading "Cellucid does not recognize "not a '
        + 'link"", followed by the kinds of link it opens.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...AT_ADDRESS_BAR,
        NOTIFICATIONS_DRAINED,
        { fill: '#data-address', value: 'not a link' },
        { click: '#data-address-open-btn' },
        { waitForText: '#notification-center', text: 'does not recognize' },
      ],
      shot: { mode: 'element', selector: '#notification-center', padding: 10 },
      settle: SETTLE,
    },
  ];
}

/**
 * Serve one store of the sample catalog with `cellucid serve` on a free
 * loopback port and return the address to type into the bar
 * (`127.0.0.1:<port>`) once its health endpoint answers. The executable is
 * `$CELLUCID_CLI`, else `cellucid` on the PATH; the catalog is
 * `$CELLUCID_DATASETS_ROOT/anndata`, as in `capture.mjs`. The server is
 * stopped when this process exits.
 *
 * @param {string} storeName - a store in the catalog folder
 * @returns {Promise<string>}
 */
async function serveSampleStore(storeName) {
  const { spawn } = await import('node:child_process');
  const { fileURLToPath } = await import('node:url');
  const { dirname, join, resolve } = await import('node:path');
  const here = dirname(fileURLToPath(import.meta.url));
  const datasets = process.env.CELLUCID_DATASETS_ROOT
    ?? resolve(here, '..', '..', '..', '..', 'cellucid-datasets');
  const { cellucid } = requirement('cellucid-serve');
  const port = await freePort(`cellucid serve ${storeName}`);
  const child = spawn(cellucid, [
    'serve', join(datasets, 'anndata', storeName),
    '--host', '127.0.0.1', '--port', String(port),
    '--no-browser', '--no-web-ui', '--quiet',
  ], { stdio: 'ignore' });
  let spawnError = null;
  child.once('error', error => { spawnError = error; });
  process.once('exit', () => child.kill());
  const deadline = Date.now() + 60_000;
  for (;;) {
    if (spawnError !== null) {
      throw new Error(`cellucid serve could not start: ${spawnError.message}`);
    }
    if (child.exitCode !== null) {
      throw new Error(`cellucid serve exited with status ${child.exitCode}`);
    }
    try {
      const health = await fetch(`http://127.0.0.1:${port}/_cellucid/health`);
      if (health.ok) return `127.0.0.1:${port}`;
    } catch {
      // Not listening yet.
    }
    if (Date.now() > deadline) {
      child.kill();
      throw new Error(`cellucid serve did not answer on port ${port} within 60 s`);
    }
    await new Promise(next => setTimeout(next, 250));
  }
}

// ---------------------------------------------------------------------------
// Highlighting and selection: f_highlighting_selection.
//
// Every figure is a real gesture on the Pancreas sample, made the way the
// pages tell a reader to make it: a tool button, then `Alt` held while the
// mouse presses, drags and releases over the plot. The 2D embedding is used
// because a flat projection makes the geometry of a gesture legible, and the
// gestures are fixed CSS coordinates in the fixed 1440x1000 viewport over that
// fixed view. A coordinate is only as good as the camera it was measured
// against, so every gesture that completes asserts the step readout the panel
// writes for it (`Step 1: 826 cells`, `Step 1: 591 cells`, …; the one lasso
// over a 3D view follows its cells instead, `lassoAroundCategory`) and every
// gesture that is photographed mid-drag asserts the drag class the renderer
// puts on the canvas. A moved default camera therefore fails the capture
// instead of photographing a different selection under an unchanged caption.
// ---------------------------------------------------------------------------

/**
 * The one lasso every lasso figure draws, as viewport CSS points: an ellipse
 * of 36 segments around the upper part of the left lobe of the 2D embedding
 * (mostly Ductal cells), starting at its lower-left and running clockwise.
 * The whole loop encloses 826 cells.
 *
 * @param {number} fraction how much of the loop has been drawn, 0..1
 * @returns {Array<{x: number, y: number}>}
 */
function highlightLassoPath(fraction) {
  const centerX = 535;
  const centerY = 400;
  const radiusX = 95;
  const radiusY = 140;
  const segments = 36;
  const start = 0.75 * Math.PI;
  const points = [];
  for (let index = 0; index <= Math.round(segments * fraction); index += 1) {
    const angle = start + (2 * Math.PI * index) / segments;
    points.push({
      x: Math.round(centerX + radiusX * Math.cos(angle)),
      y: Math.round(centerY + radiusY * Math.sin(angle)),
    });
  }
  return points;
}

/**
 * A straight drag as twelve evenly spaced pointer positions.
 *
 * @param {{x: number, y: number}} from
 * @param {{x: number, y: number}} to
 */
function highlightDragPath(from, to) {
  const points = [];
  for (let index = 0; index <= 12; index += 1) {
    points.push({
      x: Math.round(from.x + ((to.x - from.x) * index) / 12),
      y: Math.round(from.y + ((to.y - from.y) * index) / 12),
    });
  }
  return points;
}

/**
 * Hold `Alt`, press at the first point and move through the rest — the
 * gesture every highlight tool reads. `release: false` leaves the button and
 * `Alt` held, which is how a figure shows a gesture in progress: the preview
 * the renderer paints while dragging exists only while the button is down.
 *
 * @param {import('@playwright/test').Page} page
 * @param {Array<{x: number, y: number}>} path
 * @param {{release: boolean}} options
 */
async function altGesture(page, path, { release }) {
  const [first, ...rest] = path;
  await page.mouse.move(first.x, first.y);
  await page.keyboard.down('Alt');
  await page.mouse.down();
  for (const point of rest) {
    await page.mouse.move(point.x, point.y, { steps: 3 });
  }
  if (release) {
    await page.mouse.up();
    await page.keyboard.up('Alt');
  }
}

/**
 * A lasso around the cells of one category of the coloring, where the viewer
 * draws them inside `within`: the hull of the places its own pick finds them
 * (`placesOfCategories`). For a 3D view, whose camera is the sample's and moves with its preset.
 *
 * @param {import('@playwright/test').Page} page
 * @param {string} category
 * @param {{left: number, top: number, right: number, bottom: number}} within CSS pixels
 * @returns {Promise<Array<{x: number, y: number}>>}
 */
async function lassoAroundCategory(page, category, within) {
  const drawn = (await page.evaluate(placesOfCategories, 6))[category] ?? [];
  const points = drawn.filter(({ x, y }) => (
    x >= within.left && x <= within.right && y >= within.top && y <= within.bottom
  ));
  if (points.length < 3) throw new Error(`No cells of ${category} are drawn where the lasso goes.`);
  // Andrew's monotone chain: the lower hull, then the upper one.
  points.sort((a, b) => a.x - b.x || a.y - b.y);
  const chain = ordered => {
    const hull = [];
    for (const point of ordered) {
      while (hull.length > 1) {
        const [a, b] = hull.slice(-2);
        if ((b.x - a.x) * (point.y - a.y) - (b.y - a.y) * (point.x - a.x) > 0) break;
        hull.pop();
      }
      hull.push(point);
    }
    return hull.slice(0, -1);
  };
  const hull = [...chain(points), ...chain([...points].reverse())];
  return [...hull, hull[0]];
}

/**
 * Draw the pointer glyph where a canvas gesture is, plus any rings.
 *
 * `capture.mjs`'s own `cursor` field anchors to an element and, for `press`,
 * issues a real `mouse.down()`. A gesture on the canvas is neither: its point
 * is a coordinate in the plot, and the button is either already held (a
 * second press would restart the gesture) or already released (a fresh
 * press would start a new one). So the glyph is painted here, with the same
 * overlay code, at the coordinate the gesture actually used, and the real
 * pointer is left exactly where the gesture left it.
 *
 * @param {import('@playwright/test').Page} page
 * @param {{x: number, y: number}} point
 * @param {Array<{on: string, label?: string}>} [rings]
 */
async function paintGesturePointer(page, point, rings = []) {
  const ringRects = [];
  for (const ring of rings) {
    const box = await page.locator(ring.on).first().boundingBox();
    if (box === null || box.width <= 0 || box.height <= 0) {
      throw new Error(`Ring selector has no painted area: ${ring.on}`);
    }
    ringRects.push({ ...box, label: ring.label ?? null });
  }
  await page.evaluate(paintOverlay, {
    rootId: OVERLAY_ROOT_ID,
    cursor: { x: point.x, y: point.y, state: 'press' },
    rings: ringRects,
  });
}

/** @returns {Array<Object>} */
function buildHighlightingScenarios() {
  const PANEL = { mode: 'element', selector: '#highlighted-cells-section', padding: 6 };
  const WINDOW = { mode: 'window' };
  const settle = { attempts: 20, gapMs: 220 };
  const readout = text => ({ waitForText: '#highlight-mode-description', text });

  const LASSO_END = highlightLassoPath(0.8).at(-1);
  const BETA_CELL = { x: 1060, y: 400 };
  const EMPTY_SPACE = { x: 860, y: 250 };
  // A point on a drawn cell of the left lobe: a press between cells picks
  // nothing (the lobe is sparse at the size cells are drawn), and the press
  // then starts no selection gesture at all.
  const SEED = { x: 545, y: 440 };
  // Proximity drags outward and KNN drags up, by the same 112 px, from the
  // same seed cell, so the two figures compare like with like.
  const PROXIMITY_END = { x: 645, y: 490 };
  const KNN_END = { x: 545, y: 328 };

  /**
   * Pancreas, flat 2D view in Planar navigation, the given coloring, and
   * every other open section collapsed so Highlighting sits whole in the
   * window. The notification center drained is what makes the view final
   * before the first coordinate is used.
   */
  const ready2d = field => [
    PANCREAS_READY,
    { waitForStable: '#categorical-field' },
    { select: '#categorical-field', label: field },
    {
      waitForText: '#stats',
      text: field === 'None' ? 'Field: None' : `Field: ${field} (category)`,
    },
    showMap(2),
    // Every other section collapsed, so the panel fits.
    onlySections('#highlighted-cells-section'),
    NOTIFICATIONS_DRAINED,
  ];
  const READY = ready2d('cell_type');

  const LASSO_RELEASED = [
    ...READY,
    { click: '#highlight-mode-lasso' },
    { run: page => altGesture(page, highlightLassoPath(1), { release: true }) },
    readout('Step 1: 826 cells'),
  ];
  const LASSO_CONFIRMED = [
    ...LASSO_RELEASED,
    { click: '#lasso-confirm-btn' },
    { waitForText: '#highlight-count', text: '826 cells highlighted' },
    // Off the panel, so no control keeps the hover styling of the click.
    { run: page => page.mouse.move(1300, 940) },
  ];
  const ANNOTATION_CLICKED = [
    ...READY,
    { run: page => altGesture(page, [BETA_CELL], { release: true }) },
    readout('Step 1: 591 cells'),
  ];

  return [
    {
      id: 'highlighting-choose-mode',
      topic: 'highlighting_selection',
      name: 'choose-highlight-mode',
      describes:
        'The Highlighting panel before anything is selected: the Selection (i) '
        + 'and the five Tool buttons — Same category (active), Neighbors, Within '
        + 'radius, Lasso and Box — ringed, with the pointer on Lasso, and the line '
        + 'that says the active one\'s gesture under them; the Select mode '
        + 'switch, off; Highlights with one page tab reading Page 1 (0), the '
        + 'empty list reading No cells highlighted, and Tint the other cells, on; '
        + 'and the collapsed Create categorical.',
      dataset: 'pancreas',
      steps: [...READY, { scrollIntoView: '#highlighted-cells-section' }],
      shot: PANEL,
      cursor: { on: '#highlight-mode-lasso', at: 'center', state: 'hover' },
      rings: [{ on: '#highlight-mode', label: '1' }],
      settle,
    },
    {
      id: 'highlighting-lasso-draw',
      topic: 'highlighting_selection',
      name: '01-draw-lasso',
      describes:
        'The 2D planar Pancreas embedding mid-lasso: Alt is held, the pointer '
        + 'is pressed at the end of a dotted path drawn most of the way round the'
        + ' upper part of the left lobe, and the cells the path already encloses '
        + 'are drawn in the highlight color and the others pale, while the panel '
        + 'shows no step yet.',
      dataset: 'pancreas',
      steps: [
        ...READY,
        { click: '#highlight-mode-lasso' },
        { run: page => altGesture(page, highlightLassoPath(0.8), { release: false }) },
        { waitFor: '#glcanvas.lassoing' },
        { run: page => paintGesturePointer(page, LASSO_END) },
      ],
      shot: WINDOW,
      settle,
    },
    {
      id: 'highlighting-lasso-step',
      topic: 'highlighting_selection',
      name: '02-review-lasso-step',
      describes:
        'The Highlighting panel after the lasso was released, showing the step '
        + 'readout "Step 1: 826 cells" with the help line "Alt to intersect, '
        + 'Shift+Alt to add, Ctrl+Alt to subtract", and the ringed Confirm, undo, '
        + 'redo and Cancel step controls with the pointer on Confirm; the page '
        + 'tab still reads Page 1 (0) and the list still reads "No cells '
        + 'highlighted".',
      dataset: 'pancreas',
      steps: [...LASSO_RELEASED, { scrollIntoView: '#highlighted-cells-section' }],
      shot: PANEL,
      cursor: { on: '#lasso-confirm-btn', at: 'right', dx: -12, state: 'hover' },
      rings: [{ on: '#lasso-step-controls', label: '2' }],
      settle,
    },
    {
      id: 'highlighting-lasso-confirmed',
      topic: 'highlighting_selection',
      name: '03-confirm-lasso-group',
      describes:
        'The Highlighting panel after Confirm: the page tab reads Page 1 '
        + '826, and the ringed group list shows the summary "826 cells '
        + 'highlighted", CSV, .h5ad and Clear buttons, and one group row '
        + 'labeled "Lasso" with a checkbox, its count 826 and a remove '
        + 'control.',
      dataset: 'pancreas',
      steps: [...LASSO_CONFIRMED, { scrollIntoView: '#highlighted-cells-section' }],
      shot: PANEL,
      rings: [{ on: '#highlighted-groups', label: '3' }],
      settle,
    },
    {
      id: 'highlighting-lasso-result-window',
      topic: 'highlighting_selection',
      name: '04-view-highlighted-cells',
      describes:
        'The whole window after confirming the lasso group: the 826 enclosed '
        + 'cells in the upper part of the left lobe are drawn in the highlight '
        + 'color, and the Highlighting panel reports 826 cells highlighted with '
        + 'one Lasso group.',
      dataset: 'pancreas',
      steps: LASSO_CONFIRMED,
      shot: WINDOW,
      settle,
    },
    {
      id: 'highlighting-annotation-click',
      topic: 'highlighting_selection',
      name: 'select-category-by-click',
      describes:
        'The Same category tool after Alt+click on a cell of the green Beta arm: '
        + 'all 591 Beta cells are drawn in the highlight color, a tooltip by the'
        + ' pointer names Beta, 591 cells and cell_type, and the panel reads Step'
        + ' 1: 591 cells with the help line "Alt to replace, Shift+Alt to add, '
        + 'Ctrl+Alt to subtract" above the Confirm, undo, redo and Cancel '
        + 'controls.',
      dataset: 'pancreas',
      steps: [
        ...ANNOTATION_CLICKED,
        { run: page => paintGesturePointer(page, BETA_CELL) },
      ],
      shot: WINDOW,
      settle,
    },
    {
      id: 'highlighting-proximity-drag',
      topic: 'highlighting_selection',
      name: 'drag-proximity-radius',
      describes:
        'The Within radius tool mid-drag on the 2D embedding: a dashed circle '
        + 'centered on a dot at the seed cell in the left lobe, the cells '
        + 'inside it drawn in the highlight color, and the pointer pressed '
        + 'inside the circle, below and to the right of the seed.',
      dataset: 'pancreas',
      steps: [
        ...READY,
        { click: '#highlight-mode-proximity' },
        {
          run: page => altGesture(
            page, highlightDragPath(SEED, PROXIMITY_END), { release: false }
          ),
        },
        { waitFor: '#glcanvas.proximity-dragging' },
        { run: page => paintGesturePointer(page, PROXIMITY_END) },
      ],
      shot: WINDOW,
      settle,
    },
    {
      id: 'highlighting-knn-drag',
      topic: 'highlighting_selection',
      name: 'drag-knn-degree',
      describes:
        'The Neighbors tool mid-drag from the same seed cell, dragged upward by the '
        + 'same distance: a small dashed circle labeled 3° around the seed, and '
        + 'the highlighted cells spreading through the left lobe along the '
        + 'neighbor graph rather than filling a disc, with the pointer pressed '
        + 'above the seed.',
      dataset: 'pancreas',
      steps: [
        ...READY,
        { click: '#highlight-mode-knn' },
        // Entering KNN mode loads the neighbor graph if it is not loaded yet,
        // under a "Loading neighbor graph" notification, and a press made
        // before it lands only starts that load. Draining the notification
        // center waits for the load (and its completion notice) to finish.
        NOTIFICATIONS_DRAINED,
        {
          run: page => altGesture(
            page, highlightDragPath(SEED, KNN_END), { release: false }
          ),
        },
        { waitFor: '#glcanvas.knn-dragging' },
        { run: page => paintGesturePointer(page, KNN_END) },
      ],
      shot: WINDOW,
      settle,
    },
    {
      id: 'highlighting-two-pages',
      topic: 'highlighting_selection',
      name: 'compare-highlight-pages',
      describes:
        'The Highlighting panel with two page tabs ringed — Page 1 with a '
        + 'blue swatch carrying 826, and the active Page 2 with a red swatch '
        + 'carrying 267, each with a combine (⋈) and a delete (×) control — '
        + 'the list reading 267 cells highlighted above CSV, .h5ad and Clear '
        + 'buttons and one group row, Within radius, with its count 267, and the '
        + 'pointer on the button that adds another page.',
      dataset: 'pancreas',
      steps: [
        ...LASSO_CONFIRMED,
        { click: '#add-highlight-page' },
        { waitForText: '#highlight-pages-tabs', text: 'Page 2' },
        { click: '#highlight-mode-proximity' },
        {
          run: page => altGesture(
            page,
            highlightDragPath({ x: 1090, y: 640 }, { x: 1140, y: 670 }),
            { release: true }
          ),
        },
        readout('Step 1: 267 cells'),
        { click: '#proximity-confirm-btn' },
        { waitForText: '#highlight-count', text: '267 cells highlighted' },
        { scrollIntoView: '#highlighted-cells-section' },
      ],
      shot: PANEL,
      cursor: { on: '#add-highlight-page', at: 'center', state: 'hover' },
      rings: [{ on: '#highlight-pages-tabs', label: '1' }],
      settle,
    },
    {
      id: 'highlighting-across-views',
      topic: 'highlighting_selection',
      name: 'share-highlight-across-views',
      describes:
        'Two 3D panels of the same dataset side by side with the sidebar '
        + 'closed, each under a title chip (1 · UMAP 3D · cell_type, 2 · UMAP 3D '
        + '· cell_type): the left panel at its default camera, the right'
        + ' panel zoomed out and rotated; the cells confirmed by one lasso drawn '
        + 'in the left panel are drawn in the highlight color in both.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        { waitForStable: '#categorical-field' },
        { select: '#categorical-field', label: 'cell_type' },
        { waitForText: '#stats', text: 'Field: cell_type (category)' },
        showMap(3),
        { openSection: '#compare-views-section' },
        { click: '#split-keep-view-btn' },
        {
          run: page => page.waitForFunction(() => (
            document.querySelectorAll('#split-view-badges-list > .split-badge').length === 2
          )),
        },
        // Independent cameras are what let the second panel look from
        // another angle; unlink them if the kept view started linked.
        { run: async page => {
          if (await page.getAttribute('#camera-lock-btn', 'aria-pressed') === 'true') {
            await page.click('#camera-lock-btn');
          }
        } },
        { waitFor: '#camera-lock-btn[aria-pressed="false"]' },
        { click: '#highlight-mode-lasso' },
        { click: '#sidebar-toggle' },
        SIDEBAR_CLOSED,
        NOTIFICATIONS_DRAINED,
        {
          // Zoom out and orbit the focused right panel only. The pointer
          // rests before release so no drag velocity is carried past it.
          run: async page => {
            await page.mouse.move(1080, 500);
            for (let notch = 0; notch < 5; notch += 1) {
              await page.mouse.wheel(0, 300);
              await page.waitForTimeout(80);
            }
            await page.mouse.down();
            await page.mouse.move(1260, 420, { steps: 15 });
            await page.waitForTimeout(300);
            await page.mouse.up();
          },
        },
        // One lasso, in the left panel, around the Ductal cells.
        { run: async page => {
          const path = await lassoAroundCategory(page, 'Ductal', { left: 20, top: 60, right: 700, bottom: 980 });
          await altGesture(page, path, { release: true });
          await page.waitForFunction(() => (
            /Step 1: [1-9]/.test(document.querySelector('#highlight-mode-description')?.textContent ?? '')
          ));
        } },
        { click: '#sidebar-toggle' },
        SIDEBAR_OPEN,
        { click: '#lasso-confirm-btn' },
        { run: page => page.waitForFunction(() => (
          /^\s*[1-9][\d,]* cells highlighted/.test(document.querySelector('#highlight-count')?.textContent ?? '')
        )) },
        { click: '#sidebar-toggle' },
        SIDEBAR_CLOSED,
        { run: page => page.mouse.move(720, 990) },
        NOTIFICATIONS_DRAINED,
      ],
      shot: WINDOW,
      settle,
    },
    {
      id: 'highlighting-missed-click-notice',
      topic: 'highlighting_selection',
      name: 'read-missed-click-notice',
      describes:
        'An Alt+click of the Within radius tool on empty space: the pointer is pressed above the'
        + ' embedding where no cell is drawn, and the ringed line in the '
        + 'Highlighting panel, under the tool buttons, reads "That click did not '
        + 'land on a cell, so there is nothing to select. Zoom in or raise Point '
        + 'size to make cells easier to hit: only the cells the viewer is '
        + 'currently drawing can be clicked."',
      dataset: 'pancreas',
      steps: [
        ...READY,
        { click: '#highlight-mode-proximity' },
        { run: page => altGesture(page, [EMPTY_SPACE], { release: true }) },
        readout('That click did not land on a cell'),
        {
          run: page => paintGesturePointer(page, EMPTY_SPACE, [
            { on: '#highlight-mode-description', label: '1' },
          ]),
        },
      ],
      shot: WINDOW,
      settle,
    },
    {
      id: 'highlighting-no-active-field-notice',
      topic: 'highlighting_selection',
      name: 'read-no-active-field-notice',
      describes:
        'The Highlighting panel with the Same category tool chosen and no field '
        + 'colored, and the Selection (i) tip open, its first line ringed: '
        + '"Color by a field first (Coloring & filtering), then Alt+click a '
        + 'cell."',
      dataset: 'pancreas',
      steps: [
        ...ready2d('None'),
        { scrollIntoView: '#highlighted-cells-section' },
        { click: '#highlight-selection-info-btn' },
        { waitForText: '#highlight-tool-hint', text: 'Color by a field first' },
      ],
      shot: { mode: 'region', selectors: ['#highlighted-cells-section', '#highlight-selection-info-tooltip'], padding: 6 },
      rings: [{ on: '#highlight-tool-hint', label: '1' }],
      settle,
    },
    {
      id: 'highlighting-annotation-step',
      topic: 'highlighting_selection',
      name: 'read-annotation-step',
      describes:
        'The Highlighting panel after an Alt+click on a Beta cell with Same category, '
        + 'with the ringed step readout "Step 1: 591 cells" and the help line '
        + '"Alt to replace, Shift+Alt to add, Ctrl+Alt to subtract" above '
        + 'Confirm, undo, redo and Cancel.',
      dataset: 'pancreas',
      steps: [...ANNOTATION_CLICKED, { scrollIntoView: '#highlighted-cells-section' }],
      shot: PANEL,
      rings: [{ on: '#highlight-mode-description', label: '1' }],
      settle,
    },
    {
      id: 'highlighting-named-page',
      topic: 'highlighting_selection',
      name: 'highlighting-selected-page',
      describes:
        'The Highlighting panel with one page renamed "Left lobe" carrying '
        + '826 cells, the summary "826 cells highlighted" above CSV, .h5ad '
        + 'and Clear buttons, and one group row labeled "Lasso" with its '
        + 'count 826.',
      dataset: 'pancreas',
      steps: [
        ...LASSO_CONFIRMED,
        // Rename by double-clicking the tab name, as the UI page documents.
        { run: page => page.dblclick('.highlight-page-tab-name') },
        { fill: '.highlight-page-tab-input', value: 'Left lobe' },
        { press: 'Enter' },
        { waitForText: '#highlight-pages-tabs', text: 'Left lobe' },
        // Enter returns focus to the tab; a click on the summary line moves
        // it off, so the tab is drawn without a keyboard focus ring.
        { click: '#highlight-count' },
        { run: page => page.mouse.move(1300, 940) },
        { scrollIntoView: '#highlighted-cells-section' },
      ],
      shot: PANEL,
      settle,
    },
  ];
}


// ---------------------------------------------------------------------------
// Multiview: c_core_interactions and n_benchmarking_performance.
//
// Grid compare lays its panels out in the presented area — the part of the
// canvas the sidebar does not cover — as equal cells (`resolvePresentedLayout`
// in the web app's `rendering/viewer/presented-view-layout.js`). These figures
// exist to show that layout, so each one asserts it before the shutter rather
// than trusting it: every panel's title chip is centered on the panel it
// labels, so the chips' centers pin down where the panels are.
// ---------------------------------------------------------------------------

/** @returns {Array<Object>} */
function buildMultiviewScenarios() {
  const settle = { attempts: 20, gapMs: 220 };

  /** Color the selected view and wait for the stats line to say so. */
  const colorBy = (select, field, kind) => [
    { waitForStable: select },
    { select, label: field },
    { waitForText: '#stats', text: `Field: ${field} (${kind})` },
    READS_SETTLED,
  ];

  /**
   * Keep view: the live view becomes badge 1 and the new snapshot, badge 2,
   * is the selected view. The grid exists once both badges and both panel
   * title chips do.
   */
  const KEEP_VIEW = [
    { openSection: '#compare-views-section' },
    { click: '#split-keep-view-btn' },
    {
      run: page => page.waitForFunction(() => (
        document.querySelectorAll('#split-view-badges-list > .split-badge').length === 2
        && document.querySelectorAll('#view-title-layer .view-title-chip').length === 2
      )),
    },
  ];

  /**
   * The published sample's camera is framed for one full-window view; a panel
   * a little under half as wide shows the embedding too close. A wheel
   * notch over the right panel zooms both panels out (the cameras are locked),
   * and the pointer then rests in the bottom-left corner of the window, clear of
   * the embedding and of every control, so nothing in the frame carries hover
   * styling.
   */
  const ZOOM_OUT = {
    run: async page => {
      await page.mouse.move(1150, 500);
      await page.mouse.wheel(0, 300);
      await page.mouse.move(150, 995);
    },
  };

  /**
   * The layout under test: two equal panels side by side, starting at the
   * sidebar's right edge when it is open and at the window's left edge when it
   * is closed. Waiting for it, rather than reading it once, also waits out the
   * sidebar's open/close slide.
   */
  const TWO_EQUAL_PANELS_IN_PRESENTED_AREA = {
    run: page => page.waitForFunction(() => {
      const sidebar = document.querySelector('#sidebar');
      const left = sidebar.classList.contains('hidden')
        ? 0
        : Math.ceil(sidebar.getBoundingClientRect().right);
      const chips = [...document.querySelectorAll('#view-title-layer .view-title-chip')];
      const panelWidth = (window.innerWidth - left) / chips.length;
      return chips.length === 2 && chips.every((chip, index) => {
        const rect = chip.getBoundingClientRect();
        const centre = rect.left + rect.width / 2;
        return Math.abs(centre - (left + panelWidth * (index + 0.5))) < 1;
      });
    }),
  };

  /** Scroll the sidebar so one section's header sits at its top edge. */
  const scrollSidebarTo = selector => ({
    run: page => page.locator(selector).evaluate(
      element => element.scrollIntoView({ block: 'start' })
    ),
  });

  return [
    {
      id: 'core-multiview-two-panels',
      topic: 'web_app',
      name: 'multiview-two-panels',
      describes:
        'The whole window in Grid compare with the sidebar open: two equal '
        + 'panels to the right of the sidebar show the Pancreas 2D UMAP from '
        + 'the same linked camera — view 1 colored by cell_type, view 2 '
        + 'recolored by S_score on a Viridis scale — each under a title chip '
        + 'naming its embedding and field. The sidebar shows Compare views '
        + 'with the two view rows, each naming UMAP · 2D and marked linked '
        + 'and Planar, Keep view, Link cameras, Layout Grid compare and '
        + 'Clear.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...colorBy('#categorical-field', 'cell_type', 'category'),
        ...KEEP_VIEW,
        // The snapshot is the selected view, so this recolors it alone.
        ...colorBy('#continuous-field', 'S_score', 'continuous'),
        { waitForText: '#view-title-layer .view-title-chip.active', text: 'S_score' },
        ZOOM_OUT,
        TWO_EQUAL_PANELS_IN_PRESENTED_AREA,
        scrollSidebarTo('#compare-views-section'),
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      settle,
    },
    {
      id: 'performance-dark-theme-multiview',
      topic: 'web_app',
      name: 'dark-theme-multiview',
      describes:
        'The whole window in the dark theme on the Grid (dark) background, '
        + 'in Grid compare with the sidebar open: two equal panels show the '
        + 'Pancreas 2D UMAP colored by cell_type from the same linked camera, '
        + 'each under a title chip. The sidebar shows Visualization with '
        + 'Theme Dark and Background Grid (dark), and Compare views below it '
        + 'with the two view rows.',
      dataset: 'pancreas',
      theme: 'dark',
      steps: [
        PANCREAS_READY,
        { openSection: '#visualization-section' },
        { select: '#theme-select', value: 'dark' },
        { run: page => page.waitForFunction(() => document.documentElement.dataset.theme === 'dark') },
        { select: '#background-select', value: 'grid-dark' },
        ...colorBy('#categorical-field', 'cell_type', 'category'),
        ...KEEP_VIEW,
        ZOOM_OUT,
        TWO_EQUAL_PANELS_IN_PRESENTED_AREA,
        scrollSidebarTo('#visualization-section'),
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      settle,
    },
    {
      id: 'core-connectivity-multiview',
      topic: 'web_app',
      name: 'connectivity-multiview',
      describes:
        'Two equal panels filling the whole window with the sidebar closed '
        + '(the ☰ button at the top left), both showing the Pancreas 2D UMAP '
        + 'colored by cell_type from the same linked camera, each under a '
        + 'title chip, and in both the neighbor-graph edges, drawn at line '
        + 'width 2.0, form a gray web between the cells.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...colorBy('#categorical-field', 'cell_type', 'category'),
        ...KEEP_VIEW,
        // Turned on after the snapshot exists and while it is the selected
        // view, so edges in the live panel show the setting reaching it too.
        { openSection: '#visualization-section' },
        { run: page => page.check('#toggle-connectivity') },
        { waitForText: '#connectivity-info', text: '33.5K total · 33.5K visible · 33.5K shown' },
        // Thicker than the 1.0 default so the edges survive the page's
        // downscale; the alt text names the width.
        {
          run: async page => {
            await page.fill('#connectivity-width', '20');
            await page.dispatchEvent('#connectivity-width', 'change');
          },
        },
        { waitForText: '#connectivity-width-display', text: '2.0' },
        { click: '#sidebar-toggle' },
        SIDEBAR_CLOSED,
        ZOOM_OUT,
        TWO_EQUAL_PANELS_IN_PRESENTED_AREA,
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      settle,
    },
  ];
}

// ---------------------------------------------------------------------------
// The documentation home page (docs/index.md).
//
// The home page places its images with its own `<img>` markup rather than a
// `{figure}`: each picture exists in a light and a dark variant, shown by the
// theme the reader picked, and the hero also at two widths for `srcset`. So
// these scenarios emit WebP at a fixed quality instead of PNG — a full-window
// capture of hundreds of thousands of cells is megabytes as PNG and a few
// hundred kilobytes as WebP — and they name their width:
//
//   hero      1280 and 2400 px: the page column is at most 70rem (1120 CSS
//             px), so 1280 serves a 1x screen and a phone, 2400 a 2x screen.
//   features  1080 px: a feature card is at most about 540 CSS px wide, so
//             1080 is 2x there and about 3x on a phone, where it spans the
//             screen.
//
// Every scene is the app's own look, on the backdrop each theme is shown on
// (Studio in light, Nebula in dark), with the published sample data.
// ---------------------------------------------------------------------------

/** @returns {Array<Object>} */
function buildHomeScenarios() {
  const settle = { attempts: 24, gapMs: 250 };
  const WEBP = { format: 'webp', quality: 0.86 };
  const THEMES = [
    { theme: 'light', background: 'studio', backdropName: 'Studio' },
    { theme: 'dark', background: 'nebula', backdropName: 'Nebula' },
  ];

  /** The app's theme and backdrop, set the way a reader sets them. */
  const look = ({ theme, background }) => [
    { openSection: '#visualization-section' },
    { waitForStable: '#theme-select' },
    { select: '#theme-select', value: theme },
    {
      run: page => page.waitForFunction(
        expected => document.documentElement.dataset.theme === expected,
        theme
      ),
    },
    { select: '#background-select', value: background },
  ];

  const colorBy = (select, field, kind) => [
    { waitForStable: select },
    { select, label: field },
    { waitForText: '#stats', text: `Field: ${field} (${kind})` },
    READS_SETTLED,
  ];

  /** Only these accordion sections open, the first at the top of the sidebar. */
  const onlySections = (...open) => ({
    run: page => page.evaluate(wanted => {
      for (const section of document.querySelectorAll('details.accordion-section')) {
        section.open = wanted.includes(`#${section.id}`);
      }
      document.querySelector(wanted[0])?.scrollIntoView({ block: 'start' });
    }, open),
  });

  /**
   * Come a little closer, so the map fills the space beside the sidebar; then
   * rest the pointer below the sidebar, clear of the canvas (whose hover shows
   * cell info) and of every control.
   */
  const CLOSER = {
    run: async page => {
      await page.mouse.move(865, 500);
      await page.mouse.wheel(0, -200);
      await page.mouse.move(150, 995);
    },
  };

  /** Two wheel notches closer over the canvas, then the pointer at rest. */
  const CLOSER_2D = {
    run: async page => {
      await page.mouse.move(880, 500);
      for (let notch = 0; notch < 2; notch += 1) {
        await page.mouse.wheel(0, -200);
        await page.waitForTimeout(80);
      }
      await page.mouse.move(150, 995);
    },
  };

  const CLOSE_SIDEBAR = [
    { click: '#sidebar-toggle' },
    SIDEBAR_CLOSED,
  ];

  const hero = (variant, width) => ({
    id: `home-hero-${variant.theme}-${width}`,
    topic: 'home',
    name: `hero-${variant.theme}-${width}`,
    describes:
      `Cellucid in the ${variant.theme} theme on the ${variant.backdropName} `
      + 'backdrop: the UMAP of the developing human immune system atlas '
      + `(Suo), all ${SUO_CELLS} cells colored by cell type, beside the Coloring `
      + 'and filtering panel, whose legend lists each cell type.',
    dataset: 'suo',
    theme: variant.theme,
    steps: [
      SUO_READY,
      ...look(variant),
      ...colorBy('#categorical-field', 'cell_type', 'category'),
      onlySections('#coloring-filtering-section', '#highlighted-cells-section'),
      CLOSER,
      NOTIFICATIONS_DRAINED,
    ],
    shot: { mode: 'window' },
    settle,
    emitWidth: width,
    ...WEBP,
  });

  const feature = (variant, { key, describes, dataset, steps, shot, settle: own }) => ({
    id: `home-feature-${key}-${variant.theme}`,
    topic: 'home',
    name: `feature-${key}-${variant.theme}`,
    describes: describes(variant),
    dataset,
    theme: variant.theme,
    steps: steps(variant),
    shot: shot ?? { mode: 'window' },
    settle: own ?? settle,
    emitWidth: 1080,
    ...WEBP,
  });

  const FEATURES = [
    {
      key: 'genes',
      dataset: 'pancreas',
      describes: variant =>
        `The Pancreas 2D UMAP in the ${variant.theme} theme, colored by `
        + 'expression of the gene Ttr on a log color scale (Viridis): '
        + 'brightest in the endocrine cells on the right, a darker gradient '
        + 'along the trajectory, and pale gray for the few cells with none; '
        + 'the color bar is open in the sidebar.',
      steps: variant => [
        PANCREAS_READY,
        ...look(variant),
        showMap(2),
        onlySections('#coloring-filtering-section'),
        { waitForStable: '#gene-expression-search' },
        { fill: '#gene-expression-search', value: 'Ttr' },
        { waitFor: '#gene-expression-dropdown .dropdown-item' },
        {
          run: page =>
            page.locator('#gene-expression-dropdown .dropdown-item').first().click(),
        },
        { waitForText: '#stats', text: 'Field: Ttr (continuous)' },
        { waitFor: '#legend button.switch[aria-checked="true"]:has-text("Log color scale")' },
        { run: page => page.locator('#gene-expression-search').blur() },
        CLOSER_2D,
        NOTIFICATIONS_DRAINED,
      ],
    },
    {
      key: 'analysis',
      dataset: 'pancreas',
      describes: variant =>
        `The expanded Marker genes window for cell_type in the ${variant.theme} `
        + 'theme: a heatmap of z-scored expression with the eight cell types '
        + 'down the side and their top marker genes across, Export and Plot '
        + 'options beside it, and below, the summary statistics and a table of '
        + 'the top genes of the selected group.',
      steps: variant => [
        PANCREAS_READY,
        ...look(variant),
        ...colorBy('#categorical-field', 'cell_type', 'category'),
        onlySections('#page-analysis-section'),
        { run: page => openAnalysisMode(page, 'genesPanel') },
        { waitForStable: '#analysis-panel-genesPanel select[name="groupBy"]' },
        { select: '#analysis-panel-genesPanel select[name="groupBy"]', value: 'cell_type' },
        { run: page => runAnalysisAndWaitForResult(page, 'genesPanel') },
        { run: page => expandAnalysisResult(page, 'genesPanel') },
        { run: hideDuration },
        { run: page => page.mouse.move(4, 995) },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'element', selector: '.analysis-modal-content', padding: 32 },
    },
    {
      key: 'velocity',
      dataset: 'pancreas',
      describes: variant =>
        `The Pancreas 2D UMAP in the ${variant.theme} theme with the sidebar `
        + 'closed, colored by cell type, and the RNA velocity overlay on: '
        + 'streaks of particles flowing along the embedding, brightest where '
        + 'the velocity is largest.',
      steps: variant => [
        PANCREAS_READY,
        ...look(variant),
        ...colorBy('#categorical-field', 'cell_type', 'category'),
        showMap(2),
        { openSection: '#visualization-section' },
        { scrollIntoView: '#velocity-overlay-enabled' },
        { run: page => page.check('#velocity-overlay-enabled') },
        { waitFor: '#velocity-overlay-settings' },
        ...CLOSE_SIDEBAR,
        CLOSER_2D,
        VIEWER_SETTLED,
        NOTIFICATIONS_DRAINED,
      ],
    },
    {
      key: 'compare',
      dataset: 'pancreas',
      describes: variant =>
        `Two equal panels in the ${variant.theme} theme with the sidebar `
        + 'closed, both showing the Pancreas 2D UMAP from one linked '
        + 'camera: on the left colored by cell type, on the right by the '
        + 'S-phase score on a Viridis scale, each under a title chip naming '
        + 'its field.',
      steps: variant => [
        PANCREAS_READY,
        ...look(variant),
        { openSection: '#coloring-filtering-section' },
        ...colorBy('#categorical-field', 'cell_type', 'category'),
        { openSection: '#compare-views-section' },
        { openSection: '#compare-views-section' },
        { click: '#split-keep-view-btn' },
        {
          run: page => page.waitForFunction(() => (
            document.querySelectorAll('#view-title-layer .view-title-chip').length === 2
          )),
        },
        ...colorBy('#continuous-field', 'S_score', 'continuous'),
        { waitForText: '#view-title-layer .view-title-chip.active', text: 'S_score' },
        ...CLOSE_SIDEBAR,
        {
          // One notch out: a map framed for the whole window fits half of it.
          run: async page => {
            await page.mouse.move(1080, 500);
            await page.mouse.wheel(0, 300);
            await page.mouse.move(4, 995);
          },
        },
        NOTIFICATIONS_DRAINED,
      ],
    },
  ];

  return [
    ...THEMES.flatMap(variant => [hero(variant, 1280), hero(variant, 2400)]),
    ...FEATURES.flatMap(spec => THEMES.map(variant => feature(variant, spec))),
  ];
}

// ---------------------------------------------------------------------------
// Opening each format, the opening itself, the providers' sign-in lines, and
// the Python and R viewers: b_data_loading 01–20 and the package guides.
//
// Every file a scenario opens is derived from public data by
// `fixtures/build-format-fixtures.py` (the Pancreas sample as an `.h5ad`, a
// Zarr ZIP, a Loom file, a Cell Ranger `outs/` folder, a MatrixMarket folder
// and Seurat objects; the web repository's CITE-seq corpus file), built once
// per run into a cache folder outside every repository. Every address is a
// loopback host of this run; the Google and Microsoft hosts are answered by
// routes, so no capture reaches a provider.
// ---------------------------------------------------------------------------

let formatFixturesReady = null;

/**
 * The path of one format fixture, building the set on first use.
 *
 * The cache folder is named by the digest of the two generator scripts, so an
 * edited recipe is rebuilt and an unchanged one is reused across runs.
 * `$CELLUCID_DOCS_PYTHON` (anndata, h5py, numpy, pandas, scipy) and
 * `$CELLUCID_DOCS_RSCRIPT` (Matrix, SeuratObject) run them; both default to
 * the names on the PATH. A scenario that uses one declares
 * `requires: ['format-fixtures']`, so both are checked before any capture.
 *
 * @param {string} name - a file or folder the generator writes
 * @returns {Promise<string>}
 */
async function formatFixture(name) {
  const { python, rscript } = requirement('format-fixtures');
  formatFixturesReady ??= (async () => {
    const { createHash } = await import('node:crypto');
    const { access, readFile, writeFile } = await import('node:fs/promises');
    const { execFile } = await import('node:child_process');
    const { tmpdir } = await import('node:os');
    const { dirname, join } = await import('node:path');
    const { fileURLToPath } = await import('node:url');
    const here = join(dirname(fileURLToPath(import.meta.url)), 'fixtures');
    const hash = createHash('sha256');
    for (const script of ['build-format-fixtures.py', 'build-format-fixtures.R']) {
      hash.update(await readFile(join(here, script)));
    }
    const out = join(tmpdir(), `cellucid-docs-formats-${hash.digest('hex').slice(0, 12)}`);
    const complete = join(out, '.complete');
    try {
      await access(complete);
      return out;
    } catch {
      // Not built yet.
    }
    await new Promise((resolve, reject) => execFile(
      python,
      [join(here, 'build-format-fixtures.py'), out],
      { maxBuffer: 1 << 24, env: { ...process.env, CELLUCID_DOCS_RSCRIPT: rscript } },
      (error, _stdout, stderr) => (error
        ? reject(new Error(`build-format-fixtures.py failed: ${stderr || error.message}`))
        : resolve())
    ));
    await writeFile(complete, '');
    return out;
  })();
  const { join } = await import('node:path');
  return join(await formatFixturesReady, name);
}

/**
 * Serve a folder over loopback the way a bucket or a file host does: CORS,
 * HEAD, single ranges. With `slowFrom`, the bytes from that offset on come one
 * at a time: an opening that streams the file stays part-way for the
 * photograph, and its host is never silent, which the application would take
 * for a stall and ask again. With `gate`, no path is answered of which `gate.holds` says so.
 * Stopped when this process exits.
 *
 * @param {string} root
 * @param {{slowFrom?: number|null, gate?: {holds: ((path: string) => boolean)|null}|null,
 *   contentTypeOf?: ((path: string) => string|undefined)|null,
 *   extra?: Map<string, {body: Buffer, type: string}>|null, ranges?: boolean}} [options]
 * @returns {Promise<string>} the origin
 */
async function serveFolder(root, { slowFrom = null, gate = null, contentTypeOf = null, extra = null, ranges = true } = {}) {
  const http = await import('node:http');
  const { createReadStream } = await import('node:fs');
  const { stat } = await import('node:fs/promises');
  const { resolve, sep } = await import('node:path');
  const base = resolve(root);
  const server = http.createServer(async (request, response) => {
    response.setHeader('Access-Control-Allow-Origin', '*');
    response.setHeader('Access-Control-Allow-Headers', 'Range');
    response.setHeader(
      'Access-Control-Expose-Headers',
      'Content-Length, Content-Range, Accept-Ranges, ETag, Last-Modified'
    );
    if (request.method === 'OPTIONS') {
      response.writeHead(204);
      response.end();
      return;
    }
    // A held request is never answered: whatever asked for it waits.
    if (gate?.holds?.(new URL(request.url, 'http://x').pathname) === true) return;
    const own = extra?.get(decodeURIComponent(new URL(request.url, 'http://x').pathname).slice(1));
    if (own !== undefined) {
      response.writeHead(200, { 'Content-Type': own.type, 'Content-Length': String(own.body.length) });
      response.end(request.method === 'HEAD' ? undefined : own.body);
      return;
    }
    const file = resolve(base, `.${decodeURIComponent(new URL(request.url, 'http://x').pathname)}`);
    let info = null;
    if (file.startsWith(base + sep)) {
      info = await stat(file).catch(() => null);
    }
    if (info === null || !info.isFile()) {
      response.writeHead(404, { 'Content-Type': 'text/plain' });
      response.end('Not found');
      return;
    }
    let start = 0;
    let end = info.size - 1;
    let status = 200;
    const range = ranges ? /^bytes=(\d*)-(\d*)$/.exec(request.headers.range ?? '') : null;
    if (range !== null) {
      if (range[1] === '') {
        start = Math.max(0, info.size - Number(range[2]));
      } else {
        start = Number(range[1]);
        if (range[2] !== '') end = Math.min(end, Number(range[2]));
      }
      status = 206;
      response.setHeader('Content-Range', `bytes ${start}-${end}/${info.size}`);
    }
    response.writeHead(status, {
      'Accept-Ranges': ranges ? 'bytes' : 'none',
      'Content-Length': String(end - start + 1),
      'Content-Type': contentTypeOf?.(file.slice(base.length + 1).split(sep).join('/'))
        ?? 'application/octet-stream',
      ETag: `"${info.size}-${Math.round(info.mtimeMs)}"`,
      'Last-Modified': info.mtime.toUTCString(),
    });
    if (request.method === 'HEAD' || info.size === 0) {
      response.end();
      return;
    }
    if (slowFrom === null || end < slowFrom) {
      createReadStream(file, { start, end }).pipe(response);
      return;
    }
    // What lies before `slowFrom` at once, then one byte at a time.
    if (start < slowFrom) {
      for await (const part of createReadStream(file, { start, end: slowFrom - 1 })) response.write(part);
    }
    const rest = createReadStream(file, { start: Math.max(start, slowFrom), end });
    const pace = setInterval(() => {
      const byte = rest.read(1);
      if (byte !== null) response.write(byte);
    }, 100);
    response.once('close', () => {
      clearInterval(pace);
      rest.destroy();
    });
  });
  // A client that reads hundreds of files in a row over one connection (the
  // web build a server downloads) must not have it closed between two of
  // them: Node's default 5 s keep-alive races the next request.
  server.keepAliveTimeout = 120_000;
  server.headersTimeout = 125_000;
  const key = `serveFolder ${root} ${JSON.stringify({ slowFrom, ranges, gate: gate !== null, extra: extra === null ? null : [...extra.keys()] })}`;
  const port = await freePort(key);
  await new Promise(done => server.listen(port, '127.0.0.1', done));
  process.once('exit', () => server.close());
  return `http://127.0.0.1:${server.address().port}`;
}

/**
 * A free loopback port that is the same on every run for the same `key`.
 *
 * Several captures print a port: a server's address in the Link or server
 * bar, a link's host in the Dataset box or the opening panel. A port the
 * system hands out (`listen(0)`) differs on every run, so those images could
 * never be captured twice with the same bytes. The port is instead derived
 * from the key, and the next one is taken only when that one is busy on this
 * machine. The range (`5000`–`9999`) is below the ones other runs of a shared
 * machine are given and have not bound yet: the maintainers' runner hands out
 * browser-test ports from 10100 up, the system its own from 32768.
 *
 * @param {string} key - What the port is for, unique to its scenario
 * @returns {Promise<number>}
 */
export async function freePort(key) {
  if (typeof key !== 'string' || key === '') {
    throw new TypeError('freePort needs a key, so the port is the same on every run.');
  }
  const { createServer } = await import('node:net');
  const { createHash } = await import('node:crypto');
  const start = createHash('sha256').update(key).digest().readUInt32BE(0) % 5000;
  for (let attempt = 0; attempt < 200; attempt += 1) {
    const port = 5000 + ((start + attempt) % 5000);
    const free = await new Promise(done => {
      const probe = createServer();
      probe.once('error', () => done(false));
      probe.listen(port, '127.0.0.1', () => probe.close(() => done(true)));
    });
    if (free) return port;
  }
  throw new Error(`No free loopback port near the one for "${key}".`);
}

/**
 * Open a file or folder the way a reader does: **Open…**, then **File…** or
 * **Folder…**, then the browser's chooser.
 *
 * @param {import('@playwright/test').Page} page
 * @param {'file'|'folder'} kind
 * @param {string} target
 * @returns {Promise<string>} the dataset name shown before
 */
async function openFromDisk(page, kind, target) {
  // The name and the origin line together: a file of the sample opened
  // from disk keeps the sample's name, but not its origin.
  const before = await page.evaluate(() => (
    `${document.getElementById('dataset-name')?.textContent}|`
      + `${document.getElementById('dataset-origin')?.textContent}`
  ));
  // Where the browser has its own pickers (Chromium's showOpenFilePicker),
  // Open… uses them, and an automated browser cannot answer them; without
  // them the same item opens the file inputs, whose chooser it can.
  await page.evaluate(() => {
    window.showOpenFilePicker = undefined;
    window.showDirectoryPicker = undefined;
  });
  await page.click('#user-data-open-btn');
  await page.waitForSelector('#user-data-open-menu', { state: 'visible' });
  const [chooser] = await Promise.all([
    page.waitForEvent('filechooser'),
    page.click(kind === 'file' ? '#user-data-file-item' : '#user-data-folder-item'),
  ]);
  await chooser.setFiles(target);
  return before;
}

/** Wait until another dataset than `before` is open and drawn. */
function datasetReplaced(before) {
  return {
    run: page => page.waitForFunction(
      previous => (
        `${document.getElementById('dataset-name')?.textContent}|`
          + `${document.getElementById('dataset-origin')?.textContent}` !== previous
          && document.getElementById('dataset-info')?.dataset.state === 'ready'
          && document.documentElement.dataset.startupPhase === 'ready'
      ),
      before,
      { timeout: 180_000 }
    ),
  };
}

/** Open a fixture from disk and wait for it to replace the Pancreas sample. */
function openFixture(kind, name) {
  return {
    run: async page => {
      const before = await openFromDisk(page, kind, await formatFixture(name));
      await datasetReplaced(before).run(page);
    },
  };
}

/**
 * Google's hosts, answered on this machine: the Drive API says 404 for the
 * file (what it says to anyone the file is not shared with), and Google's two
 * scripts are stubs. `tokenError` is the OAuth error the stubbed sign-in
 * answers a click with; without it the click is never answered.
 */
async function stubGoogle(context, { tokenError = null } = {}) {
  await context.route('https://www.googleapis.com/**', route => route.fulfill({
    status: 404,
    contentType: 'application/json',
    headers: { 'Access-Control-Allow-Origin': '*' },
    body: JSON.stringify({ error: { code: 404, message: 'File not found: .', errors: [{ domain: 'global', reason: 'notFound', message: 'File not found: .' }] } }),
  }));
  const answer = tokenError === null
    ? ''
    : `setTimeout(() => options.callback({ error: ${JSON.stringify(tokenError)} }), 0);`;
  await context.route('https://accounts.google.com/**', route => route.fulfill({
    contentType: 'text/javascript',
    body: 'window.google = window.google || {}; google.accounts = { oauth2: { '
      + `initTokenClient: options => ({ requestAccessToken() { ${answer} } }) } };`,
  }));
  await context.route('https://apis.google.com/**', route => route.fulfill({
    contentType: 'text/javascript',
    body: 'window.gapi = { load(name, options) { window.google = window.google || {}; google.picker = {}; (options.callback || options)(); } };',
  }));
}

function buildFormatAndViewerScenarios() {
  const DATASET_BOX_WITH_DETAILS = [
    NOTIFICATIONS_DRAINED,
    { openSection: '#session-section' },
    { click: '#dataset-details .disclosure-header' },
    { waitFor: '#dataset-details-list' },
    { scrollIntoView: '#dataset-facts' },
  ];
  const SETTLE = Object.freeze({ attempts: 2, gapMs: 0 });
  const AT_ADDRESS_BAR = [
    { openSection: '#session-section' },
    { scrollIntoView: '#data-address-block' },
  ];
  // A private Google Drive file pasted into the bar, up to its sign-in line.
  const GOOGLE_PRIVATE_FILE_STEPS = [
    PANCREAS_READY,
    NOTIFICATIONS_DRAINED,
    ...AT_ADDRESS_BAR,
    { fill: '#data-address', value: 'https://drive.google.com/file/d/1AbCdEfGhIjKlMnOpQrStUvWxYz0123456/view' },
    { click: '#data-address-open-btn' },
    { waitFor: '#data-sign-in-step' },
    { waitForText: '#data-sign-in-step', text: 'Private file on Google Drive' },
    { run: page => page.waitForFunction(() => !document.getElementById('data-sign-in-btn')?.disabled) },
    { run: page => page.mouse.move(4, 995) },
  ];
  const datasetBox = ({ id, name, describes, kind, file }) => ({
    id,
    topic: 'data_loading',
    name,
    requires: ['format-fixtures'],
    describes,
    dataset: 'pancreas',
    steps: [PANCREAS_READY, NOTIFICATIONS_DRAINED, openFixture(kind, file), ...DATASET_BOX_WITH_DETAILS],
    shot: { mode: 'element', selector: '#dataset-facts', padding: 6 },
    settle: SETTLE,
  });

  return [
    // ------------------------------------------------ an .h5ad, whole window
    {
      id: 'loading-open-h5ad-window',
      topic: 'data_loading',
      name: 'h5ad-current-loaded',
      requires: ['format-fixtures'],
      describes:
        'The whole Cellucid window after the Pancreas sample was opened as '
        + 'an .h5ad file with Open… › File…: the Session panel\'s Dataset box '
        + 'names the dataset, Pancreatic endocrinogenesis, its cells and '
        + 'genes and "h5ad file · this computer", and the canvas shows its '
        + 'UMAP.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        NOTIFICATIONS_DRAINED,
        openFixture('file', 'pancreas.h5ad'),
        NOTIFICATIONS_DRAINED,
        SESSION_AT_TOP,
      ],
      shot: { mode: 'window' },
    },
    datasetBox({
      id: 'loading-open-zarr-zip-dataset-box',
      name: 'zarr-zip-loaded',
      describes:
        'The Dataset box after a Zarr ZIP archive was opened from this '
        + 'computer: the dataset\'s name, its cells and genes, "Zarr v2 ZIP · '
        + 'this computer", its description, and Details open with its source and '
        + 'citation, the file, its format and size, how it is read, and what it '
        + 'holds.',
      kind: 'file',
      file: 'pancreas.zarr.zip',
    }),
    datasetBox({
      id: 'loading-open-rds-dataset-box',
      name: 'rds-dataset-box',
      describes:
        'The Dataset box after a Seurat object saved with saveRDS() was opened: '
        + 'its cells and genes, "R object (.rds) · this computer", the line '
        + '"Read whole once (it cannot be read in parts), kept in this browser\'s '
        + 'storage for next time", and Details open with Read (whole, once, from '
        + 'start to end, nothing uploaded), Kept (the origin-private file system '
        + 'until it is removed), Read in parts (a Cellucid-ready AnnData) and what '
        + 'it holds.',
      kind: 'file',
      file: 'pancreas.rds',
    }),
    datasetBox({
      id: 'loading-open-loom-dataset-box',
      name: 'loom-dataset-box',
      describes:
        'The Dataset box after a Loom file was opened: the title stored in the '
        + 'file, its cells and genes, "Loom (.loom) · this computer", and '
        + 'Details open with the file, its size, how it is read, and what it '
        + 'holds: four obs fields and a UMAP.',
      kind: 'file',
      file: 'pancreas.loom',
    }),
    datasetBox({
      id: 'loading-open-matrix-market-dataset-box',
      name: 'matrix-market-dataset-box',
      describes:
        'The Dataset box after a MatrixMarket folder with a cell table was '
        + 'opened with Open… › Folder…: the folder\'s name, its cells and genes, '
        + '"MatrixMarket folder · this computer", the line saying where the '
        + 'converted data is kept, and Details open.',
      kind: 'folder',
      file: 'pancreas_matrix',
    }),
    {
      id: 'loading-open-tenx-outs-window',
      topic: 'data_loading',
      name: 'tenx-outs-window',
      requires: ['format-fixtures'],
      describes:
        'The whole Cellucid window after a Cell Ranger outs/ folder was '
        + 'opened with Open… › Folder…: the Dataset box reads "Cell Ranger '
        + 'outs/ folder · this computer", and the canvas shows Cell Ranger\'s '
        + 'UMAP colored by its clustering, gene_expression_clusters.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        NOTIFICATIONS_DRAINED,
        openFixture('folder', 'outs'),
        { waitForStable: '#categorical-field' },
        { select: '#categorical-field', label: 'gene_expression_clusters' },
        { waitForText: '#stats', text: 'gene_expression_clusters' },
        NOTIFICATIONS_DRAINED,
        SESSION_AT_TOP,
      ],
      shot: { mode: 'window' },
    },

    // ----------------------------------------- an .rda of two Seurat objects
    {
      id: 'loading-open-rda-choose-object',
      topic: 'data_loading',
      name: 'rda-choose-object',
      requires: ['format-fixtures'],
      describes:
        'The opening panel over the viewer reading "Opening '
        + 'pancreas-objects.rda" and "pancreas-objects.rda holds 2 single-cell '
        + 'objects. Open which one?", with one button per Seurat object, '
        + '"pancreas (Seurat, 3,696 cells)" and "pancreas_ductal (Seurat, 916 '
        + 'cells)", and Cancel.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        NOTIFICATIONS_DRAINED,
        { run: holdNotificationTimers },
        { run: async page => openFromDisk(page, 'file', await formatFixture('pancreas-objects.rda')) },
        { waitForText: '.opening-overlay .opening-actions', text: 'pancreas_ductal' },
        { run: page => page.mouse.move(4, 995) },
      ],
      shot: { mode: 'element', selector: '.opening-overlay .opening-panel', padding: 16 },
    },

    // ------------------------------------------------- the Modality select
    {
      id: 'loading-h5mu-modality-select',
      topic: 'data_loading',
      name: 'data-mapping-modality',
      requires: ['format-fixtures'],
      describes:
        'The Data mapping group of a CITE-seq .h5mu with Genes open: a Modality '
        + 'select reading "rna · 28 features" above Expression, Gene names, '
        + 'Values and Highly variable genes, and Revert and Apply below.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        NOTIFICATIONS_DRAINED,
        openFixture('file', 'citeseq-subset.h5mu'),
        // The file has no X_umap, so it opens on a best guess and says so in a
        // notification that stays until dismissed; it is outside this crop.
        { openSection: '#session-section' },
        expandSessionSection('#data-mapping-toggle'),
        { run: async page => {
          const genes = page.locator('[data-mapping-section="genes"] .disclosure-header');
          if ((await genes.getAttribute('aria-expanded')) !== 'true') await genes.click();
          await page.waitForSelector('#data-mapping-modality', { state: 'visible' });
        } },
        { scrollIntoView: '#data-mapping-controls' },
      ],
      shot: { mode: 'element', selector: '#data-mapping-controls', padding: 6 },
      cursor: { on: '#data-mapping-modality', at: 'right', dx: -12, state: 'hover' },
      settle: SETTLE,
    },

    // ------------------------------------------------ the opening, under way
    // A Seurat `.rds` linked at startup is read once from the start. The host
    // serves whole files only (as some web servers do), sends 60% at once and
    // the rest a byte at a time, so the panel stays part-way with its byte
    // count, speed and time left on screen. The page's clock is held and moved
    // on by a fixed amount, which is what the speed is worked out from, in
    // steps shorter than the silence the application allows a host.
    {
      id: 'loading-opening-progress',
      topic: 'data_loading',
      name: 'opening-progress',
      requires: ['format-fixtures'],
      describes:
        'The opening panel centered over the empty viewer while a linked Seurat '
        + '.rds is downloaded: "Opening" and the file\'s address, the step '
        + '"Downloading the whole file (9.4 MB): … does not serve parts of '
        + 'files", a progress bar part-way, how much has arrived with the speed '
        + 'and time left, the note saying the host serves the file only whole, '
        + 'how much is downloaded and that it is kept, and a Cancel button.',
      awaitStartup: false,
      query: async () => {
        const file = await formatFixture('pancreas.rds');
        const { stat } = await import('node:fs/promises');
        const { dirname, basename } = await import('node:path');
        const { size } = await stat(file);
        const origin = await serveFolder(dirname(file), { slowFrom: Math.round(size * 0.6), ranges: false });
        return { data: `${origin}/${basename(file)}` };
      },
      steps: [
        { waitFor: '.opening-overlay .opening-panel' },
        { clock: 'hold' },
        { waitForText: '.opening-overlay .opening-detail', text: ' of ' },
        ...Array.from({ length: 10 }, () => [{ clock: 'advance', ms: 470 }, { wait: 200 }]).flat(),
        { waitForText: '.opening-overlay .opening-detail', text: ' left' },
      ],
      shot: { mode: 'element', selector: '.opening-overlay .opening-panel', padding: 24 },
      settle: { attempts: 3, gapMs: 0 },
    },

    // ------------------------------------------------- the opening, failed
    {
      id: 'loading-opening-failed',
      topic: 'data_loading',
      name: 'opening-failed',
      requires: ['format-fixtures'],
      describes:
        'The panel over the empty viewer after a linked file could not be '
        + 'opened: "The data could not be opened", one sentence saying why (the '
        + 'file was not found at its host, HTTP 404) and what to do, a folded '
        + 'Details, and the buttons Open without this link, focused, and Try '
        + 'again.',
      awaitStartup: false,
      query: async () => {
        const origin = await serveFolder(await formatFixture('.'));
        return { data: `${origin}/cells.h5ad` };
      },
      steps: [
        { waitForText: '.opening-overlay .opening-title', text: 'could not be opened' },
        { waitForText: '.opening-overlay .opening-actions', text: 'Open without this link' },
      ],
      shot: { mode: 'element', selector: '.opening-overlay .opening-panel', padding: 24 },
      settle: SETTLE,
    },

    // -------------------------------------------- Google Drive, private file
    // Served as `http://127.0.0.1:8765`, an origin Cellucid registered with
    // Google, because sign-in exists only there. The Drive API answers 404 for
    // a file the visitor may not read, as it does for any private file, and
    // Google's two scripts are answered by stubs: nothing reaches Google.
    {
      id: 'loading-gdrive-private-sign-in',
      topic: 'data_loading',
      name: 'gdrive-private-sign-in',
      describes:
        'The Link or server bar holding a Google Drive file link, with one line '
        + 'under it reading "Private file on Google Drive.", a Sign in to Google '
        + 'button and an (i).',
      dataset: 'pancreas',
      servedAs: 'http://127.0.0.1:8765',
      setup: ({ context }) => stubGoogle(context),
      steps: GOOGLE_PRIVATE_FILE_STEPS,
      shot: { mode: 'element', selector: '#data-address-block', padding: 8 },
      settle: SETTLE,
    },

    // ------------------- Google Drive, an account its administrator blocks
    // The same private file; Google's token answer is the one a Google
    // Workspace account gets when its administrator has not allowed
    // Cellucid (`admin_policy_enforced`), from the stubbed sign-in script.
    {
      id: 'loading-gdrive-admin-blocked',
      topic: 'data_loading',
      name: 'gdrive-admin-blocked',
      describes:
        'The Link or server bar after Sign in to Google, for an account whose '
        + 'Google Workspace administrator does not allow Cellucid: the line '
        + 'under it says so and what to do, with a link "How an administrator '
        + 'allows Cellucid" and the button Use another account.',
      dataset: 'pancreas',
      servedAs: 'http://127.0.0.1:8765',
      setup: ({ context }) => stubGoogle(context, { tokenError: 'admin_policy_enforced' }),
      steps: [
        ...GOOGLE_PRIVATE_FILE_STEPS,
        {
          run: async page => {
            const [google] = await Promise.all([page.waitForEvent('popup'), page.click('#data-sign-in-btn')]);
            await google.getByRole('button', { name: 'Continue to Google' }).click();
          },
        },
        { waitForText: '#data-sign-in-btn', text: 'Use another account' },
        { waitFor: '#data-sign-in-help' },
        { run: page => page.mouse.move(4, 995) },
      ],
      shot: { mode: 'element', selector: '#data-address-block', padding: 8 },
      settle: SETTLE,
    },

    // ------------------------------------------------------ OneDrive file
    // OneDrive serves no file anonymously, so every link asks for a Microsoft
    // sign-in first. Microsoft's hosts are refused by routes: the picture is
    // the line Cellucid shows before anything is asked of Microsoft.
    {
      id: 'loading-onedrive-sign-in',
      topic: 'data_loading',
      name: 'onedrive-sign-in',
      describes:
        'The Link or server bar holding a OneDrive share link, with one line '
        + 'under it reading "OneDrive files open after a sign-in.", '
        + 'a Sign in with Microsoft button and an (i).',
      dataset: 'pancreas',
      servedAs: 'http://127.0.0.1:8765',
      setup: async ({ context }) => {
        for (const host of ['https://login.microsoftonline.com/**', 'https://graph.microsoft.com/**']) {
          await context.route(host, route => route.abort());
        }
      },
      steps: [
        PANCREAS_READY,
        NOTIFICATIONS_DRAINED,
        ...AT_ADDRESS_BAR,
        { fill: '#data-address', value: 'https://1drv.ms/u/c/0a1b2c3d4e5f6a7b/EaBcDeFgHiJkLmNoPqRsTuVw' },
        { click: '#data-address-open-btn' },
        { waitFor: '#data-sign-in-step' },
        { waitForText: '#data-sign-in-text', text: 'OneDrive files open after a sign-in.' },
        { waitForText: '#data-sign-in-btn', text: 'Sign in with Microsoft' },
        { run: page => page.waitForFunction(() => !document.getElementById('data-sign-in-btn')?.disabled) },
        { run: page => page.mouse.move(4, 995) },
      ],
      shot: { mode: 'element', selector: '#data-address-block', padding: 8 },
      settle: SETTLE,
    },

    // ---------------------------------------------- a GitHub path, typed
    {
      id: 'loading-github-path-typed',
      topic: 'data_loading',
      name: 'connect-github-catalog',
      describes:
        'The Link or server bar with the GitHub path '
        + '"theislab/cellucid-demo-custom-datasets/catalog" typed into it and the '
        + 'pointer on its Open button.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...AT_ADDRESS_BAR,
        { fill: '#data-address', value: 'theislab/cellucid-demo-custom-datasets/catalog' },
      ],
      shot: { mode: 'element', selector: '#data-address-block', padding: 8 },
      cursor: { on: '#data-address-open-btn', state: 'hover' },
    },

    // --------------------------- a GitHub repository with no datasets.json
    // GitHub's hosts are answered by routes with the 404 they give for a
    // file a repository does not hold.
    {
      id: 'loading-link-refusal-github-not-found',
      topic: 'data_loading',
      name: 'fail-github-catalog-not-found',
      describes:
        'The failed job Opening theislab/cellucid-annotation with its (i) open: '
        + 'the linked data could not be opened because the GitHub folder holds '
        + 'no datasets.json, after a repository path rather than its catalog '
        + 'folder was opened.',
      dataset: 'pancreas',
      setup: async ({ context }) => {
        for (const host of ['https://raw.githubusercontent.com/**', 'https://cdn.jsdelivr.net/**']) {
          await context.route(host, route => route.fulfill({
            status: 404,
            contentType: 'text/plain',
            headers: { 'Access-Control-Allow-Origin': '*' },
            body: '404: Not Found',
          }));
        }
        // GitHub's list of the repository, which has no datasets.json in any folder.
        await context.route('https://api.github.com/**', route => route.fulfill({
          status: 200,
          contentType: 'application/json',
          headers: { 'Access-Control-Allow-Origin': '*' },
          body: JSON.stringify({
            tree: [{ path: 'README.md', type: 'blob' }, { path: 'annotations', type: 'tree' }],
            truncated: false,
          }),
        }));
      },
      steps: [
        PANCREAS_READY,
        ...AT_ADDRESS_BAR,
        NOTIFICATIONS_DRAINED,
        { fill: '#data-address', value: 'theislab/cellucid-annotation' },
        { click: '#data-address-open-btn' },
        failureReason('holds no datasets.json'),
      ],
      shot: FAILURE_SHOT,
      settle: SETTLE,
    },

    // ---------------------------------- a server address with nothing there
    {
      id: 'loading-address-refusal-server-unreachable',
      topic: 'data_loading',
      name: 'fail-remote-server-unreachable',
      describes:
        'The failed job of opening a server address with its (i) open: the '
        + 'Cellucid server could not be reached because nothing readable came '
        + 'back, the connection may have failed or the address may not hold '
        + 'Cellucid data, and what to check.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...AT_ADDRESS_BAR,
        NOTIFICATIONS_DRAINED,
        { run: async page => page.fill('#data-address', `127.0.0.1:${await freePort('nothing listening (server unreachable)')}`) },
        { click: '#data-address-open-btn' },
        failureReason('could not be reached'),
      ],
      shot: FAILURE_SHOT,
      settle: SETTLE,
    },
    {
      id: 'loading-keep-dataset-after-failure',
      topic: 'data_loading',
      name: 'keep-dataset-after-failed-connect',
      describes:
        'The whole Cellucid window after a server address with nothing behind it '
        + 'was opened: the Pancreas sample is still drawn and still named in '
        + 'the Dataset box, and one error notification sits in the lower right.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...AT_ADDRESS_BAR,
        NOTIFICATIONS_DRAINED,
        { run: async page => page.fill('#data-address', `127.0.0.1:${await freePort('nothing listening (keep the dataset)')}`) },
        { click: '#data-address-open-btn' },
        { run: page => page.waitForFunction(() => (
          document.querySelector('#notification-center .notification[data-type="error"]') !== null
        ), undefined, { timeout: 120_000 }) },
        { scrollIntoView: '#dataset-facts' },
      ],
      shot: { mode: 'window' },
      settle: SETTLE,
    },

    // --------------------------------------------------- cellucid serve
    // The product's own server on the Pancreas sample's store, serving this
    // run's application as its web build (`--web-source-url`), opened at the
    // Viewer URL it prints.
    {
      id: 'server-cellucid-serve-window',
      topic: 'server',
      name: 'open-served-dataset',
      requires: ['cellucid-serve'],
      describes:
        'Cellucid opened at the Viewer URL of a Cellucid server, the Pancreas '
        + 'sample colored by clusters: the Dataset box names Pancreatic '
        + 'endocrinogenesis (scVelo) with 3.7K cells and 3.8K genes, "Zarr v2 '
        + 'folder · Cellucid server" and what was read so far; Sample dataset '
        + 'reads "Choose a sample…", the Link or server bar is empty, and '
        + 'Categorical fields shows clusters.',
      entry: async urls => startPythonServe(urls),
      steps: [
        { run: page => page.waitForFunction(
          () => document.documentElement.dataset.startupPhase === 'ready',
          undefined,
          { timeout: 180_000 }
        ) },
        // The Viewer URL carries the server's viewer channel
        // (`?viewer=true&viewerId=…&viewerToken=…&anndata=true`, since
        // `cellucid serve` holds one), so the page opens as that viewer's
        // host (`viewer-host-source.js`), not as a server typed into the
        // Link or server bar: no "Server … Disconnect" line is shown under
        // the bar (that line is `loading-address-server-connected`'s). The
        // dataset it serves being shown is the signal.
        { run: page => page.waitForFunction(
          () => document.getElementById('dataset-info')?.dataset.state === 'ready'
        ) },
        { waitForStable: '#categorical-field' },
        { select: '#categorical-field', label: 'clusters' },
        { waitForText: '#stats', text: 'Field: clusters (category)' },
        { run: page => page.waitForFunction(() => {
          const line = document.getElementById('dataset-read');
          return line !== null && !line.hidden && !/Reading/.test(line.textContent);
        }, undefined, { timeout: 120_000 }) },
        NOTIFICATIONS_DRAINED,
        SESSION_AT_TOP,
      ],
      shot: { mode: 'window' },
    },

    // ------------------------------- AnnDataViewer from a Python process
    {
      id: 'python-viewer-driven-from-python',
      topic: 'jupyter',
      name: 'show-anndata-driven-from-python',
      requires: ['python-viewer'],
      describes:
        'The viewer a Python cellucid.AnnDataViewer serves, opened at its '
        + 'viewer URL, after Python called viewer.color_by(...) and '
        + 'viewer.highlight_cells(...) on the Ductal cells: the Pancreas sample '
        + 'colored by clusters with the Ductal cells highlighted.',
      entry: async urls => startPythonViewer(urls),
      steps: [
        { run: page => page.waitForFunction(
          () => document.documentElement.dataset.startupPhase === 'ready',
          undefined,
          { timeout: 180_000 }
        ) },
        { run: () => pythonViewerDriven },
        { waitForText: '#stats', text: 'Field: clusters' },
        READS_SETTLED,
        NOTIFICATIONS_DRAINED,
        { openSection: '#highlighted-cells-section' },
      ],
      shot: { mode: 'window' },
    },

    // ------------------------------------------- cellucid_view() from R
    {
      id: 'r-viewer-driven-from-r',
      topic: 'r_package',
      name: 'cellucid-view-driven-from-r',
      requires: ['format-fixtures', 'r-viewer'],
      describes:
        'Cellucid opened by cellucid_view() on a Seurat object in an R session, '
        + 'after R called cellucid_color_by(viewer, ...) and '
        + 'cellucid_highlight_cells(viewer, ...) on the Ductal cells: the points are colored by '
        + 'clusters with the Ductal cells highlighted, and the Dataset box names '
        + 'the object.',
      entry: async urls => startRViewer(urls),
      steps: [
        { run: page => page.waitForFunction(
          () => document.documentElement.dataset.startupPhase === 'ready',
          undefined,
          { timeout: 180_000 }
        ) },
        { run: () => rViewerDriven },
        { waitForText: '#stats', text: 'Field: clusters' },
        READS_SETTLED,
        NOTIFICATIONS_DRAINED,
        SESSION_AT_TOP,
      ],
      shot: { mode: 'window' },
    },
  ];
}

/**
 * `cellucid serve` on the Pancreas sample's store, with this run's
 * application as its web build. Returns the Viewer URL once the health
 * endpoint answers; stopped when this process exits.
 *
 * @param {{appOrigin: string}} urls
 * @returns {Promise<string>}
 */
async function startPythonServe(urls) {
  const { spawn } = await import('node:child_process');
  const { mkdtemp } = await import('node:fs/promises');
  const { tmpdir } = await import('node:os');
  const { dirname, join, resolve } = await import('node:path');
  const { fileURLToPath } = await import('node:url');
  const here = dirname(fileURLToPath(import.meta.url));
  const datasets = process.env.CELLUCID_DATASETS_ROOT
    ?? resolve(here, '..', '..', '..', '..', 'cellucid-datasets');
  const { cellucid } = requirement('cellucid-serve');
  const port = await freePort('cellucid serve (Viewer URL)');
  const cache = await mkdtemp(join(tmpdir(), 'cellucid-docs-web-'));
  const output = [];
  const child = spawn(cellucid, [
    'serve', join(datasets, 'anndata', 'pancreas.zarr'),
    '--host', '127.0.0.1', '--port', String(port), '--no-browser',
    '--web-source-url', await webBuildOrigin(), '--web-cache-dir', cache,
  ], {
    stdio: ['ignore', 'pipe', 'pipe'],
    // Into a pipe Python buffers its output by block, so the banner with the
    // Viewer URL would arrive only when the server exits.
    env: { ...process.env, PYTHONUNBUFFERED: '1' },
  });
  child.stdout.on('data', chunk => output.push(String(chunk)));
  child.stderr.on('data', chunk => output.push(String(chunk)));
  process.once('exit', () => child.kill());
  const deadline = Date.now() + 300_000;
  for (;;) {
    if (child.exitCode !== null) {
      throw new Error(`cellucid serve exited with status ${child.exitCode}:\n${output.join('')}`);
    }
    const viewer = /Viewer URL:\s+(\S+)/.exec(output.join(''));
    if (viewer !== null) return viewer[1];
    if (Date.now() > deadline) {
      child.kill();
      throw new Error(`cellucid serve printed no Viewer URL within 300 s:\n${output.join('')}`);
    }
    await new Promise(next => setTimeout(next, 250));
  }
}

/** The smoke scenario's count of noise generations started and finished. */
const smokeNoise = { started: 0, ready: 0 };

/** Settles once the R session has colored and highlighted the viewer. */
let rViewerDriven = null;

/**
 * An R session (`$CELLUCID_DOCS_RSCRIPT`, else `Rscript`; the cellucid package
 * from `$CELLUCID_DOCS_R_LIBS` when set) that reads the
 * Pancreas Seurat object, shows it with `cellucid_view(pane = "none")`, and,
 * once the browser connects, colors it and highlights the Ductal cells from
 * R. Returns the viewer URL R printed; `rViewerDriven` settles when R has sent
 * both commands. Stopped when this process exits.
 *
 * @param {{appOrigin: string}} urls
 * @returns {Promise<string>}
 */
async function startRViewer(urls) {
  const { spawn } = await import('node:child_process');
  const { mkdtemp } = await import('node:fs/promises');
  const { tmpdir } = await import('node:os');
  const { join } = await import('node:path');
  const { rscript } = requirement('r-viewer');
  const rds = await formatFixture('pancreas.rds');
  const cache = await mkdtemp(join(tmpdir(), 'cellucid-docs-web-'));
  const port = await freePort('cellucid_view() (R viewer)');
  // `$CELLUCID_DOCS_R_LIBS` puts a library first on the search path, so the
  // viewer is driven by the Cellucid package of the tree being documented
  // (built from it with `R CMD build` and `R CMD INSTALL -l`) rather than an
  // older one installed in the environment.
  const libraries = process.env.CELLUCID_DOCS_R_LIBS ?? '';
  const script = [
    `if (nzchar(${JSON.stringify(libraries)})) .libPaths(c(${JSON.stringify(libraries)}, .libPaths()))`,
    'suppressPackageStartupMessages({ library(cellucid); library(SeuratObject) })',
    `pancreas <- readRDS(${JSON.stringify(rds)})`,
    `viewer <- cellucid_view(pancreas, pane = "none", port = ${port}L, quiet = TRUE,`,
    `  web_source_url = ${JSON.stringify(await webBuildOrigin())}, web_cache_dir = ${JSON.stringify(cache)})`,
    'cat("VIEWER_URL", viewer$viewer_url, "\\n"); flush(stdout())',
    'cellucid_wait_ready(viewer, timeout = 300)',
    'cellucid_color_by(viewer, field = list(source = "obs", key = "clusters"))',
    'cellucid_highlight_cells(viewer, cells = colnames(pancreas)[pancreas$clusters == "Ductal"])',
    'cat("DRIVEN\\n"); flush(stdout())',
    'repeat httpuv::service(100)',
  ].join('\n');
  const output = [];
  const child = spawn(rscript, ['-e', script], {
    stdio: ['ignore', 'pipe', 'pipe'],
  });
  child.stdout.on('data', chunk => output.push(String(chunk)));
  child.stderr.on('data', chunk => output.push(String(chunk)));
  process.once('exit', () => child.kill());
  rViewerDriven = (async () => {
    const deadline = Date.now() + 300_000;
    while (!output.join('').includes('DRIVEN')) {
      if (child.exitCode !== null || Date.now() > deadline) {
        throw new Error(`The R session did not drive the viewer:\n${output.join('')}`);
      }
      await new Promise(next => setTimeout(next, 250));
    }
  })();
  // Awaited by a step; observed here too, so a session that dies before that
  // step runs fails the scenario instead of the whole process.
  rViewerDriven.catch(() => {});
  const deadline = Date.now() + 300_000;
  for (;;) {
    if (child.exitCode !== null) {
      throw new Error(`The R session exited with status ${child.exitCode}:\n${output.join('')}`);
    }
    const viewer = /VIEWER_URL (\S+)/.exec(output.join(''));
    if (viewer !== null) return viewer[1];
    if (Date.now() > deadline) {
      child.kill();
      throw new Error(`The R session printed no viewer URL within 300 s:\n${output.join('')}`);
    }
    await new Promise(next => setTimeout(next, 250));
  }
}

/** While `hold` is true the gated sample catalog answers nothing. */
const SAMPLE_CATALOG_GATE = { holds: null };
/** The pancreas sample's expression values: a run over the genes holds at its first gene. */
const EXPRESSION_VALUES = path => /\/pancreas\.zarr\/X\/(?:data|indices)\/\d+$/.test(path);
let gatedCatalogOrigin = null;

/**
 * The sample catalog (`cellucid-datasets/anndata/`) on a host of this run
 * that does not answer for the paths of which `SAMPLE_CATALOG_GATE.holds`
 * says so: an analysis started then holds at its first read of one, so its
 * running state can be photographed. Reset to answering for every scenario
 * that asks for it.
 *
 * @returns {Promise<string>}
 */
async function gatedSampleCatalog() {
  SAMPLE_CATALOG_GATE.holds = null;
  if (gatedCatalogOrigin === null) {
    const { dirname, join, resolve } = await import('node:path');
    const { fileURLToPath } = await import('node:url');
    const here = dirname(fileURLToPath(import.meta.url));
    const datasets = process.env.CELLUCID_DATASETS_ROOT
      ?? resolve(here, '..', '..', '..', '..', 'cellucid-datasets');
    gatedCatalogOrigin = await serveFolder(join(datasets, 'anndata'), { gate: SAMPLE_CATALOG_GATE });
  }
  return gatedCatalogOrigin;
}

// ---------------------------------------------------------------------------
// Orientation, navigation and connectivity, the camera path, the vector field
// overlay, figure export and the benchmark: the figures of a_orientation,
// c_core_interactions, i_vector_field_velocity, k_figure_export and
// n_benchmarking_performance as scenarios.
// ---------------------------------------------------------------------------

/**
 * Leave only these sidebar sections open, so a crop starts at the top.
 *
 * Every other `details.accordion-section` the page holds is closed, read from
 * the page rather than listed here. A hand-written list went stale when the
 * State and Agents sections were added: State, open on first load, stayed
 * open above every subject, and its history (status line and step graph)
 * redraws in a later frame as the steps a scenario takes are recorded, so
 * the section below it moved by 8 to 20 px while its image settled and
 * `assertCropStillFramed` failed the capture (`analysis-panel-modes`,
 * `core-camera-path-unconfigured`, `export-panel-overview`,
 * `analysis-life-*`, `highlighting-lasso-confirmed`).
 *
 * @param {...string} open - selectors of the sections left open
 */
function onlySections(...open) {
  return {
    run: page => page.evaluate(keep => {
      for (const selector of keep) {
        if (!(document.querySelector(selector) instanceof HTMLDetailsElement)) {
          throw new Error(`Accordion section not found: ${selector}`);
        }
      }
      for (const section of document.querySelectorAll('details.accordion-section')) {
        section.open = keep.some(selector => section.matches(selector));
      }
    }, open),
  };
}

function buildViewAndExportScenarios() {
  const settle = { attempts: 20, gapMs: 200 };
  const colorBy = label => [
    { waitForStable: '#categorical-field' },
    { select: '#categorical-field', label },
    { waitForText: '#stats', text: `Field: ${label} (category)` },
    READS_SETTLED,
  ];
  const KANEMARU_READY = {
    run: page => page.waitForFunction(
      () => document.documentElement.dataset.startupPhase === 'ready'
        && document.getElementById('dataset-info')?.dataset.state === 'ready',
      undefined,
      { timeout: 300_000 }
    ),
  };
  /** Orbit the camera by a real drag on the canvas, away from the sidebar. */
  const orbitBy = dx => ({
    run: async page => {
      await page.mouse.move(900, 500);
      await page.mouse.down();
      for (let step = 1; step <= 10; step += 1) {
        await page.mouse.move(900 + (dx * step) / 10, 500);
      }
      await page.mouse.up();
      await page.waitForTimeout(800);
    },
  });
  const TWO_KEYFRAMES = [
    onlySections('#cinematic-camera-section'),
    { click: '#cinematic-save-btn' },
    orbitBy(120),
    { click: '#cinematic-save-btn' },
    { waitFor: '.cinematic-transport-bar' },
  ];
  const VELOCITY_ON = [
    { openSection: '#visualization-section' },
    { waitFor: '#velocity-overlay-controls:not([hidden])' },
    { run: page => page.check('#velocity-overlay-enabled') },
    { waitFor: '#velocity-overlay-settings:not([hidden])' },
  ];
  const EXPORT_PANEL = [
    PANCREAS_READY,
    ...colorBy('clusters'),
    onlySections('#figure-export-section'),
    { waitFor: '#figure-export-btn' },
  ];
  const openExportGroup = title => ({
    run: async page => {
      const header = page.locator('#figure-export-section .figure-export-accordion .disclosure-header', { hasText: title });
      if ((await header.getAttribute('aria-expanded')) !== 'true') await header.click();
      // Open once the header says so; the crop waits for the layout under it
      // to settle (`settledClip` in capture.mjs).
      await page.waitForFunction(
        element => element.getAttribute('aria-expanded') === 'true',
        await header.elementHandle()
      );
    },
  });

  return [
    // -------------------------------------------------- the app, at a glance
    {
      id: 'orientation-app-overview-cell-type',
      topic: 'web_app',
      name: 'app-overview-cell-type',
      describes:
        'The whole Cellucid window with the Pancreas sample colored by '
        + 'cell_type: the sidebar shows Coloring and filtering with the '
        + 'categorical field selected and its eight-row legend, and the 2D '
        + 'embedding fills the canvas in the matching colors.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...colorBy('cell_type'),
        onlySections('#coloring-filtering-section'),
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      settle,
    },
    {
      id: 'orientation-start',
      topic: 'web_app',
      name: 'start',
      describes:
        'Cellucid at a first visit: in the empty viewer stand Open a file, Open '
        + 'a folder, and the sample datasets, each with its maps and its cells.',
      ordinaryVisit: true,
      steps: [{ waitFor: '.start-ways .start-sample-row[data-sample-id]' }],
      shot: { mode: 'window' },
      settle,
    },
    {
      id: 'orientation-startup-loaded-build',
      topic: 'web_app',
      name: 'startup-loaded-build',
      describes:
        'The Suo atlas loaded, with '
        + 'every sidebar section collapsed so the footer shows, ending in the '
        + 'Version and Build line.',
      dataset: 'suo',
      steps: [SUO_READY, onlySections(), NOTIFICATIONS_DRAINED],
      shot: { mode: 'window' },
      settle,
    },

    // ------------------------------------------------------- the line Map
    {
      id: 'core-map-line-2d',
      topic: 'web_app',
      name: 'map-line-2d',
      describes:
        'The line Map of Coloring & filtering for a dataset with a 2D and a 3D '
        + 'UMAP: 2D is pressed, 3D stands beside it, and the picker under them '
        + 'reads UMAP.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        onlySections('#coloring-filtering-section'),
        showMap(2),
      ],
      shot: { mode: 'element', selector: '#map-controls', padding: 6 },
      settle,
    },

    // ---------------------------------------------------- connectivity edges
    {
      id: 'core-connectivity-edges-window',
      topic: 'web_app',
      name: 'connectivity-edges-controls',
      describes:
        'The whole window with Show connectivity edges on: the neighbor graph '
        + 'drawn as thin lines between the Pancreas cells, and the sidebar '
        + 'showing the Connectivity block with Edge color, Edge opacity, Line '
        + 'width and Max edges.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...colorBy('clusters'),
        onlySections('#visualization-section'),
        { waitFor: '#connectivity-controls:not([hidden])' },
        { openSection: '#visualization-section' },
        { run: page => page.check('#toggle-connectivity') },
        { waitFor: '#connectivity-sliders:not([hidden])' },
        { scrollIntoView: '#connectivity-controls' },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      settle: { attempts: 30, gapMs: 300 },
    },

    // ------------------------------------------------------------ camera path
    {
      id: 'core-camera-path-unconfigured',
      topic: 'web_app',
      name: 'camera-path-unconfigured',
      describes:
        'The Camera path panel with no saved positions: Keyframes with Save '
        + 'position and Clear all, and the Playback settings below.',
      dataset: 'pancreas',
      steps: [PANCREAS_READY, onlySections('#cinematic-camera-section')],
      shot: { mode: 'element', selector: '#cinematic-camera-section', padding: 6 },
      settle,
    },
    {
      id: 'core-camera-path-configured',
      topic: 'web_app',
      name: 'camera-path-configured-panel',
      describes:
        'The Camera path panel after two positions were saved: keyframes KF 1 '
        + 'and KF 2 with the KF 1 → KF 2 duration on auto, End with a return '
        + 'to the first keyframe, Set all with Apply, and Playback with Default '
        + 'speed on Slow, Path shape Smooth curve, Turning Smooth, Easing '
        + 'Linear, Loop playback and Autoplay unchecked, and Captions checked.',
      dataset: 'pancreas',
      steps: [PANCREAS_READY, ...TWO_KEYFRAMES, NOTIFICATIONS_DRAINED],
      shot: { mode: 'element', selector: '#cinematic-camera-section', padding: 6 },
      settle,
    },
    {
      id: 'core-camera-path-transport',
      topic: 'web_app',
      name: 'camera-path-transport-visible',
      describes:
        'The whole window after two camera positions were saved: the playback '
        + 'bar across the top of the canvas with its Play button and timeline '
        + 'markers, and the Camera path panel in the sidebar.',
      dataset: 'pancreas',
      steps: [PANCREAS_READY, ...colorBy('clusters'), ...TWO_KEYFRAMES, NOTIFICATIONS_DRAINED],
      shot: { mode: 'window' },
      settle,
    },

    // ------------------------------------------------ the vector field overlay
    {
      id: 'velocity-dataset-without-field',
      topic: 'vector_field_velocity',
      name: 'read-dataset-without-vector-field',
      describes:
        'The Connectivity block of the Visualization panel with the Kanemaru '
        + 'heart sample loaded, and no Vector field block under it, because the '
        + 'dataset has none.',
      dataset: 'kanemaru',
      steps: [KANEMARU_READY, onlySections('#visualization-section'), { scrollIntoView: '#points-controls' }],
      shot: { mode: 'element', selector: '#points-controls', padding: 8 },
      settle,
    },
    {
      id: 'velocity-dataset-with-field',
      topic: 'vector_field_velocity',
      name: 'read-dataset-with-vector-field',
      describes:
        'The same part of the Visualization panel with the Pancreas sample '
        + 'loaded: the Connectivity block followed by a Vector field block '
        + 'whose Show overlay box is unchecked.',
      dataset: 'pancreas',
      steps: [PANCREAS_READY, onlySections('#visualization-section'), { scrollIntoView: '#points-controls' }],
      shot: { mode: 'element', selector: '#points-controls', padding: 8 },
      rings: [{ on: '#velocity-overlay-controls' }],
      settle,
    },
    {
      id: 'velocity-window-without-overlay',
      topic: 'vector_field_velocity',
      name: '01-embedding-without-overlay',
      describes:
        'The Pancreas 2D embedding colored by cell_type, with the Vector field '
        + 'block ringed in the sidebar and its Show overlay box unchecked.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...colorBy('cell_type'),
        showMap(2),
        onlySections('#visualization-section'),
        { scrollIntoView: '#velocity-overlay-controls' },
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
      rings: [{ on: '#velocity-overlay-controls' }],
      settle,
    },
    {
      id: 'velocity-window-with-overlay',
      topic: 'vector_field_velocity',
      name: '02-embedding-with-overlay',
      describes:
        'The same 2D embedding with Show overlay checked: bright particle '
        + 'trails stream across the cells, and the Vector field controls are open'
        + ' in the sidebar, ending in the line that names the embeddings the '
        + 'field is available on.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...colorBy('cell_type'),
        showMap(2),
        onlySections('#visualization-section'),
        ...VELOCITY_ON,
        { scrollIntoView: '#velocity-overlay-controls' },
        VIEWER_SETTLED,
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'velocity-core-controls',
      topic: 'vector_field_velocity',
      name: 'set-core-overlay-controls',
      describes:
        'The Vector field block with Show overlay checked: the Vector field '
        + 'select on velocity, the Particle density, Flow speed, Trail length, '
        + 'Particle size and Opacity sliders with their values, Color scheme, '
        + 'Sync with LOD, and the collapsed Advanced visual settings.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        onlySections('#visualization-section'),
        ...VELOCITY_ON,
        { scrollIntoView: '#velocity-overlay-controls' },
      ],
      shot: { mode: 'element', selector: '#velocity-overlay-controls', padding: 8 },
      settle: { attempts: 6, gapMs: 200 },
    },
    {
      id: 'velocity-window-overlay-2d',
      topic: 'vector_field_velocity',
      name: 'overlay-controls',
      describes:
        'The Pancreas sample in 2D with the velocity overlay running over the '
        + 'cells and the Vector field controls open in the sidebar.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...colorBy('clusters'),
        showMap(2),
        onlySections('#visualization-section'),
        ...VELOCITY_ON,
        { scrollIntoView: '#velocity-overlay-settings' },
        VIEWER_SETTLED,
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'velocity-window-overlay-3d',
      topic: 'vector_field_velocity',
      name: 'pancreas-velocity-3d',
      describes:
        'The Pancreas sample in its 3D view colored by clusters with the '
        + 'velocity overlay running, and the Vector field controls open in the '
        + 'sidebar.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...colorBy('clusters'),
        onlySections('#visualization-section'),
        ...VELOCITY_ON,
        { scrollIntoView: '#velocity-overlay-controls' },
        VIEWER_SETTLED,
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'velocity-window-advanced',
      topic: 'vector_field_velocity',
      name: 'advanced-settings',
      describes:
        'The 2D velocity overlay with Advanced visual settings open in the sidebar: '
        + 'Particle rendering, Trail settings, HDR and bloom, Color grading '
        + 'and Cinematic effects.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        ...colorBy('clusters'),
        showMap(2),
        onlySections('#visualization-section'),
        ...VELOCITY_ON,
        { click: '[aria-controls="velocity-advanced-settings"]' },
        { waitFor: '#velocity-advanced-settings:not([hidden])' },
        { scrollIntoView: '#velocity-advanced-settings' },
        VIEWER_SETTLED,
        NOTIFICATIONS_DRAINED,
      ],
      shot: { mode: 'window' },
    },

    // ----------------------------------------------------------- figure export
    {
      id: 'export-panel-overview',
      topic: 'figure_export',
      name: 'panel-overview',
      describes:
        'The Figure export panel with its four collapsed groups, Framing, '
        + 'Labels and annotations, Style and Download, above the Export button, '
        + 'with the pointer on Export.',
      dataset: 'pancreas',
      steps: EXPORT_PANEL,
      shot: { mode: 'element', selector: '#figure-export-section', padding: 6 },
      cursor: { on: '#figure-export-btn', at: 'center', state: 'hover' },
      settle,
    },
    {
      id: 'export-framing',
      topic: 'figure_export',
      name: 'framing',
      describes:
        'The Framing group open: Figure size on its default, Double column '
        + '· 183 mm, with its W box at 183 mm and the printed size under it '
        + '(183 mm wide · height from its plot), and Preview with its Show preview checkbox, '
        + 'above the Export button.',
      dataset: 'pancreas',
      steps: [...EXPORT_PANEL, openExportGroup('Framing')],
      shot: { mode: 'element', selector: '#figure-export-section', padding: 6 },
      settle,
    },
    {
      id: 'export-labels',
      topic: 'figure_export',
      name: 'labels-annotations',
      describes:
        'The Figure export section with its Labels and annotations group '
        + 'open and Framing, Style and Download folded: the Title box '
        + 'pre-filled, starting with the dataset name; the Annotations '
        + 'checkboxes Axes, Legend, Reference grid, 3D orientation and Depth '
        + 'sort; the X and Y axis labels; Legend: Right; Emphasize selection, '
        + 'unchecked; and the Export button at the bottom.',
      dataset: 'pancreas',
      steps: [...EXPORT_PANEL, openExportGroup('Labels and annotations')],
      shot: { mode: 'element', selector: '#figure-export-section', padding: 6 },
      settle,
    },
    {
      id: 'export-style',
      topic: 'figure_export',
      name: 'style',
      describes:
        'The Style group open: background, font family and the text sizes for '
        + 'the base text, legend, ticks, axis labels, title and centroid labels.',
      dataset: 'pancreas',
      steps: [
        ...EXPORT_PANEL,
        openExportGroup('Style'),
        // The open group is taller than the room below the collapsed sections
        // above it, so the section is scrolled to the top of the sidebar.
        { run: page => page.evaluate(() => document.querySelector('#figure-export-section')
          .scrollIntoView({ block: 'start' })) },
      ],
      shot: { mode: 'element', selector: '#figure-export-section', padding: 6 },
      settle,
    },
    {
      id: 'export-download',
      topic: 'figure_export',
      name: 'download',
      describes:
        'The Download group open with the format set to SVG: the SVG point '
        + 'strategy select on Full vector, and '
        + 'Export all views (split-view) with the pointer on its checkbox, above '
        + 'the Export button.',
      dataset: 'pancreas',
      steps: [
        ...EXPORT_PANEL,
        openExportGroup('Download'),
        // SVG, so the point-strategy select (which PNG hides) is in the frame.
        { select: '#figure-export-section select[aria-label="Download format"]', value: 'svg' },
        { waitFor: '#figure-export-section select[aria-label="Vector point strategy"]' },
      ],
      shot: { mode: 'element', selector: '#figure-export-section', padding: 6 },
      cursor: { on: '#figure-export-all-views', at: 'center', state: 'hover' },
      settle,
    },
    {
      id: 'export-preview-window',
      topic: 'figure_export',
      name: 'preview',
      describes:
        'The whole window with Preview on in the Framing group: the sidebar '
        + 'shows the figure as it will be written, beside the live view on the '
        + 'canvas.',
      dataset: 'pancreas',
      steps: [
        ...EXPORT_PANEL,
        openExportGroup('Framing'),
        { run: page => page.check('#figure-export-preview-enabled') },
        { wait: 3000 },
        NOTIFICATIONS_DRAINED,
        // The preview whole, down to the line under it.
        { run: page => page.locator('.figure-export-preview-status').evaluate(line => line.scrollIntoView({ block: 'end' })) },
      ],
      shot: { mode: 'window' },
      settle: { attempts: 30, gapMs: 300 },
    },
    {
      // The smoke still (`core-window-smoke-cloud` says why: a moving cloud
      // never settles), then Export.
      id: 'export-blocked-dialog',
      topic: 'figure_export',
      name: 'read-export-blocked-dialog',
      describes:
        'The Export blocked dialog over the app in Volumetric smoke cloud mode with the '
        + 'download set to SVG in Full vector: '
        + '"Cellucid will not create an export that differs from the active view", '
        + 'The smoke cloud cannot be drawn as vector circles with its reason, and the Back button.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        onlySections('#visualization-section'),
        { openSection: '#visualization-section' },
        { run: page => {
          smokeNoise.started = 0;
          smokeNoise.ready = 0;
          page.on('console', message => {
            const text = message.text();
            if (text.includes('[SmokeRenderer] Generating cloud noise textures')) smokeNoise.started += 1;
            if (text.includes('[SmokeRenderer] Cloud noise textures ready')) smokeNoise.ready += 1;
          });
        } },
        { select: '#render-mode', value: 'smoke' },
        { waitFor: '#smoke-speed' },
        {
          run: async page => {
            const speed = page.locator('#smoke-speed');
            await speed.fill('0');
            await speed.dispatchEvent('input');
            await speed.blur();
          },
        },
        { waitForText: '#smoke-speed-display', text: 'Still' },
        { run: async page => {
          const deadline = Date.now() + 120_000;
          while (smokeNoise.started === 0 || smokeNoise.ready < smokeNoise.started) {
            if (Date.now() > deadline) {
              throw new Error(`smoke noise: ${smokeNoise.ready} of ${smokeNoise.started} generations finished in 120 s`);
            }
            await page.waitForEvent('console', { timeout: 120_000 }).catch(() => {});
          }
        } },
        NOTIFICATIONS_DRAINED,
        onlySections('#figure-export-section'),
        openExportGroup('Download'),
        { run: page => page.getByLabel('Download format').selectOption('svg') },
        { run: page => page.getByLabel('Vector point strategy').selectOption('full-vector') },
        { click: '#figure-export-btn' },
        { waitFor: '.figure-export-warning' },
      ],
      shot: { mode: 'window' },
      settle: { attempts: 40, gapMs: 250 },
    },
    {
      id: 'export-blocked-density-ink',
      topic: 'figure_export',
      name: 'read-export-blocked-density-ink',
      describes:
        'The Export blocked dialog over a view in Density ink with the '
        + 'download set to SVG in Full vector: "Density ink cannot be drawn '
        + 'as vector circles" with its reason (choose Hybrid or PNG, or '
        + 'another shader quality), and the Back button.',
      dataset: 'pancreas',
      steps: [
        ...EXPORT_PANEL,
        onlySections('#visualization-section'),
        { waitForStable: '#hp-shader-quality' },
        { select: '#hp-shader-quality', value: 'ink' },
        { waitFor: '#ink-controls:not([hidden])' },
        VIEWER_SETTLED,
        NOTIFICATIONS_DRAINED,
        onlySections('#figure-export-section'),
        openExportGroup('Download'),
        { run: page => page.getByLabel('Download format').selectOption('svg') },
        { run: page => page.getByLabel('Vector point strategy').selectOption('full-vector') },
        { click: '#figure-export-btn' },
        { waitFor: '.figure-export-warning' },
      ],
      shot: { mode: 'window' },
    },

    // -------------------------------------------------------------- benchmark
    // The live readout is hidden for the reason `benchmark-panel-controls`
    // gives: it measures the capture host, not Cellucid.
    {
      id: 'benchmark-window-synthetic',
      topic: 'benchmarking_performance',
      name: 'benchmark-panel',
      describes:
        'The whole window after the Benchmark panel generated one million '
        + 'points of the Model surface pattern: the synthetic point cloud on '
        + 'the canvas and the panel\'s presets, point count, pattern and '
        + 'embeddings controls in the sidebar; the live readout is omitted.',
      dataset: 'pancreas',
      steps: [
        PANCREAS_READY,
        onlySections('#benchmark-section'),
        { run: page => page.addStyleTag({ content: '#benchmark-stats { display: none !important; }' }) },
        { click: '#benchmark-section .benchmark-preset[data-count="1000000"]' },
        { select: '#benchmark-pattern', value: 'glb' },
        { click: '#benchmark-run' },
        { run: page => page.waitForFunction(
          () => /1,000,000/.test(document.getElementById('filter-count')?.textContent ?? ''),
          undefined,
          { timeout: 180_000 }
        ) },
        NOTIFICATIONS_DRAINED,
        // The panel whole, below the find field: it is taller than what is left under the closed sections.
        { run: page => page.locator('#benchmark-section').evaluate(section => section.scrollIntoView({ block: 'start' })) },
      ],
      shot: { mode: 'window' },
      settle: { attempts: 30, gapMs: 300 },
    },
  ];
}

/** Settles once the Python process has colored and highlighted the viewer. */
let pythonViewerDriven = null;

/**
 * A Python process (`$CELLUCID_DOCS_PYTHON`, else `python3`) that shows the
 * Pancreas sample's store with `cellucid.AnnDataViewer` on a free loopback
 * port and, once the browser connects, colors it and highlights the Ductal
 * cells from Python. Returns the viewer URL; `pythonViewerDriven` settles
 * when both commands were sent. Stopped when this process exits.
 *
 * `show_anndata()` is the notebook widget: it has no address and refuses to
 * run outside a notebook, so a browser tab is driven through
 * `AnnDataViewer`, the same viewer API with its own server and viewer URL.
 *
 * @param {{appOrigin: string}} urls
 * @returns {Promise<string>}
 */
async function startPythonViewer(urls) {
  const { spawn } = await import('node:child_process');
  const { mkdtemp } = await import('node:fs/promises');
  const { tmpdir } = await import('node:os');
  const { dirname, join, resolve } = await import('node:path');
  const { fileURLToPath } = await import('node:url');
  const here = dirname(fileURLToPath(import.meta.url));
  const datasets = process.env.CELLUCID_DATASETS_ROOT
    ?? resolve(here, '..', '..', '..', '..', 'cellucid-datasets');
  const { python } = requirement('python-viewer');
  const store = join(datasets, 'anndata', 'pancreas.zarr');
  const cache = await mkdtemp(join(tmpdir(), 'cellucid-docs-web-'));
  const port = await freePort('AnnDataViewer (Python viewer)');
  const script = [
    'import time',
    'import anndata as ad',
    'import numpy as np',
    'import cellucid',
    `viewer = cellucid.AnnDataViewer(${JSON.stringify(store)}, port=${port}, auto_open=False, web_source_url=${JSON.stringify(await webBuildOrigin())}, web_cache_dir=${JSON.stringify(cache)})`,
    'print("VIEWER_URL", viewer.viewer_url, flush=True)',
    'viewer.wait_for_ready(timeout=300)',
    'viewer.color_by(field={"source": "obs", "key": "clusters"})',
    // By obs name: the store is a Cellucid-ready AnnData, whose rows are in
    // priority order, and `cells` by position means the original position
    // (`obs['cellucid_original_position']`), not the row of this read.
    `clusters = ad.read_zarr(${JSON.stringify(store)}).obs["clusters"]`,
    'viewer.highlight_cells(cells=list(clusters.index[clusters == "Ductal"]), color="#e41a1c")',
    'print("DRIVEN", flush=True)',
    'while True:',
    '    time.sleep(1)',
  ].join('\n');
  const output = [];
  const child = spawn(python, ['-c', script], {
    stdio: ['ignore', 'pipe', 'pipe'],
  });
  child.stdout.on('data', chunk => output.push(String(chunk)));
  child.stderr.on('data', chunk => output.push(String(chunk)));
  process.once('exit', () => child.kill());
  pythonViewerDriven = (async () => {
    const deadline = Date.now() + 300_000;
    while (!output.join('').includes('DRIVEN')) {
      if (child.exitCode !== null || Date.now() > deadline) {
        throw new Error(`The Python process did not drive the viewer:\n${output.join('')}`);
      }
      await new Promise(next => setTimeout(next, 250));
    }
  })();
  pythonViewerDriven.catch(() => {});
  const deadline = Date.now() + 300_000;
  for (;;) {
    if (child.exitCode !== null) {
      throw new Error(`The Python process exited with status ${child.exitCode}:\n${output.join('')}`);
    }
    const viewer = /VIEWER_URL (\S+)/.exec(output.join(''));
    if (viewer !== null) return viewer[1];
    if (Date.now() > deadline) {
      child.kill();
      throw new Error(`The Python process printed no viewer URL within 300 s:\n${output.join('')}`);
    }
    await new Promise(next => setTimeout(next, 250));
  }
}

let webBuildHost = null;

/**
 * This run's web repository as a web build host (`cellucid-web-assets.json`
 * and the files it lists), for the servers that download the app they serve:
 * `cellucid serve`, `AnnDataViewer` and `cellucid_view()` then show this
 * tree's application.
 *
 * @returns {Promise<string>}
 */
async function webBuildOrigin() {
  if (webBuildHost === null) {
    const { dirname, resolve } = await import('node:path');
    const { fileURLToPath } = await import('node:url');
    const here = dirname(fileURLToPath(import.meta.url));
    const { readFile } = await import('node:fs/promises');
    const { join } = await import('node:path');
    const { pathToFileURL } = await import('node:url');
    const web = process.env.CELLUCID_WEB_ROOT ?? resolve(here, '..', '..', '..', '..', 'cellucid');
    // The inventory is computed over the files this host serves, with the
    // web repository's own generator and the asset list its committed
    // inventory names: on a clean tree it is that committed file byte for
    // byte, and on a tree with uncommitted edits it still describes what is
    // served, which the downloaders verify file by file.
    const generator = await import(
      pathToFileURL(join(web, 'scripts', 'generate-web-asset-inventory.mjs')).href
    );
    const committed = JSON.parse(await readFile(join(web, 'cellucid-web-assets.json'), 'utf8'));
    const inventory = await generator.buildWebAssetInventory({
      rootDir: web,
      paths: committed.assets.map(asset => asset.path),
    });
    // Each file goes out with the content type its inventory entry names,
    // which the downloaders check, as the published site sends them.
    const types = new Map(inventory.assets.map(asset => [asset.path, asset.content_type]));
    webBuildHost = await serveFolder(web, {
      contentTypeOf: path => types.get(path),
      extra: new Map([['cellucid-web-assets.json', {
        body: generator.serializeWebAssetInventory(inventory),
        type: 'application/json; charset=utf-8',
      }]]),
    });
  }
  return webBuildHost;
}

// ---------------------------------------------------------------------------
// The phone layout
// ---------------------------------------------------------------------------

// A function declaration, like every builder here: `SCENARIOS` is built when
// the module loads, before any `const` below it exists.
function buildPhoneScenarios() {
  // A phone held upright: 390x844 CSS px, a touch screen.
  const PHONE_VIEWPORT = Object.freeze({ width: 390, height: 844, touch: true });
  // The sidebar's open or close slide has finished.
  const SIDEBAR_SETTLED = {
    run: page => page.waitForFunction(
      () => document.getElementById('sidebar')?.getAnimations().length === 0
    ),
  };
  return [
    {
      id: 'orientation-phone-sidebar',
      topic: 'web_app',
      name: 'phone-sidebar-open',
      describes:
        'Cellucid on a phone-sized touch screen with the Pancreas sample open: '
        + 'the sidebar fills the screen, with its close button (✕) in a strip '
        + 'at the top right above the logo.',
      dataset: 'pancreas',
      viewport: PHONE_VIEWPORT,
      steps: [
        PANCREAS_READY,
        NOTIFICATIONS_DRAINED,
        // A phone starts with the plot and the panel as a bar at the foot of
        // the screen; a tap on the bar opens it full screen.
        { run: page => page.locator('#phone-sheet-bar').tap() },
        { run: page => page.waitForFunction(
          () => !document.getElementById('sidebar')?.classList.contains('hidden')
        ) },
        SIDEBAR_SETTLED,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'orientation-phone-plot',
      topic: 'web_app',
      name: 'phone-plot',
      describes:
        'Cellucid on a phone-sized touch screen as it opens the Pancreas sample: '
        + 'the whole sample in view on the plot, the selection bar with its '
        + 'Select mode switch, and below it the bar naming the dataset at the '
        + 'foot of the screen.',
      dataset: 'pancreas',
      viewport: PHONE_VIEWPORT,
      steps: [
        PANCREAS_READY,
        NOTIFICATIONS_DRAINED,
        // A phone opens on the plot, the panel waiting as the bar at its foot.
        { run: page => page.waitForFunction(
          () => document.getElementById('sidebar')?.classList.contains('hidden')
        ) },
        SIDEBAR_SETTLED,
      ],
      shot: { mode: 'window' },
    },
  ];
}

// ---------------------------------------------------------------------------
// Compute: the figures of the tutorials and the method pages of
// `h_analysis` (16, 17, 18, 14, 02), the PAGA graph overlay
// (`c_core_interactions/09`), its figure (`k_figure_export/06`), the obsm
// columns of the field menu (`d_fields_coloring_legends/01`) and the median
// of the expression values (`b_data_loading/13`).
//
// Four datasets of the sample catalog: the 10k PBMC sample (a raw Cell
// Ranger file, so the tutorial from counts starts at its empty view),
// the 5k PBMC sample with surface proteins (another raw file), Pancreas
// (the trajectory) and Suo (the refined atlas). A state the
// picture does not show being done is reached through the action layer
// (`{ act }`: the steps a person's controls take, each recorded) and its
// results waited for (`{ computed }`); what the picture shows being done
// (a row opened, a diagnostic opened, the armed pick, the drawn cut, the
// Save dialog) is done with the pointer.
// ---------------------------------------------------------------------------

/**
 * One of the web repository's runner-free browser-test helpers
 * (`tests/browser/helpers/<name>`), which the browser specs share: imported
 * when a scenario that needs it runs.
 *
 * @param {string} name
 */
async function webHelper(name) {
  const { dirname, join, resolve } = await import('node:path');
  const { fileURLToPath, pathToFileURL } = await import('node:url');
  const here = dirname(fileURLToPath(import.meta.url));
  const web = process.env.CELLUCID_WEB_ROOT ?? resolve(here, '..', '..', '..', '..', 'cellucid');
  return import(pathToFileURL(join(web, 'tests', 'browser', 'helpers', name)).href);
}

/** The page side of a folder opened from this computer (`private-folder-page.mjs`). */
const privateFolder = () => webHelper('private-folder-page.mjs');

/** A store of the sample catalog on this machine, by its folder or file name. */
async function sampleStorePath(name) {
  const { dirname, join, resolve } = await import('node:path');
  const { fileURLToPath } = await import('node:url');
  const here = dirname(fileURLToPath(import.meta.url));
  const datasets = process.env.CELLUCID_DATASETS_ROOT
    ?? resolve(here, '..', '..', '..', '..', 'cellucid-datasets');
  return join(datasets, 'anndata', name);
}

/**
 * In the page: where the cells of each category of the field the view is
 * colored by are drawn, found by the viewer's own pick on a grid of `step`
 * CSS pixels over the canvas (`{name: [{x, y}]}`), as the browser specs'
 * drawing helpers find them.
 */
function placesOfCategories(step) {
  const viewer = window._cellucidViewer;
  const state = window._cellucidState;
  const field = state.getActiveField();
  const canvas = document.getElementById('glcanvas');
  const box = canvas.getBoundingClientRect();
  const places = {};
  for (let y = Math.ceil(box.top) + 20; y < box.bottom - 20; y += step) {
    for (let x = Math.ceil(box.left) + 20; x < box.right - 20; x += step) {
      const record = viewer.pickCellRecordAtScreen(x, y);
      if (record === null || document.elementFromPoint(x, y) !== canvas) continue;
      const name = String(field.categories[field.codes[record.cellIndex]]);
      (places[name] ??= []).push({ x, y });
    }
  }
  return places;
}

/** @returns {Array<Object>} */
function buildComputeScenarios() {
  const PBMC = Object.freeze({ id: 'pbmc10k', name: '10k PBMCs, healthy donor (10x Genomics)', cells: 11_769 });
  const PROTEINS = Object.freeze({ id: 'pbmc5k-protein', name: '5k PBMCs with surface proteins (10x Genomics)', cells: 5_247 });
  const PANCREAS = Object.freeze({ id: 'pancreas', name: 'Pancreatic endocrinogenesis (scVelo)', cells: 3_696 });
  const SUO = Object.freeze({ id: 'suo', name: 'Developing human immune system (Suo)', cells: Number(SUO_CELLS.replaceAll(',', '')) });

  /** One action through the page's registry (`{ act }` in capture.mjs). */
  const act = (type, params = {}) => ({ act: type, params });

  /**
   * The dataset open: startup ended on it, every cell open (a device that
   * opened a share of them is raised to every cell, as Subsampling's Cells
   * to open does), its history begun and its reads settled.
   */
  const opened = dataset => ({
    run: async page => {
      await page.waitForFunction(
        name => document.documentElement.dataset.startupPhase === 'ready'
          && document.getElementById('dataset-name')?.textContent === name
          && window._cellucidHistories?.current()?.active != null,
        dataset.name,
        { timeout: 300_000 }
      );
      if (await page.evaluate(() => window._cellucidState.pointCount) !== dataset.cells) {
        await page.evaluate(() => window._cellucidActions.dispatch('cells.open', { mode: 'all' }));
      }
      await page.waitForFunction(
        cells => window._cellucidState.pointCount === cells,
        dataset.cells,
        { timeout: 300_000 }
      );
      await page.evaluate(async () => {
        await window._cellucidState.whenGenesListed();
        await window._cellucidActions.idle();
        await window._cellucidHistories.current().idle();
      });
      await waitForReadsSettled(page);
    },
  });

  /** Nothing left to draw, read or say: the viewer at rest, the reads settled, every notification gone. */
  const AT_REST = [VIEWER_SETTLED, READS_SETTLED, NOTIFICATIONS_DRAINED];

  /** The view shows an embedding of the dataset in 2D, as the Shows picker sets it. */
  const show2d = key => act('view.embedding.set', { view: 'View 1', embedding: { key, columns: [0, 1] } });
  const colorBy = key => act('color.by', { field: { source: 'obs', key } });

  /** A row of the Analysis panel opened by a click on its header, as a person opens it. */
  const openRow = family => ({
    run: async page => {
      const header = page.locator(`#analysis-header-${family}`);
      await header.scrollIntoViewIfNeeded();
      if (await header.getAttribute('aria-expanded') !== 'true') await header.click();
      await page.locator(`#analysis-panel-${family}`).waitFor({ state: 'visible' });
    },
  });

  /** A combobox of a row's form set by its accessible name, then held to the value it was given. */
  const chooseIn = (family, label, value) => ({
    run: async page => {
      const select = page.locator(`#analysis-panel-${family}`).getByRole('combobox', { name: label, exact: true });
      await select.selectOption(value);
      await page.waitForFunction(
        ([element, expected]) => element.value === expected,
        [await select.elementHandle(), value]
      );
    },
  });

  /** A row's status line once it says `text` (a price is asked as the form changes). */
  const statusSays = (family, pattern) => ({
    run: page => page.waitForFunction(
      ([id, source]) => new RegExp(source).test(document.querySelector(`#analysis-panel-${id} .compute-status`)?.textContent ?? ''),
      [family, pattern.source],
      { timeout: 60_000 }
    ),
  });

  /** The Computed row's entry of `result` (`slot/key`). */
  const RESULT = result => `#analysis-panel-computed .compute-result[data-result="${result}"]`;

  /**
   * The crop of an open result's plot: its header (the name, what it is,
   * its state), its buttons and notes, and the diagnostic with Expand under
   * it. The tables below the plot (Numbers, Written as, Computed from) are
   * not its subject and would run past the window.
   */
  const RESULT_PLOT = result => ({
    mode: 'region',
    selectors: [`${RESULT(result)} .compute-result-header`, `${RESULT(result)} .compute-diagnostic`],
    padding: 6,
  });

  /** Where the pointer rests when a picture shows no pointer: the foot of the sidebar, over nothing that answers a hover. */
  const moveAway = page => page.mouse.move(150, page.viewportSize().height - 5);

  /**
   * A result of the Computed list opened by a click on its header, as a
   * person opens it, and its diagnostic drawn.
   */
  const openResult = result => ({
    run: async page => {
      const header = page.locator(`${RESULT(result)} .compute-result-header`);
      await header.scrollIntoViewIfNeeded();
      if (await header.getAttribute('aria-expanded') !== 'true') await header.click();
      await page.locator(`${RESULT(result)} .compute-diagnostic .js-plotly-plot`).waitFor({ state: 'visible', timeout: 120_000 });
      // The pointer off the plot the opened details moved under it: over a plot, Plotly draws its tool bar.
      await moveAway(page);
    },
  });

  /** A pick of an open result's diagnostic (its Plot, a Metric, a Lineage) chosen by its label, then drawn again. */
  const pickInResult = (result, label, option) => ({
    run: async page => {
      await page.locator(`${RESULT(result)} .compute-diagnostic-controls`).getByLabel(label, { exact: true }).selectOption({ label: option });
      await page.locator(`${RESULT(result)} .compute-diagnostic .js-plotly-plot`).waitFor({ state: 'visible' });
      await page.evaluate(() => new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve))));
    },
  });

  /** An open result's diagnostic shown large (Expand), the expanded view drawn. */
  const expandResult = result => ({
    run: async page => {
      // The expanded view would keep a message behind a button in its header.
      await NOTIFICATIONS_DRAINED.run(page);
      await page.locator(`${RESULT(result)} .compute-diagnostic-expand`).click();
      await page.locator('.analysis-modal .js-plotly-plot').first().waitFor({ state: 'visible', timeout: 60_000 });
    },
  });

  /** A pick of the expanded view (Lineage, Order) chosen by its label. */
  const pickInExpanded = (label, option) => ({
    run: async page => {
      await page.locator('.analysis-modal').getByLabel(label, { exact: true }).selectOption({ label: option });
      await page.locator('.analysis-modal .js-plotly-plot').first().waitFor({ state: 'visible' });
    },
  });

  /** The Computed row open, its first result at hand: the Analysis panel alone open in the sidebar. */
  const COMPUTED_OPEN = [onlySections('#page-analysis-section'), openRow('computed')];

  /** The PBMC sample open on its empty view: a raw Cell Ranger file, counts and no embedding. */
  const PBMC_OPEN = [opened(PBMC), { waitFor: '#empty-view' }];
  /** QC metrics and QC flags, on every cell. */
  const PBMC_QC = [act('compute.qc-metrics'), act('compute.qc-flags')];
  /** The flagged cells hidden, as the tutorial hides them: `true` unticked in the legend of each flag. */
  const PBMC_FLAGGED_HIDDEN = ['outlier', 'mt_outlier'].map(key => act('filter.category.visibility', {
    field: { source: 'obs', key }, categories: ['true'], visible: false,
  }));
  /** The tutorial's chain on the visible cells: gene selection (the deviance), PCA, a UMAP (the first view), Leiden shown. */
  const PBMC_CLUSTERED = [
    ...PBMC_QC,
    ...PBMC_FLAGGED_HIDDEN,
    act('compute.highly-variable-genes', { cells: 'visible' }),
    act('compute.pca', { cells: 'visible' }),
    act('compute.umap', { cells: 'visible' }),
    act('compute.leiden', { cells: 'visible', show: true }),
  ];
  /** A surface protein of the sample that holds them, as the page names it beside the mapped genes. */
  const protein = name => ({ source: 'var', key: `Antibody Capture:${name}_TotalSeqB` });
  /** The surface proteins' tutorial: the sample open, a UMAP of its RNA and proteins joined, the proteins as their CLR. */
  const PROTEINS_JOINED = [
    opened(PROTEINS), { waitFor: '#empty-view' },
    act('compute.weighted-neighbors'), act('compute.umap'), act('expression.transform.set', { proteins: 'clr' }),
  ];
  /** The two gates of the tutorial, each a page: the cells high on one protein of the T cells and low on the other. */
  const T_CELLS_GATED = {
    run: page => page.evaluate(async fields => {
      const dispatch = async (type, params) => (await window._cellucidActions.dispatch(type, params)).outcome;
      const cells = Array.from({ length: window._cellucidState.pointCount }, (_, cell) => cell);
      const { cells: read, columns } = await dispatch('cells.values', { cells, fields });
      const [cd4, cd8] = columns.map(({ values }) => values);
      const gate = inside => dispatch('highlight.cells', { cells: read.filter((_, at) => inside(at)), label: 'Lasso' });
      await dispatch('highlight.page.rename', { page: 'Page 1', name: 'CD4 T cells' });
      await gate(at => cd4[at] > 3.9 && cd8[at] < 1.5);
      await dispatch('highlight.page.create', { name: 'CD8 T cells' });
      await gate(at => cd8[at] > 2.5 && cd4[at] < 1.5);
      await window._cellucidActions.idle();
    }, [protein('CD4'), protein('CD8a')]),
  };
  /**
   * The populations of the tutorial's table and the genes that name them,
   * in the order a person reads the markers.
   */
  const PBMC_POPULATIONS = Object.freeze([
    ['T cells', ['CD3E', 'CD3D', 'IL7R']],
    ['B cells', ['MS4A1', 'CD79A']],
    ['CD14 monocytes', ['CD14', 'LYZ']],
    ['FCGR3A monocytes', ['FCGR3A', 'MS4A7']],
    ['NK cells', ['NKG7', 'GNLY']],
    ['Dendritic cells', ['FCER1A', 'CST3']],
  ]);
  /**
   * Each population's cluster renamed after it, as a person names them from
   * the Marker genes result: the one whose top genes hold the most of the
   * population's markers (one shared by two populations, CST3 of monocytes
   * and dendritic cells, does not name a cluster alone), and of several the
   * one with the most cells. The surest matches are named first, each cluster
   * and each population once.
   */
  const PBMC_NAMED = {
    run: async page => {
      const TOP = 20;
      const answered = await page.evaluate(top => window._cellucidActions.dispatch('analysis.result', { analysis: 'markers', top }).then(made => made.outcome), TOP);
      const [groupAt, geneAt] = ['group', 'gene'].map(name => answered.columns.indexOf(name));
      const ranked = new Map();
      for (const row of answered.rows) {
        const group = String(row[groupAt]);
        if (!ranked.has(group)) ranked.set(group, []);
        ranked.get(group).push(String(row[geneAt]));
      }
      const cellsOf = new Map(await page.evaluate(async () => {
        const cells = Array.from({ length: window._cellucidState.pointCount }, (_, cell) => cell);
        const { columns: [leiden] } = (await window._cellucidActions.dispatch('cells.values', { cells, fields: [{ source: 'obs', key: 'leiden' }] })).outcome;
        const counted = new Map();
        for (const value of leiden.values) counted.set(String(value), (counted.get(String(value)) ?? 0) + 1);
        return [...counted];
      }));
      const matches = [];
      for (const [group, genes] of ranked) {
        for (const [population, markers] of PBMC_POPULATIONS) {
          const held = markers.filter(gene => genes.includes(gene)).length / markers.length;
          if (held > 0) matches.push({ group, population, held, cells: cellsOf.get(group) });
        }
      }
      if (matches.some(({ cells }) => cells === undefined)) throw new Error('A cluster of the Marker genes result holds no cell of leiden.');
      matches.sort((one, other) => other.held - one.held || other.cells - one.cells);
      const [namedGroups, namedPopulations] = [new Set(), new Set()];
      for (const { group, population } of matches) {
        if (namedGroups.has(group) || namedPopulations.has(population)) continue;
        namedGroups.add(group);
        namedPopulations.add(population);
        await page.evaluate(([category, name]) => window._cellucidActions.dispatch('category.rename', {
          field: { source: 'obs', key: 'leiden' }, category, name,
        }), [group, population]);
      }
      const missing = PBMC_POPULATIONS.map(([population]) => population).filter(population => !namedPopulations.has(population));
      if (missing.length > 0) throw new Error(`No cluster's top genes hold the markers of ${missing.join(', ')}.`);
      await page.evaluate(async () => {
        await window._cellucidActions.idle();
        await window._cellucidHistories.current().idle();
      });
    },
  };

  /** Pancreas open, shown in 2D on the UMAP its velocity was projected on, colored by the clusters. */
  const PANCREAS_2D = [opened(PANCREAS), show2d('X_umap'), colorBy('clusters')];
  const ROOT = Object.freeze({ field: 'clusters', category: 'Ductal' });
  const ENDOCRINE = Object.freeze(['Alpha', 'Beta', 'Delta', 'Epsilon']);
  /** DPT from the Ductal root, shown (the view colored by it) as the row's Show when done does. */
  const PANCREAS_DPT = act('compute.dpt', { root: ROOT, show: true });
  const PANCREAS_PALANTIR = act('compute.palantir', { root: ROOT, terminal_states: { field: 'clusters', categories: [...ENDOCRINE] } });
  /** PAGA of the clusters, shown: the PAGA graph drawn over the view, as the row's Show when done does. */
  const PANCREAS_PAGA = act('compute.paga', { groups: 'clusters', show: true });
  /** Gene trends along Palantir's pseudotime (the newest computed), every gene of the sample followed. */
  const PANCREAS_TRENDS = act('compute.gene-trends', { use_mask: false });
  /** The sidebar at its narrowest, where the Trajectory row's forms are laid out to fit. */
  const NARROWEST = act('layout.sidebar.width', { width: 280 });
  /** The Trajectory row on a method, opened alone in the Analysis panel. */
  const trajectoryOn = method => [
    onlySections('#page-analysis-section'),
    openRow('trajectory'),
    chooseIn('trajectory', 'Method', method),
  ];
  /** The Root of the Trajectory row's form named: the earliest Ductal cell of `clusters`. */
  const ROOT_NAMED = [
    chooseIn('trajectory', 'Root: field', 'clusters'),
    chooseIn('trajectory', 'Root: category', 'Ductal'),
    { waitForText: '#analysis-panel-trajectory [data-option="root"] .options-cell-state', text: 'Earliest cell' },
  ];
  /** The Visualization panel alone open, scrolled to the PAGA graph block. */
  const PAGA_BLOCK = [
    onlySections('#visualization-section'),
    { waitFor: '#paga-overlay-controls:not([hidden])' },
    { scrollIntoView: '#paga-overlay-controls' },
  ];
  /** The PAGA graph drawn at the tutorial's threshold. */
  const PAGA_AT_TENTH = act('setting.set', { setting: 'paga-overlay-threshold', value: 0.1 });

  /** Suo open, shown in 2D on its UMAP, colored by the cell types. */
  const SUO_2D = [opened(SUO), show2d('X_umap_2d'), colorBy('cell_type')];
  /** The cell type the tutorial's cut parts: one that a line across its long axis splits cleanly. */
  const CUT_TYPE = 'Primitive erythrocyte';
  /**
   * Draw on the plot: the Clustering row's drawing mode on and Cut chosen,
   * then a line drawn with the pointer across the long axis of `CUT_TYPE`.
   */
  const DRAW_THE_CUT = [
    onlySections('#page-analysis-section'),
    openRow('clustering'),
    {
      run: async page => {
        const region = page.locator('#analysis-panel-clustering');
        const toggle = region.getByRole('button', { name: 'Draw on the plot', exact: true });
        if (await toggle.getAttribute('aria-pressed') !== 'true') await toggle.click();
        await page.waitForFunction(element => element.getAttribute('aria-pressed') === 'true', await toggle.elementHandle());
        const cut = region.locator('.compute-draw-tools').getByRole('button', { name: 'Cut', exact: true });
        if (await cut.getAttribute('aria-pressed') === 'false') await cut.click();
      },
    },
    VIEWER_SETTLED,
  ];
  /**
   * The line drawn with the pointer across `CUT_TYPE`, and let go
   * (`release`), or held down at its end: the plot draws a stroke only
   * while it is under way.
   */
  const drawCutLine = ({ release }) => ({
    run: async page => {
      const places = await page.evaluate(placesOfCategories, 6);
      const points = places[CUT_TYPE];
      if (points === undefined) throw new Error(`${CUT_TYPE} is drawn nowhere on the canvas.`);
      const { from, to } = (await webHelper('cut-line.mjs')).lineAcross(points);
      await page.mouse.move(from.x, from.y);
      await page.mouse.down();
      await page.mouse.move(to.x, to.y, { steps: 30 });
      if (release) await page.mouse.up();
    },
  });

  /**
   * A box of 2 × `half` CSS pixels around a cell of the plot, for a crop
   * named by a selector (`#capture-cell-box`): the subject of the image is a
   * mark the viewer draws, which no element of the page holds. Placed where
   * the viewer's own pick finds `cell` (its open position), so it follows
   * the cell wherever the camera put it.
   */
  const boxAroundCell = (cellOf, half) => ({
    run: async page => {
      const cell = await cellOf(page);
      const at = await page.evaluate(wanted => {
        const viewer = window._cellucidViewer;
        const canvas = document.getElementById('glcanvas');
        const box = canvas.getBoundingClientRect();
        let [x, y, count] = [0, 0, 0];
        for (let atY = Math.ceil(box.top) + 4; atY < box.bottom - 4; atY += 2) {
          for (let atX = Math.ceil(box.left) + 4; atX < box.right - 4; atX += 2) {
            if (viewer.pickCellRecordAtScreen(atX, atY)?.cellIndex !== wanted) continue;
            x += atX;
            y += atY;
            count += 1;
          }
        }
        return count === 0 ? null : { x: x / count, y: y / count };
      }, cell);
      if (at === null) throw new Error(`Cell ${cell} is drawn nowhere on the canvas.`);
      await page.evaluate(([point, size]) => {
        const box = document.createElement('div');
        box.id = 'capture-cell-box';
        box.setAttribute('aria-hidden', 'true');
        box.style.cssText = `position:fixed;pointer-events:none;left:${point.x - size}px;top:${point.y - size}px;width:${2 * size}px;height:${2 * size}px`;
        document.body.append(box);
      }, [at, half]);
    },
  });
  /** The open position of the root a DPT result names. */
  const dptRootCell = page => page.evaluate(async () => {
    const made = await window._cellucidActions.dispatch('compute.result', { result: 'obs/dpt_pseudotime' });
    return window._cellucidState.cellIdentity.openPositionsOf([made.outcome.summary.root_cell])[0];
  });

  return [
    // ------------------------------------------- 16: from counts to clusters
    {
      id: 'compute-empty-view',
      topic: 'analysis',
      name: 'compute-empty-view',
      describes:
        'The 10k PBMC sample just opened, a raw Cell Ranger file with no '
        + 'embedding: in the view the line No map yet with its Make a UMAP '
        + 'button and (i), and in the sidebar Map with the same button, and '
        + 'nothing to color by yet but the genes.',
      dataset: PBMC.id,
      steps: [...PBMC_OPEN, ...AT_REST],
      shot: { mode: 'window' },
    },
    {
      id: 'compute-qc-metrics-counts-against-genes',
      topic: 'analysis',
      name: 'compute-qc-metrics-counts-against-genes',
      describes:
        'A QC metrics result opened in Computed on the 10k PBMC sample: its '
        + 'plot Total counts against genes, each cell colored by its '
        + 'mitochondrial share, with Expand below it.',
      dataset: PBMC.id,
      steps: [
        ...PBMC_OPEN, act('compute.qc-metrics'), ...COMPUTED_OPEN, openResult('obs/total_counts'),
        pickInResult('obs/total_counts', 'Plot', 'Total counts against genes'), ...AT_REST,
      ],
      shot: RESULT_PLOT('obs/total_counts'),
    },
    {
      id: 'compute-qc-flags-thresholds',
      topic: 'analysis',
      name: 'compute-qc-flags-thresholds',
      describes:
        'A QC flags result opened in Computed on the 10k PBMC sample: the plot '
        + 'Thresholds per sample, the histogram of log1p_total_counts with its '
        + 'lower and upper bounds dashed, and the Metric and Group picks above it.',
      dataset: PBMC.id,
      steps: [
        ...PBMC_OPEN, ...PBMC_QC, ...COMPUTED_OPEN, openResult('obs/outlier'),
        pickInResult('obs/outlier', 'Metric', 'log1p_total_counts'), ...AT_REST,
      ],
      shot: RESULT_PLOT('obs/outlier'),
    },
    {
      id: 'tutorial-pbmc-outliers-hidden',
      topic: 'analysis',
      name: 'tutorial-pbmc-outliers-hidden',
      describes:
        'The Coloring and filtering panel on the 10k PBMC sample colored by the '
        + 'field outlier: its legend with true unticked and false ticked, and '
        + 'the count of the cells left visible.',
      dataset: PBMC.id,
      steps: [
        ...PBMC_OPEN, ...PBMC_QC, ...PBMC_FLAGGED_HIDDEN, colorBy('outlier'),
        onlySections('#coloring-filtering-section'),
        { waitFor: '#legend' },
        ...AT_REST,
      ],
      shot: { mode: 'element', selector: '#coloring-filtering-section', padding: 6 },
    },
    {
      id: 'compute-gene-selection-deviance',
      topic: 'analysis',
      name: 'compute-gene-selection-deviance',
      describes:
        'A gene selection result opened in Computed on the 10k PBMC sample: '
        + 'the plot Deviance of each gene, the binomial deviance of every gene in at least 20 cells '
        + 'against its rank, the 4,000 selected apart from the rest and the cut dashed.',
      dataset: PBMC.id,
      steps: [
        ...PBMC_OPEN, ...PBMC_QC, ...PBMC_FLAGGED_HIDDEN,
        act('compute.highly-variable-genes', { cells: 'visible' }),
        ...COMPUTED_OPEN, openResult('var/highly_variable'), ...AT_REST,
      ],
      shot: RESULT_PLOT('var/highly_variable'),
    },
    {
      id: 'compute-pca-variance',
      topic: 'analysis',
      name: 'compute-pca-variance',
      describes:
        'A PCA result opened in Computed on the 10k PBMC sample: the plot '
        + 'Variance by component, a bar for each of the 50 components with the '
        + 'cumulative share as a line, the elbow marked.',
      dataset: PBMC.id,
      steps: [
        ...PBMC_OPEN, ...PBMC_QC, ...PBMC_FLAGGED_HIDDEN,
        act('compute.highly-variable-genes', { cells: 'visible' }),
        act('compute.pca', { cells: 'visible' }),
        ...COMPUTED_OPEN, openResult('obsm/X_pca'), ...AT_REST,
      ],
      shot: RESULT_PLOT('obsm/X_pca'),
    },
    {
      id: 'compute-prepare-row-pca',
      topic: 'analysis',
      name: 'compute-prepare-row-pca',
      describes:
        'The Prepare row open on PCA on the 10k PBMC sample: the Method select, '
        + 'Normalized to with 10,000 and Median, the Components and '
        + 'Only the selected genes options, the status line with its time, and Run.',
      dataset: PBMC.id,
      steps: [
        ...PBMC_OPEN, ...PBMC_QC,
        onlySections('#page-analysis-section'),
        openRow('prepare'),
        chooseIn('prepare', 'Method', 'pca'),
        statusSays('prepare', /(~|up to |from )\d/),
        ...AT_REST,
      ],
      shot: { mode: 'element', selector: '.analysis-mode[data-mode="prepare"]', padding: 6 },
    },
    {
      id: 'tutorial-pbmc-umap-leiden',
      topic: 'analysis',
      name: 'tutorial-pbmc-umap-leiden',
      describes:
        'The 10k PBMC sample\'s computed UMAP in the view, colored by its '
        + 'Leiden clusters, with the legend of the clusters in the sidebar.',
      dataset: PBMC.id,
      steps: [
        ...PBMC_OPEN, ...PBMC_CLUSTERED,
        onlySections('#coloring-filtering-section'),
        { waitFor: '#legend' },
        ...AT_REST,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'tutorial-pbmc-markers-named',
      topic: 'analysis',
      name: 'tutorial-pbmc-markers-named',
      describes:
        'The Marker genes result of the leiden field on the 10k PBMC sample, '
        + 'in the Analysis panel, and the view colored by leiden with each '
        + 'cluster\'s name drawn at it: T cells, B cells, CD14 monocytes, FCGR3A '
        + 'monocytes, NK cells and Dendritic cells renamed, the rest numbered.',
      dataset: PBMC.id,
      steps: [
        ...PBMC_OPEN, ...PBMC_CLUSTERED,
        act('expression.transform.set', { normalize: true, log1p: true }),
        onlySections('#page-analysis-section'),
        openRow('genesPanel'),
        {
          run: async page => {
            const panel = page.locator('#analysis-panel-genesPanel');
            await panel.getByRole('combobox', { name: 'Group by', exact: true }).selectOption('leiden');
            const run = panel.getByRole('button', { name: 'Run marker genes' });
            await run.waitFor({ state: 'visible' });
            await page.waitForFunction(element => !element.disabled, await run.elementHandle());
            await run.click();
            await panel.locator('.analysis-result-header').waitFor({ state: 'visible', timeout: 600_000 });
          },
        },
        PBMC_NAMED,
        // The names drawn at the clusters in the view: the legend is in another panel than the result.
        act('setting.set', { setting: 'toggle-centroid-labels', value: true }),
        ...AT_REST,
      ],
      shot: { mode: 'window' },
    },
    // ----------------------- 23: surface proteins, from counts to gated cells
    {
      id: 'tutorial-cite-seq-protein-gene',
      topic: 'analysis',
      name: 'tutorial-cite-seq-protein-gene',
      describes:
        'The 5k PBMC sample with surface proteins in two views of its computed '
        + 'UMAP: the first colored by the antibody CD3_TotalSeqB as its '
        + 'centered log ratio, the second by the gene CD3E, with the legend of '
        + 'the second in the sidebar.',
      dataset: PROTEINS.id,
      steps: [
        ...PROTEINS_JOINED,
        act('color.by', { field: protein('CD3') }), act('view.keep'), act('color.by', { field: { source: 'var', key: 'CD3E' } }),
        onlySections('#coloring-filtering-section'),
        { waitFor: '#legend' },
        { scrollIntoView: '#gene-expression-search' },
        ...AT_REST,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'tutorial-cite-seq-gate',
      topic: 'analysis',
      name: 'tutorial-cite-seq-gate',
      describes:
        'The 5k PBMC sample with surface proteins with every cell at its CD4 '
        + 'and its CD8a, two highlight pages named CD4 T cells and CD8 T cells, '
        + 'and the cells of the second lit in the view.',
      dataset: PROTEINS.id,
      steps: [
        ...PROTEINS_JOINED,
        act('compute.value-axes', { x: { type: 'gene_expression', key: protein('CD4').key }, y: { type: 'gene_expression', key: protein('CD8a').key }, show: true }),
        T_CELLS_GATED,
        onlySections('#highlighted-cells-section'),
        ...AT_REST,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'data-mapping-expression-values-median',
      topic: 'data_loading',
      name: 'data-mapping-expression-values-median',
      describes:
        'Session, Data mapping, Expression values on the 10k PBMC sample: '
        + 'Normalize to library size on, Normalized to set To the median with '
        + 'the median it was taken as and the cells it was taken over under it, '
        + 'Log transform on, and the line saying where each cell\'s total comes from.',
      dataset: PBMC.id,
      steps: [
        ...PBMC_OPEN, act('compute.qc-metrics'),
        act('expression.transform.set', { normalize: true, log1p: true }),
        onlySections('#session-section'),
        expandSessionSection('#data-mapping-toggle'),
        {
          run: async page => {
            const section = page.locator('.data-mapping-expression-values');
            const header = section.locator('.disclosure-header').first();
            if (await header.getAttribute('aria-expanded') !== 'true') await header.click();
            await section.getByRole('button', { name: 'To the median', exact: true }).click();
            await page.waitForFunction(() => /^Median /.test(document.querySelector('.expression-values-median')?.textContent ?? ''));
          },
        },
        { scrollIntoView: '.data-mapping-expression-values' },
        ...AT_REST,
      ],
      shot: { mode: 'element', selector: '.data-mapping-expression-values', padding: 6 },
    },

    // ------------------------------------- 17 and 14: the trajectory, Pancreas
    {
      id: 'compute-rows-trajectory',
      topic: 'analysis',
      name: 'compute-rows-trajectory',
      describes:
        'The Compute group of the Analysis panel on the Pancreas sample, '
        + 'each row collapsed with its (i): Prepare, Integration, Neighbors '
        + 'and embeddings, Tissue, Clustering, Trajectory, Scores, Quality, '
        + 'Conditions, Perturbation, Cell types, Ligand-receptor and '
        + 'Computed.',
      dataset: PANCREAS.id,
      steps: [opened(PANCREAS), onlySections('#page-analysis-section'), ...AT_REST],
      shot: { mode: 'element', selector: '.analysis-mode-section:has(#analysis-header-prepare)', padding: 6 },
    },
    {
      id: 'compute-trajectory-root-ductal',
      topic: 'analysis',
      name: 'compute-trajectory-root-ductal',
      describes:
        'The Trajectory row open on DPT on the Pancreas sample at the narrowest '
        + 'sidebar: Root with the word Earliest cell, its field clusters and its '
        + 'category Ductal, Pick on the plot and By name under them, and the '
        + 'status line First diffusion map above Run.',
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, NARROWEST, ...trajectoryOn('dpt'), ...ROOT_NAMED,
        statusSays('trajectory', /^First diffusion map/),
        ...AT_REST,
      ],
      shot: { mode: 'element', selector: '.analysis-mode[data-mode="trajectory"]', padding: 6 },
    },
    {
      id: 'compute-trajectory-pick-armed',
      topic: 'analysis',
      name: 'compute-trajectory-pick-armed',
      describes:
        'The pick armed: the pointer a crosshair over the Pancreas UMAP, and the '
        + 'Root control of the Trajectory row saying Click a cell · Esc.',
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, ...trajectoryOn('dpt'), ...ROOT_NAMED, ...AT_REST,
        { run: page => page.locator('#analysis-panel-trajectory [data-option="root"]').getByRole('button', { name: 'Pick on the plot' }).click() },
        { waitForText: '#analysis-panel-trajectory [data-option="root"] .options-cell-state', text: 'Click a cell · Esc' },
      ],
      shot: { mode: 'window' },
      cursor: { on: '#glcanvas', at: 'center', dx: 120, dy: -60, state: 'hover' },
    },
    {
      id: 'compute-trajectory-root-marker',
      topic: 'analysis',
      name: 'compute-trajectory-root-marker',
      describes:
        'The root marker: a ring around the root cell, the earliest Ductal cell, '
        + 'among the Ductal cells of the Pancreas UMAP colored by clusters.',
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, PANCREAS_DPT, colorBy('clusters'), ...COMPUTED_OPEN,
        openResult('obs/dpt_pseudotime'), ...AT_REST,
        boxAroundCell(dptRootCell, 70),
      ],
      shot: { mode: 'element', selector: '#capture-cell-box' },
    },
    {
      id: 'compute-trajectory-palantir-terminal-states',
      topic: 'analysis',
      name: 'compute-trajectory-palantir-terminal-states',
      describes:
        'Palantir\'s form in the Trajectory row on the Pancreas sample at the '
        + 'narrowest sidebar: Root the earliest Ductal cell of clusters, and '
        + 'Terminal states by categories of clusters with Alpha, Beta, Delta and '
        + 'Epsilon ticked in its open list.',
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, NARROWEST, ...trajectoryOn('palantir'), ...ROOT_NAMED,
        chooseIn('trajectory', 'Terminal states', 'categories'),
        chooseIn('trajectory', 'Terminal states: field', 'clusters'),
        {
          run: async page => {
            // The form at the top of the sidebar: the list opens under its picker, clear of the Root above it.
            await scrollAnalysisModeToTop(page, 'trajectory');
            await page.locator('#analysis-panel-trajectory [data-option="terminal_states"] .group-picker-toggle').click();
            for (const end of ENDOCRINE) await page.getByRole('checkbox', { name: new RegExp(`^${end}\\b`) }).check();
          },
        },
        statusSays('trajectory', /^First Palantir map/),
        ...AT_REST,
      ],
      // The categories' list stays open over the form, its four ends ticked: the closed picker says only "4 of 8".
      shot: { mode: 'region', selectors: ['.analysis-mode[data-mode="trajectory"]', '.group-picker-panel:popover-open'], padding: 6 },
    },
    // The trajectory's diagnostics, each expanded: one image each, since five
    // open results with their tables run to several windows' height. The
    // fifth, the gene trends on the Beta lineage, is
    // `tutorial-pancreas-gene-trends`.
    ...[
      ['eigenvalues', 'the diffusion map\'s Eigenvalues by component, the largest gap marked', [act('compute.diffmap')], 'obsm/X_diffmap', null],
      ['pseudotime', 'DPT\'s Pseudotime by group, a box of each cluster\'s pseudotimes from the Ductal root', [PANCREAS_DPT], 'obs/dpt_pseudotime', null],
      ['fates', 'Palantir\'s Fates by group, each cluster\'s mean probability of reaching Alpha, Beta, Delta and Epsilon', [PANCREAS_PALANTIR], 'obs/palantir_pseudotime', 'Fates by group'],
      ['paga', 'PAGA\'s Connectivity of the groups, the clusters against each other', [PANCREAS_PAGA], 'uns/paga', null],
    ].map(([part, shows, run, result, plot]) => ({
      id: `compute-trajectory-diagnostics-${part}`,
      topic: 'analysis',
      name: `compute-trajectory-diagnostics-${part}`,
      describes: `A diagnostic of the Pancreas sample's trajectory expanded: ${shows}.`,
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, ...run, ...COMPUTED_OPEN, openResult(result),
        ...(plot === null ? [] : [pickInResult(result, 'Plot', plot)]),
        expandResult(result),
        ...AT_REST,
      ],
      shot: { mode: 'element', selector: '.analysis-modal-content', padding: 8 },
    })),
    {
      id: 'tutorial-pancreas-dpt',
      topic: 'analysis',
      name: 'tutorial-pancreas-dpt',
      describes:
        'The Pancreas 2D UMAP colored by dpt_pseudotime, the root cell ringed, '
        + 'and the DPT result opened in Computed with its plot Pseudotime by group.',
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, PANCREAS_DPT, ...COMPUTED_OPEN, openResult('obs/dpt_pseudotime'),
        { scrollIntoView: `${RESULT('obs/dpt_pseudotime')} .compute-diagnostic` },
        ...AT_REST,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'tutorial-pancreas-palantir',
      topic: 'analysis',
      name: 'tutorial-pancreas-palantir',
      describes:
        'Three views of the Pancreas 2D UMAP in a grid: colored by '
        + 'palantir_fate_probabilities[Beta], by palantir_pseudotime, and by '
        + 'palantir_entropy.',
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, PANCREAS_PALANTIR,
        colorBy('palantir_pseudotime'), act('view.keep'),
        act('view.focus', { view: 'View 1' }),
        colorBy('palantir_entropy'), act('view.keep'),
        act('view.focus', { view: 'View 1' }),
        colorBy('palantir_fate_probabilities[Beta]'),
        act('view.layout.set', { layout: 'grid' }),
        ...AT_REST,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'tutorial-pancreas-paga',
      topic: 'analysis',
      name: 'tutorial-pancreas-paga',
      describes:
        'The Pancreas 2D UMAP colored by clusters with the PAGA graph at '
        + 'threshold 0.1 over it, and the PAGA graph block of the Visualization '
        + 'panel with its line 8 groups · 10 of 14 edges.',
      dataset: PANCREAS.id,
      steps: [...PANCREAS_2D, PANCREAS_PAGA, PAGA_AT_TENTH, ...PAGA_BLOCK, ...AT_REST],
      shot: { mode: 'window' },
    },
    {
      id: 'tutorial-pancreas-gene-trends',
      topic: 'analysis',
      name: 'tutorial-pancreas-gene-trends',
      describes:
        'The gene trends result\'s diagnostic expanded on the Beta lineage of '
        + 'the Pancreas sample: every gene\'s trend along Palantir\'s pseudotime '
        + 'as a heat map, the genes ordered by their peak.',
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, PANCREAS_PALANTIR, PANCREAS_TRENDS, ...COMPUTED_OPEN,
        openResult('varm/gene_trends_Alpha'),
        expandResult('varm/gene_trends_Alpha'),
        pickInExpanded('Lineage', 'Beta'),
        pickInExpanded('Order', 'By peak'),
        ...AT_REST,
      ],
      shot: { mode: 'element', selector: '.analysis-modal-content', padding: 8 },
    },
    {
      id: 'tutorial-pancreas-velocity',
      topic: 'analysis',
      name: 'tutorial-pancreas-velocity',
      describes:
        'The Pancreas 2D UMAP colored by dpt_pseudotime with the velocity '
        + 'overlay on, the flow running from the ductal cells to the endocrine types.',
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, PANCREAS_DPT,
        act('setting.set', { setting: 'velocity-overlay-enabled', value: true }),
        onlySections('#visualization-section'),
        { waitFor: '#velocity-overlay-settings:not([hidden])' },
        { scrollIntoView: '#velocity-overlay-controls' },
        ...AT_REST,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'fields-obsm-columns',
      topic: 'analysis',
      name: 'fields-obsm-columns',
      describes:
        'The Numeric fields menu open on the Pancreas sample after '
        + 'Palantir, scrolled to its end: the headings '
        + 'obsm[\'DM_EigenVectors\'], obsm[\'DM_EigenVectors_multiscaled\'] and '
        + 'obsm[\'palantir_fate_probabilities\'], each over its columns.',
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, PANCREAS_PALANTIR,
        onlySections('#coloring-filtering-section'),
        // A native select's open list is drawn by the operating system, out of
        // the page a screenshot takes; the base appearance draws the same
        // options and headings in the page's top layer instead.
        {
          run: async page => {
            // The page draws the select's arrow itself: the base appearance's own icon would be a second one.
            await page.addStyleTag({ content: '#continuous-field, #continuous-field::picker(select) { appearance: base-select; } #continuous-field::picker-icon { display: none; }' });
            await page.locator('#continuous-field').click();
            await page.waitForFunction(() => document.querySelector('#continuous-field')?.matches(':open') === true);
            // The list scrolled to its end, where Palantir's elements stand,
            // each heading over its columns. The open list is
            // a pseudo-element no selector names: a box over the options it
            // shows (those a point at their middle finds) is the crop's anchor.
            await page.locator('#continuous-field option').last().evaluate(option => option.scrollIntoView({ block: 'end' }));
            await page.evaluate(() => {
              const boxes = [...document.querySelectorAll('#continuous-field option')]
                .map(option => [option, option.getBoundingClientRect()])
                .filter(([option, box]) => box.height > 0 && document.elementFromPoint(box.left + box.width / 2, box.top + box.height / 2) === option)
                .map(([, box]) => box);
              const [top, bottom] = [Math.min(...boxes.map(box => box.top)), Math.max(...boxes.map(box => box.bottom))];
              const [left, right] = [Math.min(...boxes.map(box => box.left)), Math.max(...boxes.map(box => box.right))];
              const box = document.createElement('div');
              box.id = 'capture-picker-box';
              box.setAttribute('aria-hidden', 'true');
              box.style.cssText = `position:fixed;pointer-events:none;left:${left}px;top:${Math.max(0, top)}px;width:${right - left}px;height:${Math.min(window.innerHeight, bottom) - Math.max(0, top)}px`;
              document.body.append(box);
            });
          },
        },
        ...AT_REST,
      ],
      shot: { mode: 'region', selectors: ['#continuous-field', '#capture-picker-box'], padding: 6 },
    },

    // ------------------------------------------- 09: the PAGA graph overlay
    ...['light', 'dark'].map(theme => ({
      id: `paga-overlay-block-${theme}`,
      topic: 'web_app',
      name: `paga-overlay-block-${theme}`,
      describes:
        `The PAGA graph block of the Visualization panel in the ${theme} theme: `
        + 'Show PAGA graph on, Edges Above threshold, Edge threshold 0.10, Node '
        + 'size, Edge width and Opacity, and the status line under them.',
      dataset: PANCREAS.id,
      theme,
      steps: [
        ...PANCREAS_2D,
        act('layout.theme.set', { theme }),
        { run: page => page.waitForFunction(expected => document.documentElement.dataset.theme === expected, theme) },
        PANCREAS_PAGA, PAGA_AT_TENTH, ...PAGA_BLOCK, ...AT_REST,
      ],
      shot: { mode: 'element', selector: '#paga-overlay-controls', padding: 6 },
    })),
    {
      id: 'paga-overlay-tree-hollow',
      topic: 'web_app',
      name: 'paga-overlay-tree-hollow',
      describes:
        'The Pancreas UMAP with the PAGA graph\'s Edges set to Tree, and the '
        + 'Alpha and Beta clusters hidden by their legend, their nodes drawn hollow.',
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, PANCREAS_PAGA,
        act('setting.set', { setting: 'paga-overlay-edges', value: 'tree' }),
        act('filter.category.visibility', { field: { source: 'obs', key: 'clusters' }, categories: ['Alpha', 'Beta'], visible: false }),
        ...PAGA_BLOCK, ...AT_REST,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'paga-overlay-3d-grid',
      topic: 'web_app',
      name: 'paga-overlay-3d-grid',
      describes:
        'Two views side by side, each drawing the PAGA graph of the clusters '
        + 'with one set of settings: the Pancreas UMAP in 3D, and the diffusion '
        + 'map in 3D (its components 2, 3 and 4 as the view names them), in focus.',
      dataset: PANCREAS.id,
      steps: [
        opened(PANCREAS), colorBy('clusters'),
        act('view.embedding.set', { view: 'View 1', embedding: { key: 'X_umap_3d', columns: [0, 1, 2] } }),
        PANCREAS_PAGA,
        act('view.keep'),
        // Shown, a diffusion map is enabled in the data mapping and the view in
        // focus (3D) shows its components 1 to 3, as the row's Show when done does.
        act('compute.diffmap', { show: true }),
        act('view.layout.set', { layout: 'grid' }),
        ...AT_REST,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'figure-paga-graph',
      topic: 'figure_export',
      name: 'figure-paga-graph',
      describes:
        'The Figure export panel\'s preview of the Pancreas UMAP colored by '
        + 'clusters with the PAGA graph at threshold 0.1, and its row in the legend.',
      dataset: PANCREAS.id,
      steps: [
        ...PANCREAS_2D, PANCREAS_PAGA, PAGA_AT_TENTH,
        // A wide sidebar draws the preview at a size where the graph's nodes and edges read.
        act('layout.sidebar.width', { width: 560 }),
        onlySections('#figure-export-section'),
        { waitFor: '#figure-export-btn' },
        {
          run: async page => {
            const header = page.locator('#figure-export-section .figure-export-accordion .disclosure-header', { hasText: 'Framing' });
            if (await header.getAttribute('aria-expanded') !== 'true') await header.click();
            await page.check('#figure-export-preview-enabled');
            await page.locator('.figure-export-preview').waitFor({ state: 'visible' });
          },
        },
        { scrollIntoView: '.figure-export-preview-box' },
        ...AT_REST,
      ],
      shot: { mode: 'element', selector: '.figure-export-preview-box', padding: 6 },
      settle: { attempts: 30, gapMs: 300 },
    },

    // ----------------------------------------------- 18: the refined atlas, Suo
    {
      id: 'tutorial-suo-cut-line',
      topic: 'analysis',
      name: 'tutorial-suo-cut-line',
      describes:
        'Suo\'s 2D UMAP colored by cell_type, a line being drawn across '
        + 'Primitive erythrocyte, the pink cell type at the top, and the '
        + 'Clustering row with Draw on the plot on and Cut chosen.',
      dataset: SUO.id,
      steps: [...SUO_2D, ...DRAW_THE_CUT, ...AT_REST, drawCutLine({ release: false }), ...AT_REST],
      shot: { mode: 'window' },
    },
    {
      id: 'tutorial-suo-leiden-r',
      topic: 'analysis',
      name: 'tutorial-suo-leiden-r',
      describes:
        'Suo\'s 2D UMAP colored by leiden_R after the cut: the clusters of '
        + 'Primitive erythrocyte, at the top, in colors of their own, and '
        + 'every other cell type as it was.',
      dataset: SUO.id,
      steps: [
        ...SUO_2D, ...DRAW_THE_CUT, ...AT_REST, drawCutLine({ release: true }),
        { waitForText: '#analysis-panel-clustering .compute-draw-status', text: 'Split at resolution' },
        { computed: 'leiden' },
        { run: moveAway },
        ...AT_REST,
      ],
      shot: { mode: 'window' },
    },
    {
      id: 'tutorial-suo-doublets',
      topic: 'analysis',
      name: 'tutorial-suo-doublets',
      describes:
        'The Doublets result on Suo, its diagnostic expanded: Doublet scores by '
        + 'sample, the observed and simulated scores of the sample its Sample '
        + 'pick names with its threshold dashed, and the table of every sample '
        + 'with its rates.',
      dataset: SUO.id,
      steps: [
        opened(SUO), act('compute.scrublet', { batch_key: 'sample_ID' }),
        ...COMPUTED_OPEN, openResult('obs/doublet_score'), expandResult('obs/doublet_score'),
        ...AT_REST,
      ],
      shot: { mode: 'element', selector: '.analysis-modal-content', padding: 8 },
    },
    {
      id: 'tutorial-suo-save-into-folder',
      topic: 'analysis',
      name: 'tutorial-suo-save-into-folder',
      describes:
        'The question Save into suo.zarr? over Suo opened from its folder, its '
        + 'Adds group open, listing what the cut and the doublets wrote, and the '
        + 'button Save into the folder.',
      // Started on the small sample; Suo is then opened from its folder.
      dataset: PANCREAS.id,
      setup: async ({ page }) => (await privateFolder()).answerFolderPicker(page, 'suo.zarr'),
      steps: [
        opened(PANCREAS),
        { run: async page => (await privateFolder()).writeFolder(page, await sampleStorePath('suo.zarr'), 'suo.zarr') },
        { click: '#user-data-open-btn' },
        { click: '#user-data-folder-item' },
        opened(SUO),
        act('compute.leiden', { restrict_to: { field: 'cell_type', categories: [CUT_TYPE] } }),
        act('compute.scrublet', { batch_key: 'sample_ID' }),
        ...AT_REST,
        {
          run: async page => {
            await page.locator('#state-section').evaluate(section => { section.open = true; });
            await page.locator('#history-menu-btn').click();
            await page.getByRole('menuitem', { name: 'Save AnnData with this state…' }).click();
            await page.locator('dialog.save-anndata-dialog[open]').getByRole('button', { name: 'Save', exact: true }).click();
            const question = page.locator('dialog.save-anndata-dialog[open]');
            await question.locator('h2', { hasText: 'Save into suo.zarr?' }).waitFor();
            await question.locator('.save-anndata-group', { hasText: /^Adds \d+/ }).locator('summary').click();
          },
        },
      ],
      shot: { mode: 'element', selector: 'dialog.save-anndata-dialog[open]', padding: 0 },
    },
  ];
}
