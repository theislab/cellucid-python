# Decision record: Compute, a plot's picture, figure cards, the connector's card, the tool list

## At a glance

- **What it is.** An agent sees what a person sees: `analysis.picture` draws a plot or a diagnostic as the page draws
  it, `compute.make` makes a result from its recipe, `analysis.export` writes a plot as a file; the chat shows each
  picture as a figure card that keeps the picture's recipe, not its pixels; pictures are kept, exported and shared;
  the connector's card shows every picture an agent takes; every plot type draws within the frame rule at Suo's size;
  and the tool list is measured.
- **Where it lives.** `app/analysis/plots/plot-picture.js`, `app/analysis/plots/plotly-loader.js` (`imageOf`),
  `app/reads/pictures.js`, `app/actions/definitions/reads.js`; `app/agent/chat/figures.js`, `figure-card.js`,
  `figure-image.js`, `app/session/session-figures.js`; `relay/view-app.js`; `scripts/measure-tool-tokens.mjs`. Tests:
  `analysis-picture-contract`, `agent-figures`, `compute-tools-budget`; browser `analysis-picture.spec`,
  `agent-figure-cards.spec`.
- **What binds it.** A picture draws its own graph from the drawing, off the page, and never copies a window's; the
  pictures are in the page's theme (2026-12-07). The tool list is measured and nothing trimmed, Compute's ceiling
  raised by what each change measures (2026-12-08, the owner). Figure ids are the chat's (2026-12-08).
- **Numbers now.** A chat request's fixed part was 101,033 Anthropic tokens when it was last counted (2026-12-08, with
  Compute's 36 tools of 58,351 characters); what Compute's take now is the ceiling `compute-tools-budget` states.
- **Related.** Workflow 4, an agent clustering an atlas and showing it: {doc}`02_budgets_and_acceptance`. The agents'
  pages: {doc}`../32_agents_in_the_tab`, {doc}`../34_decisions_agents`. The diagnostics a picture draws:
  {doc}`12_rows_forms_and_diagnostics`.

(compute-record-pictures-cards)=
## Pictures and figure cards: a plot's picture, the data guard by marks, Make for an agent, figures in the chat, kept, exported and shared, the connector's card, the tool list measured

Wave 4's first lane: an agent sees what a person sees. It pictures an analysis's plot or a computed result's
diagnostic as the page draws it (`analysis.picture`), makes a result's values from its recipe (`compute.make`) and
exports a plot as a file (`analysis.export`'s formats); the chat shows each picture where a reply names it, as a card
that keeps the picture's recipe, not its pixels, and draws it again while its state is the one shown; the pictures
leave the page as pictures (the chat's export, a shared session) and come back with a file; the connector's card shows
every picture an agent takes; and every plot type draws within the frame rule at Suo's size. It stands on
{ref}`compute-record-prepare-ui` (the diagnostics), {ref}`compute-record-actions` (Compute's actions and
reads) and {ref}`compute-record-mounted` (a result made from its recipe). Developer docs
{doc}`../32_agents_in_the_tab` and {doc}`../34_decisions_agents` hold the agents' side; workflow 4
({ref}`compute-record-workflow-agent-atlas`) walks all of it.

### What it does now

#### The picture engine

`app/analysis/plots/plot-picture.js` `pictureOfDrawing(drawing, {width, height, format, signal})` draws a drawing
(`{plotType, pageData, options}`) into a host of its own, fixed outside the view at the picture's size, through the same
`PlotlyRenderSlot` and plot type's `render` the plot panel draws with. It waits for what the draw finishes later (the
point layer's images, `gd._promises`), takes the image and purges. A picture never reads a window's graph: an open
window, a closed one, a docked panel and a drawing made from a recipe are drawn the one way, so a picture cannot differ
by where its analysis is shown, and taking one does not touch a plot a person looks at. Pictures wait for each other (a
module queue): a reply that asks for five builds one Plotly graph at a time.

`plotly-loader.js` `imageOf(graph, {format, width, height, scale})` is the one way a plot's image is taken. It hands
the thread back before `Plotly.toImage`, takes the plot's SVG, and makes the PNG from it (`pngOfSvg`, `app/exports/figure/svg-png.js`: a canvas
read back frequently, the SVG drawn whole, the PNG's bytes by `canvas.toBlob`, the bytes of Plotly's own image), with the
SVG loaded as an image from a data URL in every
engine (Plotly loads it from a Blob URL outside Safari, which Firefox loads on the page's thread). The one base64 text
left is the agents' tool result's (`reads/pictures.js`), which needs it.

A plot's file, the plot panel's PNG, SVG and PDF and `analysis.export`'s, is a picture made for paper
(`plots/plot-file.js` `plotFileOf`): laid out at its printed size at 7/12 pt a CSS px (`PLOT_FILE_PX_PER_INCH`,
`shared/plot-file-size.js`), where the plots' 9 to 12 px text is 5.25 to 7 pt, on white in a figure's font, a PNG at
`dpi / PLOT_FILE_PX_PER_INCH` device pixels a CSS px with its `pHYs`, an SVG with its root's sides in millimetres and
its `viewBox` in those px. A plot type that makes its names smaller to fit them goes down to `leastNameSize`
(`plots/plot-paper.js`), 9 px on paper; an axis with fewer names than categories says so (`layout.meta.cellucidNote`). It is built in the
paper's colors and font from its first draw (`shared/plot-theme.js` `inThemeOf`), so the file saved from the dark theme
is, byte for byte, the one saved from the light. Plotly calls a trace and each drawing's ids by chance: a file's traces are
called by their place and its ids are numbered (`app/exports/figure/svg-ids.js`), so a plot saved twice is one file. The window's plot is not copied: it is laid out for the window, and `Plotly.toImage` at another size
stretches a plot that places its bands and labels for its size. What a person changed on it is read from it
(`plots/plot-view.js`) and shown on the file's plot.
Its points are drawn at that resolution (`point-layer.js`), an SVG's too. A plot type whose names stand on
one another in a small box says the least one that holds them (`leastSize`), and its file is that large; every plot of rows and columns
asks the frame it is laid out in (`plots/grid-frame.js` `leastGrid`, {ref}`its decision <analysis-grid-frame>`). A file says
its plot's title, and that another version of Cellucid computed its result where one did (`compute/other-version.js`):
the picture is the same, and the file still says it once it has left the page.

Each analysis says what it draws: `figureOf(result)` in `form-based-analysis.js` (its plot type over its data with its
plot options), `genes-panel-ui.js` (none when no gene passes the filters) and `detailed-analysis-ui.js` (the committed view's
drawing). The preview and the expanded view draw through it, and `figure(size)` on a shown analysis answers it. Every
plot type says what one of its marks stands for (`marks: 'cells' | 'groups'` on its definition, `marksOf`), and every
Compute diagnostic does in `app/compute/diagnostic-marks.js` (`DIAGNOSTIC_MARKS`); the agents' data guard reads
it. Every heatmap draws with Plotly's SVG `heatmap` (the WebGL probe that chose `heatmapgl` is gone). The plot types are
one list, `app/analysis/plots/types/index.js` (`PLOT_TYPES`, in the order the panel offers them, which is the order they
register and the menus list them): the panel imports it, and a picture loads it on demand (`plot-picture.js`
`plotTypes`, `plotTypeOf`).

#### Every plot type within a frame at Suo's size

A plot type whose draw would hold the page does its heavy part before the draw, and each still draws the picture
Plotly drew before:

- **The scatter plot's density.** With **Show density contours** on, a page not coloured by a category is drawn as its density
  with a sample of its points. The grid is the one Plotly's `histogram2dcontour` bins: `plotly-density-bins.js`
  (`scatterDensitySteps`) ports Plotly 2.27.0's arithmetic operation for operation (`Axes.autoBin` with
  `Lib.distinctVals`, `Axes.autoTicks`, `Lib.findBin`, the contour's padding by one bin each way). It runs on an
  analysis worker above 200,000 values (`COMPUTE_SCATTER_DENSITY`) and in slices below, and the same pass gives the
  pairs' count, x range, the 500-point sample and the trend line's band. The type hands Plotly a ready-made `contour`
  of that grid (`connectgaps: true`), whose levels and colours Plotly makes as it does for the histogram's. On a log
  axis the density is of the values' logarithms on a linear axis, each bin's centre handed back as a value (Plotly's
  own path binned the values against edges written as logarithms and drew nothing).
- **Categorical pages counted before the draw.** The bar, pie and heatmap plots (`countsCategories` on their
  definitions) have `PlotFactory.countCategoriesBeforeDraw` count any page whose labels have no kept counts, in slices
  (`shared/category-counts.js` `categoryCountsSteps`), before `buildTraces`.
- **A heavy plot draws once.** Plotly finds the room its axes' labels push for after drawing the whole plot, then
  draws it all again. A heavy type gives a light figure of the same axes (`marginFigure`: the composition bars, one
  bar a sample at its total); `PlotFactory.settleMargins` draws it off the page and hands the plot the margins it came to.
- **A figure is built in one task and drawn in the next** (`PlotFactory.render`, the volcano's `render`); an update
  draws in the task that builds it, since a quick succession of updates builds each from the plot the last one drew.
- **The dot plot's dots are the point layer's one image.** `point-layer.js` draws markers of their own sizes (Plotly's
  bubble radius, `plotlyBubbleRadius`) with one outline on axes of a set range; the worker composes each marker
  (`rasterizeMarkers`). Plotly holds the axes, the colour bar and the hover texts, and finds a dot at its own radius.
  The rows are named by the y axis's own ticks (`tickmode: 'array'`, `ticklabeloverflow: 'allow'`, the margin each
  name's room, set off by an outline tick of 6 px in no colour), where 69 annotations stood.
- **Every category axis says its type** (`category`, `multicategory` for the composition bars under conditions): an
  axis whose names are all numbers (Leiden's "0" … "21") was made linear by Plotly's `autotypenumbers`, out of order.
  The gene heatmap's trees take the places of the axis they are drawn along and follow the heatmap's zoom.
- **A modebar's colors are one style sheet a set of colors, added once and kept** (Cellucid's Plotly,
  `cellucid/scripts/plotly-patches/modebar-style.mjs`, `cellucidModebarStyle`). Upstream gives each plot's modebar a `<style>` of its own, which every draw and update deletes
  and adds again and every purge deletes; adding or removing a style sheet makes WebKit restyle the whole document. The
  rules are upstream's, scoped by a class in place of the modebar's id, so they still outrank the bundle's own.

**The bar is held in every engine by the thread's holds.** `analysis-picture.spec` "at Suo" times each picture by the
longest time the page's thread left the watch's beat unanswered (`watchFrames`' `held`,
`tests/browser/helpers/compute-run-measure.mjs`) and asserts the longest hold under 50 ms in Chromium, Firefox and
WebKit; Chromium's long animation frames are logged beside each row, with the script that held it. Not held: the
composition bars in every engine (`NOT_HELD_AT_SUO`), and in WebKit the bar plot and the heatmap (`NOT_HELD_AT_SUO_IN`;
Known limits).

#### `analysis.picture`: a plot's picture for an agent

`analysis.picture` (tool `analysis_picture`, a read, `app/reads/pictures.js`) answers a PNG of a plot drawn from its
drawing, never photographed from the page. Two kinds of plot are named: an analysis's (`analysis`, `in`: the panel or a
window by its number), drawn as its window or the panel draws it (`ui.figure(size)`); and a computed result's diagnostic
(`result`, `diagnostic`, `pick`), drawn as its Computed details draw it (`compute/diagnostics.js` `diagnosticOf`).
Exactly one of the two is named; the handler refuses otherwise (`bad-target`). The answer is `{png, width, height,
title, of, marks, notes, stale}`, 800 × 600 by default. The reads stand below the interface: `app/main.js` hands them
two resolvers (`analysisTarget()`, `diagnosticTarget()`, null while their owner is not on the page: refused
`unavailable`) and a lazily loaded engine; nothing below imports upward. An analysis whose UI draws no plot (Quick) is
refused `no-plot` by what its UI is (`figure` absent); one never run `no-result`; one out of date is drawn and said
`stale` with its reasons. `compute.result` lists the diagnostics a result draws (`diagnostics: [{id, title}]`).

#### The data guard by marks

Under "Agents see names and summaries only", a picture is of the class its marks are: `analysis.picture` is a summary
read said for its reader (`SAID_FOR_THE_READER`, told `meta.summariesOnly`). A plot whose marks are single cells is
refused **before it is drawn** (`summaries-only`, naming the read of its numbers by group); a diagnostic's marks are its
builder's, known before any value of the result is read. An analysis's marks are its plot type's, read from its
drawing. A picture of groups is sent with its image (`picturesSent` in `toolResultOf`); its `of` names the pages and
fields it was drawn of, so a picture of groups an agent made by naming cells is refused like any summary of them
(`SHAPED_INPUTS`), and an earlier picture read before the switch is withheld whole. A count of the cells in bins small
enough to hold one cell is of cells (a reference mapping's placement grid); a builder whose table is a row a mark of
such a plot says `rows: 'cells'`, and `compute.result` sends its tables without it (`CELL_TABLES`). Every place that
says what the switch keeps out (the settings, the first-use notice, what an agent is told and its instructions, a
turn's Sent line) says it in one set of words (`data-scope.js` `SUMMARIES_ONLY_PICTURES_OUT`,
`SUMMARIES_ONLY_PICTURED`): pictures that draw single cells are kept out, a picture of a plot of groups is sent.

#### `compute.make` and the export's formats

`compute.make` (tool `compute_make`, effect `outside`) makes a result's values from its recipe where this browser does
not hold them, through the person's Make path (`computed-data.js` `make`), asked as heavy work with the queue's own
price of the plans it runs (`run.js` → `ctx.heavy`). It records no step, answers `{result, made, seconds}` and refuses
a result whose values are here (`already-made`). It declares `opensLinks`: a making of a reference mapping onto a link
the person has not seen in this tab is asked first (`run.js` `openReference`, {ref}`compute-record-reference-mapping`).
A picture of a diagnostic whose values are not here says to call it (`not-made`). `analysis.export` gains `format:
csv | png | svg` and the diagnostic target: an image is made by the buttons' own road (`plot-file.js`) under the name
they give it (`plot-panel.js` `fileName()`, `diagnostic-marks.js` `diagnosticFileName`); a diagnostic's CSV is
its table (`tableCsv`).

#### Figures in the chat

A picture an agent's tool returns in Cellucid's own chat is a **figure** of the conversation (`app/agent/chat/figures.js`).
The reply shows it where it writes `![what it shows](figure:f3)` on a line of its own, as a **card**
(`figure-card.js`): the picture, its caption, one status line and an (i) with the detail. Image Markdown anywhere else
is shown as the text written; nothing is loaded from outside the page.

- **Ids are the chat's** (`f1`, `f2`, … in the order the pictures came), not the read's: one read serves the chat and
  the connector, and only the chat numbers pictures. The model is told the id in a line after the result's content
  (`[Cellucid: this picture is figure f3; …]`), never inside the result's data. A result is a picture when its tool's
  result schema holds an image and the result carries one; a picture left out (too large, or under the
  names-and-summaries switch) or a refusal is no figure.
- **The recipe** is the tool and its parameters with the target the result named filled into what the call left out (a
  view picture gets its `view`; an analysis picture its `analysis` and `in`; a diagnostic its `result`, `diagnostic`
  and resolved `pick`), the picture's size as drawn, the step shown and its history, the time, and the hash of
  each state domain the picture depends on: a view picture the data and every view-state domain; an analysis picture
  `analysis`; Detailed `analysis`, cells, the active field and filters; a diagnostic `computed`. It is a table
  (`FIGURE_KINDS`): a new kind of picture is a row.
- **Equality is per domain, at the part the picture reads.** A per-view domain (active field, filters, colours,
  visibility, camera) is compared at the picture's own view (`view-list.js` `viewPart`): recolouring View 1 leaves a
  picture of View 2 live. The analyses are compared at the picture's own analysis, its window or the panel's record
  (`state/domains/analysis.js` `analysisEntryPart`: its settings and result, not a window's title). The computed results
  are compared at what the diagnostic's own result's key holds (`computed-value.js` `computedPart`): another result
  computed or made again leaves it live. A part is hashed as the history hashes values; a picture whose parameters name
  no target compares the whole domain. A figure taken while the state moved (the whole hashes before and after the call
  differ on its domains) keeps no state.
- **Where a card stands** (`figureStanding`): live, "After step 12"; changed, "Of step 12 · changed since" with **Show
  step 12** (`history.jump`, as the timeline does); "Of a step no longer in this history"; "Of another dataset or
  history"; "Of step 12 · loading…" while a load shows its history and still puts back the state it opened
  (`history.loading`: nothing is compared yet, nothing drawn, and the card shows the picture it holds, a file's as
  shared); "Drawn while the view changed"; "Of step 12" for the moment its state is compared. A card says what needs no
  comparison as it is made (`standingUncompared`), never a standing it does not have. The root step reads "the opening". The step's label is in the tooltip and
  the (i), so the line never wraps.
- **Drawing again.** A card draws its picture again only while live, by dispatching its recipe's read through the
  page's dispatcher as the person's own read: lazily, when it first scrolls into the chat's view (an
  `IntersectionObserver`), one card after another, after a reload or when the chat shows the conversation again, and
  when the page's theme changes (pictures are drawn in the page's theme). A diagnostic whose result's values are not here
  reads "Not made here" with **Make** (`compute.make`, no step), then draws; the card waits for the computed data's
  mounts (`computed-data.js` `subscribe`, handed to the chat through `initUI` and `initAgents`), asks `compute.list` once
  per batch of mounts whether its result is made, and draws once it is, whoever made it. Any other failure reads "Could
  not draw" with Try again.
- **Opened**, every card in the analysis plots' expanded view (`figure-modal.js` over `analysis/ui/components/modal.js`):
  moved, resized, closed by Escape or the backdrop, focus back on the card; drawn again at the view's size while live.
- **Images in memory.** The images of the conversation shown are Blobs behind object URLs (`createFigureStore`), counted
  in the memory budget under "chat figures", let go when another conversation is shown or the chat closes.
- **Transcript schema 2** (no migration): a transcript carries `figures: [{id, recipe}]` in order, and a result's image
  is kept as the line `[Figure f3: a picture, kept as its recipe.]`. A transcript whose figures are out of order, lack a
  recipe, or that names a figure it does not keep is refused; schema 1 is "another version".

#### Kept, exported, shared

A figure leaves the page as a picture made by one encoder, `figure-image.js` `encodeFigure`: JPEG at quality 0.85
(`FIGURE_IMAGE`), drawn first onto the background the picture stood on (`figures.js` `figureBackground`: the plots'
background of the theme it was drawn in), since a plot's paper is transparent and JPEG has none. A JPEG already (one a
file brought) is carried as it is. Which picture (`createFigurePictures`): the one the page holds, else one drawn again
while the figure is live; the chat's export also draws a figure of a step still in the history and no longer shown at
its step, each such step shown once and the step shown before restored after, never while a turn acts on the history.

- **The chat's export** (`export.js`): a conversation whose replies show at least one figure with a picture is a ZIP of
  stored entries (`formats/zip/writer.js`): `conversation.md` and `figures/fN.jpg`, each written where its reply shows
  it with its recipe line (`*Figure f3 · `view_picture {...}` · after step 7 (Leiden)*`) or that line with "not drawn:
  why". Without a picture it stays one `.md`.
- **The session file**: a chunk kind `figure` (lazy; keys `history`, `conversation`, `figure`, `mimeType`; id
  `figure/<n>/<m>/<figure>`) after the conversations (`KIND_ORDER` ends `chat, figure`). A file that holds
  conversations carries the pictures of their figures the page can give without showing another step (the share is
  written inside the history's exclusive save). The channel is `session/session-figures.js`: the chat provides
  (`provideFigurePictures`), the serializer asks (`figurePicturesOf`). The format stays 4: it refuses unknown kinds,
  and no file with this kind existed before it.
- **Checked as untrusted input** in the web app, Python and R alike: a figure chunk's conversation is a chat chunk of
  its history, its figure one of that transcript's `figures`, each once, its `mimeType` `image/jpeg`, its bytes starting
  as a JPEG's.
- **Received**: a file's pictures are held in memory for the history they were opened into (`keepReceivedFigures`,
  memory part "received figures"), never stored; the figure store falls back to them, so a card the recipient cannot
  draw again shows what the author saw, with its own status line.
- **The share dialog** says the pictures' count and size with Conversations ticked ("2 figures, 26 KB"), asked of the
  same pictures the share writes; nothing caps them. **The report** (`state/share.js`) encodes its step pictures with
  the same encoder.
- **Python** (`CellucidSession.conversations()`: each conversation's `figures`, id → `(mime type, bytes)`) and **R**
  (`cellucid_conversations()`: `figures`, id → `list(mime_type, bytes)`) read them; an apply ignores them. The golden
  gives `conv-1` one figure and its picture (a 4 × 3 JPEG), read in the three repositories.

#### The connector's card

The relay's MCP App (`ui://cellucid/view`, `relay/view-app.js`) is drawn beside three tools' results: `view_picture`,
`analysis_picture` and `dataset_open` (`VIEW_APP.tools` in `relay-protocol.js`; `mcp-tools.js` and `relay-client.js`
follow the list). The card shows the picture the tab drew, headed by what it is (a plot's `title`, a view's `label`,
else the dataset's name), with the step it is after and the picture's notes. **Refresh asks the tool that drew it again
with the arguments it was called with, at the card's width**: the tool the host's context names (`toolInfo`), else the
first of the card's tools whose parameters take the arguments (read from the bundled tool list, never copied). A plot's
picture keeps its asked shape (the call's width and height, else the tool's defaults from the bundled list); a view's
card asks its own box, 0.62 of its width. A refusal is said, and Refresh asks the same call again.

#### The tool list measured

`scripts/measure-tool-tokens.mjs` measures the tool list as the chat sends it: the tree's provider module
(`app/agent/providers/`) is called as the chat calls it, with every catalog tool, `ask_person`, the chat's instructions
and a one-word message, and the request is taken as it leaves; the connector's is the catalog with the relay's status
tool and its instructions. Characters always; tokens by Anthropic's `count_tokens` for Haiku, Sonnet and Opus 5.5 and
by OpenAI's input-token count, each tool's own share `count([a, t]) − count([a])` with the list's fixed preamble counted
once. `--ref` measures any commit, so "before" is the commit before a change whenever it runs; `--against` gives what
changed. A refused count stops that provider's part, says its status and error type, and the characters are written.
Never in CI or a test (it spends the owner's keys).

### Decisions and why

| Date | Decision | Why | Not chosen |
| --- | --- | --- | --- |
| 2026-12-07 | A picture draws its own graph from the drawing, off the page; it never copies a window's | A window may be closed, docked or another size; one path for every caller is one behaviour, and `Plotly.toImage` lays a graph out on a copy anyway | Reading the shown graph when there is one (two paths, a picture that depends on the window) |
| 2026-12-22 | A plot's file is drawn from its drawing at a printed size, by the button and the agent alike, with one size for the page | A panel is placed at its size with its text at 5 to 7 pt; one road cannot give two files of one plot | Scaling the window's plot (its labels stand where the window had room); a size for each analysis (a figure's panels are sized on the figure page) |
| 2026-12-23 | A plot's file has 7/12 pt a CSS px: its largest text prints at 7 pt and its smallest at 5.25 | Nature takes 5 to 7 pt. At a CSS px of 1/96 inch, titles printed at 9 pt and a heatmap's genes at 4.5; one scale brings every plot type within the range and leaves each more room for its marks and names | A size for each kind of text on paper (a second set of numbers in every plot type); the page's px as they are |
| 2026-12-07 | The panel's downloads take their image through `imageOf` | A picture and a download of one drawing at one size are the same bytes | `Plotly.downloadImage` beside `toImage` |
| 2026-12-07, its place 2026-12-24 | A diagnostic's `marks` is said once an id (`DIAGNOSTIC_MARKS`, `app/compute/diagnostic-marks.js`), apart from its builder | One builder draws one id that several methods declare; the drift test holds each diagnostic's marks to what its builder draws. The agents' data guard and Compute's actions read the marks as the page starts, and the builders bring the analyses' operations with them (186 KB), which the first view does not need | The method's `diagnostics` entry (copies to check); the marks in the builders' module |
| 2026-12-07 | Pictures in the page's theme; no `theme` option | Every plot type reads its colours from the root's CSS; a picture in another theme needs the theme threaded through the factory and every type, and a global override reaches a preview redrawn meanwhile | A theme option; always-light exports (a follow-up if asked) |
| 2026-12-07 | Every heatmap is Plotly's SVG `heatmap` | `heatmapgl` drew no category axis and interpolated cells, so a heatmap PNG without values had no names and differed from run to run in one engine | `heatmapgl` for large matrices |
| 2026-12-07 | The read is drawn, not photographed; its owners are handed in by `main.js` | A drawing is held by every analysis and result whether shown or not, and off the page it gives the panel's pixels; the reads stay below the interface | A photograph of the open window |
| 2026-12-07 | Refused before drawing, sent by marks after | A plot of cells is refused before any work; `toolResultOf` sends an image under the switch only for `marks: 'groups'` | A check of the image after drawing |
| 2026-12-07 | `compute.make` priced as heavy work through `computed-data.js` `make({heavy})` | The maker already prices the exact plans it runs | An estimate of its own (a second copy of which recipes a make needs) |
| 2026-12-07 | No hand list of plotted analyses | An analysis's UI says whether it draws (`figure`) | `PLOTTED_ANALYSIS` with a drift test |
| 2026-12-08 | Figure ids are the chat's, told in a note after the result | One read serves the chat and the connector; only the chat numbers pictures, and the data stays what a connector receives | Ids from the read |
| 2026-12-08 | Every card opens the plots' expanded view, drawn again at its size | A card holds a recipe whose read returns a PNG; the interactive panel would need a second read shape or wiring from the chat into the windows | The plot panel's interactive view for analysis and diagnostic cards |
| 2026-12-08 | Equality per domain at the part the picture reads | Recolouring another view, another window's change or another result made again must leave a card live | Whole-domain equality (every card "changed since" at any change) |
| 2026-12-08 | The status line is "After step 12"; the label in the tooltip and the (i) | One short line that never wraps (the compact rule) | "After step 12 · label" |
| 2026-12-08 | A waiting card redraws on the computed data's mounts, once its own result is made (FW) | Only a mount brings values into the page; values made with no step left a card "Not made here" and its Make refused | Placing every card again on every mount (flicker, refused reads); handing the chat Compute's `statusOf` |
| 2026-12-08 | Exported and shared pictures are JPEG 0.85 on an opaque background | Every engine encodes it; WebKit has no WebP encoder; PNG is 2–4 times larger. No format gives the same bytes in two engines, so tests decode, never compare bytes | PNG; WebP |
| 2026-12-08 | The pictures go with the conversations as a `figure` chunk; no `figures` scope key | A key would change the model's `Scope` in three repositories and add a second checkbox; the dialog says their count and size | A scope key |
| 2026-12-20 | A card of a load under way reads "Of step 12 · loading…" and compares nothing until the load ends | A load shows its histories, conversations and pictures before it makes the results its head left out again ({doc}`../33_decisions_actions_domains_and_history` is the load's record); the state then is neither the step's nor another's | Comparing during the load (a card "changed since", then live); holding the conversation back until the load ends |
| 2026-12-08 | A share carries held or live pictures only; the export may draw others at their step | A share is written inside the history's exclusive save, which cannot show other steps; the export is a person's click | Drawing every step in a share |
| 2026-12-08 | Received pictures live in memory only and in the session layer | The serializer (L4) receives them and the chat (L5) reads them; nothing a person keeps in this browser holds a picture | Storing them |
| 2026-12-08 | The connector's card knows its tool from the host's `toolInfo`, else by the arguments | MCP Apps sends only the arguments in `tool-input`; a refusal carries no data, so a rule on the result's shape fails there | The tab naming its tool in `_meta` |
| 2026-12-08 | A scatter's density is a `contour` of Plotly's own grid, ported | `histogram2dcontour` sorts every value of each axis on the page's thread, in the draw and again in the image's copy; the browser spec compares grid, levels, ranges and pixels with no tolerance | Sampling before binning; a bin rule of our own (another picture) |
| 2026-12-08 | The dot plot's dots on the point layer, its rows as ticks | Plotly's per-marker style of 2,760 bubbles and 69 annotations held the draw and the image's copy | A WebGL trace (no second context); keeping the annotations |
| 2026-12-08 | The PNG from a data-URL SVG in every engine | One way an image is made, cheap in all three; Firefox's Blob-URL SVG load is its slow path | Plotly's engine switch; composing the point layer's bitmap onto the canvas (another resampling) |
| 2026-12-08 | Every category axis says its type (FW) | Plotly makes an axis of numeric names linear: groups "0" … "21" stood at those numbers, out of order | `autotypenumbers: 'strict'` once (an axis given numbers still linear) |
| 2026-12-08 | The composition bars at Suo's 69 × 25 are a measured row (owner) | What is left is Plotly's one draw of 1,725 bars and a legend that forces a layout an entry; the fix is a Plotly legend patch | Drawing the bars as an image (changes the SVG download) |
| 2026-12-09 | A picture's PNG is taken as bytes (`canvas.toBlob`), and so is the still a viewer's page shows once its host stopped (`app/viewer-host/host-view.js`, shown through an object URL revoked once the image has loaded) | A data URL made a base64 text of every picture only to decode it again; the bytes are Plotly's own (`analysis-picture.spec`) | A data URL decoded |
| 2026-12-10 | A modebar's style sheet shared by every modebar of the same colors, never removed | Each sheet added or removed restyles WebKit's whole page (34 to 37 ms at the app's 5,744 elements), so a picture's draw and purge held the thread over the frame budget for every plot type; a page draws a handful of sets of colors, so the kept sheets stay few | Hiding the modebar for pictures (a plot in the panel pays the same at every update); a shadow root a plot (Plotly's own styles are document-wide) |
| 2026-12-08 | The tool list is measured, nothing trimmed | The owner's word; Compute's ceiling (`tests/compute-tools-budget.test.mjs`) is raised by what each change measures | Trimming the whole list; an A/B |

### Measurements that justify it

**Frames at Suo's size** (800 × 600, made-up Suo-sized data, the longest hold of the page's thread while a picture is
drawn, alone, one-minute load about 8). Chromium, before → after: scatter 757 → none over 50 ms; composition bars 180 →
63; dot plot 175 → none; bar plot 75 → none; heatmap 52 → none; the other seven types none before or after. Firefox and
WebKit: scatter 870–930 → 18–38 ms; volcano (Firefox) 126 → 20–26; dot plot 252 → 51–62 (Firefox) and 254 → 48–67
(WebKit) with annotations, then under 50 with the rows as ticks; heatmap 48–66 → 37–44 (Firefox) and 42–48 (WebKit).
Every held type is under 50 ms in Chromium and Firefox cold and warm, and in WebKit warm. The scatter's grid of 561,947
pairs takes about 200 ms on a worker; the composition bars' light margin figure draws in about 8 ms and the bars then in
33–38 ms against 71. Firefox's SVG load: Blob URL 138–243 ms, data URL 18–35 ms (WebKit about 10 ms either way); the PNG's
bytes are unchanged in every engine. Plotly's first draw in a page: an empty plot 51 ms in WebKit, 24 in Firefox, 33 in
Chromium; the second 5–11 ms.

**The modebar's style sheet** (2026-12-10, the app's page of 5,744 elements). One sheet added or removed, with the layout
read that follows it: 33.5 to 36.7 ms in WebKit (six of each), 0.2 to 0.6 in Chromium, 0.7 to 1.4 in Firefox. Suo's
drawings as pictures in WebKit, the thread's longest hold with the modebar's own sheet and with no modebar (three runs
each, load 4.8 to 7.1): histogram 52–53 ms against 15, violin 52–54 against 11–13, pie 48–58 against 14–15, density 49–53
against 11–23, scatter 57–62 against 21–30, box 49–69 against 16–17, bar 100–108 against 25–37, volcano 98–107 against
19–42. In Chromium and Firefox the two are the same. `analysis-picture.spec` holds that a second plot of the same
colors, an update and a purge add or take no sheet, and that each plot keeps its colors.

**The panel's downloads** of every plot type, written before and after in Chromium, Firefox and WebKit: the same bytes,
the same pixels (Firefox writes a `deBG` chunk with a random id into every canvas PNG) or the same SVG but for Plotly's
random ids; the one exception the heatmap without values that `heatmapgl` drew differently from run to run. Typing the
category axes changes no picture whose names are not numbers (bar, box, violin, category and gene heatmaps, composition
bars: SVG and PNG equal both ways).

**Exported pictures** (`encodeFigure` at 800 wide, four pictures of Suo, five encodes, median, load 7.6–8.8):

| Picture (Suo) | PNG as drawn (C / F / W) | JPEG 0.85 (C / F / W) | Encode (C / F / W) |
| --- | --- | --- | --- |
| dot plot, 69 cell types (800 × 533) | 88 / 69 / 80 KB | 22.0 / 24.3 / 35.0 KB | 3.0 / 3 / 8 ms |
| QC scatter, every cell (800 × 533) | 116 / 105 / 107 KB | 37.1 / 38.7 / 62.0 KB | 3.4 / 3 / 9 ms |
| the view (800 × 229) | 105 / 89 / 97 KB | 31.7 / 32.0 / 49.3 KB | 1.8 / 2 / 6 ms |
| violin, every point (800 × 533) | 49 / 31 / 40 KB | 15.1 / 18.1 / 26.6 KB | 2.7 / 3 / 7 ms |

A ten-figure conversation adds about 0.2–0.6 MB to a share; no encode reaches a frame (largest 14 ms, WebKit).

**The tool list** (`scripts/measure-tool-tokens.mjs`; before at wave 3's commit `9e7b066566`, after on the integration
branch with every wave-4 tool and instruction line and the review's fixes, `94ce0fc1eb`; Anthropic's `count_tokens`, OpenAI's input-token
count of its provider's default model, `gpt-6.1-sol`). Haiku, Sonnet and Opus 5.5 count every request alike (one
tokenizer), so one Anthropic column stands for the three.

| | Before | After | Change |
| --- | --- | --- | --- |
| Tools in the catalog | 223 | 226 | +3 |
| The list as MCP JSON, characters | 268,988 | 276,855 | +7,867 |
| Compute's part (as the ceiling test counts it), characters | 54,559 (34 tools) | 58,351 (36 tools) | +3,792 |
| Instructions, chat / connector, characters | 14,423 / 14,267 | 15,562 / 15,246 | +1,139 / +979 |
| **A chat request's fixed part, Anthropic tokens** (tools, `ask_person`, chat instructions, a one-word message) | **97,644** | **101,033** | **+3,389** |
| The catalog's tools, Anthropic tokens | 92,811 | 95,802 | +2,991 |
| Compute's part, Anthropic tokens (as a list / by difference) | 21,505 / 21,219 | 22,961 / 22,675 | +1,456 |
| Instructions, chat / connector, Anthropic tokens | 4,443 / 4,412 | 4,841 / 4,756 | +398 / +344 |
| The connector's request, Anthropic tokens | 97,325 | 100,660 | +3,335 |
| A chat request, OpenAI tokens | 50,179 | 52,139 | +1,960 |
| The catalog's tools / Compute's part (as a list), OpenAI tokens | 46,740 / 11,096 | 48,431 / 11,907 | +1,691 / +811 |

The new tools, Anthropic tokens (characters as MCP JSON): `compute_ingest` 1,052 (2,635), `analysis_picture` 904
(2,533), `compute_make` 258 (835). Changed: `analysis_export` 521 → 1,139 (1,643 → 3,173 characters: the formats and the
diagnostic target), `compute_palantir` 1,058 → 1,100 and `compute_dpt` 804 → 846 (the root by name), `compute_price`
1,021 → 1,068, `analysis_open` 365 → 378, `compute_options` 317 → 322. The list's fixed preamble is 286 tokens and
`ask_person` 381; the preamble and the tools' own shares add up to the whole list's count exactly, before and after.
OpenAI counts the new tools 592, 500 and 142 tokens and `analysis_export` 302 → 673. Anthropic counts the tool list
about twice what OpenAI counts it, and about 2.9 characters make an Anthropic token of it (JSON schemas mostly; the
estimate of 3.4–3.6 from prose was low).

**The box plot's picture at Suo in WebKit** (2026-12-12, macOS's `sample` of the content process over the picture,
1 ms a sample; that run's box plot 347 ms, the thread held 66 ms). Of 225 busy main-thread samples, 59 run the
picture's script in JavaScriptCore's interpreter (LLInt: Plotly's box module cold, nothing compiled yet), 25 style
recalculation, 10 layout, 10 the image's load event (the SVG drawn into an image), 10 PNG encoding, 10 rendering
updates, 10 the driver's inspector messages, 14 network. The task over 50 ms is Plotly's own cold code; the app
already gives the draw and the image separate tasks.

### Tried and reverted

- **Reading the shown window's graph** for a picture: a second path, and `toImage` draws a copy anyway.
- **Serialising the drawn host** (`Plotly.Snapshot.toSVG`) instead of `toImage`'s copy: half the picture's main-thread
  time, but each draw keeps its long task and the picture would differ from the panel's PNG.
- **A `diagnosticMarks(id)` function** beside `DIAGNOSTIC_MARKS`: a second way to read one value.
- **A hand list of plotted analyses** with a browser drift test: the UIs say it themselves.
- **Warming Plotly at idle** with small figures of each trace type: the first of them holds 56 ms in WebKit itself; it
  moves the first draw's cost, it does not divide it.
- **Placing every waiting card again on every mount**: cards flickered and sent refused reads at each mount.
- **Byte assertions on encoded pictures across engines**: no encoder gives one byte stream in two engines.

### Known limits and open items

- **The composition bars at Suo's 69 × 25** hold 60 to 63 ms in Chromium and 73–79 ms in Firefox and WebKit, inside
  Plotly's one draw of 1,725 bars (a measured row the owner accepted). The legend is not what holds them: a Plotly
  patched to measure every legend entry in one layout held the bars 42 to 51 ms against 42 to 54 unpatched (Chromium,
  three pictures each). Since the draw slices (below) Chromium holds them 30 to 33 ms; `analysis-picture.spec` excepts them in Firefox and WebKit only (`NOT_HELD_AT_SUO_IN`).
- **WebKit's first pictures in a page** hold over 50 ms for the bar plot (an empty `newPlot` holds 51 ms first and 5 ms
  after: Plotly's one-time setup) and the heatmap (its margins pass draws it twice in one task; the module's first draw
  holds 24 ms, its second 12).
- **Other pictures at Suo still over 50 ms** (2026-12-10, one run each, alone, with the modebar's one sheet): WebKit (load
  4.1 to 5.0) the gene heatmap 85, the scatter 62, the box 58, beside the bar plot 106 and the heatmap 79 it excepts;
  Firefox (load 6.5 to 7.5) the box 73 and the scatter 55; Chromium none. In Firefox the holds are Plotly's own
  `newPlot` (the scatter 24 to 46 ms, the heatmap's two draws 23 to 57 and 16 to 20) and `toImage` (11 to 28 ms), no
  step of the app's. In WebKit the holds of one picture vary from 15 to 77 ms between runs with nothing of the page
  changed. The spec is red on these rows. Earlier ({doc}`ledger`), with a sheet a modebar: the bar plot 85 ms and the
  heatmap 60 in WebKit's first pictures.
- **Run again alone** (2026-12-10, load 3.2 to 4.7 at start; 5 runs, every one red): WebKit, two runs, the bar plot 94 and
  101 ms, the box 61 and 58, the density 58 and 44, the dot plot 58 and 57, the gene heatmap 93 and 88, the heatmap 80
  and 75, the histogram 55 and 43, the scatter 74 and 62, the composition bars 109 and 108, with no memory event;
  Firefox, three runs, the box 91, 72 and 69, the scatter 34, 39 and 60, the composition bars 101, 105 and 110, every
  other type under 50 ms.
- **Since 2026-12-16 a Plotly draw hands the thread back between its steps** (`draw-slices.mjs`) **and `toImage` copies no box record** (the bundle's box calc makes them; {doc}`../37_decisions_analysis`, the 2026-12-16 rows and the pictures at Suo). Three runs each, alone: Chromium every type 8 to 36 ms; Firefox every type under 50 but one scatter of three (54) and the composition bars 43 to 46; WebKit the box 36 to 38, the heatmap 42 to 49, and still over 50 the bar plot, the dot plot, the scatter, the volcano and the composition bars (52 to 80), mostly a pass of about 30 ms once a picture that is no step of Plotly. The spec is red in WebKit on the dot plot, the scatter and the volcano.
- **An enrichment's two plots at Suo's size** (2026-12-22, one run an engine, alone, EPYC 9745): the dots of 60 sets by 68
  groups hold the thread at most 37 ms in Chromium, 20 in Firefox and 56 in WebKit, the dot plot of 40 genes beside them
  33, 23 and 49; the running score 20, 22 and 28. In WebKit the box (51) and the pie (59) were over 50 too.
- A picture is drawn in the page's theme; `Plotly.toImage` rasterises on the page's thread however it is drawn.
- A picture of the screen (`view.picture` source `screen`) needs its view on screen to draw again.
- The "taken while the state moved" check compares whole domains: another window's change during the call leaves the
  figure with no state, never a wrong one.
- A share made after a reload carries the pictures of live figures and of those a card or the export drew; a figure of
  a step no longer shown that nothing drew goes as its recipe (the dialog says how many). A recipient's picture of
  another history's figure is not redrawn after the recipient changes the theme.
- A person's Make in the frame between a mount and a waiting card's look is refused `already-made` and draws all the
  same.
- The deployed relay shows the card on `analysis_picture` once the owner deploys the regenerated bundle; whether each
  host sends `toolInfo` is not checked against a live host.
- Under summaries-only, `compute.result`'s diagnostic tables are checked by `by` only, not against groups an agent made
  by naming cells (older; in the known regressions).

### Where the code and tests live

| What | Code | Tests |
| --- | --- | --- |
| The picture engine, marks | `app/analysis/plots/plot-picture.js` (`pictureOfDrawing`, `marksOf`), `plotly-loader.js` (`imageOf`), `plot-file.js` (`plotFileOf`), `plot-view.js`, `shared/plot-file-size.js`, each analysis's `figureOf` (`app/analysis/ui/analysis-types/base/form-based-analysis.js`), `app/compute/diagnostic-marks.js` (`DIAGNOSTIC_MARKS`) | `plot-marks-contract`, `compute-diagnostics-contract`, `plot-panel-contract`, `analysis-picture.spec` |
| Plots at Suo's size | `plots/plotly-density-bins.js` (`scatterDensitySteps`), `plots/types/scatterplot.js`, `shared/category-counts.js`, `plots/plot-factory.js` (`countCategoriesBeforeDraw`, `settleMargins`, `render`), `plots/point-layer.js`, `plots/types/dotplot.js` | `analysis-scatter-density-identity.spec`, `analysis-point-layer-identity.spec`, `analysis-dotplot.spec`, `analysis-plot-tick-anchor.spec`, `analysis-picture.spec` |
| The reads | `app/reads/pictures.js`, `app/actions/definitions/reads.js` (`analysis.picture`), `app/actions/definitions/analysis.js` (`analysis.export`, `COMPUTED_RESULT`), `app/actions/definitions/compute.js` (`compute.make`), `app/compute/actions.js`, `app/compute/computed-data.js` (`make`), `app/main.js` (the owners handed in) | `analysis-picture-contract`, `analysis-picture.spec`, `compute-history-contract`, `agent-data-guard` |
| The data guard | `app/agent/bridge/data-guard.js` (`SAID_FOR_THE_READER`, `SHAPED_INPUTS`), `app/agent/bridge/tool-call.js` (`toolResultOf`) | `agent-data-guard` |
| Figures and cards | `app/agent/chat/figures.js` (`FIGURE_KINDS`, `figureStanding`, `createFigureStore`), `figure-card.js`, `figure-modal.js`, `markdown.js`; the parts `view-list.js` `viewPart`, `state/domains/analysis.js` `analysisEntryPart`, `computed-value.js` `computedPart` | `agent-figures`, `agent-figure-cards.spec` |
| Kept, exported, shared | `app/agent/chat/figure-image.js` (`encodeFigure`, `createFigurePictures`), `export.js`, `app/session/session-figures.js`, `app/session/history-file.js`, `state/share-dialog.js`, `state/share.js`; Python `session.py` (`conversations`), R `cellucid_conversations()` | `agent-chat-export-safety`, `session-history-file`, `history-golden-fixture`, `agent-figure-cards.spec`, `agent-workflow4.spec`; Python `test_sessions.py`, R `test-sessions.R` |
| The connector's card | `relay/view-app.js`, `app/agent/bridge/relay-protocol.js` (`VIEW_APP`) | `relay-view-app.spec`, `agent-connect.spec`, `relay-mcp` |
| The tool list | `scripts/measure-tool-tokens.mjs` | (run by hand); `compute-tools-budget` holds Compute's part to `CEILING` |
