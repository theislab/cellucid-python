# Tissue sections

**Audience:** everyone with spatial data (Visium, Xenium, MERFISH, CODEX, …)  
**Time:** 5 minutes  
**What you’ll learn:**
- Which embeddings Cellucid shows as a tissue, and how that differs from a map
- What to do when a section stands on its head, or on top of another
- When the image of a section lies under its cells
- How large a spot is drawn, and how to hide the spots outside the tissue
- Where the scale bar takes its length from

---

## A tissue is not a map

A UMAP has no top. A section of tissue has one: its image shows it. Images
count their rows from the top, so the positions a spatial tool writes
(`obsm['spatial']`) grow **downwards**, while a plot's y grows upwards. Drawn
as a plot, the section is the mirror image of its own picture: a left
hippocampus becomes a right one.

Cellucid shows a tissue the way up of its image, as scanpy's and squidpy's
spatial plots do. Nothing is mirrored: left stays left. The file and every
number read from it stay as they are; a figure's axes still read the
coordinates the file holds.

An `obsm` array is taken for a tissue when it has two or three columns and is
named

- `spatial` or `X_spatial` (scanpy, squidpy, spatialdata, and the positions
  Cellucid reads from a Seurat object's images or a SpatialExperiment),
- `X_spatial_coords`, or
- `spatial_` and more (`spatial_aligned`),

also as a modality's array in a MuData file (`rna:spatial`). A tissue in three
columns is turned as a whole, so it is not mirrored either.

A file with a UMAP opens on it, and a notification says that it also has a
tissue: **Show tissue** switches the view. The menu of **Map**, at the top of
**Coloring & filtering**, does the same at any time.

---

## The Tissue block

While the selected view shows a tissue, **Compare views** has a **Tissue**
block under the embedding picker:

| Control | What it says |
|---|---|
| the menu | whether **y grows downwards**, as an image's rows do, or **y grows upwards**. Choose the other when the section stands on its head: some tools write y upwards |
| **1 unit = … µm** | how long one unit of the coordinates is. Gray text is what the file says (`?`: nothing); type a number over 0 to say it yourself (anything else stays in the box, framed, and is not taken), and empty the box to go back to the file's |
| **Scale bar** | a bar on every tissue, on the screen and in figures |
| **Image** | how strong the section's image stands under its cells, from 100% to 0% (hidden). There only when the file has an image for the shown cells |
| **Sections in a grid…** | nothing by itself: it opens the form that lays them out (below) |

All of it is a step of the history (Undo takes it back), belongs to the
session, and holds for every view of a tissue.

### An array under another name

Open its row under **Session › Data mapping › Embeddings** (click its
dimension, `2D ⌄`) and check **A section of tissue**. Uncheck it for an array
that only has a tissue's name. This applies at once, without **Apply**.

---

## The image under the cells

A Visium file usually keeps the photograph of each section, stained tissue
seen through the microscope. Cellucid draws it under the cells, in its place:
every spot lies on the tissue it was measured in, and the image moves and zooms
with them. It is read when a view first shows the tissue, and of a large one
only the part on the screen, at the detail the zoom shows: zoom in, and it
sharpens there. A gene's zeros, where they are drawn gray
({ref}`gray-for-zero`), take a gray near the image's own color, so the tissue
shows and the cells that have the gene stand out from it.

Cellucid looks for the images where scanpy and squidpy keep them,
`uns['spatial'][<section>]`:

- `images`: each an array of rows and columns, of one gray value or three or
  four colors (the last axis, or the first), as whole numbers from 0 to 255 or
  numbers from 0 to 1. The opacity of a fourth color is not drawn. Whole
  numbers that go past 255, as a microscope's do, are drawn over their own
  range, from the 0.2nd to the 99.8th percentile: a few hot or dead pixels do
  not decide how bright the tissue is. The percentiles are those of the
  section's smallest such image, so the brightness is the same at every zoom.
- `scalefactors`: for the image `hires`, its pixels a unit of the coordinates
  in `tissue_hires_scalef`, and so for every other. An image without a scale
  has no place and is not drawn; `fullres`, whose pixels the coordinates are,
  needs none. An image that begins elsewhere than the coordinates, or whose
  pixels are not square, has four numbers in `tissue_hires_placement` instead:
  its pixels a unit along x and along y, and the x and y of its first corner.

Space Ranger's `outs/` folder opens with its two pictures of the slide
({doc}`../b_data_loading/18_open_loom_and_10x`). A Visium HD folder opens at the resolution you
choose, its 8 µm bins or its segmented cells for one
({ref}`open-a-visium-hd-folder`). A Xenium folder opens with its
cells in micrometers and without its photograph
({ref}`open-a-xenium-folder`). A SpatialData store opens with the finest image
that lies upright on each region
({doc}`../b_data_loading/22_open_spatialdata`). An `.rds` file has images too: a
Seurat object the image of each Visium slide, a SpatialExperiment those loaded
into it ({doc}`../b_data_loading/17_open_r_objects`).
`prepare()` and `cellucid_prepare()` keep the images in the file they write; a
full-resolution one only with `fullres_images`, since it can be larger than all
the rest ({ref}`the images of tissue sections <tissue-images-spec>`).

They lie under the coordinates they were taken with, `spatial` or `X_spatial`
(a modality's own in a MuData file), and under those laid side by side. They
do not lie under coordinates moved elsewhere (`spatial_aligned`), where their
scales no longer hold.

**Several sections** each have an image at an origin of their own, one on top
of the other. The Tissue block then says so, `12 images: shown once side by
side`: lay the sections side by side (below), and each image follows the
section whose name it is kept under in `uns['spatial']`.

A figure carries the images too, in every format, read again at the figure's own
resolution.

---

## The spots of a Visium section

**They are drawn at their true size.** Where the file says how wide a spot is
(`spot_diameter_fullres`; for Visium HD the side of a bin), a view of the
tissue draws the spots so wide, and the tissue shows between them. Every view
has this size while one of them shows such a tissue; without one, the size
follows the number of cells, as for any dataset. Move **Point size** and yours
holds instead.

**Spots outside the tissue.** Some files keep every spot of the slide, also
those no tissue covers: most of the 4,992 in many a Visium file of CELLxGENE.
Where the file marks them (`in_tissue` in `obs`, 0 outside), a notification
says how many there are, and **Hide them** filters them out: an ordinary
filter on `in_tissue`, taken back under **Filters** or with Undo.

---

## Several sections in one file

A file of several sections often gives each its own origin, so they lie on top
of each other. Press **Sections in a grid…**, choose the field that names
the **Section**, and press **Run**. Where the names repeat (slice 1 of every
donor), also choose the field they are counted **Within**. The view then has a
second tissue to show, `spatial_sections`: every section moved as a whole into
a grid, on one scale, in the order the field's legend lists them (its **Order**
sets it; press **Run** anew to follow another). The tissue takes the way up and
the unit of the coordinates it is of until you say otherwise, and the file's own
coordinates stay as they are.
{ref}`Sections in a grid <compute-arrange-sections>` has the details.

What is counted over the tissue needs no sections laid out: the methods of
**Compute › Tissue** read the field that names the section of each cell and
join no cell to one of another section: which cells lie beside which
({ref}`compute-tissue-neighbors`), which cell types do
({ref}`compute-neighborhood-enrichment`), how far that reaches
({ref}`compute-co-occurrence`), whether it differs between two conditions
({ref}`compute-neighborhood-change`), which genes follow the tissue
({ref}`compute-spatial-genes`), and which parts of it have one mixture of cell
types ({ref}`compute-niches`).

To look at one section instead, filter to it, or keep a view for each
({doc}`04_view_layout_live_snapshots_small_multiples`).

---

## The scale bar

The bar is 1, 2 or 5 times a power of ten long, whatever fits a fifth of the
pane, and changes as you zoom. It stands in the pane's bottom left corner and,
at the same rule, in the plot of an exported figure.

It is drawn only where it is true:

- **The length of a unit is known.** For Visium it is in the file: a spot is
  65 µm, and `uns['spatial'][<library>]['scalefactors']` holds its size in
  pixels. `microns_per_pixel`, which Visium HD writes there, is taken as it is.
  Where a file's sections disagree by more than 1 %, or it says nothing (most
  MERFISH and Xenium files, whose units often *are* micrometers), there is no
  bar until you type the length.
- **The view is flat**: a 2D embedding looked at straight on. Orbit it and the
  bar goes, for one length would then be right at one depth only.

---

## Edge cases

- **No image, though the file has one.** It has no scale factor, its section
  has another name than the category of the section field, or the view shows an
  array that is not `spatial`.
- **The smoke cloud** is drawn without the image.
- **A camera you saved before turning a section over** looks at the mirrored
  place. Press **Reset camera**.

---

## Next steps

- {doc}`05_dimension_switching_1d_2d_3d`: which embedding a view shows
- {doc}`../b_data_loading/13_data_mapping`: which arrays are offered
- {doc}`../k_figure_export/01_figure_export_goals_wysiwyg_and_reproducibility`:
  what a figure carries
