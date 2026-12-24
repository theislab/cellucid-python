# Open a SpatialData store

**Audience:** anyone with a `.zarr` store written by [spatialdata](https://spatialdata.scverse.org) or a reader of spatialdata-io  
**Time:** 5 minutes  
**What you’ll learn:** how to open a store with its cells in place on their tissue, what of it Cellucid shows, and
what it leaves out  
**Prerequisites:** none

A SpatialData store keeps a whole experiment in one Zarr folder: images, the
shapes or labels of the cells, molecules, and tables that count something for
each cell. Cellucid opens **one table** as its dataset, puts each cell where its
shape is, and draws the image of the tissue under them. Everything is read in
place: opening reads the table's structure and the places of the cells, and
the image only as far as the view shows it.

---

## Open it

- **On this computer:** **Open… › Folder…**, and choose the `.zarr` folder
  itself, or drop it on the page. The folder zipped (`.zarr.zip`) opens under
  **File…**.
- **From a link:** paste the store's address ({doc}`14_open_from_link`).
- **From Python or R:** `cellucid serve slide.zarr`, `cellucid.show_anndata("slide.zarr")` or
  `cellucid_view("slide.zarr")`.

A store of **several tables** asks which one opens. The tables of a Visium HD
slide are its bins and its segmented cells; the 8 µm bins stand first, as 10x
recommends. The Dataset box names the table that is open and the others. Each
table is a dataset of its own, called after the store and the table, so what
you save of one stays apart from the other. (Served, or listed in a catalog,
the dataset keeps the name and the id it is given there, whichever table is
open.)

A table with a UMAP of its own opens on it, and a notice offers the tissue
(**Show tissue**); any other opens on the tissue.

A store without a table has no cells to show and is refused.

---

## What of it is shown

| In the store | In Cellucid |
|---|---|
| `tables/<name>` | the dataset, as any AnnData: genes, fields, embeddings, layers, graphs |
| `shapes/<region>`, where the table has no `obsm['spatial']` | the embedding `spatial`: each cell at its point, or at the centroid of its outline |
| `images/<name>` | the tissue under the cells, one image for each region |
| the radius of a Visium spot, the side of a Visium HD bin | the size the cells are drawn at, and the length the scale bar stands for |

A table says which regions its cells are of, and each region is a section of
tissue of its own. Several lie on top of each other until you lay them **side by
side**; then each has its image
({doc}`../c_core_interactions/10_tissue_sections`).

**The coordinates are the region's own**, in the units its shapes are written
in, not those of a coordinate system the store aligns it to. An image is placed
on them through a coordinate system that the two share, so it lies where
spatialdata puts it.

**Of several images the finest is shown.** An image of three channels is shown
in color, and so is one of red, green, blue and opacity (`rgba`). Of any other
number, the first channel is shown in gray. A stain counted in 16 bits is drawn
from the 0.2nd percentile of its values to the 99.8th, so that a hot pixel does
not darken the tissue.

The Dataset box says what is left out and why:

- **the other tables** of the store, by name;
- **the other images** of a region, by name;
- **the other channels** of an image, with the name of the one shown;
- **an image that is turned, mirrored or sheared** against its cells: Cellucid
  draws only upright ones. `sdata.transform_to_coordinate_system("global")`
  before writing puts everything upright in one system;
- **outlines written as GeoArrow lists**: the table opens without their places.
  `sdata.write(new_path, shapes_geometry_encoding="WKB")`, spatialdata's
  default, writes them so that they are read.

Not shown at all: the outlines of cells, labels and molecules (`points`).

---

## Save

A save from the State panel writes **a copy**: the table with the places, the
images and what you computed, as one AnnData that opens in Cellucid as the store
did. Cellucid does not write into a SpatialData folder.

---

## Where to go next

- {doc}`../c_core_interactions/10_tissue_sections`: which way up, the scale bar,
  sections side by side.
- {doc}`18_open_loom_and_10x`: the folder of a Space Ranger, Visium HD or Xenium
  run opens as it is, without a conversion.
- {doc}`08_troubleshooting_data_loading`: every refusal and what to do.
