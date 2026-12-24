# Citing Cellucid

<!-- BEGIN cellucid-citation (generated from CITATION.cff in theislab/cellucid; do not edit) source-sha256=4b12f9517a20c0e915bcfc2de6ea086f219d50316be1689c96bc0b8fffecf3ca body-sha256=32b6e7a6adee9337f00a9f1ac6851162ff5ec672d8de8a088f2c23f32f4780f3 -->
If you use Cellucid (the web app, the Python package or the R package), please cite it with the version you used:

Inecik, K. *Cellucid*, version x.y.z. https://www.cellucid.com

```bibtex
@misc{cellucid,
  author = {Inecik, Kemal},
  title  = {{Cellucid}},
  note   = {Version x.y.z},
  url    = {https://www.cellucid.com},
}
```
<!-- END cellucid-citation -->

Put your version in place of `x.y.z`. The web app and the two packages share
their version numbers:

- **Web app:** **Cite** in the sidebar footer opens this reference with your
  version in it, with **Copy reference** and **Copy BibTeX**
  ({doc}`user_guide/web_app/a_orientation/08_cite_cellucid`).
- **R:** `citation("cellucid")` prints it with your version, and the R package
  after it.
- **Python:** `cellucid.__version__` is the version.

## Other things you may need to cite

- **A built-in sample dataset.** Cite the study it came from, not Cellucid.
  {doc}`user_guide/web_app/b_data_loading/12_sample_dataset_provenance` names
  each sample's study and the citation to use.
- **A gene set, a network or a table of the library.** Cite the paper of the
  entry you used: the result shows it, and so does the entry's `LICENSE.txt` in
  [the Cellucid library](https://github.com/theislab/cellucid-library)
  ({doc}`user_guide/web_app/h_analysis/20_gene_set_library`).
- **A method of Compute.** Cite the method's own paper: the **Cite** line of its
  section in {doc}`user_guide/web_app/h_analysis/14_compute_methods` names it.

## Where this citation comes from

Every Cellucid repository's `CITATION.cff` carries the same `preferred-citation`,
so GitHub's "Cite this repository" button shows this reference too. It is written
in exactly one place, `CITATION.cff` in
[theislab/cellucid](https://github.com/theislab/cellucid), and copied from there,
together with the README citations, this page, and the R package's citation
entry, by the citation sync script. Each repository's test
suite fails if any of those copies drifts from its own `CITATION.cff`.
