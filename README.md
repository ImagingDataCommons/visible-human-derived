# visible-human-derived

The code, decisions, methods and validation behind **VHP-WholeBody-Volumes**, *Reconstructed continuous
whole-body CT and cryosection volumes for the NLM Visible Human Project collection*, an analysis result in
[NCI Imaging Data Commons](https://imaging.datacommons.cancer.gov) (IDC).

IDC's `nlm_visible_human_project` collection holds the CT and the cryosection photographs of the
[NLM Visible Human Project](https://www.nlm.nih.gov/research/visible/visible_human.html). There, the CT of each body is
split into the 2–3 series in which it was scanned, and the cryosections are individual photographs.
VHP-WholeBody-Volumes adds continuous whole-body volumes of both subjects, VHP-F and VHP-M, made from those IDC
images. It has 22 DICOM series, 11 per subject, placed in the studies of the images they were made from.

## The dataset

Published in IDC data release v26 (2026-12-04) as `analysis_result_id` `vhp_wholebody_volumes`: 18,058
instances, 35.68 GB, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
* **Zenodo record:** [doi:10.5281/zenodo.24544425](https://doi.org/10.5281/zenodo.24544425) (concept DOI). It has
  the full description and the download manifests.
* **Browse:** [IDC Portal](https://portal.imaging.datacommons.cancer.gov/explore/filters/?analysis_results_id=vhp_wholebody_volumes).

| Series | Content | DICOM |
|---|---|---|
| 1001 / 1002 | Whole-body CT, vertex to toes, 1 mm slices, on a 0.9375 mm grid | CT Image (one instance per slice) / Enhanced CT (one instance) |
| 1003 / 1004 | The same CT on the finest native pixel spacing: 0.488281 mm (VHP-F), 0.527344 mm (VHP-M) | as 1001 / 1002 |
| 1101 / 1102 | Colour cryosections, 3 × 3 block mean (about 1 mm), as acquired | Secondary Capture / Multi-frame True Color SC |
| 1103 / 1104 | The same, realigned: in-plane offsets between sections removed piecewise rigidly | as 1101 / 1102 |
| 1105 / 1106 | The realigned series shifted by one translation to lie near the CT (rough) | as 1101 / 1102 |
| 1107 | How the Frames of Reference of 1103–1106 relate to the CT's | Spatial Registration |

![What VHP-WholeBody-Volumes adds to each subject in IDC: the original IDC series, the 11 new series grouped by study, how each was made, and their Frames of Reference](docs/diagram/structure.png)

* **Whole-body CT:** the IDC CT series of each subject are joined by NLM image number. The later series are
  placed by integer-pixel in-plane offsets. Each slice is resampled once, in plane only, and slices whose native
  pixel spacing equals the grid's are copied exactly. Each single-frame slice references the IDC instance it was
  made from. Each Enhanced CT frame names its NLM image.
* **Colour cryosections:** made from the IDC full-colour photographs. VHP-F's three photographs per mm are
  averaged. The realignment uses the University of Denver's VHP-F block transforms where they exist. The shift
  to the CT takes z from the NLM numbering and x and y from mutual information. By body region, its in-plane
  offset differs by up to 6 mm (VHP-M) and 20 mm (VHP-F).
* **Every instance** carries the dataset DOI in `OtherClinicalTrialProtocolIDsSequence`. Every instance was
  validated with dicom3tools (no errors) and read back voxel for voxel.

[REPORT.md](REPORT.md) has the methods, findings and measurements, and [PLAN.md](PLAN.md) the decisions and
status. The figure's source is in [docs/diagram/](docs/diagram/).

### Download

With [idc-index](https://github.com/ImagingDataCommons/idc-index) 0.14.0 or later (free, no account):

```python
from idc_index import IDCClient
IDCClient().download_from_selection(downloadDir="vhp", analysis_result_id="vhp_wholebody_volumes")
```

Or `idc download vhp_wholebody_volumes-idc_v26-aws.s5cmd`, with a manifest from the Zenodo record.

### Citation

Cite the dataset, [doi:10.5281/zenodo.24544425](https://doi.org/10.5281/zenodo.24544425), and IDC: Fedorov A et
al., *RadioGraphics* 43(12), 2023, [doi:10.1148/rg.230180](https://doi.org/10.1148/rg.230180). Cite also the
source collection, [doi:10.5281/zenodo.12690049](https://doi.org/10.5281/zenodo.12690049), and follow the
[NLM Terms and Conditions](https://www.nlm.nih.gov/databases/download/terms_and_conditions.html) for the Visible
Human images. [CITATION.cff](CITATION.cff) has the full references.

## Where the transformations are

Each geometric step is a translation or an in-plane rigid transform. Each is saved in `reports/` and stated in
the DICOM. `<S>` is `VHP-F` or `VHP-M`. [REPORT.md](REPORT.md), "Where the transformations are", gives the
conventions, the columns of each file, and how each transform was obtained.

| Step | Transform | Saved in | Stated in the DICOM |
|---|---|---|---|
| CT stitching | one translation per IDC CT series | `reports/ct_stitch_<S>.csv` | 1001–1004 are in the patient coordinates of the first IDC series; each slice or frame names its source |
| CT in-plane resampling | from each source spacing to the grid's | `reports/ct_grid_build.csv` | DerivationDescription; Frame Type value 4 (Enhanced CT) |
| Colour 3 × 3 block mean | fixed | — | ImagePositionPatient and PixelSpacing |
| Realignment | one in-plane rigid transform per segment of slices | `reports/xc_realign_segments_<S>.csv` (applied; `scripts/46` shows how) | DerivationDescription or ImageComments of 1103–1106 |
| Shift to the CT | one translation per subject | `reports/xc_ct_translation_<S>.json` | positions of 1105/1106; Spatial Registration 1107 |

## Source data

| Source | Used for | License |
|---|---|---|
| IDC `nlm_visible_human_project` ([doi:10.5281/zenodo.12690049](https://doi.org/10.5281/zenodo.12690049)) | all CT and colour series | [NLM Terms and Conditions](https://www.nlm.nih.gov/databases/download/terms_and_conditions.html) |
| University of Denver aligned cryosection stack ([doi:10.56902/COB.vh.2022.0](https://doi.org/10.56902/COB.vh.2022.0); Andreassen et al., *Sci Data* 10:34, 2023) | the VHP-F block transforms of the realignment | CC BY 4.0 |

This repository contains no source images. Prior work is listed at the end of [REPORT.md](REPORT.md).

## Repository

| Path | Contents |
|---|---|
| `scripts/01`–`04`, `25`–`29`, `48` | Whole-body CT: stitch, grids, DICOM writer, validation, checks |
| `scripts/30`–`46` | Colour cryosections: downsampling, realignment, shift to the CT, DICOM writer, validation, checks |
| `scripts/47` | The IDC submitter manifest |
| `scripts/vhp.py` | Shared helpers |
| `reports/` | QC tables, transforms and figures |
| `docs/diagram/` | The figure above, its source and its render script |
| `review/` | The script that filled the review copy before release (REPORT.md, "Review copy in Google Cloud") |

The other scripts are exploratory work that is not part of the dataset. REPORT.md describes them.

To run: `python3.14 -m venv .venv && .venv/bin/pip install -r requirements.txt`, then run each script from the
repository root as `.venv/bin/python -I scripts/<n>_....py`. The commands, in order, are in the "Reproduce"
sections of REPORT.md. The released files were written from commit `73d0131`, and the Enhanced CT from
`e43bd2a`. SoftwareVersions in each instance names the commit that wrote it.

## License

The code is under the [Apache License 2.0](LICENSE). The DICOM series of VHP-WholeBody-Volumes are under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and the source data under the licenses of their sources.
