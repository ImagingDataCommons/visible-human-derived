# visible-human-derived

Standard DICOM for the [NLM Visible Human Project](https://www.nlm.nih.gov/research/visible/visible_human.html)
data in [NCI Imaging Data Commons](https://imaging.datacommons.cancer.gov) (IDC), collection
`nlm_visible_human_project`. The code here produces:

* **Whole-body CT** of the female and the male subject. Each subject was scanned in 2–3 pieces, and IDC holds each
  piece as a separate series. Here the pieces are stitched into one volume and written as DICOM CT, both as
  single-frame CT Image and as one Enhanced CT (multi-frame) instance.
* **Segmentations**, to be encoded as DICOM SEG on that CT:
  * 142–143 bones per subject from [BoneHub/visible-human-3d-models](https://huggingface.co/datasets/BoneHub/visible-human-3d-models);
  * the lower-limb musculoskeletal labels of the University of Denver (Andreassen et al. 2023, *Sci Data*).
* **Colour cryosection volumes** of both subjects at 1 mm, made from the IDC full-colour cryosection photographs
  (3 × 3 block mean; VHP-F's three photos per mm averaged), written as Secondary Capture DICOM, both single-frame
  and multi-frame True Color, in the cryosection study and Frame of Reference of the source photographs.
  A second, realigned version removes the in-plane offsets between sections, piecewise rigidly. It uses
  the University of Denver's VHP-F block alignment where that exists, and estimates from clean slices
  elsewhere, and is written as new series with its own Frame of Reference.
  A third version is the realigned one shifted as a whole by one translation, so that it lies near the CT of
  the same subject for viewing the two together. It is rough. It has its own Frame of Reference, and a Spatial
  Registration object records how it, and the realigned series, relate to the CT.
* **Postponed:** the University of Denver cryosection volume, with the musculoskeletal labels on it.

**Status:** work in progress; nothing is published yet. The whole-body CT is converted and validated, and the
choice between two in-plane grids is open. The colour cryosection volumes, as acquired and realigned, are converted and
validated; viewer checks remain. See [PLAN.md](PLAN.md) for the status and next steps, and
[REPORT.md](REPORT.md) for methods, findings and measurements.

The derived dataset will be published on Zenodo under the concept DOI
[10.5281/zenodo.24544425](https://doi.org/10.5281/zenodo.24544425) (reserved, not yet resolving). It will then
be ingested into IDC. This repository will be released with it.

## Source data

| Source | Used for | License |
|---|---|---|
| IDC `nlm_visible_human_project`: CT, and cryosection (XC) series | the CT volumes; the colour cryosection volumes | NLM Terms and Conditions, May 21, 2019 |
| BoneHub, `visible-human-3d-models` (doi:10.57967/hf/10464) | bone labelmaps | CC BY 4.0 |
| University of Denver, Visible Human musculoskeletal models (doi:10.56902/COB.vh.2022.0); Andreassen et al., *Sci Data* (2023), doi:10.1038/s41597-022-01905-2 | lower-limb bone, muscle, cartilage and ligament labels; the aligned cryosection volume, from which the VHP-F block transforms of the realigned colour series are read | CC BY 4.0 |

This repository contains no source images. `reports/` holds QC tables and small preview figures derived from
the data above, and `data/ct_headers.pkl` holds the DICOM header values of the IDC CT series.

## Layout

| Path | Contents |
|---|---|
| `scripts/01`–`04` | IDC CT headers, per-series volumes, series junctions, whole-body stitch |
| `scripts/05`–`13` | BoneHub bone labels: merge, verify, compare with the IDC CT, map onto the stitched CT |
| `scripts/14`–`24` | University of Denver labels: fetch, code (SNOMED CT), merge, verify, register to the CT (paused) |
| `scripts/25`–`29` | Whole-body CT as DICOM: grids, writer, validation, grid comparison, check in 3D Slicer |
| `scripts/30`–`32` | IDC cryosection (XC) headers, samples, and matching them to the DU cryosection stack (paused) |
| `scripts/33`–`36` | Colour cryosections as DICOM: 1 mm volume, writer (`--aligned` for the realigned series), validation, check in 3D Slicer |
| `scripts/37`–`42`, `46` | Realigning the colour cryosections: neighbour shifts, first pass, DU's VHP-F block transforms, event transforms from clean slices, resampling, figures; `46` exports the per-segment transforms (`reports/xc_realign_segments_<SUBJ>.csv`), shows how to apply them, and checks them on the DICOM |
| `scripts/43`–`45` | Shifting the realigned colour cryosections to the CT: translation fit, check in 3D Slicer, Spatial Registration object (the shifted series are `34 --shifted`) |
| `scripts/vhp.py` | Shared helpers: series list, stitch geometry, dataset DOI, Clinical Trial attributes |
| `reports/` | QC tables (CSV) and figures |
| `review/` | The review page of the staged series, and the script that filled the review DICOM store (PLAN.md, "Review staging") |
| `PLAN.md`, `REPORT.md` | Plan and status; methods and results |
| `work/` | Local data and outputs, not in git (about 51 GB) |

## Running

```
python3.14 -m venv .venv && .venv/bin/pip install -r requirements.txt
```

Every step is a script run from the repository root, as `.venv/bin/python -I scripts/<n>_....py <arguments>`.
The commands, in order, are in the "Reproduce" sections of [REPORT.md](REPORT.md). The IDC data are downloaded
with [idc-index](https://github.com/ImagingDataCommons/idc-index), with no credentials needed. Run one subject at
a time: some steps need 9–14 GB of memory.

## The whole-body CT DICOM, in short

* CT Image (single-frame) and Enhanced CT (multi-frame), in the study of the first head-first IDC series, with
  a new Frame of Reference per subject.
* Each slice or frame references the IDC CT instance it was made from (Source Image Sequence, or the Derivation
  Image functional group). Slices whose native pixel spacing equals the grid's are copied without interpolation.
* The dataset DOI is in `OtherClinicalTrialProtocolIDsSequence`, as IDC does for derived datasets.
* Validated with dicom3tools (`dciodvfy`, and `dcentvfy` together with the IDC sources), and read back voxel for
  voxel with SimpleITK, highdicom and 3D Slicer.
* The Enhanced CT frames are stored in ascending z. 3D Slicer 5.12 stacks the frames of a multi-frame file along
  the image-plane normal and ignores their positions. See REPORT.md.

## License

The code in this repository is licensed under the [Apache License 2.0](LICENSE). The source data and the DICOM
derived from them are under the licenses of their sources, listed above.
