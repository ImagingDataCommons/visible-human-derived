# visible-human-derived

Standard DICOM for the [NLM Visible Human Project](https://www.nlm.nih.gov/research/visible/visible_human.html)
data in [NCI Imaging Data Commons](https://imaging.datacommons.cancer.gov) (IDC), collection
`nlm_visible_human_project`. The code here produces:

* **Whole-body CT** of the female and the male subject. Each subject was scanned in 2–3 pieces, and IDC holds each
  piece as a separate series. Here the pieces are stitched into one volume and written as DICOM CT, both as
  single-frame CT Image and as one Enhanced CT (multi-frame) instance.
* **Colour cryosection volumes** of both subjects at 1 mm, made from the IDC full-colour cryosection photographs
  (3 × 3 block mean; VHP-F's three photos per mm averaged), written as Secondary Capture DICOM, both single-frame
  and multi-frame True Color, in the cryosection study and Frame of Reference of the source photographs.
  A second, realigned version removes the in-plane offsets between sections, piecewise rigidly. It uses
  the University of Denver's VHP-F block alignment where that exists, and estimates from clean slices
  elsewhere, and is written as new series with its own Frame of Reference.
  A third version is the realigned one shifted as a whole by one translation, so that it lies near the CT of
  the same subject for viewing the two together. It is rough. It has its own Frame of Reference, and a Spatial
  Registration object records how it, and the realigned series, relate to the CT.

Planned, not yet done (see [PLAN.md](PLAN.md)):

* **Segmentations as DICOM SEG on the CT:**
  * 142–143 bones per subject from [BoneHub/visible-human-3d-models](https://huggingface.co/datasets/BoneHub/visible-human-3d-models);
  * the lower-limb musculoskeletal labels of the University of Denver (Andreassen et al. 2023, *Sci Data*). These
    first need the cryosection–CT registration, which is postponed.
* **The University of Denver cryosection volume**, with the musculoskeletal labels on it (postponed).
* **The VOXEL-MAN Segmented Internal Organs** of the Visible Human Male
  ([doi:10.5281/zenodo.15882019](https://doi.org/10.5281/zenodo.15882019)), as DICOM segmentations.

**Status:** work in progress; nothing is published yet.

* **Final regeneration:** all 22 series were regenerated from commit `73d0131` and validated on 2026-12-02:
  * the whole-body CT on two in-plane grids, both of which will be released;
  * the colour cryosection volumes as acquired, realigned, and shifted to the CT, all of which will be released;
  * the registration objects.
* **Review:** the series are staged for review. The OHIF check remains.
* **More:** [PLAN.md](PLAN.md) has the status and next steps, and [REPORT.md](REPORT.md) the methods, findings and
  measurements.

The CT and colour cryosection series are submitted to IDC as the analysis result **VHP-WholeBody-Volumes**,
"Reconstructed continuous whole-body CT and cryosection volumes for the NLM Visible Human Project collection"
([idc-comet#83](https://github.com/ImagingDataCommons/idc-comet/pull/83)). The planned segmentations are not part
of it. It will be published on Zenodo under the concept DOI
[10.5281/zenodo.24544425](https://doi.org/10.5281/zenodo.24544425) (reserved, not yet resolving), and this
repository will be released with it.

## Source data

| Source | Used for | License |
|---|---|---|
| IDC `nlm_visible_human_project`: CT, and cryosection (XC) series ([doi:10.5281/zenodo.12690049](https://doi.org/10.5281/zenodo.12690049)) | the CT volumes; the colour cryosection volumes | [NLM Terms and Conditions, May 21, 2019](https://www.nlm.nih.gov/databases/download/terms_and_conditions.html) |
| BoneHub, [`visible-human-3d-models`](https://huggingface.co/datasets/BoneHub/visible-human-3d-models) ([doi:10.57967/hf/10464](https://doi.org/10.57967/hf/10464)) | bone labelmaps | CC BY 4.0 |
| University of Denver, Visible Human musculoskeletal models ([doi:10.56902/COB.vh.2022.0](https://doi.org/10.56902/COB.vh.2022.0)); Andreassen et al., *Sci Data* 10:34 (2023), [doi:10.1038/s41597-022-01905-2](https://doi.org/10.1038/s41597-022-01905-2) | lower-limb bone, muscle, cartilage and ligament labels; the aligned cryosection volume, from which the VHP-F block transforms of the realigned colour series are read | CC BY 4.0 |

This repository contains no source images. `reports/` holds QC tables and small preview figures derived from
the data above, and `data/ct_headers.pkl` holds the DICOM header values of the IDC CT series.

## Prior work

Earlier work this repository builds on, or checks itself against:

* **The Visible Human Project** of the U.S. National Library of Medicine:
  https://www.nlm.nih.gov/research/visible/visible_human.html. The original files are at
  https://data.lhncbc.nlm.nih.gov/public/Visible-Human/.
* **Spitzer V, Ackerman MJ, Scherzinger AL, Whitlock D.** The Visible Human Male: a technical report.
  *J Am Med Inform Assoc* 3(2):118–130, 1996. [doi:10.1136/jamia.1996.96236280](https://doi.org/10.1136/jamia.1996.96236280).
  It describes the acquisition: blocks, kerf-loss placeholders, and the numbering by which CT and anatomic slices
  correspond. Our CT shift takes its z from that numbering.
* **The conversion of the originals to DICOM for IDC:**
  https://github.com/ImagingDataCommons/NLM-Visible-Human-Project-DICOM-Conversion. It records the decisions
  behind the IDC series our data are derived from; see PLAN.md, "Review of the IDC conversion notes".
* **University of Denver musculoskeletal models** (Andreassen et al. 2023, above). Their aligned VHP-F
  cryosection stack supplies two block transforms of our realigned colour series.
* **BoneHub, visible-human-3d-models** (above): bone labels on the DU aligned CT.
* **VOXEL-MAN, Segmented Internal Organs of the Visible Human Male**, Höhne et al.:
  [doi:10.5281/zenodo.15882019](https://doi.org/10.5281/zenodo.15882019), CC BY 4.0.
  * More than 200 labelled objects of the torso, 1 mm isotropic, NLM mm 1256–2029.
  * The VHP-M cryosections were downscaled and aligned to the frozen CT, so this is earlier cryosection-to-CT
    alignment.
  * Described in Höhne KH et al., *Methods Inf Med* 40(2):83–89, 2001,
    [doi:10.1055/s-0038-1634481](https://doi.org/10.1055/s-0038-1634481), and Pommert A et al., *Med Image
    Anal* 5(3):221–228, 2001, [doi:10.1016/S1361-8415(01)00044-5](https://doi.org/10.1016/S1361-8415(01)00044-5).
  * Converting it to DICOM is a future item (PLAN.md).
* **Thoma GR, Long LR.** Compressing and transmitting Visible Human images. *IEEE MultiMedia* 4(2):36–45, 1997.
  [doi:10.1109/93.591160](https://doi.org/10.1109/93.591160). Lossless compression of the colour images gives
  about 2:1. Cited by the IDC conversion notes.
* **Tools:**
  * [dicom3tools](https://www.dclunie.com/dicom3tools.html) (dciodvfy, dcentvfy);
  * [pydicom](https://github.com/pydicom/pydicom), [highdicom](https://github.com/ImagingDataCommons/highdicom),
    [SimpleITK](https://simpleitk.org);
  * [3D Slicer](https://www.slicer.org), with the [slicer-skill](https://github.com/pieper/slicer-skill) MCP
    server;
  * [gcp-dicomweb-proxy](https://github.com/ImagingDataCommons/gcp-dicomweb-proxy) for the review copy.
  * The DCMTK/dcmqi defect with BINARY segmentation frames that start mid-byte is
    [dcmqi issue 341](https://github.com/QIICR/dcmqi/issues/341).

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
| `scripts/47` | The IDC submitter instance manifest of the 22 series, checked against the staging bucket |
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

The code in this repository is licensed under the [Apache License 2.0](LICENSE). The source data are under the
licenses of their sources, listed above. The DICOM series of VHP-WholeBody-Volumes are released under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
