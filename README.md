# visible-human-derived

Standard DICOM for the [NLM Visible Human Project](https://www.nlm.nih.gov/research/visible/visible_human.html)
data in [NCI Imaging Data Commons](https://imaging.datacommons.cancer.gov) (IDC), collection
`nlm_visible_human_project`. This repository holds the code, the decisions and the QC behind the IDC analysis
result **VHP-WholeBody-Volumes**, *Reconstructed continuous whole-body CT and cryosection volumes for the NLM
Visible Human Project collection*. It adds the following to each subject:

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

## The released data

**Published** in IDC data release v26 (2026-12-04) as `analysis_result_id` `vhp_wholebody_volumes`: 22 DICOM
series, 11 for each subject, 18,058 instances, 35.68 GB, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

* **Zenodo:** [doi:10.5281/zenodo.24544426](https://doi.org/10.5281/zenodo.24544426) (this version, 2026-12-17);
  the concept DOI, for all versions, is [doi:10.5281/zenodo.24544425](https://doi.org/10.5281/zenodo.24544425).
  The record describes the dataset and holds the IDC download manifests (DCF, and s5cmd for the AWS and the Google
  Cloud buckets).
* **Browse and view:** the [IDC Portal](https://portal.imaging.datacommons.cancer.gov/explore/filters/?analysis_results_id=vhp_wholebody_volumes)
  opens each study in the IDC viewer.
* **Every instance** carries the concept DOI in `ClinicalTrialProtocolID`, within
  `OtherClinicalTrialProtocolIDsSequence`.

### How the new series relate to the original IDC series

The new series are not a separate collection. They are in the studies of the IDC images they were made from, so
each study in IDC shows the new series beside their sources. Every subject has the same structure:

[![What VHP-WholeBody-Volumes adds to the Visible Human Project in IDC: the original IDC series, the 11 new series of each subject grouped by study, how each was made, and their Frames of Reference](docs/diagram/structure.png)](docs/diagram/structure.png)

The figure's source is [docs/diagram/structure.html](docs/diagram/structure.html), rendered by
[docs/diagram/render.sh](docs/diagram/render.sh). FoR numbers are those of the descriptor's Figure 1.

Every series, with its size, grid and instance count, is listed in
[paper/tables/series_inventory.md](paper/tables/series_inventory.md). The finest native grid is 0.488281 mm for
VHP-F and 0.527344 mm for VHP-M. "Where the transformations are", below, says where each arrow's
transform is saved.

### Download

IDC data are free to download, with no account. With [idc-index](https://github.com/ImagingDataCommons/idc-index)
0.14.0 or later, which indexes IDC v26:

```python
from idc_index import IDCClient
IDCClient().download_from_selection(downloadDir="vhp", analysis_result_id="vhp_wholebody_volumes")
```

This downloads all 22 series (35.68 GB). To take one subject, or only the CT, filter `IDCClient().index` on
`analysis_result_id`, `PatientID` and `Modality`, and pass the `SeriesInstanceUID`s to `download_from_selection`.
The manifests in the Zenodo record download the same files from the command line, for example
`idc download vhp_wholebody_volumes-idc_v26-aws.s5cmd` (the `idc` command comes with idc-index).
`requirements.txt` pins an older idc-index, which is enough to rerun the scripts: their IDC sources are unchanged
in v26.

### Citation

If you use these data, please cite the dataset and IDC:

* Fedorov A. *VHP-WholeBody-Volumes: Reconstructed continuous whole-body CT and cryosection volumes for the NLM
  Visible Human Project collection* [Dataset]. Zenodo; 2026.
  [doi:10.5281/zenodo.24544425](https://doi.org/10.5281/zenodo.24544425).
* Fedorov A, Longabaugh WJR, Pot D, et al. National Cancer Institute Imaging Data Commons: toward transparency,
  reproducibility, and scalability in imaging artificial intelligence. *RadioGraphics* 43(12), 2023.
  [doi:10.1148/rg.230180](https://doi.org/10.1148/rg.230180).
* Cite also the source collection, NLM-Visible-Human-Project in IDC,
  [doi:10.5281/zenodo.12690049](https://doi.org/10.5281/zenodo.12690049). Follow the
  [NLM Terms and Conditions](https://www.nlm.nih.gov/databases/download/terms_and_conditions.html) for the
  Visible Human images.

[CITATION.cff](CITATION.cff) has the same in machine-readable form.

## Not in this release

Planned, not yet done (see [PLAN.md](PLAN.md)):

* **Segmentations as DICOM SEG on the CT:**
  * 142–143 bones per subject from [BoneHub/visible-human-3d-models](https://huggingface.co/datasets/BoneHub/visible-human-3d-models);
  * the lower-limb musculoskeletal labels of the University of Denver (Andreassen et al. 2023, *Sci Data*). These
    first need the cryosection–CT registration, which is postponed.
* **The University of Denver cryosection volume**, with the musculoskeletal labels on it (postponed).
* **The VOXEL-MAN Segmented Internal Organs** of the Visible Human Male
  ([doi:10.5281/zenodo.15882019](https://doi.org/10.5281/zenodo.15882019)), as DICOM segmentations.

The code for some of these is in `scripts/` (see "Layout"); its outputs are not released. [PLAN.md](PLAN.md)
has the status and next steps, and [REPORT.md](REPORT.md) the methods, findings and measurements. The released
series were regenerated from commit `73d0131` (the four Enhanced CT series from `e43bd2a`) and validated on
2026-12-02; SoftwareVersions in each instance names the commit that wrote it.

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
| `scripts/48` | The stitch translation of each IDC CT series (`reports/ct_stitch_<SUBJ>.csv`), checked against the CT DICOM |
| `scripts/43`–`45` | Shifting the realigned colour cryosections to the CT: translation fit, check in 3D Slicer, Spatial Registration object (the shifted series are `34 --shifted`) |
| `scripts/vhp.py` | Shared helpers: series list, stitch geometry, dataset DOI, Clinical Trial attributes |
| `reports/` | QC tables (CSV) and figures |
| `docs/diagram/` | The README figure: its HTML source, the rendered PNG, and the script that renders it |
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
* Each single-frame slice references the IDC CT instance it was made from (Source Image Sequence). In the Enhanced
  CT, Frame Label names each frame's NLM image, and Source Image Evidence Sequence lists all the source instances;
  the Derivation Image group is shared by all frames, which keeps the per-frame groups small enough for Google
  Cloud Healthcare's DICOMweb metadata. Slices whose native pixel spacing equals the grid's are copied without
  interpolation.
* The dataset DOI is in `OtherClinicalTrialProtocolIDsSequence`, as IDC does for derived datasets.
* Validated with dicom3tools (`dciodvfy`, and `dcentvfy` together with the IDC sources), and read back voxel for
  voxel with SimpleITK, highdicom and 3D Slicer.
* The Enhanced CT frames are stored in ascending z. 3D Slicer 5.12 stacks the frames of a multi-frame file along
  the image-plane normal and ignores their positions. See REPORT.md.

## Where the transformations are

Every geometric step from the IDC images to the derived series is a translation or an in-plane rigid transform.
Each is saved in `reports/`, stated in the DICOM, or both. `<S>` is `VHP-F` or `VHP-M`; mm are LPS patient
coordinates, px are (row, column) pixels.

**Whole-body CT (series 1001–1004)**

* **Stitching** (`04`, `25`): one translation per IDC CT series, with no rotation. In plane it is a whole number of
  0.9375 mm pixels, found by cross-correlating the two slices adjacent across each junction. Along z it follows the
  NLM image number.
  * `reports/ct_stitch_<S>.csv` (`48`): for each IDC series, the NLM images it supplies, its shift at the junction
    and relative to the first series in pixels, and t in mm, with p_series = p_wholebody + t. `48` checks t against
    series 1001 and the positions of the IDC source instances.
  * DICOM: series 1001–1004 are in the patient coordinates of the first IDC series, in a new Frame of Reference.
    Each single-frame slice references the IDC instance it was made from. The Enhanced CT names each frame's NLM
    image in Frame Label; its source is that of the single-frame slice at the same position.
* **In-plane resampling** (`25`), from the pixel spacing of each source series to that of the grid:
  * `reports/ct_grid_build.csv`: for each subject, grid and source pixel spacing, the scale factor, the sigma of the
    Gaussian smoothing applied before reducing, and whether the slices are copied exactly.
  * DICOM: DerivationDescription and ImageComments of each single-frame slice state the source and target spacing.
    The Enhanced CT's shared DerivationDescription gives the spacings once for the series, and Frame Type value 4
    of each frame says whether it was copied (NONE) or resampled (RESAMPLED).

**Colour cryosections (series 1101–1107)**

* **3 × 3 block mean** (`33`): pixel (r, c) is the mean of source pixels 3r…3r+2, 3c…3c+2. VHP-F also averages the
  three photos of each mm. There are no parameters to save. Series 1101/1102 keep the Frame of Reference of the IDC
  photos, and ImagePositionPatient and PixelSpacing (0.99 mm) place the new pixels.
* **Realignment** (`37`–`41`, `46`): one in-plane rigid transform G per segment of slices,
  aligned(p) = acquired(G p), with G the identity for the reference segment.
  * `reports/xc_realign_segments_<S>.csv` (`46`) holds **the transforms applied**. For each segment it gives the
    slices, theta, (dy, dx), the centre C, the 2 × 3 pixel matrix g, and the same transform in patient coordinates,
    l. `46` shows how to apply them, and checks that applying them to series 1101 reproduces 1103 exactly.
  * How they were obtained:
    * `reports/xc_slice_shifts_<S>.csv` (`37`): the shift between each pair of neighbouring slices. This is a survey;
      it is not applied.
    * `reports/xc_align_events_<S>.csv` (`38`): the events, which are jumps of the picture and block boundaries, that
      split the stack into segments, with a first estimate of each.
    * `reports/xc_boundaries_<S>.csv` (`40`): the transform S across each event, a rotation theta about
      (c_row, c_col) and a shift (dy, dx), and whether it came from clean slices or from DU. Then G_B = S G_A.
      For VHP-F, the columns `du_theta`, `du_dy` and `du_dx` hold the University of Denver's block transforms (`39`;
      `reports/xc_du_offsets_VHP-F.png`). `reports/xc_boundary_pairs_<S>.csv` holds the fit for each pair of slices.
    * `reports/xc_realign_<S>.csv`: the NCC across each event, before and after.
  * DICOM: in 1103 and 1105, DerivationDescription and ImageComments of each slice give its segment, theta, (dy, dx)
    and C. In the multi-frame 1104 and 1106, ImageComments lists every segment with its frames and transform.
* **Shift to the CT** (`43`, `45`): one translation t of the realigned volume, with no rotation. z comes from the NLM
  numbering, and x and y from mutual information.
  * `reports/xc_ct_translation_<S>.json`: `t_mm` (ITK convention, p_xc = p_ct + t) and `ipp_shift_mm` = −t, to
    0.01 mm. These are the values series 1105–1107 use. The file also holds the fits per body region, and a fit
    with in-plane rotation kept for comparison. `reports/xc_ct_translation_<S>.png` shows the fit.
  * `43` also writes t as an ITK transform, `work/xcct/<S>_xc_to_ct_translation.tfm`, which is not in git and
    holds t unrounded (within 0.005 mm of the JSON). To write the value the DICOM uses as an ITK transform:
    ```
    .venv/bin/python -I -c "import json, SimpleITK as sitk; s = 'VHP-M'; t = json.load(open(f'reports/xc_ct_translation_{s}.json'))['t_mm']; sitk.WriteTransform(sitk.TranslationTransform(3, t), f'{s}_xc_to_ct_translation.tfm')"
    ```
    As the parent transform of the realigned colour volume (1103) in 3D Slicer, it places that volume on the CT
    (`44`).
  * DICOM: series 1105/1106 are 1103/1104 with ImagePositionPatient shifted by −t, which DerivationDescription
    states. Series 1107, a Spatial Registration object, holds 4 × 4 matrices into the CT's Frame of Reference: a
    translation by −t from that of 1103/1104, and the identity from that of 1105/1106.
    `reports/xc_ct_registration_validation_<S>.csv` holds its validation.

## License

The code in this repository is licensed under the [Apache License 2.0](LICENSE). The source data are under the
licenses of their sources, listed above. The DICOM series of VHP-WholeBody-Volumes are released under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
