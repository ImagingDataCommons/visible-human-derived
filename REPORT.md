# Whole-body CT of the Visible Human from IDC

Collection `nlm_visible_human_project` (IDC data release v25, `idc-index-data==25.0.5`).

Prior work is listed, with links, under "Prior work" at the end of this report. This report uses these
short names for it:
* **the male technical report:** Spitzer V et al., *J Am Med Inform Assoc* 3(2):118–130, 1996,
  https://doi.org/10.1136/jamia.1996.96236280;
* **the IDC conversion notes:** https://github.com/ImagingDataCommons/NLM-Visible-Human-Project-DICOM-Conversion;
* **DU:** the University of Denver models, Andreassen et al. 2023, https://doi.org/10.1038/s41597-022-01905-2,
  with the data at https://doi.org/10.56902/COB.vh.2022.0;
* **BoneHub:** https://huggingface.co/datasets/BoneHub/visible-human-3d-models;
* **VOXEL-MAN SIO:** the Segmented Internal Organs of the Visible Human Male, https://doi.org/10.5281/zenodo.15882019.

## What IDC has

IDC has no single whole-body CT series for either subject. Each body was scanned in
pieces: head-first-supine (HFS) down to the proximal thigh, then turned around and scanned
feet-first-supine (FFS). Each piece is its own series, with its own FrameOfReferenceUID and
TableHeight. Within a series the reconstruction FOV also changes by region (for example
250 mm for the head and 480 mm for the trunk), so PixelSpacing and the in-plane origin vary
from slice to slice.

| Subject | Study | SeriesInstanceUID | Pos. | Slices | Spacing | SliceLocation | Covers |
|---|---|---|---|---|---|---|---|
| VHP-F | Normal 1993-09-22 | 1.3.6.1.4.1.5962.1.3.370.2.1672334394.26545 | HFS | 985 | 1 mm | 1001–1985 | vertex → proximal thigh |
| VHP-F | Normal 1993-09-23 | 1.3.6.1.4.1.5962.1.3.371.2.1672334394.26545 | FFS | 749 | 1 mm | 1986–2734 | thigh → toes |
| VHP-M | Frozen 1993-08-29 | 1.3.6.1.4.1.5962.1.3.32.4.1672334394.26545 | HFS | 844 | 1 mm | 1006–1849 | vertex → hips |
| VHP-M | Frozen 1993-08-29 | 1.3.6.1.4.1.5962.1.3.34.3.1672334394.26545 | FFS | 809 | 1 mm | 1850–2658 | thigh → ankle |
| VHP-M | Frozen 1993-10-14 | 1.3.6.1.4.1.5962.1.3.646.2.1672334394.26545 | FFS | 224 | 1 mm | 2659–2882 | ankle → toes |
| VHP-M | Normal 1993-08-05 | 1.3.6.1.4.1.5962.1.3.1174.2.1672334394.26545 | HFS | 417 | 1/3/6 mm | 1012–1957 | vertex → thigh (gappy) |
| VHP-M | Normal 1993-08-05 | 1.3.6.1.4.1.5962.1.3.1174.5.1672334394.26545 | FFS | 104 | 5 mm | 1958–2893 | thigh + feet, **425 mm gap** at knees/legs |
| VHP-M | Frozen 1993-11-11 | …999.1, …998.1, …999.4, …999.6 | — | 1 each | — | — | single sagittal/coronal localizer-like images |

The VHP-M "Normal" (fresh cadaver) CT cannot be made into a complete body because the
knees and lower legs are missing. The complete 1 mm datasets are VHP-F and VHP-M "Frozen".

## How the pieces fit

* `SliceLocation` is the original NLM image number and runs continuously across series
  (1985→1986, 1849→1850, 2658→2659). Within every series,
  `ImagePositionPatient[2] = const − SliceLocation` exactly, so it is a 1 mm head-to-foot axis.
* Across junctions (`scripts/03_junctions.py`), the slice that best matches the last slice of
  the upper series is the first slice of the lower series. The normalized cross-correlation
  (NCC) is 0.973 for VHP-F and 0.965 for VHP-M, against 0.97–0.99 for adjacent slices
  inside a series. At the VHP-M ankle junction the match is flat over 0–2 mm (0.951–0.954),
  so contiguity by SliceLocation is assumed there.
* No left-right flip is needed for the FFS series: mirroring drops NCC to 0.76–0.85. The
  pixel data and the IOP of (1,0,0,0,1,0) are therefore consistent with HFS.
* The required in-plane shifts are small: (dy, dx) = (4, −6) px for VHP-F and (1, −3) px for
  VHP-M thigh. The VHP-M ankle junction needs (39, −7) px, and its 37 mm AP part equals
  the TableHeight difference (208.9 vs 171.9 mm).
* `reports/ct_stitch_<SUBJ>.csv` (`48_ct_stitch_offsets.py`) lists, for each IDC series, these shifts and the
  translation in mm from the whole-body CT's patient coordinates to the series'. It checks them against the
  whole-body CT DICOM and the IDC source positions. "Where the transformations are", below, lists all the
  transformations of this repository.

## Result

`scripts/04_stitch.py` writes `work/out/{VHP-F,VHP-M}_wholebody_ct.nii.gz` (int16 HU,
0.9375 × 0.9375 × 1 mm). The geometry is that of the first HFS series, which is real patient
coordinates in its frame of reference.

* VHP-F: 518 × 516 × 1734 (1734 mm, vertex to toes), 318 MB
* VHP-M frozen: 522 × 552 × 1877 (1877 mm), 419 MB

Previews: `reports/*_wholebody_preview.png` and `reports/junction_zoom.png`.

Caveats:
* Slices reconstructed at a smaller FOV (head, 0.49–0.86 mm) are downsampled to 0.9375 mm.
* Alignment across series is an integer-pixel translation only. No rotation or deformation
  is applied, because the body was repositioned between scans.
* The VHP-M frozen FFS series contains dense blocks beside the knees (packing material
  around the frozen body). They are part of the source data.

## Reproduce

```
python3.14 -m venv .venv && .venv/bin/pip install -r requirements.txt
.venv/bin/python -I scripts/01_ct_headers.py data/ct_headers.pkl     # headers only, via HTTP range
.venv/bin/idc download-from-selection --download-dir work/dicom \
    --dir-template '%PatientID/%SeriesInstanceUID' --series-instance-uid <the 1 mm UIDs above>   # 2.17 GB
.venv/bin/python -I scripts/02_inspect_series.py work/dicom work/series
.venv/bin/python -I scripts/03_junctions.py work/series
.venv/bin/python -I scripts/04_stitch.py work/series work/out
```

# Per-bone labelmaps from BoneHub/visible-human-3d-models

[BoneHub/visible-human-3d-models](https://huggingface.co/datasets/BoneHub/visible-human-3d-models)
(CC BY 4.0, doi:10.57967/hf/10464) labels 142 (VHP-M) and 143 (VHP-F) bones. It ships
STL meshes, and also the voxel segmentations the meshes were made from (`CT/Segmentation/<subject>/<region>.seg.nrrd`,
11 Slicer files per subject). The meshes were exported from these segmentations with smoothing
0.5, so rasterizing the STLs would only approximate the labelmaps that are already shipped.
The labelmaps are merged as they are; the STLs are not used.

## Merged labelmaps

`scripts/05_merge_bone_segs.py` writes to `work/bones/`:

* `{VHP-M,VHP-F}_bones.seg.nrrd`: one Slicer segmentation per subject with all bones, names and colours
* `{VHP-M,VHP-F}_bones_layer<k>.nrrd`: the same layers as plain 3D uint8 labelmaps
* `labels.csv` (copied to `reports/bone_labels.csv`): label value → bone name and region. Each bone
  has the same value in both subjects (for example FEMUR_LEFT = 100). VERTEBRA_L6 exists only in VHP-F.
* `{VHP-M,VHP-F}_overlaps.csv` (copied to `reports/`): pairs of bones that share voxels

The grid is the one the dataset ships: VHP-M 520 × 552 × 1873 at 0.9375 × 0.9375 × 1 mm,
VHP-F 673 × 670 × 1727 at 0.7227 × 0.7227 × 1 mm, LPS, origin (0, 0, 0). This is the grid of
`CT/Image/<subject>.nii.gz`, not IDC patient coordinates (see below).

Overlaps: the source segmentations let adjacent bones share a few voxels at joints. There are 35
such pairs (994 voxels) in VHP-M and 49 pairs (1746 voxels) in VHP-F. The largest is SACRUM/L5 at
317 voxels, and no pair exceeds 5.5 % of either bone. Bones are therefore split across layers by
greedy colouring of the overlap graph:

| Subject | Layers | Bones per layer |
|---|---|---|
| VHP-M | 3 | 111 / 30 / 1 (VERTEBRA_L5) |
| VHP-F | 2 | 109 / 34 |

`scripts/07_verify_merge.py` confirms that every one of the 285 input segments is reproduced voxel
for voxel. Slicer 5.10 loads both `.seg.nrrd` files with all segments and layers.
Preview: `reports/bones_preview.png` (`scripts/09_bones_preview.py`).

## The dataset's CT compared with the IDC stitch

The dataset's `CT/Image` volumes are the University of Denver "aligned CT" (Andreassen et al.
2023). They are uint16 with air = 0, z running feet → head, and origin 0. They are the same
images as the IDC stitch above (`scripts/06_compare_hf_ct.py`, `reports/*_ct_vs_hf.png`,
`reports/ct_vs_hf_slabs.csv`). Global NCC is 0.991 for both subjects, and 0.998–0.999 for each
5 mm slab after a residual shift of at most 4 voxels. The differences are how the blocks were put together:

* In-plane: the DU volume differs from the IDC stitch by 1–2 px at series junctions
  (VHP-F dy −1; VHP-M dx −1, then −2). The female DU grid uses 0.7227 mm, the pixel size of the
  370 mm-FOV slices; the IDC stitch uses 0.9375 mm.
* Along z, the DU volume is missing one slice wherever the reconstruction changes: at each change
  of reconstruction FOV inside a series, and at each series junction (`scripts/08_fov_transitions.py`).
  At each such place, two consecutive IDC slices best match the same DU slice. The IDC slices
  there are distinct images with no repeated anatomy, and their `SliceLocation` and
  `ImagePositionPatient` are continuous.
  * VHP-F: 3 FOV changes in the head (250 → 370 → 440 → 480 mm), 1 junction, and 3 in the
    feet-first series where the FOV alternates 480 / 370 mm at SliceLocation 2107–2118.
    That is 7 slices: 1734 vs 1727.
  * VHP-M: 2 FOV changes in the head, 2 series junctions. That is 4 slices: 1877 vs 1873.
    One of the 4 is justified. IDC VHP-M frozen HFS instances 254 and 255 (SliceLocation 1259 and
    1260) have byte-identical pixel data, the only duplicated image in the 1 mm series, and the
    DU volume keeps one copy. The notes of the IDC conversion explain it: that slice was lost, and the
    source has a copy of its neighbour in its place
    ([IDC conversion notes](https://github.com/ImagingDataCommons/NLM-Visible-Human-Project-DICOM-Conversion)).
* As a result, z offsets between the two volumes accumulate along the body, from +3 slices at the
  vertex to −4 at the feet (VHP-F) and from +2 to −2 (VHP-M). Mapping the bone labels onto the
  IDC stitch (or onto the IDC DICOM) therefore needs a piecewise shift per block, not one translation.

## Reproduce

```
B=https://huggingface.co/datasets/BoneHub/visible-human-3d-models/resolve/main/visible_human_3d_models/CT
for s in 01_Male 02_Female; do for r in SKULL SPINAL_COLUMN THORAX UPPER_EXTREMITY_LEFT UPPER_EXTREMITY_RIGHT \
    HAND_LEFT HAND_RIGHT LOWER_EXTREMITY_LEFT LOWER_EXTREMITY_RIGHT FOOT_LEFT FOOT_RIGHT; do
  mkdir -p work/hf/visible_human_3d_models/CT/Segmentation/$s
  curl -sfL -o work/hf/visible_human_3d_models/CT/Segmentation/$s/$r.seg.nrrd $B/Segmentation/$s/$r.seg.nrrd
done; mkdir -p work/hf_image; curl -sfL -o work/hf_image/$s.nii.gz $B/Image/$s.nii.gz; done   # 25 MB + 920 MB
.venv/bin/python -I scripts/05_merge_bone_segs.py work/hf work/bones
.venv/bin/python -I scripts/07_verify_merge.py work/hf work/bones
.venv/bin/python -I scripts/09_bones_preview.py work/bones reports
.venv/bin/python -I scripts/06_compare_hf_ct.py work/hf_image work/out reports
.venv/bin/python -I scripts/08_fov_transitions.py work/hf_image work/out
```

# Bone labels in IDC coordinates

The BoneHub labels are on the DU grid (origin 0), which is not the IDC DICOM patient space.
They are moved onto the IDC whole-body CT (`work/out/{SUBJ}_wholebody_ct.nii.gz`, 04_stitch.py) in two steps.

1. `scripts/10_ct_on_seg_grid.py` matches every DU slice to the IDC DICOM slice it came from.
   The DU volume is built from blocks, one block per series and reconstruction FOV (5 blocks for
   VHP-M, 8 for VHP-F). Within a block, each DU slice is one IDC slice at a constant slice offset
   and a constant in-plane translation. The translation is fitted per block to 0.05 px; it differs
   between blocks of the same series by up to 1.3 mm. As a by-product, the script rebuilds the IDC
   CT on the DU grid from the original DICOM pixels (`work/bones/{SUBJ}_ct_on_seg_grid.nrrd`, int16
   HU, same geometry as `{SUBJ}_bones.seg.nrrd`). Per-slice NCC against the DU CT has a median of
   0.9998 (minimum 0.983 for M, 0.992 for F), and DU value = HU + 1024. The provenance table
   `{SUBJ}_ct_on_seg_grid_slices.csv` gives the source SOPInstanceUID of each DU slice.
2. `scripts/12_seg_to_idc_grid.py` inverts that mapping. Each slice of the IDC stitch is one IDC
   DICOM slice; it takes the labels of its DU slice, sampled (nearest neighbour) at the patient
   coordinates of the stitched pixels in that slice's own series. The series junction offsets are
   recomputed exactly as in 04_stitch.py and checked against the saved NIfTI affine. The IDC slices
   the DU volume dropped (VHP-M SliceLocation 1236, 1260, 1849, 2658; VHP-F 1209, 1227, 1249, 1986,
   2107, 2110, 2118) take the labels of the nearest slice in the same block, 1 mm away. They are
   flagged in `{SUBJ}_bones_idc_slices.csv`, which also gives the source SOPInstanceUID of every
   stitched slice.

Result: `work/bones/{SUBJ}_bones_idc.seg.nrrd`. It has the same segments, label values and layers
as `{SUBJ}_bones.seg.nrrd`, and the geometry of `{SUBJ}_wholebody_ct.nii.gz`: LPS, 0.9375 × 0.9375 mm,
z = −1 mm per slice. That is the patient space of the first head-first IDC series. The feet-first
series sit in it by the integer translations the stitch applied to their pixels, and the labels
follow those pixels.

QC (`scripts/13_qc_bones_idc.py`, `reports/bones_idc_vs_du.csv`, `reports/bones_idc_overlay.png`)
compares HU inside each label on the IDC CT with HU inside the original label on the DU CT:

| Subject | Bones | Volume IDC/DU, median (range) | Median-HU difference, max | ≥150 HU fraction difference, max |
|---|---|---|---|---|
| VHP-M | 142 | 1.000 (1.000–1.073) | 14 HU | 0.045 |
| VHP-F | 143 | 1.000 (0.985–1.081) | 16 HU | 0.049 |

The bones more than 2 % larger on the IDC grid are the cervical vertebrae (head FOV changes) and,
in VHP-M, the hands (series junction). Each crosses a neighbour-filled slice, where the IDC data
has a real 1 mm slice that the DU volume lacks. Loaded together in Slicer 5.10, the IDC CT and the
IDC-grid segmentation cover the same z range, with median femur HU of 284 (F) and 304 (M) inside the label.

Caveats for DICOM conversion:
* The stitch combines series with different FrameOfReferenceUIDs; the feet-first series were
  re-imaged after the body was turned. A DICOM CT series made from the stitch therefore needs its
  own new Frame of Reference, and a SEG made from these labels would reference that derived series.
* In-plane, the stitch is 0.9375 mm everywhere, so head slices (native 0.49–0.86 mm) are downsampled.
* The 4 (M) and 7 (F) neighbour-filled slices are a 1 mm extrapolation of the expert labels.

```
.venv/bin/python -I scripts/10_ct_on_seg_grid.py work/dicom work/hf_image work/bones work/bones
.venv/bin/python -I scripts/12_seg_to_idc_grid.py work/series work/out work/bones data/ct_headers.pkl
.venv/bin/python -I scripts/13_qc_bones_idc.py work/bones work/out work/hf_image reports
```

# Elbows are outside the reconstruction FOV

The BoneHub README notes that the elbow region is incomplete. This comes from the IDC DICOM itself,
and it is an in-plane cut, not missing slices. In the head-first series the arms lie beside the
trunk, wider than the 480 mm reconstruction circle, so arm tissue runs into the circle's edge
(`reports/elbow_fov.png`). Slices where this happens, with ≥ 16 tissue rows in image column 1 or 510:

| Series | Patient right | Patient left | Elbow level from the labels (humerus end → radius/ulna start) |
|---|---|---|---|
| VHP-M frozen HFS (…32.4) | SL 1310–1700 | SL 1301–1705 | SL 1567–1574 → 1614–1646 |
| VHP-F HFS (…370.2) | SL 1335–1655 | SL 1337–1601 | SL 1526–1534 → 1507–1598 |

No other series of either subject has a wider FOV at these levels. The VHP-M fresh-cadaver series
is reconstructed at ≤ 460 mm. The four single VHP-M images of 1993-11-11 (FOV 849–999 mm) look
like localizers.

Viewer (IDC v25): VHP-M at SliceLocation 1591 (InstanceNumber 592),
https://viewer.imaging.datacommons.cancer.gov/v3/viewer/?StudyInstanceUIDs=1.3.6.1.4.1.5962.1.2.32.1672334394.26545&initialSeriesInstanceUID=1.3.6.1.4.1.5962.1.3.32.4.1672334394.26545 ;
VHP-F at SliceLocation 1531 (InstanceNumber 535),
https://viewer.imaging.datacommons.cancer.gov/v3/viewer/?StudyInstanceUIDs=1.3.6.1.4.1.5962.1.2.370.1672334394.26545&initialSeriesInstanceUID=1.3.6.1.4.1.5962.1.3.370.2.1672334394.26545

# University of Denver musculoskeletal labels (work in progress)

Andreassen et al. 2023, *Sci Data* 10:34, https://doi.org/10.1038/s41597-022-01905-2; data
https://doi.org/10.56902/COB.vh.2022.0 (https://digitalcommons.du.edu/visiblehuman/), CC BY 4.0.
They cover the lower limbs and pelvis of both subjects: 28 bones, 76 muscles, 16 cartilages, 8 ligaments
and 2 fat compartments per subject (left and right counted separately). They were drawn in ScanIP
**on the cryosection images**; the CT, aligned to them, was used as an aid.

## What the DU packages contain

`scripts/14_du_fetch.py` downloads only the zip members used, with HTTP range requests made from a
visible Chrome window. The site's Cloudflare check blocks curl, and the server rate-limits requests (HTTP 429).
With `--scan` it also downloads the aligned cryosection volume the labels were drawn on.

| | Cryosection volume (`*_Scan.nrrd`) | Spacing | Labels |
|---|---|---|---|
| VHP-F | 666 × 434 × 3533, uint8, one channel | 0.666 × 0.666 × 0.333 mm | Left / Right / Both `.seg.nrrd` on the same lattice, at integer offsets |
| VHP-M | 1360 × 843 × 1309, uint8, one channel | 0.333 × 0.333 × 1 mm | Left / Right / Both / Full `.seg.nrrd`, same lattice |

The labels overlay the cryosection volume directly (same lattice). The DU "Aligned CT-DICOM" is the
BoneHub `CT/Image` volume voxel for voxel (checked on the first and last slice). The DU packages give
the CT and the labels origins that do not overlap, and no transform between them.

## Merged and coded labels (on the cryosection lattice)

`scripts/16_du_merge.py` merges the per-side files into one layered `<SUBJ>_msk_native.seg.nrrd`.
It uses the same greedy layering as `05_merge_bone_segs.py` and adds Slicer terminology tags.
`scripts/17_du_verify_merge.py` checks that every source segment is reproduced exactly.

| | Structures | Layers | Overlapping pairs |
|---|---|---|---|
| VHP-F | 132 (incl. `SACRUM_RIGHT_MODEL`, `COCCYX_RIGHT_MODEL`: VHP-F has two independent sacrum/coccyx models) | 6 | 320 |
| VHP-M | 130 | 4 | 218 |

Codes are in `scripts/du_structures.csv`. They use category 91723000 *Anatomical Structure* (fat:
85756007 *Tissue*) with SNOMED CT types and laterality 7771000 / 24028007. All 71 codes were checked
active on tx.fhir.org (`scripts/15_check_codes.py`, `reports/msk_codes_check.csv`). One deviation from
the DICOM context groups: the navicular of the foot is 75772009. DICOM's 30518006 *Navicular of
forefoot* is the scaphoid in veterinary usage.

## Relation to the CT (paused)

The label header axes do not match the CT. Relative to CT/Image (LPS), VHP-F has x and y reversed and
VHP-M has y and z reversed. Both were found by scoring all 8 axis reversals, and laterality was checked
on the femurs (`scripts/18_du_register.py`). Fits compared by Dice with the BoneHub bones (24 lower-limb
bones per subject, `scripts/22_compare_fits.py`, `reports/msk_fit_comparison.csv`):

| Dice vs BoneHub, median (min) | Label fit, one affine (18) | Mutual information, cryosection scan → CT, rigid (23) | Label fit per leg part (24) |
|---|---|---|---|
| VHP-F | 0.80 (0.50) | 0.68 (0.21) | **0.91 (0.80)** |
| VHP-M | 0.87 (0.59) | 0.86 (0.59) | **0.93 (0.81)** |

* No single transform fits a whole leg. The mutual-information fit uses no labels. It aligns the femur
  better than the label fit and the foot much worse, so the cryosection volume and the CT differ by
  more than a rigid motion, independently of the labels.
* `scripts/24_du_register_parts.py` gives each leg's thigh, shank and foot a rigid correction on top of
  the one-affine fit. The parts are split at knee and ankle planes and blended over 20 mm. The
  corrections are 1–2 mm at the thigh, 1–3 mm at the shank and 2–5.5 mm (up to 2.3°) at the foot.
  The largest is the VHP-M right foot: 5.5 mm, mostly translation.
* Plausible causes, not proven:
  * The VHP-F CT is of the fresh cadaver, while the cryosections are of the frozen body.
  * The VHP-M CT from the ankle down is a separate series, scanned six weeks after the rest.
  * The cryosection volume itself was assembled from separately sectioned blocks.
  * The VHP-M left foot, in the same CT series as the right, needs only 1.8 mm, so a series offset alone does not explain it.
* The Dice check is not fully independent: the label fit pulls DU bone onto CT bone, and BoneHub is
  CT bone. A label-free check (mutual information per part) has not been run yet.

Stale outputs, to be regenerated once a transform is chosen: `work/msk/<SUBJ>_msk.seg.nrrd`,
`_msk_idc.seg.nrrd`, `work/msk/dcmqi/*` (all from an earlier per-leg z-translation fit), and
`reports/msk_vs_bonehub_dice.csv`, `msk_idc_vs_du.csv`, `msk_idc_overlay.png`, `msk_dz_check.csv`.

```
.venv/bin/python -I scripts/14_du_fetch.py work/du --scan
.venv/bin/python -I scripts/15_check_codes.py scripts/du_structures.csv reports/msk_codes_check.csv
.venv/bin/python -I scripts/16_du_merge.py work/du work/msk
.venv/bin/python -I scripts/17_du_verify_merge.py work/du work/msk
.venv/bin/python -I scripts/18_du_register.py work/du work/hf_image work/msk work/msk
.venv/bin/python -I scripts/23_du_register_mi.py work/du work/hf_image work/msk work/msk grid=2
.venv/bin/python -I scripts/24_du_register_parts.py work/du work/hf_image work/msk work/msk score=label
.venv/bin/python -I scripts/22_compare_fits.py work/msk work/bones work/msk label_global mi_global parts_label
```
Run one subject at a time (append `VHP-F` or `VHP-M`): each process holds about 9 GB.

# Whole-body CT as DICOM (2026-11)

The stitched whole-body CT of each subject is converted to DICOM in two forms and on two in-plane grids, so that
it can be published in IDC and segmentations can reference it. Scripts `25`–`28`; outputs in `work/ctdicom/`
(not in git); reports in `reports/ct_*`. Both grids are kept for release (user, 2026-12-02), after the comparison
below.

## What is produced

| Subject | Grid | Size (x × y × z) | Slices copied exactly | Single-frame (series 1001 / 1003) | Enhanced CT (series 1002 / 1004) |
|---|---|---|---|---|---|
| VHP-F | coarse, 0.9375 mm | 518 × 516 × 1734 | 864 | 1734 files, 0.87 GB | 1 file, 0.87 GB |
| VHP-F | fine, 0.488281 mm | 996 × 992 × 1734 | 209 | 1734 files, 3.19 GB | 1 file, 3.19 GB |
| VHP-M | coarse, 0.9375 mm | 522 × 552 × 1877 | 1622 | 1877 files, 1.01 GB | 1 file, 1.01 GB |
| VHP-M | fine, 0.527344 mm | 929 × 984 × 1877 | 231 | 1877 files, 3.20 GB | 1 file, 3.20 GB |

Slices are 1 mm apart and 1 mm thick everywhere, and they run from the vertex to the toes (see the next
section). The fine spacing is the finest native pixel spacing of the subject (the head series), as written in
the source PixelSpacing.

Every grid has Columns × Rows a multiple of 8, so that each frame of a BINARY segmentation on it is a whole
number of bytes. DICOM packs 1-bit frames back to back with no padding between them (PS3.5 8.1.1), and readers
have repeatedly mishandled frames that start mid-byte: DCMTK, and with it dcmqi and 3D Slicer, was fixed for
encoding in 2018, for decoding in 2021, and again in 2026 ([dcmqi issue 341](https://github.com/QIICR/dcmqi/issues/341)).
The coarse grids already met this. The fine grids, at first 996 × 991 (F) and 929 × 982 (M), have rows added at the
posterior edge (1 for F, 2 for M) with the origin unchanged, so the exact copies are unaffected. `27` checks it.

## Slice spacing and thickness

The grids are resampled in-plane only, never along z. Slice k of every grid is the source slice with NLM
image number sl0 + k, at z = z0 − k. The spacing and thickness are therefore those of the source.

* **Source:** every slice of the five series used has SliceThickness 1.0 and lies 1 mm from the next, along
  both ImagePositionPatient and SliceLocation. This includes the head. Its finer pixels come from a smaller
  reconstruction FOV on the same 512 × 512 matrix (250 mm for F, 270 mm for M), not from thinner slices.
  Head voxels are 0.49 × 0.49 × 1 mm (F) and 0.53 × 0.53 × 1 mm (M), against 0.72–0.94 mm pixels at
  FOV 370–480 mm elsewhere.
* **Unused series:** the VHP-M Normal series, left out above, mix thicknesses. The head-first series has 1 mm
  slices to NLM image 1161, then 3 mm slices that are mostly 3 mm apart, with three 6 mm steps. The feet-first
  series has 5 mm slices.
* **Output:** SliceThickness is 1 on every grid and in both forms. SpacingBetweenSlices, 1, is only in the
  Enhanced CT (Pixel Measures), because the CT Image module has no such attribute. Slice positions step by
  exactly 1 mm.
* **Checks in `25_ct_grid.py`:** NLM image numbers run 1 apart over the whole body. In the first series, z is
  1 mm from slice to slice. Every source slice has SliceThickness 1, which matters because `26_ct_to_dicom.py`
  writes 1 rather than copying the value.
* **Across series junctions:** each series has its own frame of reference, and the body was repositioned
  between scans, so source z values cannot be compared across a junction. The 1 mm step there rests on the
  NLM image numbers continuing and on the NCC match described in "How the pieces fit". The first slice of the
  lower series is the best of its first 40 at matching the last slice of the upper series. Its NCC equals that
  of adjacent slices inside a series. At the VHP-M ankle junction the match is flat over 0–2 mm, so the step
  there is assumed, and it could be off by up to 2 mm.
* **Limit:** the 1 mm thickness is the value recorded in the 1993 headers. It has not been measured from
  the images.

## Resampling (`25_ct_grid.py`)

Every source slice is resampled once, from the IDC DICOM, onto the grid. The geometry is that of `04_stitch.py`:
patient coordinates of the first head-first series, with the later series placed by the 04 integer-pixel
junction offsets (applied in mm on the fine grid). When the grid is coarser than the slice (factor f > 1), the
slice is first smoothed with a Gaussian of σ = (f − 1)/2 source pixels, the scikit-image anti-aliasing convention.
Sampling is bilinear, values are rounded to integers, and anything outside the source image is padding (−1024 HU).

* Slices whose native spacing equals the grid's fall exactly on source pixels and are copied. A pixel-by-pixel
  check found 0 mismatches.
* The coarse grid is the 04 stitch geometry, and every native-0.9375 slice is identical to it. The 04 slices
  downsampled by up to 1.3× differ by about 0.5 HU (rounding instead of truncation). The head slices differ by
  2.9 HU (F) and 1.6 HU (M) on average, because 04 had no anti-aliasing (`reports/ct_grid_build.csv`).
* Coarse and fine lie in the same patient space: sampling the fine grid at the coarse voxel centres fits best
  with zero shift.

## DICOM content (`26_ct_to_dicom.py`)

* **Single-frame:** CT Image Storage, one instance per slice, ImageType `DERIVED\SECONDARY\AXIAL`.
  * Source Image Sequence points to the IDC CT instance the slice was made from, with purpose (121322, DCM,
    "Source image for image processing operation").
  * Derivation Code (113090, DCM, "Image stitching"), plus (113085, DCM, "Spatial resampling") if the slice was
    interpolated.
  * The acquisition attributes of the source slice are copied (KVP, mA, exposure, filter, kernel). ImageComments
    gives the NLM image number and the source FOV.
  * **SliceLocation is the NLM image number** (user decision B, 2026-12-01). The IDC source CT does the same,
    since that number is also the number of the cryosection at the same level. It increases toward the feet,
    1 mm per slice. Files written before this decision carry z.
* **A slice made from a duplicated source image says so** (user decision D, 2026-12-01). In the source, VHP-M
  NLM 1260 is a copy of 1259, because the slice was lost (see "The dataset's CT compared with the IDC stitch").
  The derived slice keeps the pixels, as the IDC conversion did; adds a sentence to ImageComments
  (single-frame), or to that frame's FrameComments (Enhanced CT); and `27` checks it. The list of such slices is
  `vhp.DUPLICATE_CT_SLICES`. Files written before this decision lack the sentence.
* **Checked on a crop of VHP-M (slices 240–269, both forms):** B and D, with `27` passing in full. dciodvfy shows
  0 errors and 0 warnings; dcentvfy shows the usual 7 Clinical Trial warnings. The full CT series take B and D at
  the final regeneration.
* **Multi-frame:** Enhanced CT Image Storage, one instance.
  * Frame layout: frames are in ascending z (see the Slicer section below), with Stack ID and In-Stack Position
    as dimensions.
  * Per frame:
    * Plane Position;
    * Frame Content, whose Frame Label names the NLM image the frame was made from (`NLM image 2734`);
    * CT Image Frame Type, value 4 `NONE` for frames copied exactly and `RESAMPLED` otherwise (image level
      `MIXED` when both occur);
    * CT Exposure and Irradiation Event Identification, which differ between the source series.
  * Shared: Pixel Measures, Plane Orientation, HU rescale, window 40/400, Frame Anatomy (SCT 38266002 *Entire
    body*), and Derivation Image.
  * Derivation Image, for all frames:
    * one Derivation Description, which gives the source spacings once;
    * (113090, DCM, "Image stitching"), and (113085, DCM, "Spatial resampling") if any frame is resampled;
    * an empty Source Image Sequence (Type 2).
  * Sources: all the source instances are listed in `SourceImageEvidenceSequence`. The source of each frame is
    that of the single-frame slice at the same position (1001 or 1003).
  * Files before `e43bd2a` had a Derivation Image per frame, with its IDC source instance. That made the
    per-frame groups too large for Google's DICOMweb metadata, so OHIF could not place the frames ("Enhanced CT
    and Google's DICOMweb metadata limit", below).
  * Missing: KVP and the kernel. The CT X-Ray Details and CT Reconstruction macros need Type 1C values that the
    1993 headers lack (focal spots, filter material, reconstruction algorithm), so they are left out.
  * Generated: no IrradiationEventUID was recorded in 1993, so one is generated per source series.
* **Both forms:**
  * Study: the study of the first head-first IDC series. One new Frame of Reference per subject is shared by
    both grids and both forms. PatientPosition is HFS.
  * Equipment: General Equipment names this software. The GE "Zeus" scanner is in the Contributing Equipment
    Sequence as (109101, DCM, "Acquisition Equipment").
  * Pixels: int16, stored = HU + 1024, as in the source.
  * UIDs: deterministic, from `pydicom.uid.generate_uid` with entropy sources.
* **Dataset DOI**, as in the IDC `rcc_aid` SEGs: `OtherClinicalTrialProtocolIDsSequence` holds
  `10.5281/zenodo.24544425` (the Zenodo concept DOI, without the `doi:` prefix), with issuer `DOI`.
  * The source CT has no Clinical Trial attributes, so the Clinical Trial Subject module is filled in: sponsor
    National Library of Medicine, protocol `NLM-Visible-Human-Project`, subject ID = PatientID.
  * The optional Clinical Trial Study and Series modules are left out.

## Validation (`27_ct_dicom_qc.py --validate`, `reports/ct_dicom_validation.csv`)

* dciodvfy `-new`: 0 errors and 0 warnings, on every single-frame instance and on every Enhanced CT file.
* dcentvfy, run with the IDC source files: 0 errors, and every reference resolves. Each instance gets 7
  warnings that the Patient-level Clinical Trial attributes, which carry the DOI, are absent from the original
  instances. That cannot be avoided when the DOI goes where IDC puts it.
* Readback, voxel for voxel against the grid volume, with origin, spacing and direction:
  * SimpleITK/GDCM for the single-frame series;
  * highdicom 0.29 `get_volume()` and SimpleITK for the Enhanced CT.
* Provenance:
  * every single-frame slice references the IDC SOPInstanceUID listed for its NLM image number;
  * every Enhanced CT frame's Frame Label is its NLM image number;
  * the Enhanced CT's `SourceImageEvidenceSequence` lists exactly the IDC instances of those images;
  * Derivation Image is only in the shared group.
* Every top-level sequence is under 0.9 MiB, so that Google's DICOMweb metadata returns it (next section).

## Enhanced CT and Google's DICOMweb metadata limit

OHIF, reading the review store (2026-12-02), flagged the Enhanced CT series 1002 and 1004 of both subjects:
"Multi frame display sets do not have position information" and "Display set is not a reconstructable 3D
volume".

* **Cause:**
  * The store's `/metadata` for these four instances had no Per-frame Functional Groups Sequence (5200,9230).
    Google's DICOM conformance statement says that sequences with more than about 1 MiB of data are not returned
    in metadata. The stored file keeps them.
  * OHIF takes each frame's position from that sequence.
  * The per-frame groups of the four files were 1.70–1.88 MiB, of which the per-frame Derivation Image was
    1.0–1.1 MiB: a ~300-character Derivation Description and a source reference in every frame.
  * The colour multi-frame series, whose per-frame groups hold only Plane Position (0.1 MiB), were returned in
    full.
* **Dropping less was not enough:** without the per-frame Derivation Description and the optional CT Exposure, the
  per-frame groups were still 1.09–1.23 MiB.
* **Derivation Image is required:** PS3.3 Table A.38-2 requires it "if the image or Frame has been derived from
  another SOP Instance". Inside it, Source Image Sequence is Type 2, so it may be empty.
* **Fix (`e43bd2a`):**
  * Derivation Image moved to the shared group, with an empty Source Image Sequence ("DICOM content" above);
  * each frame names its source in Frame Label;
  * `MF_LAYOUT` gives the four files new series and instance UIDs;
  * `27` fails any top-level sequence over 0.9 MiB.
* **Checked:** the store's metadata for each new file has the per-frame groups, 1734 (F) or 1877 (M) items, each
  with Plane Position.
* **Scope:** this matters beyond the review store. IDC's viewer also reads metadata from Google Healthcare DICOM
  stores, and the planned SEGs will have large per-frame groups too.

| Series | Frames | Per-frame groups, `73d0131` | Per-frame groups, `e43bd2a` |
|---|---|---|---|
| VHP-F 1002 (coarse) | 1734 | 1.70 MiB | 0.71 MiB |
| VHP-F 1004 (fine) | 1734 | 1.74 MiB | 0.73 MiB |
| VHP-M 1002 (coarse) | 1877 | 1.74 MiB | 0.77 MiB |
| VHP-M 1004 (fine) | 1877 | 1.88 MiB | 0.79 MiB |

## 3D Slicer reads a multi-frame file as if its frames run along the normal

Slicer 5.12.4 displayed the first Enhanced CT files upside down along the head–feet axis. Those files were
valid DICOM, and highdicom and SimpleITK read them correctly.

* **What Slicer does:** it loads the frames of a single multi-frame file in stored order, puts frame 1 at its
  Plane Position, and stacks the rest along +normal (row × column direction of the IOP). It ignores the
  per-frame Plane Position.
* **Why that failed here:** the first files stored the frames head first, against the normal, which DICOM allows
  (PS3.3 C.7.6.17: the frame order is up to the writer).
* **Code path:** `DICOMScalarVolumePlugin` and the single-file branch of `vtkITKArchetypeImageSeriesReader` (ITK
  `ImageFileReader` + GDCMImageIO). `DICOMScalarVolumePlugin.AcquisitionModeling` notes that it does not handle
  "multiframe with per-frame positions".
* **Single-frame series are not affected:** Slicer sorts the files by position.
* **Workaround:** the Enhanced CT frames are now stored in ascending z (frame 1 = most inferior slice).
  `27_ct_dicom_qc.py` checks that frame positions step +1 mm along the normal.
* **Check in Slicer 5.12.4:** each series was loaded from the DICOM database through the slicer-skill MCP server,
  and about 1800 voxels at known patient coordinates were compared with the grid volume. All 8 series match
  100 %: four single-frame and four ascending-z Enhanced CT. The Enhanced CT files now load with IJKToRAS +1 mm
  along z, starting from the most inferior slice (z = −1771 for F, −1896 for M), and the head is at the top in
  the coronal and sagittal views.

## Coarse or fine grid (`28_ct_grid_eval.py`)

Every 5th slice of each source block is interpolated from the grid back to the pixel centres of its source
slice and compared with the source inside the body. The table gives the mean RMSE in HU, and the crops are
in `reports/ct_grid_crops_{VHP-F,VHP-M}.png`.

| Source block | VHP-F slices | Coarse | Fine | VHP-M slices | Coarse | Fine |
|---|---|---|---|---|---|---|
| Head, native 0.488 (F) / 0.527 (M) mm | 209 | 33 | 0 | 231 | 36 | 0 |
| Native 0.72–0.86 mm (F) / 0.78 mm (M) | 661 | 21–33 | 11–18 | 24 | 23 | 14 |
| Native 0.9375 mm | 864 | 0 | 15–19 | 1622 | 0 | 19–29 |

* **Coarse grid:** it copies the trunk exactly. It loses detail where it downsamples: the heads, and the
  VHP-F legs (621 slices at native 0.72 mm), which is where the DU musculoskeletal labels are. The crops show
  blurred mastoid air cells.
* **Fine grid:** it copies the heads exactly. Elsewhere it is an upsample, so its round-trip error is blur from
  interpolating twice, not lost detail.
* **Size:** the fine grid is 3.7× larger, 3.2 GB per form instead of 0.9–1.0 GB.
* **Decision (user, 2026-12-02): both grids are released.** They complement each other: coarse is exact where
  the source is 0.9375 mm (most of the trunk), fine where it is finest (the heads). They share one Frame of
  Reference, so a segmentation that references one grid lies in the same patient space as the other.

## Reproduce

```
.venv/bin/pip install -r requirements.txt     # adds highdicom, dicom3tools
for s in VHP-F VHP-M; do for g in coarse fine; do
  .venv/bin/python -I scripts/25_ct_grid.py $s $g work/dicom work/series work/out work/ctdicom reports
  for f in sf mf; do
    .venv/bin/python -I scripts/26_ct_to_dicom.py $s $g $f work/ctdicom work/dicom
    .venv/bin/python -I scripts/27_ct_dicom_qc.py $s $g $f work/ctdicom data/ct_headers.pkl --validate work/dicom reports
  done; done
  .venv/bin/python -I scripts/28_ct_grid_eval.py $s work/ctdicom work/dicom work/series reports 5
done
.venv/bin/python -I scripts/48_ct_stitch_offsets.py work/series work/ctdicom reports   # stitch translations
# with Slicer running the slicer-skill MCP server (see the script's docstring), for each series:
.venv/bin/python -I scripts/29_slicer_check.py VHP-F coarse mf work/ctdicom /tmp/VHP-F_coarse_mf.png
```
One subject at a time. The fine grid takes about 2 min to build, and its multi-frame QC peaks at 14 GB of memory.

# Colour cryosections as DICOM (2026-11)

A downsampled colour volume of each subject, made from the IDC cryosection photographs as they are, to be
published with the whole-body CT. Scripts `30`, `31`, `33`–`35`; volumes in `work/cryo/`, DICOM in
`work/xcdicom/` (not in git); validation counts in `reports/xc_dicom_validation_*.csv`.

## Source

IDC `nlm_visible_human_project`, Modality XC, series "Fullcolor - direct digital": VHP-F 5186 photos, VHP-M
1878. Every photo is 2048 × 1216 RGB, uncompressed SC Image (`30_xc_headers.py` reads all headers with range
requests).
* **Spacing:** pixels are 0.3333 mm (F) and 0.33 mm (M). Photos are 0.3333 mm apart for F (three per NLM mm,
  `avf<mm>a|b|c`) and 1 mm apart for M.
* **Geometry:** IOP (1,0,0, 0,−1,0), IPP (0, 0, −SliceLocation), one Frame of Reference per series.
* **The orientation was checked anatomically:** spine at the top of the image, heart below and to the right of
  centre, slice tags legible. So rows run toward the patient's left and columns toward anterior, and the
  normal points inferior.
* **No in-plane alignment:** IPP x and y are 0 on every photo. The sections show known offsets between blocks
  of the body (University of Denver corrected them for their segmentations; Andreassen et al. 2023), and
  these volumes keep them. A realigned version is described in "Realigned colour cryosections" below.

**IDC reproduces the NLM originals exactly** (`https://data.lhncbc.nlm.nih.gov/public/Visible-Human/{Female,Male}-Images/Fullcolor/fullbody/`):
* **Same files:** NLM has the same files as IDC (5186 F, 1878 M).
* **Missing photos:** VHP-F lacks 2328c, 2329a and 2329b at NLM as in IDC.
* **Byte-identical:** the NLM `avf1977b.raw` equals the IDC PixelData of that photo byte for byte.
* **Black photos:** the photos that are black in IDC are black at NLM: all-zero frames, 5454 bytes as `.raw.Z`.
  * VHP-F, 21 photos: avf1492b–avf1497b, avf1977c–avf1978b, avf2329c–avf2330a.
  * VHP-M, 12 photos: a_vm2424–a_vm2435.
  * They are placeholders. The male technical report says: "Anatomic slices missing due to kerf loss were
    indicated by the use of empty files as place holders"
    ([doi:10.1136/jamia.1996.96236280](https://doi.org/10.1136/jamia.1996.96236280), quoted in the
    [IDC conversion notes](https://github.com/ImagingDataCommons/NLM-Visible-Human-Project-DICOM-Conversion)).
    All of them lie at block boundaries.

## What is produced (`33_xc_downsample.py`)

| Subject | Size (x × y × z) | Pixel | Slices | Black slices | Single-frame (series 1101) | Multi-frame (series 1102) |
|---|---|---|---|---|---|---|
| VHP-F | 680 × 405 × 1730 | 1.0 mm | 1001–2730 + 1/3, 1 mm | mm 1493–1496, 2329 | 1730 files, 1.3 GB | 1 file, 1.3 GB |
| VHP-M | 680 × 405 × 1878 | 0.99 mm | 1001–2878, 1 mm | mm 2424–2435 | 1878 files, 1.5 GB | 1 file, 1.4 GB |

* **In-plane:** each output pixel is the mean of a 3 × 3 block of source pixels, rounded to uint8. The
  output covers source columns 0–2039 and rows 0–1214: 8 columns and 1 row of camera frame are dropped, so that
  Columns × Rows is a multiple of 8, as on the CT grids. The output pixel (0, 0) is centred on source pixel (1, 1).
* **VHP-F slices:** each slice is the mean of the photos of one NLM mm, placed at the middle photo
  (SL = mm + 1/3). Black photos are left out of the mean, and a mm whose photos are all black gives a black
  slice. Fewer than three photos are averaged at mm 1492, 1497, 1977, 1978, 2328, 2330 and 2730 (the series
  ends after 2730b).
  * **The tissue is in register** across the three photos of a mm: phase correlation of the central tissue
    gives a shift of 0 px (0.33 mm px) between a, b and c at mm 1601 and 2201. A slice is a 1 mm thick mean of
    three sections 0.33 mm apart.
  * **The photo-number card appears three times.** Each photo shows a yellow card with a hand-written running
    number (5668, 5669, 5670 at mm 2201), and the card was placed by hand for each photo, 2–10 mm from the last.
    So in every VHP-F slice three cards show through each other (found by the user in Slicer, 2026-12-01).
    This is cosmetic. Avoiding it would mean one photo per mm, giving up the averaging, or masking the card.
    VHP-M has one photo, and one card, per slice.
* **VHP-M slices:** one slice per photo.
* **Provenance:** `<SUBJ>_xc_rgb_1mm_slices.csv` lists, per slice, the photos used and the black photos left out.
* **Streaming:** the photos are streamed from the IDC bucket and not kept: 13.7 GB (M) and 37.9 GB (F), about
  15 MB/s, 16 min (M) and 40 min (F, in two runs with `--mm`). The run is resumable.
* **Check:** every slice of the local sample (39 M photos) equals a direct 3 × 3 mean exactly, and so do two
  complete VHP-F triples (mm 1601 and 2201), as the mean of 3 photos × 3 × 3 pixels.
* **Black photos:** the photos left out as black are exactly the NLM all-zero files (21 F, 12 M).

## DICOM content (`34_xc_to_dicom.py`)

* **sf:** Secondary Capture Image Storage, one instance per slice.
  * Image Plane module and Frame of Reference.
  * Source Image Sequence: the photos of that slice.
* **mf:** Multi-frame True Color Secondary Capture, one instance.
  * Pixel Measures, Plane Position (Patient) and Plane Orientation (Patient) functional groups, the only ones
    PS3.3 A.8.5.4 allows. Also FrameIncrementPointer → Slice Location Vector.
  * Frames run along the normal of the image plane, as Slicer needs. With this IOP the normal points to the
    feet, so frame 1 is the most superior slice, the opposite of the Enhanced CT.
  * The functional groups cannot hold per-frame source references, so the image-level Source Image Sequence
    lists all source photos in frame order. A frame's sources are also the photos at its position in the
    shared Frame of Reference.
* **Both forms:**
  * Modality XC, ImageType `DERIVED\SECONDARY`, PatientOrientation `L\A`, ConversionType WSD.
  * Derivation codes: 113085 *Spatial resampling*, plus 113049 *Pixel by pixel mean* where photos were averaged.
  * The study, Frame of Reference and PositionReferenceIndicator (`VERTEX_IS_1001`) are those of the IDC
    full-colour series, because nothing was registered or moved.
  * The dataset DOI and Clinical Trial Subject module are as for the CT.
  * RGB, 8 bit, pixel-interleaved, uncompressed: the multi-frame Pixel Data is 1.4–1.6 GB, under the 32-bit
    length limit.
  * **No SliceThickness** (user decision C, 2026-12-01).
    * Single-frame: empty (Type 2). Multi-frame: left out of Pixel Measures; SpacingBetweenSlices there is 1.
    * This follows the IDC conversion, which leaves it out for the photographs, "theoretically zero, since these
      are photographs not slices".
    * A VHP-M slice is one photograph. A VHP-F slice is the mean of three photographs 0.33 mm apart.
    * dciodvfy accepts both forms without it, with no new warnings. SimpleITK (GDCM) still places every slice
      and frame at its position.
    * Series written before this decision say 1: 1101–1104 until the final regeneration. 1105/1106 were written
      after it.

## Validation (`35_xc_dicom_qc.py --validate`)

* **Readback:** pydicom and SimpleITK (GDCM) read back the volume voxel for voxel. Every slice or frame sits at
  its IPP, and SimpleITK's physical points match the IPP and in-plane axes.
* **Source references:** they are as `33` recorded them.
* **dciodvfy `-new`:**
  * VHP-M: 0 errors and 0 warnings.
  * VHP-F: 0 errors, plus warnings that StudyDate and StudyTime are empty, which they also are in the source.
* **dcentvfy**, with a sample of the source photos:
  * no errors;
  * the 7 Patient-level Clinical Trial warnings, as for the CT;
  * the references dcentvfy cannot resolve, because the sources are not kept, are each checked to be
    instances of the IDC series.

## Reproduce

```
.venv/bin/python -I scripts/30_xc_headers.py work/cryo                  # all XC headers, about 2 min
.venv/bin/python -I scripts/31_xc_sample.py work/cryo VHP-M 50          # local sample, used for checks
.venv/bin/python -I scripts/31_xc_sample.py work/cryo VHP-F 100
for s in VHP-M VHP-F; do
  .venv/bin/python -I scripts/33_xc_downsample.py work/cryo $s          # 16 min (M), 40 min (F); resumable
  for f in sf mf; do
    .venv/bin/python -I scripts/34_xc_to_dicom.py $s $f work/cryo work/xcdicom
    .venv/bin/python -I scripts/35_xc_dicom_qc.py $s $f work/cryo work/xcdicom --validate reports
  done
done
```

# Realigned colour cryosections (2026-11)

A second version of each colour volume, realigned piecewise rigidly. Consecutive sections are offset from each
other where the picture moved relative to the camera, and where the body was sawn into blocks and remounted.
The as-acquired series (1101/1102) stay unchanged; the realigned ones are new series (1103/1104) with their
own Frame of Reference. Scripts `37`–`42` and `34`/`35 --aligned`; tables and figures in `reports/`.

## What is offset (`37_xc_slice_shifts.py`)

Phase correlation of neighbouring slices, on the tissue gradient and on the ice gradient
(`reports/xc_slice_shifts_<SUBJ>.{csv,png}`):
* **Within a block, neighbours agree** to a median of 0.015–0.07 px (1 mm px). The running sums drift slowly
  by tens of px over hundreds of slices; that is mostly the anatomy changing shape, so it is not corrected.
* **Jumps (VHP-M):** six places where the whole picture (tissue and ice) moves by 2–4 px between neighbours: SL
  1230, 1252, 1360, 1390, 1416 and 1729.
* **Block boundaries:** VHP-F at 1496|1497, 1977|1978 and 2328|2330; VHP-M at 1505|1506, 2016|2017 and
  2435|2436.
  * The last slices of a block are stained or damaged, or show mounting holes.
  * The first slices of the next block are frosted.
  * Black photos lie between at VHP-F 1493–1496 and 2329, and at VHP-M 2424–2435.

## DU's alignment of VHP-F (`39_xc_du_offsets.py`)

* **Method:** every 1 mm VHP-F slice in DU's range (SL 1554–2730, 1169 slices) is registered rigidly to DU's
  aligned gray slice. That slice is the mean of the DU slices of its photos, DU k = 5192 − rank; it is
  x-flipped and 2 × 2 averaged, and mapped into the 1 mm grid with DU's upper-block crop.
* **Result:** DU applied one rigid transform per block and nothing per slice. Within each block the spread
  is about 0.002 px and 0.003°, the scale is 1.0000, and the luma NCC after the fit is 0.999
  (`reports/xc_du_offsets_VHP-F.png`).

| DU block | SL | θ | dy, dx (1 mm px) |
|---|---|---|---|
| 0 | 1554–1977 | 0 | 0, 0 |
| 1 | 1978–2328 | 0 | −1.335, −2.000 (DU's crop moved by (−2, −3) DU px) |
| 2 | 2330–2730 | −1.560° | +0.606, −4.842 (about row 173, column 353) |

* **The lower block is not film:** it is the full-colour photos rotated by 1.56°, not the 70 mm film. The
  earlier hypothesis came from a model without rotation.
* **DU did nothing for VHP-M:** its VHP-M stack is one constant crop, so it keeps the VHP-M jumps.
* **DU's range** starts at SL 1554, so it does not cover the VHP-F boundary at 1497.

## Event transforms from clean slices (`40_xc_boundaries.py`)

* **Model:** b(p) = a(S⁻¹p), S(q) = R(θ)(q − C) + C + d, with p = (row, column) in 1 mm px. C is
  (173, 353) for VHP-F and the grid centre (202, 339.5) for VHP-M. Scale is 1: nothing in the acquisition
  changes it, and a fitted scale picks up the tapering anatomy (0.6–0.9 %).
* **Clean slices** were chosen by eye on each side of each event (PLAN.md has the ranges). S is fitted for
  pairs across the event:
  * all 9 pairs of the 3 nearest clean slices on each side at a block boundary;
  * at a jump, only the 6 pairs at most 3 mm apart, because in the neck pairs 4–5 mm apart no longer match.

  The fit uses a rotation grid with phase correlation, then Powell on the NCC of the luma gradient inside
  the tissue.
* **The anatomy's own change** is measured by pairs at the same separations inside the blocks. Its median
  rate per mm is removed: S_pair = S_anatomy S_event. The event transform is the median over the pairs.
* **Which transform is used:** DU's where DU has one (VHP-F 1977, 2329), the slice estimate elsewhere.

| Event | Slices: θ, dy, dx (sd) | DU | Used | Gradient NCC: identity → fit (DU) |
|---|---|---|---|---|
| F 1496\|1497 | −0.28° (0.19), +0.17 (0.24), −1.10 (0.41) | — | slices | 0.33 → 0.40 |
| F 1977\|1978 | +0.50° (0.25), −2.62 (0.27), −0.93 (0.13) | 0, −1.335, −2.000 | DU | 0.20 → 0.38 (0.35) |
| F 2328\|2330 | −1.53° (0.11), +3.08 (0.18), −1.86 (0.14) | −1.560, +1.995, −2.879 | DU | 0.30 → 0.56 (0.48) |
| M 1230\|1231 jump | +0.51° (0.30), −0.00 (0.12), +3.35 (0.26) | — | slices | 0.26 → 0.56 |
| M 1252\|1253 jump | −0.29° (0.32), +0.08 (0.06), −3.75 (0.14) | — | slices | 0.26 → 0.57 |
| M 1360\|1361 jump | −0.04° (0.008), +0.69 (0.13), +4.41 (0.02) | — | slices | 0.29 → 0.65 |
| M 1390\|1391 jump | −0.01° (0.007), −0.58 (0.26), −4.06 (0.05) | — | slices | 0.30 → 0.69 |
| M 1416\|1417 jump | −0.01° (0.004), +0.09 (0.07), +4.04 (0.06) | — | slices | 0.26 → 0.68 |
| M 1505\|1506 | −0.02° (0.19), −0.57 (0.10), −0.02 (0.54) | — | slices | 0.36 → 0.40 |
| M 1729\|1730 jump | +0.04° (0.12), +0.09 (0.09), +1.88 (0.03) | — | slices | 0.47 → 0.72 |
| M 2016\|2017 | +0.15° (0.14), −0.61 (0.12), +0.13 (0.14) | — | slices | 0.53 → 0.58 |
| M 2435\|2436 | −0.20° (0.02), +0.78 (0.31), −0.81 (0.06) | — | slices | 0.48 → 0.57 |

* **Agreement with DU:** the slice estimates agree with DU's to about 1 px, and the 2329 rotation to 0.03°.
  That is the uncertainty of the slice method at a block boundary, where the clean slices are 6–18 mm
  apart and the anatomy's change over that distance must be removed.
* **Least certain:** dy at VHP-M 2435. Above the 12 black slices the anatomy changes about three times faster
  than below them, so the estimate depends on the rate used: +0.78 with the median rate, +1.80 with a fit
  through the origin, +0.65 to +2.9 with one side's rate. It is uncertain by about ±1 px.
* **Jumps:** the trunk jumps are rotation-free shifts, known to a few hundredths of a px. In the neck (1230,
  1252), the rotation is uncertain by about 0.3°.
* **Tables:** `reports/xc_boundaries_<SUBJ>.csv` (one row per event, with the DU values) and
  `reports/xc_boundary_pairs_<SUBJ>.csv` (every pair fit).

## Resampling (`41_xc_realign.py`, `42_xc_realign_detail.py`)

* **Segments:** the events split the stack into segments (VHP-F 4, VHP-M 10). Each segment gets one rigid
  transform G, chained from the event transforms to a reference segment: aligned(p) = raw(G p). The
  reference is the segment holding the middle slice, and is copied unchanged: VHP-F mm 1497–1977, which is
  also DU's frame; VHP-M mm 1730–2016. Nothing changes inside a segment, so the anatomy's slow drift is kept.
* **Resampling:** each other slice is resampled bilinearly per RGB channel on the same grid; pixels from
  outside the source image are 0. The per-slice segment and G are in
  `work/cryo/<SUBJ>_xc_rgb_1mm_aligned_slices.csv`.
* **Segment transforms G** (θ, dy, dx about C):
  * VHP-F:
    * mm 1001–1496: +0.277°, −0.173, +1.103;
    * mm 1978–2328: 0, −1.335, −2.000;
    * mm 2329–2730: −1.560°, +0.606, −4.842.
  * VHP-M:
    * mm 1001–1230: −0.18°, +0.18, −5.85;
    * mm 1231–1252: +0.33°, +0.23, −2.49;
    * mm 1253–1360: +0.04°, +0.29, −6.25;
    * mm 1361–1390: 0.00°, +0.98, −1.84;
    * mm 1391–1416: −0.01°, +0.40, −5.90;
    * mm 1417–1505: −0.02°, +0.48, −1.86;
    * mm 1506–1729: −0.04°, −0.09, −1.88;
    * mm 2017–2435: +0.15°, −0.61, +0.13;
    * mm 2436–2878: −0.05°, +0.18, −0.68.
* **Result** (gradient NCC of the nearest clean pair across each event, as acquired → realigned;
  `reports/xc_realign_<SUBJ>.csv`):
  * VHP-M jumps: 0.22–0.50 → 0.59–0.89;
  * VHP-M block boundaries: 1505 0.37 → 0.40, 2016 0.58 → 0.63, 2435 0.50 → 0.55;
  * VHP-F: 1497 0.39 → 0.42, 1977 0.30 → 0.41, 2329 0.35 → 0.59.
* **Reformats** (`reports/xc_realign_detail_<SUBJ>.png`): the VHP-M cervical and thoracic spine, broken into
  displaced pieces at 1230–1252 and 1360–1416 as acquired, is continuous after realignment, and the VHP-F step
  at 2329 is gone.
* **Not corrected:** slow drift and rotation within a segment, and the frosted, stained and black slices
  themselves.

## DICOM content (`34_xc_to_dicom.py --aligned`)

As for 1101/1102 (above), with these differences:
* **Series:** 1103 (single-frame) and 1104 (multi-frame); SeriesDescription "… mm, realigned, …".
* **Frame of Reference:** a new one, shared by both forms, because positions moved. The grid (IOP, IPP,
  spacing) and the PositionReferenceIndicator are kept, because z is unchanged.
* **Derivation:** NCIt C192383 *Rigid Image Registration* (coding scheme `NCIt`) is added on the moved
  slices. The DICOM context group CID 7203 is extensible, and its nearest code, DCM 125027 *Deformed for
  Registration*, would say the image was deformed. The source photo
  items of moved slices carry Spatial Locations Preserved NO.
* **The transforms are in the files:**
  * sf: DerivationDescription and ImageComments give the segment and its transform;
  * mf: ImageComments lists the frame range and transform of every segment, and the source of each event's
    transform (DU, or clean slices).

## What is produced, and validation (`35_xc_dicom_qc.py --aligned --validate`)

| Subject | Single-frame (series 1103) | Multi-frame (series 1104) | Slices moved |
|---|---|---|---|
| VHP-F | 1730 files, 1.3 GB | 1 file, 1.3 GB | 1249 of 1730 |
| VHP-M | 1878 files, 1.5 GB | 1 file, 1.4 GB | 1591 of 1878 |

* **Readback:** pydicom and SimpleITK read back the realigned volume voxel for voxel, at the same positions as
  1101/1102.
* **Realignment attributes:**
  * the new Frame of Reference is shared by both forms and differs from the source's;
  * C192383 and Spatial Locations Preserved NO appear on exactly the moved slices (sf), or on the sources of
    the moved frames (mf).
* **Validators:** dciodvfy and dcentvfy report no errors, and the same warnings as for 1101/1102
  (`reports/xc_dicom_validation_<SUBJ>_<sf|mf>_aligned.csv`).

## The transforms, and how to apply them (`46_xc_realign_apply.py`)

**`reports/xc_realign_segments_<SUBJ>.csv`** holds the realignment, one row per segment (4 for VHP-F, 10 for
VHP-M), at full precision:
* **Which slices the row applies to:** `first_slice`–`last_slice` and `first_mm`–`last_mm`. Slice k is NLM mm
  k + 1001. It is InstanceNumber k + 1 in the single-frame series, and frame k + 1 in the multi-frame ones.
* **The transform G as defined above:** `theta_deg`, `dy_px`, `dx_px` about (`c_row`, `c_col`), and as a
  2 × 3 matrix, `g00`…`g12`, on (row, column, 1) pixels of the 1 mm grid.
* **The same transform in patient coordinates:** `l00`…`l12`, on (x, y, 1) in LPS mm; z is unchanged.

The per-slice tables `work/cryo/<SUBJ>_xc_rgb_1mm_aligned_slices.csv` repeat G for every slice, to 6 decimals.
They are not in git; the per-segment table carries all their content.

**Applying the transforms:**
* **Resampling:** the realigned slice k at pixel p shows the as-acquired slice k at pixel G p, bilinear per RGB
  channel, 0 outside the image, rounded to uint8. With SciPy, `ndimage.affine_transform(slice[..., c], G[:2, :2],
  offset=G[:2, 2], order=1, cval=0)` for each channel c; `46`'s `realign_slice()` does this.
* **Mapping a point:** an anatomical point at P_1103 (LPS mm, realigned series) lies at P_1101 = L P_1103 in the
  as-acquired series, with L the l-matrix of its slice; the inverse maps the other way. `46` has
  `aligned_to_raw()` and `raw_to_aligned()`.
* **On to the series shifted to the CT:** P_1105 = P_1103 + `ipp_shift_mm` of
  `reports/xc_ct_translation_<SUBJ>.json`, which is also the transform in the Spatial Registration object,
  series 1107. P_1105 is roughly the CT position (see "Colour cryosections shifted to the CT").

**Checks (`46`, 2026-12-01, both subjects):**
* G rebuilt from the table equals `41`'s matrix on every slice, to the 6 decimals of that file. The largest
  difference is 4.9 × 10⁻⁷.
* The l-matrix is G in patient coordinates, and its inverse maps back, to 10⁻¹² mm.
* For 12 randomly chosen moved slices per subject, the pixels of the as-acquired DICOM slice (1101), realigned
  with the table, equal the realigned DICOM slice (1103) exactly. So the released DICOM and the table are enough
  to reproduce, or undo, the realignment.

## Reproduce

After the volumes of `33` (above):
```
.venv/bin/python -I scripts/39_xc_du_offsets.py work/cryo reports        # VHP-F only; 16 min; needs the DU scan
for s in VHP-F VHP-M; do
  .venv/bin/python -I scripts/37_xc_slice_shifts.py work/cryo $s reports # survey of neighbour shifts
  .venv/bin/python -I scripts/40_xc_boundaries.py work/cryo $s reports   # event transforms; F 5 min, M 9 min
  .venv/bin/python -I scripts/41_xc_realign.py work/cryo $s reports      # realigned volume; 2 min
  .venv/bin/python -I scripts/42_xc_realign_detail.py work/cryo $s reports
  for f in sf mf; do
    .venv/bin/python -I scripts/34_xc_to_dicom.py $s $f work/cryo work/xcdicom --aligned
    .venv/bin/python -I scripts/35_xc_dicom_qc.py $s $f work/cryo work/xcdicom --aligned --validate reports
  done
  .venv/bin/python -I scripts/46_xc_realign_apply.py $s work/cryo work/xcdicom reports   # segment table, checks
done
```
`38_xc_align.py` was a first pass whose block-boundary fits failed, because it used frosted and stained
slices. It is kept for the record; the series do not use it.

# Colour cryosections shifted to the CT (2026-12)

A third version of each colour volume: the realigned series moved as a whole by one 3D translation, so that it
lies near the whole-body CT of the same subject. It is for showing CT and cryosection together, overlaid or
side by side. It is a rough placement, not a registration of the anatomy. Before it, the two were in unrelated
coordinates, about a metre apart. Scripts `43`–`45`; series 1105/1106, and a Spatial Registration object,
series 1107.

## Decisions (user, 2026-12-01 and -02)

* **All three colour versions are released** (2026-12-02): as acquired (1101/1102), realigned (1103/1104), and
  realigned and shifted to the CT (1105/1106, with 1107).
* **One rigid transform per subject, translation only.** There is no rotation out of the slice plane, so the
  cryosection slices stay parallel to the CT slices. A translation along z is allowed. A rotation about the slice
  normal was fitted for comparison (below) and left out.
* **New series for the shifted copies**, 1105 (single-frame) and 1106 (multi-frame). 1103/1104 stay as they are.
* **Their own Frame of Reference, not the CT's.** A shared Frame of Reference would tell software that CT and
  cryosection are registered.
* **The transform is also kept as a DICOM Spatial Registration object**, series 1107.
* **Checked by eye in 3D Slicer before any DICOM was written.** The user's verdict: VHP-M looks great. VHP-F is
  not as good, and its quality varies along the body, as expected, but it is much better than before.

## Earlier alignment of cryosections to CT

* **VOXEL-MAN** aligned the downscaled VHP-M cryosections to the frozen CT for their Segmented Internal Organs.
  * Coverage: the torso, NLM mm 1256–2029, 1 mm isotropic.
  * Reference: [doi:10.5281/zenodo.15882019](https://doi.org/10.5281/zenodo.15882019); described in Höhne et al.
    2001, [doi:10.1055/s-0038-1634481](https://doi.org/10.1055/s-0038-1634481), and Pommert et al. 2001,
    [doi:10.1016/S1361-8415(01)00044-5](https://doi.org/10.1016/S1361-8415(01)00044-5).
  * Their cryosection and CT images are paired by NLM number. They could serve to check this shift over the
    VHP-M torso; that has not been done.
* **DU** aligned the CT to their cryosection stack, with no transform between them published (see "University of
  Denver musculoskeletal labels").

## Why one translation cannot fit everywhere

* **The CT is 2–3 scans.** The body was turned around between the head-first and feet-first series, and the
  VHP-M ankle series was scanned six weeks later. The stitch placed the pieces by in-plane shifts only.
* **The cryosections are 3–4 blocks**, sawn and remounted. The realignment corrected shifts and rotations in the
  slice plane between blocks, but not tilts or z offsets. The male technical report mentions "the opposing
  cut surfaces of the second and third blocks' not being perfectly parallel".
* **VHP-F's CT is of the fresh body**, and its cryosections of the frozen one; the legs are spread apart in the
  CT.
* **At the thorax, the CT's 480 mm reconstruction circle cuts off the arms** (see "Elbows are outside the
  reconstruction FOV"), while the cryosections show them whole. At 300–450 mm below the vertex the CT is 477 mm
  wide and the cryosections 540–590 mm, with similar tissue areas.

## The fit (`43_xc_ct_translation.py`)

* **Images:** the realigned volume (the geometry of 1103) as luma, against the coarse CT (the geometry of 1001)
  in HU. Both are reduced to block means of 4 × 4 pixels × 4 slices, about 4 mm.
The translation t maps CT points to cryosection points, the ITK convention: p_xc = p_ct + t. The shifted series
have IPP − t.

* **z comes from the NLM numbering, not from the images** (user decision A, 2026-12-01, after the notes of the
  IDC conversion).
  * The male technical report ([doi:10.1136/jamia.1996.96236280](https://doi.org/10.1136/jamia.1996.96236280))
    says that once the CT and the anatomic slices were aligned, both "were renumbered to reflect the
    correspondence", from 1001. So CT image n and cryosection mm n are one level.
  * For VHP-M, t_z = −986.000 mm: CT image 1006 lies at z −20, and cryosection mm 1006 at −1006.
  * For VHP-F, t_z = −963.333 mm, stored as −963.33 (the shift is kept to 0.01 mm), taking the middle photo of
    each mm. Its numbering is assumed to correspond in
    the same way.
  * The offset is the same for every number both stacks have: 1873 (M) and 1730 (F).
  * The cryosection z is minus the NLM mm (the vertex at −1001), and the CT z is the scanner's (the vertex near
    −20 to −40), hence offsets near −1 m.
* **x and y by mutual information, with z fixed.** Mattes MI, 32 bins, 30 % random samples, the CT body dilated
  by about 2 cm as mask, regular-step gradient descent at 16, 8 and 4 mm. The start is the median difference of
  the body centroids at matching numbers. The tissue of the cryosections is the pixels with red above blue,
  since the gel is blue.

| Subject | t (mm, LPS), used | Mattes MI, start → fit | With z free, for the record | Its MI |
|---|---|---|---|---|
| VHP-M | 336.59, −165.95, −986.00 | −0.159 → −0.187 | 336.59, −165.93, −986.91 | −0.188 |
| VHP-F | 358.54, −158.87, −963.33 | −0.138 → −0.238 | 358.51, −158.93, −965.43 | −0.243 |

* **The first version of the fit had z free.** That is what the user checked in Slicer. It came within 0.9 mm
  (M) and 2.1 mm (F) of the numbering, and its x and y are within 0.06 mm of the present ones. Started from the
  cross-section area profile alone, z would be −979 (M) and −965 (F).
* **Rotation about the slice normal**, fitted for comparison with z fixed: +0.65° for VHP-M and −1.56° for VHP-F.
  Each changes x and y by less than 0.3 mm and improves the metric by about 2 %. It is not used.
* **Roughness:** the in-plane translation is refitted with the CT masked to each of six body regions
  (fractions of the body length). The table gives the region's difference from the global translation, in mm.
  z is not refitted per region, because a slab of near-uniform anatomy, such as the thighs, barely constrains
  it. A refit of more than 30 mm is reported as failed.

| Region | VHP-M | VHP-F |
|---|---|---|
| Head | 6.1 | 19.8 |
| Thorax | 4.4 | failed (247.8), probably because the CT cuts off the arms there |
| Abdomen, pelvis | 0.6 | 4.5 |
| Thighs | 2.5 | 3.5 |
| Legs | 4.3 | 7.9 |
| Feet | 6.0 | 9.6 |

* **Figures:** `reports/xc_ct_translation_<SUBJ>.png`, coronal and sagittal views: CT, cryosection, and a
  40 mm checkerboard.
* **Outputs in `work/xcct/`:**
  * `<SUBJ>_xc_to_ct_translation.tfm`: the ITK transform;
  * `_inplane.tfm`: the comparison fit with rotation;
  * `<SUBJ>_xc_aligned.nhdr`: a detached NRRD header over the realigned RGB volume, with the geometry of 1103,
    for Slicer.

## The check in 3D Slicer (`44_xc_ct_slicer_view.py`)

* **What it loads:** the coarse CT, the realigned RGB volume (as a vector volume) and the transform, with the
  colour at 50 % over the CT.
* **The transform:** Slicer reads it as moving the cryosections by −t, as intended. For the free-z version
  checked by the user, its translation to parent is (336.59, −165.93, 986.91) mm for VHP-M and (358.51,
  −158.93, 965.43) for VHP-F (RAS), which is −t.
* **For the user:** the transform can be switched off, or edited, in the Transforms module.
* **Verdict (user, 2026-12-01), on the free-z version:** VHP-M looks great. VHP-F is less good and varies along
  the body, as expected, but is much better than before. The present version differs from it by 0.9 mm (M)
  and 2.1 mm (F) in z.

## DICOM

**Series 1105/1106 (`34_xc_to_dicom.py --shifted`):** as 1103/1104, with these differences.
* Every position (IPP; per-frame Plane Position) is moved by −t. Pixels, IOP, spacing and SliceLocation (the NLM
  mm) are unchanged.
* **Frame of Reference:** a new one, shared by both forms.
  * PositionReferenceIndicator is empty: after the shift, `VERTEX_IS_1001` no longer holds. The CT's is empty
    too.
* **SeriesDescription:** "Full colour cryosections, <spacing> mm, realigned to CT, single-frame" (or multi-frame).
  "Realigned, shifted to CT" does not fit the 64 characters of SeriesDescription.
* **Codes and source references:**
  * NCIt C192383 *Rigid Image Registration* is on every slice, since every slice moved.
  * Spatial Locations Preserved NO stays on the source photos of the slices that were moved in plane, as in
    1103/1104. The shift moves positions, not pixels.
* **The headers state the shift, the method, and how rough it is.** DerivationDescription and ImageComments say
  that z comes from the NLM numbering and x and y from mutual information, and that the in-plane offset
  differs by body region by up to 6 mm (VHP-M) or 20 mm (VHP-F). For the multi-frame form this is in
  ImageComments.
* **SliceThickness:** empty (single-frame) or absent (multi-frame Pixel Measures), as for every colour series
  since decision C (see "DICOM content" of the colour cryosections).
* **UIDs:** new, deterministic.

**Series 1107 (`45_xc_ct_registration.py`):** Spatial Registration Storage, Modality REG, in the cryosection
study.
* **The registered coordinate system** (its Frame of Reference) is the CT's.
* **The Registration Sequence** has one item per Frame of Reference, each with a RIGID matrix into the CT's
  coordinates:
  * the CT's, 1001–1004: identity;
  * 1103/1104's: translation −t, coded (125024, DCM, "Image Content-based Alignment"); x and y come from the
    images, z from the NLM numbering;
  * 1105/1106's: identity, since their positions already carry −t.
* **The items name Frames of Reference, not images**, so each applies to every series in it.
* **Comments:** FrameOfReferenceTransformationComment is LO, 64 characters, so the full account is in
  1105/1106 and here.
* **BodyPartExamined:** WHOLEBODY, as in the other series. Without it, dciodvfy asks for Laterality.

## Validation

* **1105/1106 (`35_xc_dicom_qc.py --shifted --validate`), both subjects and both forms:** all pass, both when
  first written on 2026-12-01 and when regenerated on 2026-12-02 after decisions A (z from the numbering) and C
  (no SliceThickness). 1107 was regenerated with them and passes too.
  * Pixels equal the realigned volume (pydicom, and SimpleITK/GDCM).
  * Every position equals the 1103/1104 position minus t, and SimpleITK's physical points agree.
  * The Frame of Reference is the new one; the series number is 1105 or 1106.
  * C192383 is on every slice; Spatial Locations Preserved NO is exactly on the slices moved in plane.
  * The source photos are as `33` recorded them.
  * dciodvfy and dcentvfy: no errors, and the same warnings as 1101–1104: the Patient-level Clinical Trial
    attributes, and VHP-F's empty StudyDate and StudyTime
    (`reports/xc_dicom_validation_<SUBJ>_<sf|mf>_shifted.csv`).
  * Sizes: 1.3 GB (F) and 1.4–1.5 GB (M) per form.
* **1107:**
  * the matrices map a 1103 slice and the same 1105 slice to the same CT point;
  * the translation is −t;
  * dciodvfy: 0 errors, 0 warnings;
  * dcentvfy, with one instance each of 1001, 1103 and 1105: no errors. The one warning is that PatientSex is
    empty in some of the instances. IDC's colour photographs leave it empty while IDC's CT says M or F, and
    each derived series copies its source.

## Reproduce

After the realigned volumes (above):
```
for s in VHP-M VHP-F; do
  .venv/bin/python -I scripts/43_xc_ct_translation.py $s work/cryo work/ctdicom work/xcct reports   # 2 min
  J=reports/xc_ct_translation_$s.json
  for f in sf mf; do
    .venv/bin/python -I scripts/34_xc_to_dicom.py $s $f work/cryo work/xcdicom --shifted $J
    .venv/bin/python -I scripts/35_xc_dicom_qc.py $s $f work/cryo work/xcdicom --shifted $J --validate reports
  done
  .venv/bin/python -I scripts/45_xc_ct_registration.py $s $J work/ctdicom work/xcdicom --validate reports
done
# with Slicer running the slicer-skill MCP server, for each subject:
.venv/bin/python -I scripts/44_xc_ct_slicer_view.py VHP-M work/ctdicom work/xcct reports /tmp/VHP-M_xc_ct.png
```

# Where the transformations are

README.md, "Where the transformations are", lists them in short; this is the full account.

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

# Final regeneration (2026-12-02)

Every series was regenerated from one clean commit, `73d0131`, for release. That is 22 series: CT 1001–1004 and
colour 1101–1106 of both subjects, and the registration objects 1107.

* **What changed from the files before:**
  * Manufacturer is `Imaging Data Commons`, and SoftwareVersions is `73d0131` on every instance (the Enhanced CT
    files were later replaced; see the end of this section).
  * The CT's SliceLocation is the NLM image number (decision B).
  * The colour series have no SliceThickness (C).
  * VHP-M CT NLM 1260 says it is a copy of 1259 (D).
  * The UIDs are unchanged, as the UIDs are deterministic.
* **Inputs, not rerun:** the grid volumes of `25` and the colour volumes of `33`/`41`. Their code is unchanged in
  effect since they were made.
* **How:**
  * four stages, CT and colour per subject;
  * the driver refused to start on a dirty tree, and the version was the same at the end of every stage;
  * the validators wrote their CSVs to a scratch folder, which were then copied into `reports/`;
  * logs are in `work/final_logs/`.
* **Validation, all passing:**
  * **CT (`27 --validate`, 8 series):** voxels, geometry and source references, as in "Validation" above.
    SliceLocation is the NLM number on every slice. The duplicate note is on NLM 1260 of VHP-M only, in both
    forms. dciodvfy: 0 errors and 0 warnings. dcentvfy with the IDC sources: 0 errors, and the 7 Clinical Trial
    warnings per instance (`reports/ct_dicom_validation.csv`).
  * **Colour (`35 --validate`, 12 series):** all checks pass, with no validator errors, and the same warnings as
    before (`reports/xc_dicom_validation_*.csv`).
  * **Registration objects (`45 --validate`, 2):** all checks pass, with no validator errors.
* **Time:** CT 14 min (M) and 17 min (F); colour 29 min (M) and 37 min (F).
* **Not rerun on these files:** the Slicer checks (`29`, `36`).
* **The four Enhanced CT files, 1002 and 1004, were regenerated later that day from `e43bd2a`:**
  * Why: the metadata limit ("Enhanced CT and Google's DICOMweb metadata limit").
  * They have new UIDs and SoftwareVersions `e43bd2a`. The other 18 series are unchanged.
  * `27 --validate` passes on all four. The validator messages and counts are identical to those of the
    `73d0131` files, so `reports/ct_dicom_validation.csv` is unchanged.
  * Time: 1–4 min per file. Logs are in `work/final_logs_e43bd2a/`.
  * A release tag on `e43bd2a` or later reproduces every file except the SoftwareVersions value of the 18
    unchanged series.

# IDC submission (2026-12-02)

The 22 series are submitted to IDC as a new analysis result, VHP-WholeBody-Volumes
(`vhp_wholebody_volumes`, "Reconstructed continuous whole-body CT and cryosection volumes for the NLM Visible
Human Project collection"), under CC BY 4.0, in ImagingDataCommons/idc-comet#83 against `release/v26`.

* **Submitter manifest** (`47_submitter_manifest.py`):
  * `gs://vhp_wholebody_volumes/vhp_wholebody_volumes-v26.csv`, MD5
    `518a483a941e4e92db5a1fd697b4862c`. It replaced the first manifest (`bfa02b4f…`) after the four Enhanced CT
    files were regenerated from `e43bd2a` with new UIDs ("Enhanced CT and Google's DICOMweb metadata limit"): only
    their four rows changed. Those UIDs were never in IDC, so the rows stay additions;
  * one row per instance, 18058 additions, following idc-comet's `docs/submitter-manifest.md`:
    the analyzed collection `nlm_visible_human_project`, the concept DOI, the SOPInstanceUID, the path
    relative to the manifest, and the file's MD5.
  * The script checks that every instance carries the DOI and that no SOPInstanceUID repeats. With
    `--bucket-md5` it also checks that every file is in the bucket with the same MD5, and that the
    bucket holds no other DICOM object.
* **idc-comet's validator** (`validate_submitter_manifest.py --check-gcs`) passes: the manifest's hash
  matches, and every referenced file exists. With `--check-idc` (and the fix of idc-comet#82), none of the 18058
  additions is already in IDC.
* **Composite objects:**
  * The 10 multi-frame files had been uploaded in parallel pieces, as composite objects, which GCS
    stores without an MD5.
  * They were uploaded again as single objects, so that every object carries the MD5 the manifest
    declares. `review/upload_import.sh` now turns parallel composite uploads off.
* **Bucket against local files** (`47 --bucket-md5`, after the four new Enhanced CT files were uploaded as single
  objects): 18058 DICOM objects, none missing, none with a different MD5, none extra.
* **Staging** (2026-12-03): `gs://vhp_wholebody_volumes`, in `idc-converted-data`, which ETL stages from.
  * It is a server-side copy of `gs://visible-human-derived-review` in `idc-external-031`, where the files were
    first staged and checked, and which the review store was imported from.
  * The two buckets were compared object by object: the same 18059 objects (18058 DICOM files and the
    manifest), 35,687,941,888 bytes, with the same names, MD5s and sizes. The manifest is unchanged, because its
    paths are relative.
  * idc-comet's validator passes against the new bucket (`--check-gcs --check-idc`), and its new rule 25 (that
    a manifest's bucket is in `idc-converted-data`) fails the old one.

```
gcloud storage objects list "gs://vhp_wholebody_volumes/**" --format="value(name,md5_hash)" > work/submitter_bucket_md5.txt
.venv/bin/python -I scripts/47_submitter_manifest.py work/ctdicom work/xcdicom gs://vhp_wholebody_volumes \
    work/submitter/vhp_wholebody_volumes-v26.csv --bucket-md5 work/submitter_bucket_md5.txt
gcloud storage cp work/submitter/vhp_wholebody_volumes-v26.csv gs://vhp_wholebody_volumes/
```

# Review copy in Google Cloud (2026-12)

All 22 final series are in a Google Cloud Healthcare DICOM store for review, 35.7 GB: CT 1001–1004 and colour
1101–1107 of both subjects, from the final regeneration (commit `73d0131`, "Final regeneration" above). They
replaced the 16 series first staged on 2026-12-01 from the files written before it; the UIDs are the same. The
copy is for review, not the release, which will be on Zenodo and in IDC.

* **Enhanced CT replaced (2026-12-02):** the four Enhanced CT series (1002, 1004) are the files of `e43bd2a`,
  with new UIDs.
* **How:** each was uploaded over its old file in the bucket and imported. The old series was then deleted from
  the store by DICOMweb DELETE.
* **Why:** "Enhanced CT and Google's DICOMweb metadata limit".

## Where the data are

Everything is in Google Cloud region `us-central1`; the files are in project `idc-converted-data`, the
rest in `idc-external-031`.

| What | Location | Who can read it |
|---|---|---|
| Public DICOMweb root (read-only proxy) | https://us-central1-idc-external-031.cloudfunctions.net/visible_human_derived_proxy | Anyone, no sign-in |
| DICOM store | `projects/idc-external-031/locations/us-central1/datasets/visible-human-derived/dicomStores/review-2026-12` | Any signed-in Google account (`allAuthenticatedUsers` has `roles/healthcare.dicomViewer`) |
| The store's own DICOMweb root | https://healthcare.googleapis.com/v1/projects/idc-external-031/locations/us-central1/datasets/visible-human-derived/dicomStores/review-2026-12/dicomWeb | Same as the store, with a Google access token |
| OHIF, one link per study | `https://viewers-sandbox-gha-testing.web.app/projects/idc-external-031/locations/us-central1/datasets/visible-human-derived/dicomStores/review-2026-12/study/<StudyInstanceUID>` | Any Google sign-in |
| Staging bucket, the same files the store was imported from | `gs://vhp_wholebody_volumes` (`idc-converted-data`; a copy of `gs://visible-human-derived-review` in `idc-external-031`, which the store was imported from; see "IDC submission"): `ct/<SUBJ>/<coarse\|fine>/<sf\|mf>/`, `xc/<SUBJ>/<sf\|mf\|sf_aligned\|mf_aligned\|sf_shifted\|mf_shifted\|reg>/` | Members of `idc-converted-data` and of `idc-external-031`, and reviewers given `roles/storage.objectViewer` (one since 2026-12-02) |
| Review page | https://claude.ai/artifact/MtDrf21eU6eSUDomz29dRd (source `review/index.html`) | Anyone with the link |

* **Studies:** the series are in the IDC studies of their sources. The store holds only the derived series.
  * VHP-F CT `1.3.6.1.4.1.5962.1.2.370.1672334394.26545`;
  * VHP-M CT `1.3.6.1.4.1.5962.1.2.32.1672334394.26545`;
  * VHP-F colour `1.3.6.1.4.1.5962.1.2.0.1677425356.1733`;
  * VHP-M colour `1.3.6.1.4.1.5962.1.2.0.1672334394.26545`.
* **The proxy:** [gcp-dicomweb-proxy](https://github.com/ImagingDataCommons/gcp-dicomweb-proxy), a Cloud Run
  function. It forwards GET and HEAD with CORS, refuses writes, and runs as a service account that can only read
  this store.

## Checks (2026-12-01)

* **Completeness, through the proxy:**
  * every single-frame series has its full instance count: 1734 (VHP-F CT), 1877 (VHP-M CT), 1730 (VHP-F colour),
    1878 (VHP-M colour);
  * every multi-frame series is one instance with that many frames.
* **The proxy:** its smoke test passes. Metadata and the Part-10 file of an instance are byte-identical to what
  the store returns, and writes and paths outside the store are refused.
* **Frames:** frame 900 of VHP-M 1004 (fine Enhanced CT) and of VHP-M 1104 (realigned colour) each come back in
  under 1 s, at 929 × 984 × 2 and 680 × 405 × 3 bytes plus the multipart framing.
* **Access:** a service account from another project, with no role on `idc-external-031`, reads the store
  directly.
* **OHIF (2026-12-02):**
  * The first look flagged the Enhanced CT series 1002/1004 as having no frame positions. The store's metadata
    lacked their per-frame groups ("Enhanced CT and Google's DICOMweb metadata limit").
  * The replaced files are returned with them.
  * The rest of the OHIF review, including MPR, is pending.

## Retrieval speed

* **Whole series:** a whole-series retrieval runs at about 4 MB/s. VHP-M 1001 (1.09 GB) took 263 s through the
  proxy. A 30 s sample from the store directly, with a token, was no faster (0.95 MB/s), so the limit is the
  Healthcare API's series retrieval, not the proxy.
* **Timeout:** a fine series or a fine multi-frame file (3.4 GB) therefore takes about 15 minutes. The proxy's
  timeout was raised from 300 s to 3600 s, the Cloud Run maximum, so such requests are not cut off.
* **Frames:** one at a time, as OHIF requests them, they are fast (above).

## Viewers

* **OHIF** reads the store directly and shows every series, colour and multi-frame included. It reads frame
  positions from the store's metadata, so an Enhanced CT shows as a volume only if its per-frame groups are under
  Google's ~1 MiB metadata limit.
* **SlicerRAD-IDC** cannot show these series:
  * it reads image series only from IDC's S3 buckets, and its `?dicomweb=` parameter adds only SEGs;
  * it has no RGB volume path;
  * it holds the whole volume as a float32 GPU texture: 2.2 GB for the coarse CT, 6.9 GB for the fine, against
    its own budget of 0.75 GB.

  Its links on the review page open the IDC source CT of each study instead.

## Reproduce

```
P=idc-external-031; L=us-central1
STORE=projects/$P/locations/$L/datasets/visible-human-derived/dicomStores/review-2026-12
# The bucket is in idc-converted-data, where IDC stages from; it was first made in $P as
# gs://visible-human-derived-review and copied (gcloud storage rsync -r) on 2026-12-03.
gcloud storage buckets create gs://vhp_wholebody_volumes --project idc-converted-data --location $L --uniform-bucket-level-access
gcloud healthcare datasets create visible-human-derived --project $P --location $L
gcloud healthcare dicom-stores create review-2026-12 --dataset visible-human-derived --project $P --location $L
gcloud storage buckets add-iam-policy-binding gs://vhp_wholebody_volumes --role roles/storage.objectViewer \
    --member serviceAccount:service-$(gcloud projects describe $P --format='value(projectNumber)')@gcp-sa-healthcare.iam.gserviceaccount.com
for s in VHP-F VHP-M; do                       # upload each folder, then import it into the store
  review/upload_import.sh work/ctdicom/$s/coarse/sf:ct/$s/coarse work/ctdicom/$s/coarse/mf:ct/$s/coarse \
    work/ctdicom/$s/fine/sf:ct/$s/fine work/ctdicom/$s/fine/mf:ct/$s/fine \
    work/xcdicom/$s/sf:xc/$s work/xcdicom/$s/mf:xc/$s work/xcdicom/$s/sf_aligned:xc/$s work/xcdicom/$s/mf_aligned:xc/$s
done
~/github/gcp-dicomweb-proxy/deploy.sh $P visible_human_derived_proxy $STORE   # public, read-only
gcloud run services update visible-human-derived-proxy --region $L --project $P --timeout 3600
gcloud healthcare dicom-stores add-iam-policy-binding review-2026-12 --dataset visible-human-derived \
    --location $L --project $P --member allAuthenticatedUsers --role roles/healthcare.dicomViewer
```
Upload ran at 4–8 MB/s for the single-frame folders and about 15 MB/s for the multi-frame files; the whole
upload and import took about 70 minutes.

# Prior work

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
* **BoneHub, visible-human-3d-models**, https://huggingface.co/datasets/BoneHub/visible-human-3d-models
  ([doi:10.57967/hf/10464](https://doi.org/10.57967/hf/10464)), CC BY 4.0: bone labels on the DU aligned CT,
  used in "Per-bone labelmaps from BoneHub" above. Not part of the released dataset.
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
