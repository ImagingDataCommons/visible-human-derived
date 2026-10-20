# Whole-body CT of the Visible Human from IDC

Collection `nlm_visible_human_project` (IDC data release v25, `idc-index-data==25.0.5`).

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
    DU volume keeps one copy.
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
