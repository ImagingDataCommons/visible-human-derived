# Visible Human in IDC: plan

Findings so far are in `REPORT.md`; this file is the plan of record. Work in stages of under 30 minutes, with
a short report after each. Run one subject at a time, because the full-resolution label volumes need about 9 GB per process.
Ask before any download over a few GB.

## Status

| Stream | State |
|---|---|
| Whole-body CT stitched from the IDC CT series (`01`–`08`) | done |
| BoneHub bone labels on the DU CT and IDC CT grids (`05`, `10`–`13`) | done |
| DU musculoskeletal labels: fetched, merged, coded, verified on the cryosection lattice (`14`–`17`) | done |
| DU labels → CT registration (`18`, `22`–`24`) | **paused**. The per-part label fit is best so far (Dice median 0.91 F / 0.93 M), but it still needs a label-free check |
| DU labels on the CT grids and their DICOM SEG inputs (`19`–`21`) | outputs are stale; regenerate after the registration is settled |

## Next: cryosection-first

The DU labels were drawn on the cryosections, so their natural reference image is the cryosection volume, not
the CT. Build the DICOM around that first.

### A. Grayscale cryosection stack and labels, ready to overlay and convert

1. Keep the DU cryosection volume voxels unchanged, saved as `work/cryo/<SUBJ>_cryo_gray.nrrd`, with
   `<SUBJ>_msk_native.seg.nrrd` on the same lattice. Confirm the overlay in Slicer (user review).
2. Patient orientation: the DU header axes are not patient LPS. Relative to the CT, VHP-F has x and y
   reversed and VHP-M has y and z reversed. Write the stack and labels with the corrected direction, using
   the IDC XC geometry from B, before anything goes to DICOM.
3. Adapt `21_dcmqi_inputs.py` to the native lattice: per-layer labelmaps plus segment JSON, to reference the
   grayscale cryosection series of D.

### B. Match the IDC XC slices to the DU stack

IDC `nlm_visible_human_project`, modality XC:

| Subject | Series | Instances | Size |
|---|---|---|---|
| VHP-F | Fullcolor - direct digital | 5186 | 37.9 GB |
| VHP-F | 70mm film - digitized | 5189 | 190.6 GB |
| VHP-M | Fullcolor - direct digital | 1878 | 13.7 GB |
| VHP-M | 70mm film - digitized | 1871 | 60.6 GB |

1. Headers only, no pixel download: Rows/Columns, PixelSpacing, ImagePositionPatient and
   ImageOrientationPatient (if present), InstanceNumber, SliceLocation, FrameOfReferenceUID, photometric
   interpretation, transfer syntax. Decide which series DU used; the full-colour series is expected (0.33 mm,
   matching the DU spacing).
2. Download a sample (e.g. every 100th instance plus the two ends; about 0.3 GB) and fit the mapping:
   * DU slice k → IDC instance: an offset, plus any dropped or repeated slices;
   * in-plane: crop offset, downsampling factor (VHP-F 2×), axis flips;
   * how DU made one channel from RGB (a single channel or luminance weights), by regression.
3. Verify the mapping on every slice with a cheap test (downsampled NCC per slice). Output
   `<SUBJ>_cryo_slices.csv` (DU k, SOPInstanceUID, InstanceNumber, offsets, NCC) and the in-plane transform as JSON.

### C. RGB volume on the DU grid

1. With approval, download the matched full-colour instances (about 38 GB F, 14 GB M; check disk space first),
   streaming slice by slice.
2. Block-average each matched slice to the DU lattice, the same grid as the DU grayscale stack (decided; the
   IDC original resolution is too large): `<SUBJ>_cryo_rgb.nrrd`, about 3.1 GB F and 4.5 GB M uncompressed.
3. QC: the RGB converted with B's channel model against the DU stack (per-slice NCC, expected ~1); label
   overlay PNGs on RGB.

### D. DICOM

1. Secondary Capture, one instance per slice: Grayscale SC for the gray stack (8 bit) and RGB SC for the colour
   volume, as two series. Single-frame, because the multi-frame SC IODs have no per-frame position.
   Neither SC IOD carries geometry, so each instance adds FrameOfReferenceUID, ImagePositionPatient,
   ImageOrientationPatient, PixelSpacing and SliceThickness (a standard extended SOP class). Both series and
   the SEG share one **new** Frame of Reference, which nothing else in IDC uses. Each slice links back to its
   source XC instance (Source Image Sequence). Before converting everything, check that the series load as a volume in Slicer, that dcmqi accepts them as SEG references,
   and how the IDC viewer shows them.
2. SEG with dcmqi, referencing the grayscale (or RGB) series; review it with the `dicom-seg-review` skill.

### E. Then back to the cryosection ↔ CT relation

Label-free check of the per-part fit (mutual information of cryosection vs CT per part, and checkerboards at the
knee and ankle for Slicer). Then choose the transform and regenerate `19`–`21` on the CT grids.

## Decisions (2026-10-21)

* DICOM objects: Secondary Capture with geometry added (D.1).
* Frame of Reference: a new one for the cryosection stacks and their SEG.
* RGB grid: the DU grayscale grid.

## Open questions

* What geometry, if any, the IDC XC instances carry (B.1). It is used only to orient the stack;
  the Frame of Reference is new either way.
