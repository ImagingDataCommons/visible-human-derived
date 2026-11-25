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
| Whole-body CT as DICOM, single-frame and Enhanced CT, on two grids (`25`–`27`) | **in progress** (since 2026-11-25) |

## Next: whole-body CT as DICOM (first, since 2026-11-25)

The stitched CT exists only as NIfTI. IDC publication, and SEGs that reference it, need it as DICOM.

### Decisions (2026-11-25)

* **Single-frame:** CT Image Storage (`1.2.840.10008.5.1.4.1.1.2`), ImageType `DERIVED\SECONDARY\AXIAL`;
  each slice has a Source Image Sequence entry for its IDC CT instance.
* **Multi-frame:** Enhanced CT Image Storage (`…1.2.1`), built with pydicom; each frame refers to its IDC
  instance through the per-frame Derivation Image macro. Not chosen:
  * Grayscale Byte SC: 8 bit, so it loses HU.
  * Grayscale Word SC: PS3.3 2026e A.8.4 allows only Pixel Measures, Plane Position and Plane Orientation, so
    frames cannot refer to their sources. Rescale Type's only defined term is `US`.
  * Legacy Converted Enhanced CT: A.70 converts Classic single-frame instances. Our frames are resampled and
    come from 2–3 series, so the conversion source could only be our own single-frame series.
* **Study:** the study of the first head-first series (VHP-F `…1.2.370…`, VHP-M `…1.2.32…`), with new
  series UIDs. Each subject gets one **new** Frame of Reference, shared by both grids, both forms and the SEGs later.
* **Grids:** both are built, and one is chosen after evaluation:
  * coarse: 0.9375 mm, the 04 stitch geometry;
  * finest per subject: F 0.488281, M 0.527344 mm.

  The current stitch copies the native-0.9375 slices exactly and downsamples the rest. That is F 870 of 1734,
  including 621 of the 749 thigh→toes slices (native 0.7227), and M 255 of 1877, the head. Both grids are
  resampled once from the source DICOM: Gaussian anti-alias prefilter (σ = (f−1)/2 source pixels) when
  downsampling, bilinear sampling, and rounding to int16.
* **Pixels:** int16, stored = HU + 1024, RescaleIntercept −1024 (as the source), uncompressed.
* **Dataset DOI**, as in IDC `rcc_aid`: `OtherClinicalTrialProtocolIDsSequence` with one item,
  `ClinicalTrialProtocolID` = `10.5281/zenodo.24544425` (the concept DOI, no `doi:` prefix) and
  `IssuerOfClinicalTrialProtocolID` = `DOI`. The source CT has no Clinical Trial attributes, so the module's
  required attributes are filled in:
  * Sponsor `National Library of Medicine`;
  * Protocol ID `NLM-Visible-Human-Project`;
  * Protocol name `NLM Visible Human Project`;
  * Subject ID = PatientID;
  * site ID and site name empty.

  The optional Clinical Trial Study and Series modules are left out. They would hold only empty values, and the
  Study-level ones would differ from the original instances of the same study. dcentvfy still warns that the
  Patient-level Clinical Trial attributes are absent from the original IDC instances; that cannot be avoided
  when the DOI is put where IDC puts it.

### Stages (each under 30 min)

1. **Done.** Setup: branch `visible-human-ct-dicom`; highdicom and dicom3tools in `.venv`.
2. **Done.** `25_ct_grid.py`: build both grids per subject, one subject at a time, plus a per-slice provenance CSV.
   QC: native-spacing slices are bit-identical to the source.

   | | Coarse 0.9375 | Fine |
   |---|---|---|
   | VHP-F | 518 × 516 × 1734; 864 exact copies | 0.488281 mm, 996 × 991 × 1734; 209 exact |
   | VHP-M | 522 × 552 × 1877; 1622 exact | 0.527344 mm, 929 × 982 × 1877; 231 exact |

   Exact copies have 0 pixel mismatches. Coarse equals the 04 stitch on every native slice. The 04 slices
   downsampled by up to 1.3× differ by about 0.5 HU on average (rounding instead of truncation). The head slices
   differ by 2.9 HU (F) and 1.6 HU (M) on average, from the anti-alias prefilter, which 04 lacked
   (`reports/ct_grid_build.csv`).
3. **Done.** `26_ct_to_dicom.py`, single-frame, on test crops: F coarse k 970–999 (the junction) and 200–239
   (two FOV changes), and F fine 200–239.
   * dciodvfy `-new` is clean on all 110 instances.
   * dcentvfy, run with the source files, resolves every reference. Its only messages are warnings that the
     Patient-level Clinical Trial attributes are absent from the originals.
   * `27_ct_dicom_qc.py` passes: SimpleITK readback equals the grid volume, and every source reference is correct.
4. `26_ct_to_dicom.py`, Enhanced CT, on the same crop: dciodvfy clean, readback with highdicom and SimpleITK.
5. Viewer check on the crop (user): Slicer 5.10 and OHIF local mode.
6. Full conversion: both grids, both forms, F then M. Watch disk space (about 27 GB; stop below 15 GB free).
7. `27_ct_dicom_qc.py` grid evaluation: size, the fraction of exact copies, round-trip error per FOV block, and
   crops. The user chooses the grid.
8. REPORT.md section and the reproduce commands.

## Then: cryosection-first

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

1. Secondary Capture, as two series: the gray stack (8 bit) and the colour volume. The current edition
   (PS3.3 2026d, A.8) gives both forms geometry in the standard IOD:
   * **Multi-frame**, one instance per volume. The Grayscale Byte SC (`1.2.840.10008.5.1.4.1.1.7.2`) and
     True Color SC (`…7.4`) IODs include Multi-frame Functional Groups (U). The functional group macros
     allowed (A.8.3.5, A.8.5.5) are Pixel Measures, Plane Position (Patient) and Plane Orientation (Patient),
     each required if any of the others is present. The Frame of Reference module is required when they are present.
   * **Single-frame**, one instance per slice: SC Image (`…7`) includes the Image Plane module (U). The
     Frame of Reference module is required if ImagePositionPatient or ImageOrientationPatient is present.

   Preferred: multi-frame, if Slicer, dcmqi/highdicom and the IDC viewer read the per-frame positions
   correctly; test on a small volume first. The fallback is single-frame. Uncompressed pixel data in one
   instance is limited to 2^32 − 2 bytes, so the VHP-M RGB volume (about 4.5 GB) needs an encapsulated transfer
   syntax, or a split into several instances. Both series and the SEG share one **new** Frame of
   Reference, which nothing else in IDC uses. Each frame or slice links back to its source XC instance (Source Image Sequence).
   No legacy converted enhanced IOD exists for SC or XC; PS3.4 2026d defines them only for CT (and CT For
   Processing), MR and PET.
2. SEG with dcmqi, referencing the grayscale (or RGB) series; review it with the `dicom-seg-review` skill.

### E. Then back to the cryosection ↔ CT relation

Label-free check of the per-part fit (mutual information of cryosection vs CT per part, and checkerboards at the
knee and ankle for Slicer). Then choose the transform and regenerate `19`–`21` on the CT grids.

## Decisions (2026-10-21)

* DICOM objects: Secondary Capture with geometry, multi-frame preferred if tools support it (D.1).
* Frame of Reference: a new one for the cryosection stacks and their SEG.
* RGB grid: the DU grayscale grid.

## Open questions

* What geometry, if any, the IDC XC instances carry (B.1). It is used only to orient the stack;
  the Frame of Reference is new either way.
