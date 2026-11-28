# Visible Human in IDC: plan

This is the plan of record and the hand-off document. Findings and methods are in `REPORT.md`; the README
gives the overview. Start a new working session by reading "Where things stand" and "Next steps" below.

## Where things stand (2026-11-28)

The work was developed in a subfolder of a private scratch repository and moved here on 2026-11-28, with its
full git history (`git filter-repo --subdirectory-filter`). Commits before that date refer to paths under
`visible-human/`, and to their old commit hashes.

| Stream | State |
|---|---|
| Whole-body CT stitched from the IDC CT series (`01`–`08`) | done |
| BoneHub bone labels on the DU CT and IDC CT grids (`05`, `10`–`13`) | done |
| DU musculoskeletal labels: fetched, merged, coded, verified on the cryosection lattice (`14`–`17`) | done |
| DU labels → CT registration (`18`, `22`–`24`) | **paused**. The per-part label fit is best so far (Dice median 0.91 F / 0.93 M), but it still needs a label-free check |
| DU labels on the CT grids and their DICOM SEG inputs (`19`–`21`) | outputs are stale; regenerate after the registration is settled |
| Whole-body CT as DICOM: single-frame CT and Enhanced CT, coarse and fine grids (`25`–`29`) | **converted and validated; grid choice open** |

### Next steps, in order

1. **Choose the CT grid**, coarse (0.9375 mm) or fine (finest native spacing). The evidence is in REPORT.md,
   "Coarse or fine grid", and in `reports/ct_grid_crops_{VHP-F,VHP-M}.png`.
   * Coarse copies the trunk exactly (86 % of VHP-M slices, 50 % of VHP-F). It blurs the heads, and the VHP-F legs
     where the DU labels are.
   * Fine copies the heads exactly. It is 3.7× larger (3.2 GB per form) and blurs the native-0.9375 slices slightly.
2. **Delete the other grid's DICOM, commit, and regenerate the chosen grid**, so that `SoftwareVersions` names a
   real commit. The current files say `3e815a6-dirty`, a hash from the old repository.
   * For the fine grid, check that `work/ctdicom/<SUBJ>_fine_ct.nrrd` exists, or run `25` first (about 2–5 min).
   * Then run `26` sf and mf, `27 --validate`, and `29` in Slicer.
   * When this repository has its public URL, set `MANUFACTURER` in `26_ct_to_dicom.py` to it.
3. **OHIF check**, not done yet: both forms, including MPR. Use https://viewer.ohif.org/local (files stay in the
   browser). Uploading to a test DICOMweb store for the IDC viewer is a separate decision.
4. **Values to review once more before publishing:**
   * Manufacturer and model;
   * SeriesDescription; SeriesNumber 1001/1002 for coarse and 1003/1004 for fine (single-frame/multi-frame);
   * the UID root, which is pydicom's `1.2.826.0.1.3680043.8.498`;
   * the Clinical Trial Subject values (sponsor, protocol ID and name);
   * PatientPosition HFS.
5. **SEGs on the chosen grid:**
   * BoneHub bones: `work/bones/<SUBJ>_bones_idc.seg.nrrd` is already on the coarse grid. For the fine grid, map
     the labels again as `12_seg_to_idc_grid.py` does.
   * DU musculoskeletal labels: after the registration (E below).
   * Encode with dcmqi or highdicom, reference the chosen series, and review with the `dicom-seg-review` skill.
   * Any SEG lattice needs Columns × Rows a multiple of 8, so that BINARY frames start on byte boundaries. Both
     CT grids meet this. The VHP-F cryosection lattice (666 × 434) does not; see A.4.
6. **Cryosection stages A–D, then E** (below).
7. **Publication:**
   * Zenodo: concept DOI `10.5281/zenodo.24544425`, reserved; it is already written into every instance.
   * IDC submission.
   * Release this repository together with the data.
8. **Smaller items:**
   * `data/ct_headers.pkl` is a pandas pickle. For a public repository, CSV or Parquet is safer, because
     loading a pickle can execute code.
   * Optionally report the Slicer multi-frame ordering issue (below) to the Slicer project.
   * The article number of Andreassen et al. 2023 is inconsistent: REPORT.md says *Sci Data* 10:12, while the
     SEG citation in `21_dcmqi_inputs.py` says 10, 34. Check it against doi:10.1038/s41597-022-01905-2 before it
     goes into any DICOM.

### Working notes for continuing

* **Environment:** `python3.14 -m venv .venv && .venv/bin/pip install -r requirements.txt`. The requirements
  include `dicom3tools`, so `dciodvfy` and `dcentvfy` are in `.venv/bin`.
  * `14_du_fetch.py` also needs Google Chrome; it opens a visible Chrome window.
  * Run scripts with `.venv/bin/python -I scripts/<n>_....py` from the repository root.
* **Local data:** `work/` is not in git; about 27 GB on 2026-11-28. Every part is reproducible with the commands
  in REPORT.md.
  * `dicom/`: the IDC CT series (2.0 GB). `series/`: per-series volumes (2.0 GB). `out/`: the 04 stitch.
  * `hf/`, `hf_image/`: BoneHub. `bones/`: merged and mapped bone labels.
  * `du/`, `msk/`: DU labels and the cryosection scan.
  * `ctdicom/`: grid volumes, per-slice tables and the DICOM outputs (18 GB), with logs in `ctdicom/logs/`.
    The raw grid volumes of both grids are there as of 2026-11-28 (fine 3.2 GB each); delete the fine ones if
    disk is short, and rebuild them with `25`.
* **Conventions:**
  * Work in stages of under 30 minutes, with a short report after each.
  * Run one subject at a time. Full-resolution label volumes take about 9 GB per process, and the fine-grid
    multi-frame QC peaks at 14 GB.
  * Ask before any download over a few GB.
  * The working disk was 95–98 % full: check `df` before large outputs, and stop below 15 GB free.
* **Slicer checks:** `29_slicer_check.py` drives a running Slicer through the slicer-skill MCP server. The user
  starts that server in Slicer; never take over a Slicer session without asking. The script imports series
  into Slicer's current DICOM database by reference, and removes the volumes it loads.

## Whole-body CT as DICOM (since 2026-11-25)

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

1. **Done.** Setup: highdicom and dicom3tools in `.venv`. This was done on a branch of the old repository; the
   work moved here on 2026-11-28.
2. **Done.** `25_ct_grid.py`: build both grids per subject, one subject at a time, plus a per-slice provenance CSV.
   QC: native-spacing slices are bit-identical to the source.

   | | Coarse 0.9375 | Fine |
   |---|---|---|
   | VHP-F | 518 × 516 × 1734; 864 exact copies | 0.488281 mm, 996 × 992 × 1734; 209 exact |
   | VHP-M | 522 × 552 × 1877; 1622 exact | 0.527344 mm, 929 × 984 × 1877; 231 exact |

   Columns × Rows is a multiple of 8 on every grid, so that BINARY SEG frames start on byte boundaries
   (REPORT.md, "What is produced"). The fine grids got 1 (F) and 2 (M) rows at the posterior edge for this on
   2026-11-28; they were 996 × 991 and 929 × 982 before.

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
4. **Done.** `26_ct_to_dicom.py`, Enhanced CT, on the same crops (F coarse and fine, 970–999 and 200–239).
   * dciodvfy `-new` is clean.
   * dcentvfy with the sources gives only the Patient-level Clinical Trial warnings.
   * `27_ct_dicom_qc.py`: highdicom `get_volume()` and SimpleITK/GDCM both read the voxels and affine exactly,
     including frame order and z direction −1. Every per-frame source reference is correct.

   Layout:
   * Shared functional groups: Pixel Measures, Plane Orientation, Pixel Value Transformation (HU), Frame
     VOI LUT, Frame Anatomy (SCT 38266002, laterality U), CT Exposure, and Irradiation Event Identification
     when the frames are from one series.
   * Per frame: Frame Content (Stack ID and In-Stack Position as dimensions), Plane Position, Derivation
     Image, and CT Image Frame Type. Value 4 is `NONE` for exact copies and `RESAMPLED` otherwise; the
     image-level Image Type is `MIXED` where frames differ.
   * The source instances are listed in `SourceImageEvidenceSequence`. The optional Common Instance
     Reference module is left out of mf, because it would repeat that sequence and highdicom warns about duplicates.
   * CT X-Ray Details and CT Reconstruction are left out. They need Type 1C values the 1993 headers lack
     (FocalSpots, FilterMaterial, ReconstructionAlgorithm and others). KVP and the kernel are therefore in
     the single-frame form only.
   * No IrradiationEventUID was recorded in 1993, so one is generated per source series.
5. Viewer check. **Slicer: done, and it found a Slicer limitation; see the next section. OHIF: not yet.**
6. **Done.** Full conversion: both grids, both forms, F then M (logs in `work/ctdicom/logs/`).
   * All 8 series pass `27_ct_dicom_qc.py --validate`:
     * readback (SimpleITK; highdicom for mf) equals the grid volume voxel for voxel, with matching geometry;
     * every source reference is correct;
     * dciodvfy `-new` gives 0 errors and 0 warnings on every instance;
     * dcentvfy, run with the IDC sources, gives 0 errors, plus the 7 Patient-level Clinical Trial warnings per instance.
   * Sizes: coarse 0.87 GB (F) and 1.01 GB (M) per form; fine 3.19 GB per form.
   * Each run takes 1–5 min; peak memory is 14 GB (fine mf QC).
   * The Enhanced CT files were regenerated with ascending-z frame order on 2026-11-27, with new mf UIDs.
   * The fine grids were rebuilt on 2026-11-28 with Columns × Rows a multiple of 8 (996 × 992 F, 929 × 984 M),
     and both fine forms rewritten with new UIDs (`GRID_UID` in `26`). All checks pass again, including the new
     frame-size check in `27`; `reports/ct_grid_eval.csv` is unchanged (log: `work/ctdicom/logs/fine_rows8.log`).
     `29` in Slicer 5.12.4: all four fine series load at 996 × 992 × 1734 and 929 × 984 × 1877 with no parent
     transform, and 100 % of the sampled voxels match (log: `work/ctdicom/logs/slicer_fine_rows8.log`).
7. **Evaluation done; decision open.** `28_ct_grid_eval.py` writes `reports/ct_grid_eval.csv` and
   `reports/ct_grid_crops_<SUBJ>.png`. Round-trip RMSE against the source slices:
   * coarse: about 33–36 HU for the heads (native 0.49 and 0.53 mm), 33 HU for the VHP-F legs (0.72 mm), and 0 where the
     native spacing is 0.9375;
   * fine: 0 for the heads, 17 HU for the VHP-F legs, and 15–29 HU (interpolation blur) for the native-0.9375 slices.

   The user chooses the grid; the other grid's DICOM is then deleted.
8. **Done.** REPORT.md section "Whole-body CT as DICOM", with reproduce commands. `29_slicer_check.py` makes the
   Slicer check reproducible.

### 3D Slicer reads a multi-frame file as if its frames run along the normal (2026-11-26)

In Slicer 5.12.4 the first Enhanced CT files showed the body upside down along the head–feet axis. Those files
stored the frames head first: frame 1 at the vertex, each next frame 1 mm lower, so the frames ran against the
normal (row × column direction, +z) of IOP (1,0,0,0,1,0). Slicer loaded the frames in stored order, put frame 1 at its
Plane Position, and stacked the rest along **+normal**, ignoring the per-frame Plane Position (Patient). So IJKToRAS
had +1 along z where the data needed −1.

* **Code path:** a single multi-frame file goes through `DICOMScalarVolumePlugin` and the single-file branch of
  `vtkITKArchetypeImageSeriesReader`, which is an ITK `ImageFileReader` with GDCMImageIO.
  `DICOMScalarVolumePlugin.AcquisitionModeling` notes that it does not handle "multiframe with per-frame positions".
* **Other readers:** highdicom 0.29 (`get_volume`, sorted by position) and SimpleITK 2.5.6 (pip) read either order
  correctly. Single-frame series are not affected, because Slicer sorts the files by position.
* **DICOM rules:** the standard leaves the frame order to the writer (PS3.3 C.7.6.17; In-Stack Position Number is only
  an ordinal, C.7.6.16.2.2.4). The head-first files were valid.
* **Workaround, now in `26_ct_to_dicom.py`:** frames are stored in ascending z (frame 1 = most inferior slice), with
  In-Stack Position = frame number. `27_ct_dicom_qc.py` checks that frame positions step +1 mm along the normal.
  The multi-frame series and instance UIDs changed with this layout; the single-frame series and the Frame of
  Reference did not.
* **Check in Slicer 5.12.4**, through the slicer-skill MCP server: each series is loaded from the DICOM database, then
  about 1800 voxels at known patient coordinates are compared with the grid volume. 100 % match for all four
  single-frame series, for the ascending-z test crop, and for all four regenerated Enhanced CT files.

## Cryosection-first (planned 2026-10-21; after the CT)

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
4. Frame size: VHP-F 666 × 434 has Columns × Rows = 4 (mod 8), so its BINARY SEG frames would start mid-byte.
   Add 2 rows (434 → 436) or 2 columns (666 → 668) of padding, the same to the gray stack, the RGB volume and
   the labels, before anything goes to DICOM. VHP-M 1360 × 843 is a multiple of 8 already.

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
