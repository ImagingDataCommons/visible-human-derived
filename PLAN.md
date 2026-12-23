# Visible Human in IDC: plan

This is the plan of record and the hand-off document. Findings and methods are in `REPORT.md`; the README
gives the overview. Start a new working session by reading "Where things stand" and "Next steps" below.

The dataset descriptor (preprint) that goes to Zenodo with the release has its own plan:
[paper/DESCRIPTOR_PLAN.md](paper/DESCRIPTOR_PLAN.md) (2026-12-11).

**Published (2026-12-19 check):** the 22 series are in IDC v26 (released 2026-12-04) as `vhp_wholebody_volumes`,
and the Zenodo record is live, [10.5281/zenodo.24544426](https://doi.org/10.5281/zenodo.24544426) (2026-12-17).
See item 8 of "Next steps". What remains before this repository goes public is listed there.

## Where things stand (2026-12-02)

**Repository name: `visible-human-derived`** (user, 2026-11-30). It replaces `visible-human-dicom`, because the
originals are already DICOM in IDC, and this repository will hold derived volumes and the segmentations.
* Updated so far: the README title, and `MANUFACTURER` in `26` and `34`.
* The text "(visible-human-derived 25_ct_grid.py)" in the CT derivation description of `26` is also new.
* The UID namespace labels (`visible-human-ct-dicom`, `visible-human-xc-dicom`) are kept, so UIDs do not
  change.
* The local folder is still `visible-human-dicom`. Renaming the folder is the user's step; Claude Code's project
  memory is keyed by the folder path.
* Remote: `origin` = https://github.com/ImagingDataCommons/visible-human-derived (private). It was created under
  `fedorov` on 2026-12-01 and transferred to the org on 2026-12-02, so org members can read it; the org gives
  members read access by default. GitHub redirects the old URL.
* The notes of the original IDC conversion are in
  https://github.com/ImagingDataCommons/NLM-Visible-Human-Project-DICOM-Conversion. See "Review of the IDC
  conversion notes" below.
* DICOM already written says Manufacturer `visible-human-dicom` until it is regenerated.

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
| Whole-body CT as DICOM: single-frame CT and Enhanced CT, coarse and fine grids (`25`–`29`) | **converted and validated; both grids are kept** (user, 2026-12-02); final regeneration pending |
| IDC cryosection (XC) headers, and matching the IDC slices to the DU cryosection stack (`30`–`32`) | **paused 2026-11-28**. VHP-M and VHP-F are mapped exactly; the VHP-F lower legs were resolved on 2026-11-30 by `39`: DU rotated that block by 1.56°. See "Cryosection-first", B |
| Downsampled colour cryosection volumes as DICOM, released with the CT (`33`–`35`) | **converted and validated (2026-11-28)**. Both subjects: 1 mm volume, sf and mf DICOM, all checks pass. Viewer checks and the final regeneration remain. See "Downsampled colour cryosections as DICOM" and REPORT.md "Colour cryosections as DICOM" |
| Realigned colour cryosections, new series 1103/1104 (`37`–`42`, `34`/`35 --aligned`) | **converted and validated (2026-11-30)**. Viewer checks and the final regeneration remain. Piecewise rigid: DU's VHP-F block transforms where DU has them, estimates from clean slices elsewhere. See "Realigned colour series" and REPORT.md "Realigned colour cryosections" |
| Review staging: all 16 series in a Google Cloud DICOM store, a public DICOMweb proxy, OHIF links and a review page (`review/`) | **set up 2026-12-01**. The review itself is pending. Every resource is listed in "Review staging" below |
| Colour cryosections shifted to the CT: series 1105/1106 and a Spatial Registration object, series 1107 (`43`–`45`) | **converted and validated 2026-12-01**, with z from the NLM numbering (decision A of "Review of the IDC conversion notes"). One translation per subject, checked in Slicer by the user (the free-z version, 0.9/2.1 mm away in z). Not yet in the review store. REPORT.md "Colour cryosections shifted to the CT" |

**Change of direction (2026-11-28).** The user postponed all work on the DU cryosection volume and the DU
segmentations: Cryosection-first A–E, the DU → CT registration, and the DU SEGs. The cryosection deliverable for
the first release is a downsampled colour volume per subject, made from the IDC full-colour series as they are
(no realignment), written as DICOM and released together with the whole-body CT.

### Next steps, in order

1. **CT grid: both are kept** (user, 2026-12-02).
   * Coarse, 0.9375 mm (series 1001/1002), copies the trunk exactly: 86 % of VHP-M slices, 50 % of VHP-F.
   * Fine, the finest native spacing (series 1003/1004), copies the heads exactly.
   * The two complement each other (REPORT.md, "Coarse or fine grid"), and share one Frame of Reference.
2. **Final regeneration: done 2026-12-02, from commit `73d0131`.** All 22 series (8 CT, 12 colour, 2 registration
   objects) were written and validated, with SoftwareVersions `73d0131` and Manufacturer `Imaging Data Commons`.
   * **Applied:** decisions B, C and D; the `25` grid volumes and the `33`/`41` colour volumes as before.
   * **How:** in four stages (CT and colour, per subject) by a driver that refused to start on a dirty tree.
     The validators wrote to a scratch folder, so the tree stayed clean, and their CSVs were then copied into
     `reports/`. Logs are in `work/final_logs/`.
   * **Result:** every check passes, with no validator errors (REPORT.md, "Final regeneration").
   * **Enhanced CT replaced, 2026-12-02:**
     * The four Enhanced CT files (1002/1004) were regenerated from `e43bd2a`, with new UIDs.
     * Their per-frame Derivation Image made the per-frame groups 1.7–1.9 MiB. Google's DICOMweb metadata drops
       sequences over ~1 MiB, so OHIF found no frame positions.
     * Derivation Image is now shared, and each frame has Frame Label `NLM image <n>`. `27` passes on all four,
       and checks every sequence is under 0.9 MiB.
     * Logs are in `work/final_logs_e43bd2a/`. REPORT.md, "Enhanced CT and Google's DICOMweb metadata limit".
   * **A release tag** goes on `e43bd2a` or later. It reproduces every file except the SoftwareVersions value
     (`73d0131`) of the 18 unchanged series.
   * **Not run:** the Slicer checks (`29` for the CT, `36` for the colour). `29` passed on the earlier files of
     the same geometry, and `36` still needs `--aligned`/`--shifted` support.
3. **OHIF check**, started 2026-12-02: both forms, including MPR. All 22 final series are in the review store, with
   one OHIF link per study on the review page (see "Review staging"). https://viewer.ohif.org/local, where files
   stay in the browser, remains an option for local files.
   * **Found and fixed:** 1002/1004 showed as "not a reconstructable 3D volume", because the store's metadata
     lacked their per-frame groups. They have been replaced (step 2), and the store now returns those groups.
   * **Still to do:** look at the replaced 1002/1004 in OHIF, including MPR, and at the other series.
4. **Values to review once more before publishing:**
   * Manufacturer: **`Imaging Data Commons`** (user, 2026-12-01), in `MANUFACTURER` of `26` and `34`, at the
     final regeneration. The written files say `idc-investigations` (coarse CT) or `visible-human-dicom`. The
     model is the script path (`MODEL`), and SoftwareVersions the commit;
   * SeriesDescription; SeriesNumber 1001/1002 for coarse and 1003/1004 for fine (single-frame/multi-frame);
   * the UID root, which is pydicom's `1.2.826.0.1.3680043.8.498`;
   * the Clinical Trial Subject values (sponsor, protocol ID and name);
   * PatientPosition HFS.
5. **Colour cryosections as DICOM** (sections below), independent of the CT grids.
   * **All three versions are released** (user, 2026-12-02): as acquired (1101/1102), realigned (1103/1104), and
     realigned and shifted to the CT (1105/1106), with the Spatial Registration object (1107).
   * Checks in 3D Slicer (`36_xc_slicer_check.py`, after the user starts the MCP server) and in OHIF. `36` needs
     `--aligned` and `--shifted` support for 1103–1106.
   * Before publishing, review:
     * the uncertainty statements (block boundaries about 1 px; VHP-M 2435 dy about ±1 px; the CT shift, up to
       6 mm (M) and 20 mm (F) by body region);
     * SeriesDescription of 1105/1106, "…, realigned to CT, …", shortened to fit 64 characters;
     * whether to do anything about the three photo-number cards in every VHP-F slice (REPORT.md, "What is
       produced"): cosmetic; the options are one photo per mm or masking the card.
   * Add 1105–1107 to the review store and page (PLAN "Review staging"), if wanted.
6. **SEGs on the CT grids:**
   * With both grids kept, ask whether a SEG goes on one grid or on both. All four CT series share one Frame of
     Reference, so a SEG on either grid overlays both.
   * BoneHub bones: `work/bones/<SUBJ>_bones_idc.seg.nrrd` is already on the coarse grid. For the fine grid, map
     the labels again as `12_seg_to_idc_grid.py` does.
   * Whether BoneHub SEGs go into the first release was not discussed on 2026-11-28; ask.
   * DU musculoskeletal labels: postponed (they need the registration, E below).
   * Encode with dcmqi or highdicom, reference the chosen series, and review with the `dicom-seg-review` skill.
   * Any SEG lattice needs Columns × Rows a multiple of 8, so that BINARY frames start on byte boundaries. Both
     CT grids meet this. The VHP-F cryosection lattice (666 × 434) does not; see A.4.
7. **Postponed:** Cryosection-first stages A–D, then E (below).
   * **Future (user, 2026-12-01): the VOXEL-MAN Segmented Internal Organs (SIO) as DICOM.**
     * **Source:** "Segmented Internal Organs of the Visible Human Male", Höhne, Pflesser, Pommert, Riemer,
       Schiemann, Schubert, Schumacher, Tiede. https://doi.org/10.5281/zenodo.15882019, CC BY 4.0, published
       2025-08-11.
     * **Contents** (from the record): a zip of 395 MB and `SIO Object Labels.xlsx`.
       * 774 positions, NLM mm 1256–2029 (the torso), 1 mm isotropic.
       * Each position has three TIFFs: the cryosection (24-bit RGB), the frozen CT (8-bit) and the labels
         (16-bit).
       * More than 200 labelled objects; some objects have more than one label number.
       * The record states that the cryosections were downscaled and aligned to the frozen CT, and that images
         with the same number are at the same position. Described in Höhne et al., *Methods Inf Med* 40(2):83–89,
         2001, https://doi.org/10.1055/s-0038-1634481, and Pommert et al., *Med Image Anal* 5(3):221–228, 2001,
         https://doi.org/10.1016/S1361-8415(01)00044-5.
     * **IDC's intent:** the record says IDC plans to harmonize and ingest it, next to IDC's Visible Human record
       (https://doi.org/10.5281/zenodo.12690049). Coordinate with that.
     * **Also seen:** `gs://af-visible-human-voxel-man/VOXEL-MAN/` (idc-external-031, 1.66 GB) holds
       `segmented-internal-organs/`, a `segmented-head-and-neck/` that is not in the Zenodo record, a README, an
       object list and a licence notice PDF. Not yet read.
     * **Questions to settle:**
       * which image the segmentation references: our VHP-M CT (the labels sit on a 1 mm grid aligned to the
         frozen CT, so mapping onto 1001–1004 needs only the in-plane relation of their CT to ours, with z from
         the NLM number), their own cryosection or CT images as new series, or our colour series 1103/1105;
       * the codes: SNOMED CT for more than 200 objects, as for the DU labels (`15_check_codes.py`);
       * the many-to-one label numbers.
     * **Also useful:** their aligned cryosection–CT pairs could check our rough CT shift over the VHP-M torso.
8. **Publication** (the CT and the downsampled colour cryosections together):
   * **Done (checked 2026-12-19).**
     * IDC v26, released 2026-12-04, holds the 22 series: 18,058 instances, 35.68 GB, `series_init_idc_version`
       26, `source_DOI` 10.5281/zenodo.24544425, licence CC BY 4.0. The other IDC series of the collection are
       unchanged.
     * idc-index 0.14.0 (data v26) finds them: a dry run of
       `download_from_selection(analysis_result_id="vhp_wholebody_volumes")` reports 35.68 GB, and the two REG
       series downloaded from IDC are byte-identical to `work/xcdicom/<SUBJ>/reg/`. The idc-index 0.13.4 pinned in
       `requirements.txt` has v25 data and does not find them.
     * Zenodo record 24544426, version DOI `10.5281/zenodo.24544426`, published 2026-12-17, under the concept
       DOI `10.5281/zenodo.24544425`, which every instance carries. Creator: A. Fedorov. CC BY 4.0, community
       `nci-idc`. Files: the IDC manifests `vhp_wholebody_volumes-idc_v26-dcf.dcf`, `-gcs.s5cmd` and `-aws.s5cmd`.
       Related identifiers: `isDerivedFrom` 10.5281/zenodo.12690049; cites Spitzer 1996, Andreassen 2023 and the
       IDC paper; references the DU dataset.
     * The README (shortened 2026-12-22) introduces the dataset: its series, a figure of how they relate to the
       IDC series, the download, the citation, and where the transformations are. The details are in REPORT.md,
       which now also holds the full "Where the transformations are" and "Prior work". `CITATION.cff` added.
   * **Before the repository goes public** (it is cited by the Zenodo record and the IDC description, and is still
     private):
     * The review copy: the proxy URL, store path, project ids and service account are in PLAN.md, REPORT.md and
       `review/`. Tear the review copy down (commands under "Review staging") or keep it, and decide whether to
       leave those details in the public text.
     * `idc-comet` is private, so its PR numbers in PLAN.md, REPORT.md and the descriptor do not resolve for
       readers.
     * `data/ct_headers.pkl` (item 9).
     * Merge PR #2 (`release-v26`: README, figure, CITATION.cff) into `main`, then `descriptor`; tag a release,
       and optionally archive it on Zenodo through the GitHub integration, which gives the code its own DOI
       (descriptor's "Code Availability" TODO).
   * Zenodo: concept DOI `10.5281/zenodo.24544425`, reserved; it is already written into every instance.
   * IDC submission: ImagingDataCommons/idc-comet#83 (2026-12-02), against `release/v26`. It adds the
     analysis result `vhp_wholebody_volumes` (`collections/analysis/vhp_wholebody_volumes.yaml`).
     * **Name** (user, 2026-12-02): VHP-WholeBody-Volumes, "VHP-WholeBody-Volumes: Reconstructed continuous
       whole-body CT and cryosection volumes for the NLM Visible Human Project collection". It replaced
       Visible-Human-Derived, because this analysis result holds none of the planned segmentations. The
       repository keeps its name. No DICOM header carries the collection name, so nothing was regenerated.
     * **Licence** (user, 2026-12-02): CC BY 4.0.
     * **Description** (user's review, 2026-12-02): written as content already in IDC; it cites this
       repository as reference [6]; `zenodo.manifests: []` makes the Zenodo description carry the IDC
       introduction and the Acknowledgments section with the IDC funding statement.
     * The submitter manifest is at `gs://vhp_wholebody_volumes/vhp_wholebody_volumes-v26.csv`
       (18058 additions), written by `47`.
     * **Staging bucket moved** (user, 2026-12-03): ETL stages from `idc-converted-data`, so the files were
       copied from `gs://visible-human-derived-review` (`idc-external-031`) to `gs://vhp_wholebody_volumes` in
       `idc-converted-data`, named after the collection id as the other buckets there are. Same 18059 objects,
       names and MD5s; the manifest's hash is unchanged. idc-comet's validator now checks the project of every
       manifest's bucket (rule 25, ImagingDataCommons/idc-comet#85).
     * Zenodo creators, citation, record ID and version DOI: confirmed in the published record (above).
     * This repository must be public when the analysis result is, since its description cites it.
   * Release this repository, `visible-human-derived`, together with the data.
9. **Smaller items:**
   * `data/ct_headers.pkl` is a pandas pickle. For a public repository, CSV or Parquet is safer, because
     loading a pickle can execute code.
   * Optionally report the Slicer multi-frame ordering issue (below) to the Slicer project.
   * The article number of Andreassen et al. 2023 is **10:34** (Sci Data 2023 Jan 18; PMC9849470, checked
     2026-11-28). Corrected in REPORT.md; `21_dcmqi_inputs.py` is right.

### Working notes for continuing

* **Environment:** `python3.14 -m venv .venv && .venv/bin/pip install -r requirements.txt`. The requirements
  include `dicom3tools`, so `dciodvfy` and `dcentvfy` are in `.venv/bin`.
  * `14_du_fetch.py` also needs Google Chrome; it opens a visible Chrome window.
  * Run scripts with `.venv/bin/python -I scripts/<n>_....py` from the repository root.
* **Local data:** `work/` is not in git; about 51 GB on 2026-11-30. Every part is reproducible with the commands
  in REPORT.md.
  * `dicom/`: the IDC CT series (2.0 GB). `series/`: per-series volumes (2.0 GB). `out/`: the 04 stitch.
  * `hf/`, `hf_image/`: BoneHub. `bones/`: merged and mapped bone labels.
  * `du/`, `msk/`: DU labels and the cryosection scan.
  * `cryo/` (0.94 GB):
    * `xc_headers.csv`: 14,124 rows, every IDC XC instance;
    * `sample/`: full-colour samples, 80 VHP-F and 39 VHP-M, plus 3 VHP-F film slices in `sample/VHP-F_film/`;
    * `<SUBJ>_xc_sample_match.csv`, `match_*.log`, `block_test.log`;
    * `qc/`: contact sheets and `orientation_check.png`.
  * `du/packages_<F|M>.txt`: the listings of DU's zip packages. `du/<F|M>/Aligned Cryosection-DICOM/` holds a
    few of DU's aligned DICOM slices. The full VHP-M package is in `~/Downloads/Aligned Cryosection-DICOM.zip`.
  * `cryo/` also holds, since 2026-11-30:
    * the realigned volumes `<SUBJ>_xc_rgb_1mm_aligned.{u8,json}` and `_aligned_slices.csv`;
    * DU's offsets `VHP-F_du_offsets.csv`;
    * the QC images in `qc/`.
  * `xcdicom/`: the colour DICOM, as acquired (`sf`, `mf`) and realigned (`sf_aligned`, `mf_aligned`), about
    11 GB.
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

## Colour cryosections shifted to the CT (2026-12-01)

Methods, numbers and validation are in REPORT.md, "Colour cryosections shifted to the CT". This section keeps
the decisions and how they were reached.

* **The request (user):** a very rough alignment of the body, so that users of the data can see CT and
  cryosection together, overlaid or side by side.
* **Options proposed and declined:**
  * One rigid transform per piece: the stretches of body that are one CT scan and one cryosection block,
    about 5–6 per subject. This would be needed for an accurate alignment, and is part of the postponed
    cryosection ↔ CT work (E below).
  * Putting the shifted series in the CT's Frame of Reference.
* **Decisions (user, 2026-12-01):**
  * a single transform per subject, translation only: no out-of-plane rotation;
  * the Frames of Reference kept separate;
  * new series for the shifted copies;
  * the transform saved as a Spatial Registration object;
  * the result checked in Slicer before any DICOM was made.
* **Choices made in the implementation (Claude, documented in REPORT.md):**
  * the realigned series (1103/1104) is the one shifted;
  * the coarse CT is the target, since both grids share one Frame of Reference;
  * mutual information on 4 mm block means;
  * series numbers 1105/1106/1107, with the registration object in the cryosection study;
  * three registration items: CT identity, 1103/1104 by −t, 1105/1106 identity.
* **The Slicer check (user, 2026-12-01):**
  * VHP-M "looks great".
  * VHP-F is not as good, and its quality varies along the body, which is expected. It is much better than
    before.
  * In VHP-F the photo-number cards of the three photos per mm show through each other. Explained in REPORT.md:
    the three photos are averaged, and the tissue is in register between them.
* **The rotation about the slice normal**, fitted only for comparison, came out at +0.6° for VHP-M and −1.6° for
  VHP-F. Its transform is saved as `work/xcct/<SUBJ>_xc_to_ct_inplane.tfm`, should it be wanted.

## Review of the IDC conversion notes (2026-12-01)

The user pointed to https://github.com/ImagingDataCommons/NLM-Visible-Human-Project-DICOM-Conversion: how the
originals were converted for IDC in 2023 (README, `vhp_f_fc.sh`, `vhp_f_70mm.sh`). It was read against this
repository's decisions.

* **Agrees, no change:**
  * the cryosection geometry: IOP (1,0,0, 0,−1,0), IPP (0, 0, −SliceLocation), PositionReferenceIndicator
    `VERTEX_IS_1001`, one Frame of Reference per series;
  * the VHP-F photos a, b and c at +0, +1/3 and +2/3 mm (our VHP-F slice sits at the middle photo);
  * CT window 40/400, BodyPartExamined WHOLEBODY;
  * a separate Frame of Reference for data not known to be registered (their 70 mm film; our 1103–1106).
  * The originals were neither interpolated nor registered. Ours are, as declared derived data.
* **Added to REPORT.md:**
  * the black photos are kerf-loss placeholders;
  * the cut surfaces of blocks 2 and 3 are not parallel;
  * the VHP-M CT slice 1260 is a copy of 1259, standing in for a lost slice;
  * the z of the CT shift agrees with the NLM numbering to 0.9 mm (M) and 2.1 mm (F).
* **Decided by the user on 2026-12-01: do A, B, C and D.** All four are implemented. A is applied; B, C and D
  apply to the series as they are regenerated. Details in REPORT.md.
  * **A. The z of the CT shift comes from the NLM numbering, not the fit.** Done.
    * t_z = −986.00 (M) and −963.33 (F), instead of the fitted −986.91 and −965.43. x and y were refitted with z
      fixed and moved by less than 0.06 mm.
    * The male technical report (Spitzer et al. 1996, https://doi.org/10.1136/jamia.1996.96236280) says the CT
      and anatomic slices were renumbered to correspond. For VHP-F this is
      assumed.
    * `43` was rerun, and 1105–1107 regenerated and revalidated.
  * **B. The SliceLocation of our CT is the NLM image number, not z.**
    * IDC's CT carries the NLM number, which "correspond[s] to the cryosections", and our colour series keep
      the NLM mm.
    * In `26`, checked by `27`, and tested on a VHP-M crop. The CT series in `work/ctdicom` and in the review
      store still carry z until the final regeneration.
  * **C. No SliceThickness in the colour series.**
    * IDC leaves it out for the photos ("theoretically zero, since these are photographs").
    * In `34`: empty in single-frame, absent from the multi-frame Pixel Measures; SpacingBetweenSlices stays 1.
      dciodvfy accepts both forms.
    * 1105/1106 have it. 1101–1104 still say 1 until the final regeneration.
  * **D. VHP-M CT NLM 1260 is noted as a copy of 1259.**
    * The pixels are kept, as IDC did. `26` writes a sentence in ImageComments (single-frame) or in the frame's
      FrameComments (Enhanced CT); `vhp.DUPLICATE_CT_SLICES` lists the slice; `27` checks it.
    * Tested on a VHP-M crop. In the full series from the final regeneration.
* **Still open:**
  * **E. For consideration only:** IDC kept the colour images uncompressed. Its notes give about 2:1 for
    reversible JPEG 2000, without changing SOP Instance UIDs. The same holds for ours (1.4–1.6 GB per series).
    This is consistent with Thoma GR, Long LR, *IEEE MultiMedia* 4(2):36–45, 1997,
    https://doi.org/10.1109/93.591160, cited there.

## Review staging (2026-12-01)

All 22 final series are in a Google Cloud DICOM store for review: CT 1001–1004 and colour 1101–1107 of both
subjects, 35.7 GB, from the final regeneration (commit `73d0131`). Everything is in project `idc-external-031`,
region `us-central1`.

* **Refreshed 2026-12-02.**
  * The 16 series first staged on 2026-12-01 were deleted by DICOMweb DELETE. Each is a long-running operation,
    and the UIDs were unchanged.
  * Then all 22 folders were uploaded and imported (`review/upload_import.sh`).
* **Enhanced CT replaced later on 2026-12-02:**
  * the four files of `e43bd2a` (new UIDs) were uploaded over the old ones in the bucket and imported;
  * the old 1002/1004 series were then deleted from the store by DICOMweb DELETE;
  * the store's metadata of each new file has its per-frame groups.
* **Checked through the proxy:** the store holds exactly the 22 series, with full instance and frame counts, all
  stamped `73d0131` and `Imaging Data Commons`.
* **Checked against the local files:** every bucket folder is identical in object count and bytes, with no extra
  objects.
* **The review page** (version 7) lists all 22 series and has a "Download the files" section for the bucket. REPORT.md, "Review copy in Google Cloud", has the same locations with who can read each,
the checks, the retrieval speed, the viewer findings and the setup commands. This section adds what is needed to
operate it.

### Where everything is

| Resource | Location | Notes |
|---|---|---|
| Review page | https://claude.ai/artifact/MtDrf21eU6eSUDomz29dRd | Shared with anyone who has the link. Source: `review/index.html` |
| DICOM store | `projects/idc-external-031/locations/us-central1/datasets/visible-human-derived/dicomStores/review-2026-12` | `roles/healthcare.dicomViewer` for `allAuthenticatedUsers` (user, 2026-12-01) and for the proxy's service account |
| Healthcare dataset | `visible-human-derived` | Holds only this store |
| Staging bucket | `gs://vhp_wholebody_volumes`, in project `idc-converted-data` | IDC's staging for v26, and the same files the store was imported from: `ct/<SUBJ>/<coarse\|fine>/<sf\|mf>/` and `xc/<SUBJ>/<sf\|mf\|sf_aligned\|mf_aligned\|sf_shifted\|mf_shifted\|reg>/`. A copy (2026-12-03) of `gs://visible-human-derived-review` in `idc-external-031`, which the store was imported from and which still exists. `roles/storage.objectViewer` for the members of `idc-external-031` (owners, editors and viewers; read only), for the reviewer given access on 2026-12-02 (the review page tells others to ask), and for the Healthcare service agent `service-293449031882@gcp-sa-healthcare.iam.gserviceaccount.com` |
| Public DICOMweb root | https://us-central1-idc-external-031.cloudfunctions.net/visible_human_derived_proxy | Read-only, no sign-in, CORS open. Cloud Run function `visible_human_derived_proxy` (Cloud Run service `visible-human-derived-proxy`), deployed with `deploy.sh` of `~/github/gcp-dicomweb-proxy` |
| Proxy service account | `dwp-visible-human-derived-3a39@idc-external-031.iam.gserviceaccount.com` | Can only read the store |
| OHIF, one link per study | `https://viewers-sandbox-gha-testing.web.app/projects/idc-external-031/locations/us-central1/datasets/visible-human-derived/dicomStores/review-2026-12/study/<StudyInstanceUID>` | Any Google sign-in |
| Upload script | `review/upload_import.sh` | Uploads series folders to the bucket and imports each into the store |

The four studies are the IDC studies the series belong to:
* VHP-F CT `1.3.6.1.4.1.5962.1.2.370.1672334394.26545`;
* VHP-M CT `1.3.6.1.4.1.5962.1.2.32.1672334394.26545`;
* VHP-F colour `1.3.6.1.4.1.5962.1.2.0.1677425356.1733`;
* VHP-M colour `1.3.6.1.4.1.5962.1.2.0.1672334394.26545`.

The store holds only the derived series, not IDC's.

### Notes

* **Proxy timeout:** 3600 s, not `deploy.sh`'s 300 s.
  * Whole-series retrieval runs at about 4 MB/s, from the store directly as well, so a 3.4 GB fine series or
    multi-frame file takes about 15 minutes.
  * It was set with
    `gcloud run services update visible-human-derived-proxy --region us-central1 --project idc-external-031 --timeout 3600`.
  * Re-running `deploy.sh` resets it to 300 s; run the update again afterwards.
* **Public means public:** anyone with the proxy URL can read the store, and `idc-external-031` pays the egress.
* **SlicerRAD-IDC cannot show these series.** It reads image series only from IDC's S3 buckets (`?dicomweb=`
  adds SEGs only), has no RGB path, and holds the whole volume as a float32 GPU texture.
  * The user decided on 2026-12-01: no viewer changes for now. OHIF is the viewer for the store's series.
  * The SlicerRAD-IDC links on the page (https://fedorov.github.io/SlicerRAD-IDC/) open the IDC source CT of each
    study.
* **Checked on 2026-12-01:** see REPORT.md, "Review copy in Google Cloud". Not done: opening the OHIF links in a
  browser.
* **The review page:**
  * Its series table shows store status from `IN_STORE` in the page script.
  * To update it, publish `review/index.html` with Claude Code's Artifact tool, passing the page URL above and
    two figure files: `img/ct-grid-crops-vhp-f.png` from `reports/ct_grid_crops_VHP-F.png`, and
    `img/xc-realign-detail-vhp-m.png` from `reports/xc_realign_detail_VHP-M.png`.

### After the final regeneration

The regenerated files keep their UIDs, and the store keeps instances by UID. So either delete the old series
first (DICOMweb `DELETE .../dicomWeb/studies/<study>/series/<series>` with an access token), or import into a new
store and redeploy the proxy for it. Then run, for example:
```
review/upload_import.sh work/ctdicom/VHP-F/coarse/sf:ct/VHP-F/coarse work/xcdicom/VHP-M/sf_aligned:xc/VHP-M
```
Throughput on 2026-12-01: 4–8 MB/s for the single-frame folders and about 15 MB/s for the multi-frame files.

### To remove it all

```
gcloud functions delete visible_human_derived_proxy --region us-central1 --project idc-external-031
gcloud iam service-accounts delete dwp-visible-human-derived-3a39@idc-external-031.iam.gserviceaccount.com --project idc-external-031
gcloud healthcare datasets delete visible-human-derived --location us-central1 --project idc-external-031
gcloud storage rm -r gs://visible-human-derived-review   # the original staging bucket, copied to gs://vhp_wholebody_volumes
```
The review page is deleted separately, from claude.ai. `gs://vhp_wholebody_volumes` is IDC's staging for the
release, in `idc-converted-data`, and is not removed with the review copy.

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
* **Grids:** both are built and, after evaluation, both are kept (user, 2026-12-02):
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

## Downsampled colour cryosections as DICOM (planned 2026-11-28; next)

Goal: one downsampled RGB volume per subject, from the IDC "Fullcolor - direct digital" series (VHP-F 5186,
VHP-M 1878 instances), written as DICOM and released with the whole-body CT. The source slices are used as
they are: no realignment and nothing from DU.

### What is known (from `30`–`32`, 2026-11-28)

* **Source format:** SC Image Storage, Modality XC, RGB 2048 × 1216, Explicit VR Little Endian, PlanarConfiguration 1.
  * Pixel spacing is 0.3333 mm (F) and 0.33 mm (M).
  * Slice step is 0.3333 mm for F (three photos per mm, NLM names `avf<mm><a|b|c>.raw`) and 1 mm for M.
* **Gaps and bad slices:**
  * VHP-F has one gap: 2328c, 2329a and 2329b are missing.
  * IDC 1977.67 (InstanceNumber 19772) is all black.
  * DU blanked SL ≈ 1970.33–1978.33 and ≈ 2100, so there may be more bad images there. The downsampling run
    must detect black or bad slices, and the report must list them.
* **The black photos are black at NLM too (checked 2026-11-28).** NLM serves the originals as
  `https://data.lhncbc.nlm.nih.gov/public/Visible-Human/Female-Images/Fullcolor/fullbody/avf<mm><a|b|c>.raw.Z`
  (listing saved as `work/cryo/nlm_female_fullcolor_listing.csv`).
  * The NLM listing has exactly the 5186 files IDC has; the gap (2328c, 2329a, 2329b) is absent at NLM too.
  * 21 NLM files are 5454 bytes, the compressed size of an all-zero frame: avf1492b–avf1497b (16),
    avf1977c–avf1978b (3) and avf2329c–avf2330a (2). Decompressed, avf1977c and avf2329c are 7,471,104 zero bytes.
  * The NLM `avf1977b.raw` is byte-identical to the IDC PixelData of InstanceNumber 19771 (planar RGB).
  * So IDC reproduces NLM exactly, black frames included.
  * In the 1 mm VHP-F volume, mm 1493–1496 and 2329 are black slices that reference their black photos, and
    mm 1492, 1497, 1977, 1978, 2328 and 2330 average fewer than 3 photos.
  * VHP-M (`Male-Images/Fullcolor/fullbody/a_vm<mm>.raw.Z`, listing in
    `work/cryo/nlm_male_fullcolor_listing.csv`): the same 1878 files as IDC. 12 are 5454 bytes: a_vm2424–a_vm2435,
    12 consecutive mm in the lower legs. They are black slices in the VHP-M volume.
* **Orientation, checked anatomically on 2026-11-28** (`work/cryo/qc/orientation_check.png`, both subjects):
  * The spine is at the top of the image, the heart below it and right of centre, and the handwritten slice
    labels read normally.
  * So IOP (1,0,0, 0,−1,0) is correct: row direction toward patient left, column direction toward anterior,
    and the normal points inferior, toward the camera.
  * IPP is (0, 0, −SliceLocation) on every slice. With x = y = 0 everywhere, the source carries no in-plane
    alignment.
* **UIDs:**
  * Each XC series has its own Frame of Reference.
  * The XC studies are separate from the CT studies: F `1.3.6.1.4.1.5962.1.2.0.1677425356.1733`, M
    `1.3.6.1.4.1.5962.1.2.0.1672334394.26545`.
* **Known misalignment, copied as is into the release:**
  * VHP-F offsets change near SL 1970–1978 and at the gap (2329), and vary slice to slice in the lower legs
    (see B.2).
  * The VHP-M sections between 1570 and 2878 needed no correction for DU's crop; above 1570 they were not
    examined.
  * Say this in the report and the release notes.
* **Download:**
  * F 37.9 GB and M 13.7 GB, streamed: the source files are not kept.
  * The sample downloads ran at about 15 MB/s with 8 threads, so about 15 min for M and 45 min for F. Split F
    into runs under 30 min, and make the run resumable.
* **Disk:** 52 GB free on 2026-11-28.

### Decisions (user, 2026-11-28)

* **Resolution:** 1 mm, a 3 × 3 block average of the source pixels. The grid is 680 × 405: source columns
  0–2039 and rows 0–1214, dropping 8 columns and 1 row of camera frame at the right and bottom edges, so that
  Columns × Rows is a multiple of 8 for any later SEG. Pixel spacing is 1.0 mm (F) and 0.99 mm (M).
  * The output pixel (0, 0) is centred on source pixel (1, 1), so IPP = (+ps, −ps, z).
* **VHP-F z:** the photos of each NLM mm (a, b, c; SL = mm + j/3) are averaged into one slice at
  z = −(mm + 1/3). Black or missing photos are left out, and the count is recorded per slice. VHP-M:
  one slice per photo, at z = −SL.
* **DICOM:** both forms, single-frame SC Image and multi-frame True Color SC, as for the CT.
* **Frame of Reference and study:** the source XC series' own.
* **Field of view:** the full photographic field (my default, not asked).

### Open decisions (as proposed before the user chose; kept for the record)

1. **Resolution.**
   * Recommended: 1 mm, as a 3 × 3 block average, with VHP-F's three photos per mm combined into one slice.
     That gives 682 × 405 pixels × 1729 (F) or 1878 (M) slices × 3 bytes, about 1.4–1.6 GB per subject. It is
     comparable to the CT and fits one uncompressed multi-frame instance (under 2³² − 2 bytes).
   * Alternative: 0.67 mm (2 × 2), at 1.87 MB per slice: M 3.5 GB; F 3.2 GB at 1 mm z, or 9.7 GB with every
     photo.
2. **VHP-F z.** Either average the three photos of each mm (a box filter, consistent with the CT anti-alias
   prefilter), or keep one exact photo per mm.
   * Handle the gap: mm 2328 has a and b, and 2329 has only c.
   * Leave black or bad photos out of the average.
3. **DICOM form.**
   * Single-frame SC Image (`…7`), with the Image Plane module, Frame of Reference, and a Source Image
     Sequence per slice;
   * and/or multi-frame True Color SC (`…7.4`) with the Pixel Measures, Plane Position and Plane Orientation
     functional groups (PS3.3 2026d A.8.5.5). Per-frame source references cannot be expressed there, so all
     sources go in one image-level Source Image Sequence.
   * The CT has both forms; mirror that? The multi-frame form needs the Slicer frame-order check (store frames
     in ascending z; see the Slicer note above).
4. **Frame of Reference and study.** Recommended: reuse the source XC series' Frame of Reference (nothing is
   registered, so the coordinates are the same) and put the series in the source XC study. The alternative
   is a new Frame of Reference.
5. **Other attributes, as for the CT in `26`:**
   * Modality XC, ImageType `DERIVED\SECONDARY`, and a Derivation Description naming the block factor;
   * the DOI in `OtherClinicalTrialProtocolIDsSequence`, and the Clinical Trial Subject values;
   * new SeriesNumbers.
6. **Field of view.** Recommended: keep the full photographic field, including the gray scale and the label
   tag. Cropping to the ice block would roughly halve the size.

### Progress (2026-11-28)

* **`33_xc_downsample.py`, `34_xc_to_dicom.py` and `35_xc_dicom_qc.py` are written.** The test crops (VHP-F
  974–979 and 1326–1329, with black photos and an all-black mm) pass.
* **VHP-M is done:**
  * the volume took 15.7 min and 13.7 GB streamed;
  * all 39 sample slices equal a direct 3 × 3 mean;
  * the black slices are exactly the NLM 5454-byte photos;
  * sf (1.5 GB) and mf (1.4 GB) pass `35 --validate`: dciodvfy 0 errors and 0 warnings, and dcentvfy only
    the 7 Clinical Trial warnings.
* **VHP-F is done:**
  * the volume took 20.1 + 19.3 min and 38 GB streamed;
  * two complete mm triples equal a direct mean;
  * the 21 black photos left out are exactly the NLM 5454-byte files, and the black slices are mm 1493–1496
    and 2329;
  * sf and mf (1.3 GB each) pass `35 --validate`: dciodvfy 0 errors, with StudyDate and StudyTime empty as
    in the source, and dcentvfy only the Clinical Trial warnings.
* **Final regeneration done:** all four series were regenerated at commit `cf0168f` (2026-11-29), and all pass
  `35 --validate` again (logs in `work/xcdicom/logs/*_qc_final.log`). Series numbers are 1101 (sf) and 1102 (mf).
* **Still to do:**
  * Slicer check with `36_xc_slicer_check.py` (written, not yet run): ask the user to start the
    slicer-skill MCP server. The multi-frame frame order runs superior → inferior here, the opposite of the
    CT. Also watch whether Slicer loads the colour series as an RGB volume, a gray volume or an image sequence.
  * OHIF check (https://viewer.ohif.org/local), both forms.
  * Before publishing: the same review of values as for the CT (Manufacturer, SeriesDescription, UID root,
    Clinical Trial values), and `MANUFACTURER` in `34` set to `Imaging Data Commons`.
* **A fact for the multi-frame layout:** with IOP (1,0,0, 0,−1,0) the normal is (0,0,−1), so "along the
  normal" means frame 1 is the most superior slice. Storing frames in ascending z, as for the CT, would have
  shown upside down in Slicer.

### Realigned colour series (user request, 2026-11-29; survey, stage 1 and DU check done)

Goal: a separate, realigned series of the 1 mm colour stack, with the slices registered to remove offsets
between sections. It is a new series, in addition to the as-acquired one.

**Survey** (`37_xc_slice_shifts.py`; `reports/xc_slice_shifts_<SUBJ>.{csv,png}`): phase correlation of
neighbouring slices, on the tissue gradient and on the ice gradient.
* **Within a block, neighbours are aligned to a few hundredths of a pixel:** median |shift| 0.015–0.07 px of
  1 mm.
* **The running sums drift slowly,** by tens of px over hundreds of slices. That is mostly the anatomy
  changing shape, and the ice mask includes the body outline. Plain slice-to-slice registration would
  accumulate this drift and straighten the body falsely, so do not correct it.
* **VHP-M has discrete jumps**, the same in tissue and ice, i.e. the picture moved relative to the camera:
  * +3.0 px at SL 1230 and −3.9 at 1252, so slices 1231–1252 are displaced;
  * +4.3 at 1360 and −4.1 at 1390;
  * +4.1 at 1416, and +1.9 at 1729.

  At these jumps the NCC goes from 0.35–0.57 before the shift to 0.81–0.94 after. At SL 2016 the tissue match
  fails and the ice says (1.9, −1.1) px, probably a block boundary.
* **VHP-F has no such jumps inside blocks.** Its events are at block boundaries, where the tissue match
  fails: SL ≈ 1490–1492 (next to the black mm 1493–1496), 1977 (where DU's offset changed; the ice alone says
  (5, 17) px, but the ice is a different block there), and the gap at 2329 (pairs skipped there because of
  the black slice).
* **Both ends** (top of the head, feet) are noisy, because there is little anatomy there.
* **Slow bumps:** in VHP-F, 1230–1260 and 2240–2260 have dy of about −0.5 to −1 px per slice. They may be
  real slow motion or anatomy.

**Proposed approach: piecewise rigid, event-based** (to be approved):
1. **Detect events:** jumps, where |shift| > 1 px and NCC rises clearly after the shift; block boundaries,
   where the tissue match fails; and black or partial slices. The slices between two events form a rigid
   segment, which is not corrected inside, so the anatomy's own drift is kept.
2. **At each event,** estimate a 2D rigid transform (translation and rotation, ±3°) from a few good slices
   on each side, skipping black and partial slices. Use NCC of the tissue gradient.
3. **Chain the segments** to a reference segment (the largest, mid-body), so that every slice gets its
   segment's transform.
4. **Resample** each slice (bilinear, RGB) onto a 1 mm grid of the same size. Write it as a new series with a
   new Frame of Reference, because positions now differ from the source's. Put the per-slice transform in the
   derivation description, and add a registration derivation code.
5. **QC:**
   * NCC across each event, before and after;
   * coronal and sagittal reformats, before and after;
   * a checkerboard at each event;
   * an independent check against DU's VHP-F alignment. DU's crop moved by (−2, −3) DU px of 0.666 mm at
     SL ≈ 1970–1981, and its lower block (below 2329) is rotated by about 1° relative to the IDC photos.

**Not corrected:** slow drifts, rotation within a segment, and the noisy ends.

**Stage 1 result (2026-11-29, `38_xc_align.py`, rigid; `reports/xc_align_events_<SUBJ>.{csv,png}`):**
* **VHP-M jumps are solid.** They are pure shifts: +2.8 px at 1230, −3.8 at 1252, +4.4 at 1360, −4.4 at
  1390, +4.4 at 1416 and +1.7 at 1729. NCC on the nearest pair goes from 0.22–0.47 to 0.54–0.84.
  * Doubtful: −0.46° fitted at 1230, which persists until 1505, where +0.57° undoes it. Check whether it is
    real.
* **Block boundaries are not solved yet.** The first several slices of each new block are frosted or stained,
  and the last ones show mounting holes; the "clear" test (neighbour NCC ≥ 0.7) let such slices through.
  * VHP-F 1977: −11.5, −17.9 px, NCC ≈ 0. DU's crop offset changes at this boundary by (−2, −3) DU px of
    0.666 mm, i.e. about (−1.3, −2.0) mm, so the fit is wrong.
  * VHP-F 2329: −1.1°, about the size of DU's lower-block rotation, but NCC is unchanged (0.19).
  * VHP-F 1497 and VHP-M 1505, 2016 and 2435: small transforms, low NCC. The checkerboards look plausible
    for VHP-M.
* **A first version also fitted scale.** It gave 0.6–0.9 % from tapering anatomy, so scale is not fitted.
* **Options proposed to the user:**
  * (a) Improve the boundary fits: choose slices by an appearance test (frost: bright and unsaturated
    inside the body; stain: blue inside the body), use several slices 5–15 mm from the boundary on each
    side, use a lighting-robust similarity (tissue-class maps or mutual information), and validate against
    DU's F offsets.
  * (b) Take the VHP-F block offsets from DU's alignment, as found in B.2.
  * (c) Correct only the within-block jumps, and leave block boundaries as acquired.
* **The user chose to look further into (b)** (2026-11-30).

**Option (b): DU's VHP-F block transforms (2026-11-30).**

`39_xc_du_offsets.py` (16 min) registers every 1 mm VHP-F slice in DU's range (SL 1554–2730, 1169 slices)
to DU's aligned gray slice. For each slice it averages the DU slices of its non-black photos (DU k = 5192 − rank)
and maps them into the 1 mm grid with the upper-block crop (43, 197). It then fits a rigid transform, first
with a rotation grid and phase correlation, then by Powell on luma NCC every 10th slice, with and without
scale. Outputs: `work/cryo/VHP-F_du_offsets.csv`, `reports/xc_du_offsets_VHP-F.png`.

The model is our(p) = DU(R(−θ)(p − C − d) + C), with p = (row, column) in 1 mm px and C = (173, 353).

* **DU applied one rigid transform per block, and nothing per slice.** In each block the spread is about
  0.002 px and 0.003°, scale is 1.0000, and the luma NCC after the fit is 0.999.

  | DU block | SL | θ | dy, dx (1 mm px) |
  |---|---|---|---|
  | 0 | 1554.33–1970.33 (and our 1971–1977, which DU blanked) | 0 | 0, 0 |
  | 1 | 1978.33–2328.33 | 0.000° | −1.335, −2.000: exactly the (−2, −3) DU px crop change |
  | 2 | 2330.33–2730.33 | −1.560° | +0.606, −4.842 |

  * This corrects B.2: the lower block is the full-colour photos rotated by 1.56°, not the film. Its 0.91–0.94
    NCC and "jitter" in B.2 came from a model without rotation.
  * Block 2 relative to block 1 is θ −1.560°, (dy, dx) (+1.995, −2.879).
  * Within 1 mm, DU's frame equals our block 0 as acquired, which is also 38's VHP-F reference segment.
* **The boundaries are between mm 1977 and 1978, and at the black mm 2329.** The neighbour shifts of 37
  are near zero from 1970 to 1977, so 1971–1977 belong to block 0.
  * mm 1977 is the stained end of the old block; 1978–1979 are the frosted start of the new one; 1981 is clean.
  * mm 2328 has a damaged right leg; 2330–2331 are frosted; 2333 is clean.
  * Image: `work/cryo/qc/F_boundary_slices.png`.
* **What DU does not cover:**
  * the VHP-F boundary at 1497, because DU starts at SL 1554;
  * all of VHP-M, because DU's VHP-M stack is one constant crop (B.2). DU left the VHP-M jumps (e.g. 1729)
    uncorrected.
* **Independent check** (`40_xc_boundary_check.py`, 3 min; `reports/xc_boundary_check_VHP-F.csv`):
  * **Method:** rigid fits on the gradient NCC of clean slices 6–9 mm across each boundary, minus the
    anatomical change. That change is estimated from 12 within-block pairs at the same separations, through
    the origin.

    | Boundary | Source | θ | dy, dx (px) | NCC |
    |---|---|---|---|---|
    | 1977 | slices | +0.73° (sd 0.23) | −2.55, −0.97 (sd 0.12) | identity 0.21, DU 0.36, fit 0.39 |
    | 1977 | DU | 0 | −1.34, −2.00 | |
    | 2329 | slices | −1.59° (sd 0.23) | +2.93, −1.96 (sd 0.2) | identity 0.30, DU 0.49, fit 0.57 |
    | 2329 | DU | −1.56° | +2.00, −2.88 | |

  * **The two agree to about 1 px,** and to 0.03° for the 2329 rotation. That is about the uncertainty of
    the slice method: the anatomical change on the two sides of 2329 differs by about 0.8 px over 7 mm. The
    sd of the 1977 rotation reflects a dependence on separation (0.9–1.0° at 6–7 mm, 0.55° at 9 mm).
  * **Reformats** (scratch script; `work/cryo/qc/F_boundary_reformats.png`): DU's and the slice transforms
    both remove the clear 2329 step, e.g. the posterior skin edge at column 402. At 1977 the step is small,
    and the two cannot be told apart at 1 mm.
* **Conclusion:** DU's transforms are exact, citable and consistent with an independent estimate to about
  1 mm. The slice method of 40 also works where the slices are clean, so it can cover the boundaries DU
  does not.
* **Proposed for the realigned series** (to confirm with the user):
  * VHP-F: DU's transforms at 1977 and 2329. At 1497, the 40 method or as acquired.
  * VHP-M: the within-block jumps from 38. At the block boundaries 1505, 2016 and 2435, the 40 method or as
    acquired.
  * Record the source of each boundary transform in the series.
* **User decision (2026-11-30):** "use your clean-slice method, document everything". So: DU's transforms where
  DU has them (VHP-F 1977, 2329), and the clean-slice method everywhere else. Scale is never fitted or changed
  (user, same day: "there should be no plausible reason to rescale").

**Stages of the realigned series (2026-11-30):**
1. Estimate every event: `40_xc_boundaries.py` (was `40_xc_boundary_check.py`).
2. Resample: `41_xc_realign.py`.
3. DICOM: `34_xc_to_dicom.py --aligned`, series 1103/1104, new Frame of Reference. Validate with 35.
4. Document in PLAN, REPORT and README.

**Stage 1: `40_xc_boundaries.py <SUBJ>`** (F 5 min, M 12 min). Outputs: `reports/xc_boundaries_<SUBJ>.csv`
(one row per event) and `reports/xc_boundary_pairs_<SUBJ>.csv` (every pair fit).
* **Events and clean ranges** (chosen by eye; images `work/cryo/qc/uncovered_boundary_slices.png`,
  `F1497_edges.png`, `F_boundary_slices.png`):

  | Event | What is there | Clean A | Clean B |
  |---|---|---|---|
  | VHP-F 1496\|1497 | holes from 1489, black 1493–1496, frost 1497–1499 | ≤1488 | ≥1500 |
  | VHP-F 1977\|1978 | stain at 1977, frost 1978–1980 | ≤1975 | ≥1981 |
  | VHP-F 2328\|2330 | damage at 2327–2328, black 2329, frost 2330–2332 | ≤2326 | ≥2333 |
  | VHP-M 1505\|1506 | stain at 1505, frost 1506–1507 | ≤1504 | ≥1508 |
  | VHP-M 2016\|2017 | dark or frosted 2017–2021 | ≤2016 | ≥2022 |
  | VHP-M 2435\|2436 | black 2424–2435, a new mount | ≤2423 | ≥2437 |

  The VHP-M jumps (1230, 1252, 1360, 1390, 1416, 1729) have clean neighbours.
* **Method** (final, after the fix below):
  * Pairs across each event come from the 3 nearest clean slices on each side: all 9 at a block boundary,
    and at a jump only the 6 that are at most 3 mm apart.
  * Pairs at the same separations inside the clean ranges measure the anatomy's own change: 4 per
    separation at a block boundary, 2 at a jump.
  * The anatomy rate is the median of the per-pair rates (parameter / separation). It is removed from each
    pair: S_pair = S_anatomy S_event.
  * The event transform is the median over the pairs across the event.
  * The rotation centre C is (173, 353) for VHP-F (DU's footprint centre) and the grid centre (202, 339.5)
    for VHP-M.
* **The fix (user approved, 2026-11-30).** The first run used 9 pairs at every event and a rate fitted
  through the origin.
  * At the 1230 jump (neck) that gave +1.08° (sd 0.89), dx +3.77 (sd 0.62). The neck changes fast: the
    gradient NCC of within-block pairs drops from 0.78 at 1 mm to 0.31 at 5 mm, the fits 4–5 mm apart were
    unreliable (rotations of −1.7° and −2.6°), and they corrupted the rate (−0.235° per mm).
  * After the fix, the trunk jumps and the block boundaries changed by less than about 0.2 px, except dy at
    2435 (below).
* **VHP-F:** θ, dy, dx; sd over the pairs in brackets.

  | Event | Slices | DU | Used |
  |---|---|---|---|
  | 1496\|1497 | −0.28° (0.19), +0.17 (0.24), −1.10 (0.41); NCC 0.33 → 0.40 | outside DU | slices |
  | 1977\|1978 | +0.50° (0.25), −2.62 (0.27), −0.93 (0.13); NCC 0.20 → 0.38 | 0, −1.335, −2.000; NCC 0.35 | DU |
  | 2328\|2330 | −1.53° (0.11), +3.08 (0.18), −1.86 (0.14); NCC 0.30 → 0.56 | −1.560, +1.995, −2.879; NCC 0.48 | DU |

* **VHP-M** (all from slices):

  | Event | θ | dy | dx | NCC |
  |---|---|---|---|---|
  | 1230\|1231 jump | +0.51° (0.30) | −0.00 (0.12) | +3.35 (0.26) | 0.26 → 0.56 |
  | 1252\|1253 jump | −0.29° (0.32) | +0.08 (0.06) | −3.75 (0.14) | 0.26 → 0.57 |
  | 1360\|1361 jump | −0.04° (0.008) | +0.69 (0.13) | +4.41 (0.02) | 0.29 → 0.65 |
  | 1390\|1391 jump | −0.01° (0.007) | −0.58 (0.26) | −4.06 (0.05) | 0.30 → 0.69 |
  | 1416\|1417 jump | −0.01° (0.004) | +0.09 (0.07) | +4.04 (0.06) | 0.26 → 0.68 |
  | 1505\|1506 block | −0.02° (0.19) | −0.57 (0.10) | −0.02 (0.54) | 0.36 → 0.40 |
  | 1729\|1730 jump | +0.04° (0.12) | +0.09 (0.09) | +1.88 (0.03) | 0.47 → 0.72 |
  | 2016\|2017 block | +0.15° (0.14) | −0.61 (0.12) | +0.13 (0.14) | 0.53 → 0.58 |
  | 2435\|2436 block | −0.20° (0.02) | +0.78 (0.31) | −0.81 (0.06) | 0.48 → 0.57 |

  * **Jumps:** the trunk jumps are rotation-free shifts, determined to a few hundredths of a px. In the neck
    (1230, 1252), rotation stays uncertain (sd 0.3°); the net rotation of segment 1231–1252 is +0.33°.
  * **1505:** stage 1 of 38 fitted +0.57° here, which seemed to undo −0.5° at 1230. With clean slices,
    1505 has no rotation.
  * **Uncertainty at 2435:** the 12 black slices plus frost put the clean slices 14–18 mm apart, and the
    anatomy changes at different rates on the two sides. The first run (rate fitted through the origin) gave
    dy +1.80; the median rate gives +0.78; the rate of either side alone would give about +0.65 or +2.9.
    Treat dy at 2435 as uncertain by about ±1 px.
* **Overall uncertainty:**
  * jumps: about 0.1 px (trunk) to 0.3 px and 0.3° (neck);
  * block boundaries from slices: about 0.5–1 px and 0.2°;
  * DU's transforms: consistent with the slices to about 1 px.

**Stage 2: `41_xc_realign.py`** (2 min per subject).
* Outputs: `work/cryo/<SUBJ>_xc_rgb_1mm_aligned.{u8,json}`, `_aligned_slices.csv` (per-slice segment and
  transform), `reports/xc_realign_<SUBJ>.{csv,png}`.
* `42_xc_realign_detail.py` makes `reports/xc_realign_detail_<SUBJ>.png`: zoomed reformats, as acquired and
  realigned.
* The reference is the segment holding the middle slice. For VHP-F that is mm 1497–1977, which is also DU's
  frame; for VHP-M it is mm 1730–2016.
* Each other segment is resampled bilinearly with one rigid transform (no scale). Pixels from outside the
  source image are 0.
* Segment transforms G (θ, dy, dx about C):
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
* Gradient NCC of the nearest clean pair across each event, as acquired → realigned:
  * VHP-F: 1497 0.39 → 0.42, 1977 0.30 → 0.41, 2329 0.35 → 0.59.
  * VHP-M jumps: 0.22–0.50 → 0.59–0.89.
  * VHP-M block boundaries: 1505 0.37 → 0.40, 2016 0.58 → 0.63, 2435 0.50 → 0.55.
* **Reformats:** in VHP-M the cervical and thoracic spine, broken into displaced pieces at 1230–1252 and
  1360–1416 as acquired, is continuous after realignment (`reports/xc_realign_detail_VHP-M.png`). The VHP-F
  2329 step is gone.

**Stage 3: DICOM.** `34_xc_to_dicom.py --aligned` writes series 1103 (sf) and 1104 (mf).
* **Frame of Reference:** a new one, shared by both forms. PositionReferenceIndicator is kept, because z is
  unchanged.
* **Grid:** the same as the as-acquired series.
* **Derivation:**
  * Codes: 113085 Spatial resampling, 113049 Pixel by pixel mean, and, on the slices that were moved,
    NCIt C192383 "Rigid Image Registration" (user, 2026-11-30).
    * CID 7203 has no rigid-registration code. The first version used DCM 125027 "Deformed for Registration",
      which says the image was deformed.
    * NCIt is a DICOM coding scheme, and CID 7203 is extensible. dciodvfy accepts the code with no message.
    * The files written on 2026-11-30 still carry 125027; the final regeneration replaces it.
  * The source photos are referenced as before. On moved slices, their items carry Spatial Locations
    Preserved NO.
* **Transforms in the files:** sf gives the segment and transform of each slice in DerivationDescription and
  ImageComments; mf lists every segment and the source of each event in ImageComments.
* **Checks:** `35_xc_dicom_qc.py --aligned` also checks the new Frame of Reference, the series number, and
  that C192383 and Spatial Locations Preserved NO appear exactly on the moved slices.
* **Tested on crops** (VHP-F slices 488–502, sf and mf): all checks pass. dciodvfy and dcentvfy show no
  errors, and the warnings are the same kinds as for 1101/1102. The as-acquired output of the changed 34 is
  identical to the released one, except UIDs and dates.
* **Full run (2026-11-30, about 25 min for all four):** everything is in `work/xcdicom/<SUBJ>/{sf,mf}_aligned/`,
  with logs in `work/xcdicom/logs/aligned_*`.
  * VHP-F: 1730 sf files, 1.3 GB, and an mf file of 1.3 GB; 1249 slices moved.
  * VHP-M: 1878 sf files, 1.5 GB, and an mf file of 1.4 GB; 1591 slices moved.
  * All four pass every check of `35 --aligned --validate`.
  * The validation counts are in `reports/xc_dicom_validation_<SUBJ>_<form>_aligned.csv`.
* **SoftwareVersions in these files reads `8e6e278-dirty`.** Only the documentation was edited during the run;
  the code was that commit's. After the run, 34 changed only the wording of the event source in the mf
  ImageComments, to avoid nested parentheses.
  * **Regenerate 1103/1104 in the final pass, together with 1101/1102.**
* **Still to do:** the Slicer check (`36` needs `--aligned` support), OHIF, and the review items in "Next steps" 5.

### Future task: the 70 mm film series (user, 2026-11-29)

Process the "70mm film - digitized" XC series the same way. They are:
* VHP-F: 5189 photos, 4096 × 3061, 0.144 mm, 195 GB. No gap: it has the 3 photos missing from the full-colour
  series.
* VHP-M: 1871 photos, 4096 × 2700, 0.144 mm, 62 GB. One 8 mm gap.

* **Grid:** a 7 × 7 block mean gives 1.008 mm, about 585 × 437 (F) and 585 × 385 (M); trim so that Columns ×
  Rows is a multiple of 8.
* **Code:** add `--film` to `33`–`35`, with new series numbers.
* **Time:** about 257 GB streamed, roughly 5 h at 15 MB/s, in resumable runs.
* **Check first:**
  * black frames;
  * orientation (the film matched DU with the same x flip as the full colour, so it probably has the same
    orientation);
  * pixel spacing: three film-to-DU fits gave 4.79 film pixels per 0.666 mm, i.e. about 0.139 mm, against
    the header's 0.144. Verify it against the full-colour photos before writing geometry.

### Stages (each under 30 min)

1. `33_xc_downsample.py`:
   * stream each instance (the request code of `31`) and block-average it;
   * write a per-subject volume, resumable (e.g. a `.npy` memmap plus a done-list), and a per-slice provenance
     CSV (output slice → source SOPInstanceUIDs, black or bad flags);
   * test it on the local sample.
2. Run VHP-M, then QC: comparison with the sample, a contact sheet, and the black-slice list.
3. Run VHP-F, in two runs.
4. `34_xc_to_dicom.py` writes the chosen forms. Validate with dciodvfy `-new`, dcentvfy against a sample of
   source instances, and a readback QC like `27`.
5. Viewer checks: Slicer (ask before driving it) and OHIF local.
6. REPORT.md section, PLAN.md update, commit.

## Cryosection-first (planned 2026-10-21; **postponed 2026-11-28**)

**Where to resume.** B.1 is done; B.2 is done for VHP-M and for VHP-F above SL 2328.33. The next step for
the VHP-F lower block, proposed on 2026-11-28 and not run, is this diagnostic:
* Download 8 consecutive full-colour slices and the matching 8 film slices around SL 2402 (about 0.4 GB).
* For each DU slice there, fit four models:
  * an affine to one IDC slice;
  * an affine to a blend of two adjacent IDC slices, in case DU resampled in z;
  * an affine to the film slice;
  * a smooth non-rigid warp.
* The model that reaches NCC ≈ 0.99 shows what DU did.
* Then register the whole block (about 1200 slices, 9 GB streamed).
* Open question for the user: is NCC 0.95–0.97 (per-slice affine) good enough, or must the colour volume
  match DU's alignment exactly?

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

**B.1 done (2026-11-28).** `30_xc_headers.py` reads every XC header with a 16 KB range request (about 2 min for
all 14,124 instances) and writes `work/cryo/xc_headers.csv`. All four series are SC Image Storage,
Explicit VR Little Endian, RGB, uncompressed, one Frame of Reference per series.

| | Full colour | 70 mm film |
|---|---|---|
| VHP-F | 2048 × 1216, 0.3333 mm, slices 1001–2730.33 every 0.3333 mm (one gap of 1.33 mm), PlanarConfiguration 1 | 4096 × 3061, 0.144 mm |
| VHP-M | 2048 × 1216, **0.33 mm**, slices 1001–2878 every 1 mm, no gap, PlanarConfiguration 1 | 4096 × 2700, 0.144 mm, one gap of 8 mm |

* Geometry: IOP (1,0,0, 0,−1,0), IPP (0, 0, −SliceLocation), PositionReferenceIndicator `VERTEX_IS_1001`.
  IPP x and y are 0 on every slice, so the IDC slices carry no in-plane alignment. DU calls its volume
  "Aligned Scans", so B.2 must allow a per-slice in-plane shift, not only one crop.
* The private element (0009,1001) holds the NLM source file name (e.g. `avf1865b.raw`, `a_vm1940.raw`).
* DU spacing differs slightly from IDC: VHP-M 0.33333 mm (IDC 0.33, 1 % larger), VHP-F 0.666 × 0.333
  (IDC 2 × 0.3333 and 0.3333). To decide which to state in the derived series.
* The DU READMEs and Slicer scenes say nothing about the slice range or the alignment.

**B.2 sample match (2026-11-28; in progress).** `31_xc_sample.py` downloaded every 100th (F) and 50th (M)
full-colour instance, 0.69 GB, to `work/cryo/sample/`. `32_xc_match.py` finds, per sampled slice, the DU slice,
flip and translation of best NCC (coarse at 2.7 mm, then at the DU resolution) and regresses DU on R, G, B.
Results in `work/cryo/<SUBJ>_xc_sample_match.csv`.

* **VHP-M: solved.** DU k = SliceLocation − 1570 (IDC 1570–2878 = DU 0–1308), no flip, the same integer crop
  on every slice: IDC rows 89–931, columns 329–1688 (1:1 pixels). NCC 0.998–0.999 (pelvis, thighs) and
  0.977–0.99 (lower legs, where DU set some dark areas to 0).
* **DU gray** ≈ Rec. 709 luma (≈ 0.21 R + 0.72 G + 0.07 B). It is not exact: the RMS difference is about 2
  levels. There is no JPEG block pattern and no sub-pixel shift, and smoothing does not explain it.
* **VHP-F, above the gap** (SL 1554.33–2328.33): DU k = 5192 − rank (rank = position in the IDC series,
  0-based), x flipped, 2 × 2 block average at phase (0, 0), NCC 0.99–0.998. The in-plane offset is
  piecewise constant: (y0, x0) = (43, 197) DU pixels down to SL 1967.67 and (41, 194) from SL 2001, so DU
  shifted pieces of the stack.
* **VHP-F, below the full-colour gap** (avf2328b → avf2329c; SL 2329.67–2730.33, the lower legs and feet, DU
  k ≈ 0–1300): NCC only 0.91–0.94, with varying sub-pixel phase and ±5 slices of jitter in k. The DU slices
  there are not 2 × 2 block averages of the full-colour slices. Hypotheses: DU registered this block
  (rotation, scale, sub-pixel), or used another source, e.g. the 70 mm film series, which has no gap.
* **VHP-F breaks, from a denser sample** (every 10th slice at ranks 2900–3000 and 3880–4030, 0.17 GB):
  * The offset changes inside a run of 25 slices that DU blanked: DU k 2260–2284, SL 1970.33–1978.33.
    IDC 1977.67 (InstanceNumber 19772) is all zero; 1971 and 1974.33 have content.
  * DU also blanked k 1894–1895 (SL ≈ 2100), k 1208–1209 (at the IDC gap) and k 0–6 (beyond the last IDC
    slice). There are 36 blank DU slices in all, and no duplicated ones.
  * The lower block starts exactly at the gap: SL 2327.67 matches at 0.991 and 2332 at 0.910.
* **Lower-block hypothesis test** (scratch script; log `work/cryo/block_test.log`; 3 film slices, 0.11 GB, in
  `work/cryo/sample/VHP-F_film/`). A per-slice 2D affine fit by NCC at SL 2402 / 2502 / 2602:
  * full colour: 0.971 / 0.944 / 0.961, rotation −1.2° / −0.6° / −0.8°, scale ≈ 2.01 and 1.99;
  * film: 0.981 / 0.979 / 0.956, at 4.79 film pixels per DU pixel.

  Neither reaches ~0.99, and the rotation differs per slice. DU's paper (Sci Data 10:34, Methods step 1)
  says only: "Offsets were created using original Cartesian coordinates of images from the original dataset,
  and manual/automatic alignment registration in non-aligning areas" (ScanIP S-2021.06), and "The Visible
  Human Female images contain some challenging offsets". Its Data Records list "Aligned Cryosection Images
  (DICOM)", which `14_du_fetch.py` has not looked at.
  * **Resolved 2026-11-30** (`39_xc_du_offsets.py`; see "Realigned colour series", option (b)). DU's lower
    block is the full-colour photos, rotated by −1.560° and shifted, one transform for the whole block. The
    NCC after the fit is 0.999. The affine fit above was imprecise, and the film hypothesis is ruled out.
* **DU packages listed (2026-11-28):** `14_du_fetch.py --list` writes `work/du/packages_<F|M>.txt`
  (zip directories only), and `--get S N REGEX` fetches any members.
  * Package 0, "Aligned Cryosection-DICOM": one file per DU slice (3533 F, 1309 M), SC, MONOCHROME2,
    JPEG 2000 lossless, written by GDCM/ITK. The headers are generic: no patient data, no
    ImagePositionPatient, SliceLocation = k × spacing, no source references.
  * The pixels equal the DU `*_Scan.nrrd` slices exactly (F k 7, 1207, 1210, 1211, 2259, 2285, 3532; M k 0,
    654, 1308). The README is the generic license text.
  * The user downloaded the M package to `~/Downloads/Aligned Cryosection-DICOM.zip`.
  * Package 2, "Aligned Scan Images-mat_tif" (F 1.54 GB, M 2.09 GB): `VHF_Scan_Data.mat` and `.tif`, sized like
    the gray volume. Not opened.
  * **DU published no aligned colour images, and no per-slice offsets** in these files.

**VHP-M crop ruled out (2026-11-28).** The VHP-M RGB volume (4.50 × 10⁹ bytes) cannot be cropped under the
2³² − 2 byte limit: the labels touch both x edges (top 156–180 slices) and the posterior y edge (top 342
slices). It needs an encapsulated transfer syntax or a split (D.1).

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

* ~~What geometry, if any, the IDC XC instances carry (B.1).~~ Answered: see B.1.
* Which in-plane spacing the derived cryosection series state for VHP-M, IDC's 0.33 mm or DU's 0.33333 mm.
