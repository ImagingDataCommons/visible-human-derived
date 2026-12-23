---
title: "VHP-WholeBody-Volumes: reconstructed continuous whole-body CT and colour cryosection volumes of the NLM Visible Human, in DICOM"
author:
  - name: Andrey Fedorov
    affiliation: "Brigham and Women's Hospital, Harvard Medical School, Boston, MA, USA"
    orcid: 0000-0003-4806-9413
    email: fedorov@bwh.harvard.edu
date: "Draft, 2026-12-11"
abstract: |
  The Visible Human Project of the U.S. National Library of Medicine (NLM) imaged a male and a female cadaver with
  CT and MR and then photographed them section by section. NCI Imaging Data Commons (IDC) distributes these images
  in DICOM, as they were acquired. There, the CT of each body is split into the two or three series in which it
  was scanned. The cryosection photographs are individual images, offset from one another where the camera
  picture moved and where the body was sawn into blocks. The CT and the cryosections share no coordinate system.
  VHP-WholeBody-Volumes adds 22 DICOM series, derived from the IDC images, to the IDC collection. For each subject
  it contains:
  a continuous whole-body CT, from the vertex to the toes, on two in-plane grids, each as single-frame CT Image and
  as Enhanced CT;
  colour cryosection volumes at about 1 mm, in three versions: as acquired, realigned piecewise rigidly between
  sections, and realigned and moved by one translation to lie near the CT;
  and a Spatial Registration object that relates the cryosection volumes to the CT.
  Every geometric step is a translation or an in-plane rigid transform. Each is stated in the DICOM headers and
  tabulated in the code repository, and every derived image references its source images. All instances pass
  validation with dicom3tools and are read back voxel for voxel.
  The series are available from IDC under CC BY 4.0, together with the code that made them. The code was written,
  and this descriptor drafted, by an AI coding assistant under the direction of the author; its role is
  described in this paper.
keywords: [Visible Human Project, DICOM, CT, cryosection, Imaging Data Commons, image registration, dataset]
lang: en-US
header-includes: |
  ```{=typst}
  #show figure.where(kind: table): set text(size: 8.5pt)
  #show table.cell: set par(justify: false)
  #show figure.caption: set align(left)
  #show <refs>: set par(spacing: 0.6em)
  #show <refs>: set block(spacing: 0.6em)
  #show <refs>: set text(size: 9.5pt)
  ```
---

<!--
Draft of the dataset descriptor. The plan of record is DESCRIPTOR_PLAN.md in this folder.
Every TODO: in this file must be resolved before the Zenodo deposit.
Numbers come from tables/ (made by scripts/49_descriptor_tables.py) or from REPORT.md and reports/; do not type a
number that a table can supply.
-->

# Background & Summary

The Visible Human Project of the U.S. National Library of Medicine (NLM) produced CT, MR and anatomic images of a
male and a female cadaver [@nlm_vhp; @spitzer1996; @ackerman1998; @spitzer1998]. Each body was scanned with CT,
frozen, sawn into blocks, and sectioned from head to toe. The exposed surface was photographed at every section:
every 1 mm for the male and every 0.33 mm for the female. For the male, the CT slices and the anatomic sections
were renumbered after alignment so that image n of each lies at the same level of the body [@spitzer1996]; for the
female the same correspondence is assumed. These data have been used widely in
anatomy teaching, visualization and image analysis [@ackerman1998], and several groups have built models on
them, among them
the segmented internal organs of the VOXEL-MAN project [@hohne2001; @pommert2001; @hohne2025sio] and the
lower-limb musculoskeletal models of the University of Denver [@andreassen2023; @du_vh_models].

NCI Imaging Data Commons (IDC) [@fedorov2021idc; @fedorov2023idc] holds the Visible Human images in DICOM in the
collection `nlm_visible_human_project` [@clunie2024vhp]. The conversion kept the images as they were acquired,
and its notes record how [@idc_vhp_conversion]. Three properties of that form limit its use as anatomy:

* **The CT is in pieces.** Each body was scanned head first down to the thighs, then turned around and scanned
  feet first. The male's ankles and feet were scanned in a later session. Each piece is a separate series with
  its own Frame of Reference. Within a series the reconstruction field of view changes by body region, and with
  it the pixel spacing (from 0.49 mm in the head to 0.94 mm in the trunk). No series shows the whole body.
* **The cryosections are not aligned.** Each photograph is a separate image placed by its section number only,
  with no in-plane alignment. At six places in the male stack the picture jumps by 2–4 mm. Where the body
  was sawn into blocks and remounted, the sections of the next block are shifted and rotated.
* **CT and cryosections have no common coordinates.** Their numbering puts them at corresponding levels, but in
  the DICOM they are about a metre apart.

VHP-WholeBody-Volumes, the dataset described here, adds 22 DICOM series to the IDC collection, 11 for each
subject. They are listed in Table 1.

* **Whole-body CT** (series 1001–1004): one volume from the vertex to the toes, stitched from the CT series
  in IDC. It is written on two in-plane grids, each as CT Image (one instance per slice) and as Enhanced CT (one
  multi-frame instance).
* **Colour cryosection volumes** at about 1 mm, made from the full-colour photographs in three versions: as
  acquired (series 1101/1102); realigned piecewise rigidly between sections (1103/1104); and realigned and
  moved by one translation to lie near the CT (1105/1106). Each version is written as Secondary Capture and as
  Multi-frame True Color Secondary Capture.
* **A Spatial Registration object** (series 1107) that relates the Frames of Reference of the realigned and the
  shifted cryosection volumes to that of the CT.

```{.include}
tables/series_inventory.md
```

The series are added to the IDC studies of their sources, so they appear beside the images they were made from.
Every derived image references its source images. Every geometric step is a translation or an in-plane rigid
transform, stated in the DICOM headers and tabulated in the code repository [@visible_human_derived], so the
derived volumes can be related to the original images, and the original images to each other. The volumes are
meant for viewing the whole body in standard DICOM viewers, for relating CT and anatomy, and as reference images
for segmentations encoded as DICOM SEG. Segmentations are not part of this release (see Usage Notes).

This work was done with an AI coding assistant, which wrote the code, ran the checks and drafted the
documentation under the author's direction. The section "Use of an AI coding assistant" describes what it did,
what the author did, and how the results were checked.

# Methods

All processing used the IDC data of release v25 (`idc-index-data` 25.0.5), read from IDC's public buckets with
idc-index 0.13.4 [@idc_index]. It was written in Python 3.14 with pydicom 3.0.2 [@mason2011pydicom;
@pydicom_software], highdicom 0.29.0 [@bridge2022highdicom; @highdicom_software], SimpleITK 2.5.6 [@lowekamp2013;
@yaniv2018; @simpleitk_software], NumPy 2.5.4 [@harris2020numpy; @numpy_software], SciPy 1.18.1
[@virtanen2020scipy; @scipy_software] and pandas 3.0.6 [@mckinney2010pandas; @pandas_software], and the figures
were drawn with Matplotlib 3.11.2 [@hunter2007matplotlib; @matplotlib_software]. The repository's
`requirements.txt` pins every package. The scripts are numbered in the order in which they run, and the
repository's REPORT.md gives the commands that reproduce each step [@visible_human_derived].

## Source data

**CT.** The CT series used are the complete 1 mm series of each subject (Table 2). For the female (VHP-F),
these are the two series of the fresh ("Normal") body. For the male (VHP-M), they are the three series of the
frozen body. The male's fresh-body CT has 3 mm and 5 mm slices over much of the body and a 425 mm gap at the
knees and lower legs, so it cannot make a complete body and is not used. In every series, SliceLocation holds
the NLM image number. It continues across the series of a subject, and within a series
ImagePositionPatient z equals a constant minus SliceLocation, exactly, so each series is a 1 mm axis from head
to foot. Every slice of the series used has SliceThickness 1.0 mm. Head slices have finer pixels because they
were reconstructed with a smaller field of view on the same 512 × 512 matrix, not because they are thinner. In
the VHP-M source, NLM image 1260 is a copy of image 1259, standing in for a lost slice [@idc_vhp_conversion].

| Subject | Body | Patient position | Slices | NLM images | Covers |
|---|---|---|--:|---|---|
| VHP-F | fresh, 1993-09-22 | head first, supine | 985 | 1001–1985 | vertex → proximal thigh |
| VHP-F | fresh, 1993-09-23 | feet first, supine | 749 | 1986–2734 | thigh → toes |
| VHP-M | frozen, 1993-08-29 | head first, supine | 844 | 1006–1849 | vertex → hips |
| VHP-M | frozen, 1993-08-29 | feet first, supine | 809 | 1850–2658 | thigh → ankle |
| VHP-M | frozen, 1993-10-14 | feet first, supine | 224 | 2659–2882 | ankle → toes |

Table: The IDC CT series stitched into the whole-body CT. Their SeriesInstanceUIDs are in the repository
(`scripts/vhp.py`, `reports/ct_stitch_<subject>.csv`). {#tbl:ct-sources}

**Cryosections.** The colour volumes are made from the IDC series "Fullcolor - direct digital": 5,186
photographs of VHP-F and 1,878 of VHP-M. Each is a 2048 × 1216 RGB image with pixels of 0.3333 mm (F) or
0.33 mm (M). VHP-F was photographed three times per millimetre and VHP-M once. Some photographs are black, all
zero: 21 of VHP-F and 12 of VHP-M, all at block boundaries. They are the placeholders by which NLM marked sections
lost to the saw's kerf [@spitzer1996]. A comparison with NLM's original files showed that IDC reproduces them: the
same files, the same missing photographs of VHP-F, the same black placeholders, and identical pixel data in the
file compared byte for byte.

## Whole-body CT

**Stitching.** The pieces of each subject are joined in the order of their NLM image numbers. Along the body
axis, the whole-body CT follows the numbering, 1 mm per image, with no resampling. In plane, each later piece
is placed by one integer-pixel translation, the shift that maximizes the cross-correlation between the last
slice of the upper piece and the first slice of the lower one. HU values are clipped to [−300, 1200] for this
match. The normalized cross-correlation (NCC) across the junction is 0.973 (VHP-F) and 0.965 (VHP-M thigh),
within the range of adjacent slices inside a series (0.97–0.99). This confirms both the contiguity and the
translation. Searching the first 40 slices of the lower piece, the first is the best match. The shifts are
small: (4, −6) pixels for VHP-F and (1, −3) for the VHP-M thigh. At the VHP-M ankle junction, scanned six weeks
after the rest, the shift is (39, −7) pixels; its 37 mm anteroposterior part equals the difference in table
height between the two sessions. There the match is flat over 0–2 mm of z, so the junction is taken as
contiguous by its numbering, which may be off by up to 2 mm. Mirroring the feet-first pieces lowers the NCC to
0.76–0.85, so no left–right flip is needed. No rotation or deformation is applied, although the body was
repositioned between scans. The whole-body CT uses the patient coordinates of the first head-first series. The
translation of every IDC series into it is tabulated in `reports/ct_stitch_<subject>.csv`.

**Grids.** The source pixel spacing varies from slice to slice, so the whole-body CT must be resampled in
plane onto one grid. Two grids are released, because each copies a different part of the body exactly:

* the coarse grid, 0.9375 mm, the coarsest native spacing (480 mm field of view), which copies most of the
  trunk;
* the fine grid, the finest native spacing of the subject: 0.488281 mm (VHP-F) or 0.527344 mm (VHP-M), which
  copies the head.

Both grids of a subject lie in the same patient space and share one Frame of Reference.

**Resampling.** Each source slice is resampled once, in plane only, from the IDC DICOM onto the grid. Where the
grid is coarser than the slice by a factor f > 1, the slice is first smoothed with a Gaussian of
σ = (f − 1)/2 source pixels. Sampling is bilinear, values are rounded to integers, and pixels outside the source
image are set to −1024 HU. Slices whose native spacing equals the grid's fall exactly on source pixels and are
copied unchanged. That is 864 of 1,734 slices (VHP-F) and 1,622 of 1,877 (VHP-M) on the coarse grid, and 209
and 231 on the fine grid. Slice k of every grid is the source slice with NLM image number n~0~ + k, so the
slices are 1 mm apart and 1 mm thick, as in the source. The fine grids were padded by 1 row (VHP-F) or 2 rows
(VHP-M) at the posterior edge, with the origin unchanged. This makes Columns × Rows a multiple of 8, so that
every frame of a future binary DICOM segmentation on these grids starts on a byte boundary. Frames that do not
have repeatedly been encoded or decoded incorrectly by software; one example is dcmqi [@dcmqi_issue341].

## Colour cryosection volumes

**Downsampling.** Each output pixel is the mean of a 3 × 3 block of source pixels, rounded to 8 bits per
channel. The volume therefore has pixels of 1.0 mm (VHP-F) or 0.99 mm (VHP-M), 680 × 405 per slice. Eight columns
and one row of the camera frame are dropped, so that Columns × Rows is a multiple of 8. The output pixel (0, 0)
is centred on source pixel (1, 1). Each VHP-M slice is one photograph. Each VHP-F slice is the mean of the three
photographs of one NLM millimetre, placed at the middle one; black placeholders are left out of the mean. Phase
correlation of the tissue showed no shift between the three photographs of a millimetre, so averaging them does
not blur the anatomy. It does superimpose the hand-placed number cards that appear in each photograph (see Usage
Notes). Slices whose photographs are all black stay black. The photographs were streamed from IDC's bucket and
not stored: 37.9 GB (F) and 13.7 GB (M).

**Version as acquired** (series 1101/1102). The volume keeps the study, Frame of Reference, orientation and
positions of the IDC photographs. Nothing has been moved, so it is in register with them.

## Realignment of the cryosection stacks

**Where the sections are offset.** Phase correlation of neighbouring slices, on the gradients of the tissue
and of the surrounding ice, shows two kinds of offsets.

* **Jumps:** in six places in VHP-M, the whole picture, tissue and ice together, moves by 2–4 pixels (about
  2–4 mm) between neighbours. These are at NLM mm 1230, 1252, 1360, 1390, 1416 and 1729.
* **Block boundaries:** three per subject, where the body was sawn into blocks and remounted. These are at
  VHP-F 1496|1497, 1977|1978 and 2328|2330, and VHP-M 1505|1506, 2016|2017 and 2435|2436. The last slices of a
  block are often stained or damaged, and the first slices of the next are frosted.

Within a block, neighbours agree to a median of 0.015–0.07 pixels. Their running sum drifts slowly over hundreds
of slices, which is mostly the anatomy changing shape. That drift is not corrected.

**Model.** The events split each stack into segments: 4 for VHP-F and 10 for VHP-M. Each segment gets one
in-plane rigid transform G, with aligned(p) = acquired(G p) for pixel p = (row, column). Within a segment
nothing changes, so the slow drift of the anatomy is kept. The segment holding the middle slice is the
reference and is copied unchanged. G is chained from the transform S across each event,
S(q) = R(θ)(q − C) + C + d, with scale fixed at 1: nothing in the acquisition changes the scale, and a fitted
scale picks up the tapering of the anatomy instead (0.6–0.9 %).

**Transforms from clean slices.** For each event, clean slices on each side were chosen by eye, avoiding the
stained, frosted and black ones. S was fitted for pairs of slices across the event: all 9 pairs of the three
nearest clean slices on each side at a block boundary, and the 6 pairs at most 3 mm apart at a jump. The fit
searches a grid of rotations with phase correlation, then refines it with Powell's method on the NCC of the
luma gradient inside the tissue. Clean slices at a block boundary are 6–18 mm apart, so the anatomy's own change
over that distance must be removed. It is measured from pairs at the same separations within the blocks, and its
median rate per millimetre is factored out of each pair. The event transform is the median over the pairs.

**The University of Denver block transforms.** For their musculoskeletal models, the University of Denver
aligned the VHP-F cryosections from NLM mm 1554 down [@andreassen2023; @du_vh_models]. Their transforms were
read off their aligned stack. Each 1 mm VHP-F slice in their range (1,169 slices) was
registered rigidly to the corresponding slice of their stack. Their alignment turned out to be one rigid
transform per block, with no per-slice correction: within a block the fitted transforms vary by about
0.002 pixels and 0.003°, the scale is 1.0000, and the NCC after the fit is 0.999. Their lower block is
rotated by 1.56°. The clean-slice estimates agree with their transforms to about 1 pixel, and the rotation to
0.03°. That is the uncertainty of the clean-slice method at a block boundary. Where their transforms exist
(VHP-F at 1977|1978 and 2328|2330), they are used; the clean-slice estimates are used elsewhere. Their stack
does not cover the boundary at 1496|1497, and they did not realign VHP-M.

**Resampling.** Each slice outside the reference segment is resampled bilinearly, per RGB channel, on the same
grid, with 0 outside the source image. Of the 1,730 VHP-F slices 1,249 are moved, and of the 1,878 VHP-M slices
1,591. The result is written as new series (1103/1104) with a new Frame of Reference, since positions within
the slices changed. The grid, and so the position of every slice along z, is unchanged. The transforms
across the events, and the gradient NCC across each event before and after, are given in Technical Validation.
The transform of every segment, as a matrix in pixel and in patient coordinates, is tabulated in
`reports/xc_realign_segments_<subject>.csv`.

## Shift of the cryosection volumes to the CT

The realigned volumes are about a metre away from the CT in patient coordinates. To view the two together, a
third version moves each realigned volume as a whole by one translation t per subject, with no rotation, so
that it lies near the CT of the same subject. This is a rough placement, not a registration of the anatomy; its
limits are discussed below and in Usage Notes.

* **z, from the numbering.** For the male, NLM renumbered the CT images and the anatomic sections so that image
  n of each lies at the same level [@spitzer1996]; for the female the same correspondence is assumed. The z component of t is therefore fixed by the numbers: −986.000 mm for
  VHP-M, and −963.333 mm for VHP-F, whose slices sit at the middle photograph of each millimetre. The same
  offset holds for every number that both stacks have.
* **x and y, by mutual information.** z is held fixed, and the realigned volume (as luma) is registered to the
  coarse CT, both reduced to block means of about 4 mm. The metric is Mattes mutual information [@mattes2003]:
  32 bins, 30 % random samples, and a mask of the CT body dilated by about 2 cm. The optimizer is regular-step
  gradient descent at 16, 8 and 4 mm, started from the median difference of the body centroids at matching
  numbers.

t is given to 0.01 mm: (336.59, −165.95, −986.00) mm for VHP-M and (358.54, −158.87, −963.33) mm for VHP-F, in
LPS patient coordinates, with p~cryosection~ = p~CT~ + t. A fit with z free came within 0.9 mm (VHP-M) and
2.1 mm (VHP-F) of the numbering. A rotation about the slice normal was fitted for comparison, +0.65° (VHP-M) and
−1.56° (VHP-F). It changed x and y by less than 0.3 mm and the metric by about 2 %, and is not used. One
translation cannot fit everywhere. The CT was scanned in 2–3 sessions with the body repositioned between them,
and the cryosections come from 3–4 blocks sawn with cuts that are not quite parallel. The VHP-F CT is of the
fresh body and its cryosections of the frozen one. At the level of the arms, the CT's 480 mm reconstruction
circle cuts them off. Refitting x and y for each of six body regions measures how rough the placement is
(Technical Validation).

The shifted series 1105/1106 are 1103/1104 with every position moved by −t, in their own Frame of Reference. A
shared Frame of Reference with the CT would tell software that the two are registered, which they are not. The
Spatial Registration object, series 1107, records the relation in DICOM. Its registered Frame of Reference is
the CT's, and it holds one rigid matrix for each of the other Frames of Reference: a translation by −t from that
of 1103/1104, and the identity from that of 1105/1106, whose positions already include the shift.

## DICOM encoding

The series were written with pydicom and highdicom [@bridge2022highdicom] to the DICOM standard, edition
2026d [@dicom_standard]. Table 1 lists the series, and the following conventions apply to all of them.

**Study, series and Frame of Reference.** The CT series are placed in the study of the first head-first IDC CT
series of the subject, and the colour series and the registration object in the cryosection study. One new
Frame of Reference per subject is shared by the four CT series. The colour series as acquired keep the Frame of
Reference of the IDC photographs; the realigned and the shifted versions each have a new one.

**Source references and derivation.** Each single-frame CT slice references, in Source Image Sequence, the IDC CT
instance it was made from, with purpose of reference (121322, DCM, "Source image for image processing
operation"). It also carries the derivation codes (113090, DCM, "Image stitching"), and (113085, DCM, "Spatial
resampling") where it was interpolated. ImageComments and DerivationDescription give the NLM image number and the
source and target pixel spacing. SliceLocation is the NLM image number, as in the IDC CT, since that number is
also the number of the cryosection at the same level. The Enhanced CT shares one Derivation Image functional
group among all frames, with an empty Source Image Sequence. Instead, each frame names its NLM image in Frame
Label, and Source Image Evidence Sequence lists all the source instances. Frame Type value 4 is NONE for frames
copied exactly and RESAMPLED otherwise. This layout keeps the per-frame functional groups under the size above
which Google Cloud Healthcare drops a sequence from DICOMweb metadata (see Technical Validation). The CT X-Ray
Details and CT Reconstruction macros are left out of the Enhanced CT, because the 1993 headers lack values they
require. An Irradiation Event UID is generated per source series. The derived slice of VHP-M NLM image 1260
states that its source is a copy of image 1259. The colour series reference their source photographs, slice by
slice in the single-frame form and all together, in frame order, in the multi-frame form. Their derivation codes
are (113085, DCM, "Spatial resampling"), with (113049, DCM, "Pixel by pixel mean") where photographs were
averaged. The realigned and shifted slices that moved add NCIt C192383, "Rigid Image Registration"
[@sioutos2007]. The DICOM context group for derivation codes (CID 7203) is extensible and has no code for a rigid
registration; its nearest, (125027, DCM, "Deformed for Registration"), would say the image was deformed. Their
source references carry Spatial Locations Preserved NO. Every realigned slice states its segment's transform in
DerivationDescription and ImageComments. The multi-frame form lists every segment, with its frames and its
transform, in ImageComments.

**Pixel data.** The CT is 16-bit signed, stored as HU + 1024 as in the source. The colour series are 8-bit RGB,
pixel-interleaved. All pixel data are uncompressed. The colour series have no SliceThickness: a VHP-M slice is
one photograph and a VHP-F slice the mean of three photographs 0.33 mm apart. This follows the IDC conversion,
which leaves SliceThickness out for the photographs [@idc_vhp_conversion]. The Enhanced CT frames are stored in
ascending z, and the colour multi-frame frames from head to feet. In both cases this is the direction of the
image-plane normal, which some readers assume (see Usage Notes).

**Identification.** Every instance carries the dataset DOI, 10.5281/zenodo.24544425, in
OtherClinicalTrialProtocolIDsSequence with issuer "DOI", as IDC does for derived datasets. The Clinical Trial
Subject module names the sponsor (National Library of Medicine) and the protocol (NLM-Visible-Human-Project).
Manufacturer is "Imaging Data Commons", ManufacturerModelName the script that wrote the series, and
SoftwareVersions the git commit of the code. The equipment that acquired the source images, the CT scanner or
the camera, is listed as Contributing Equipment with purpose (109101, DCM, "Acquisition Equipment"). UIDs are deterministic, so rerunning the code reproduces them.

## Use of an AI coding assistant

The code, the processing and the documentation of this dataset were produced by an AI coding assistant, Claude
Code [@claude_code], working under the author's direction. This section describes that use, following the
guidance that AI tools cannot be authors and that their use must be disclosed [@cope_ai; @icmje; @nature2023ai].
Appendix A gives the chronology.

**Tools.** Claude Code versions 2.1.301–2.1.335 ran in the VS Code editor on the author's workstation, with the
model claude-opus-5-5 throughout. Six short subagents that fetched web pages (parts of the DICOM standard, the
University of Denver paper, a Zenodo record) ran on claude-haiku-5-5. The assistant ran shell commands (Python,
dicom3tools, the Google Cloud and GitHub command-line tools) under the author's accounts, and used three Model
Context Protocol servers: IDC's, for IDC metadata; slicer-skill [@slicer_skill], to load data into and inspect the
3D Slicer instance the author had open; and Claude's artifact service, to publish the review page (Technical Validation).

**Extent.** Ten sessions from 20 October to 3 December 2026, with 101 messages from the author on 11 days and
about 1,700 tool calls by the assistant. Session time, counted as the time between consecutive events in the
transcripts and leaving out gaps longer than 30 minutes, was about 33 hours; it includes stretches in which the
assistant worked while the author did other things. The work began in a separate working repository and moved to
this one on 28 November. The October sessions also prepared bone segmentations from BoneHub [@bonehub2026] and
the University of Denver [@du_vh_models], which are not part of this release.

**Division of work.** The assistant wrote all the code in the repository, ran the processing and the checks, read
the relevant parts of the DICOM standard and the literature, set up the review copy in Google Cloud (a DICOM store, a public read-only proxy and a review page; Technical
Validation), and drafted
README.md, PLAN.md, REPORT.md, the commit messages, the IDC submission and this descriptor. It proposed methods and
options and reported what it had done and found at each step. The author set the goal and the scope, and changed
them along the way: from segmentations to colour volumes built from IDC's cryosections (21 October), the Denver
volume postponed (28 November), a single translation-only shift to the CT (1 December). The author made or approved
every decision on content and encoding, among them keeping both CT
grids and all three colour versions, a separate Frame of Reference for the shifted series, the Manufacturer
value, the code for the rigid realignment, and the names of the collection and the repository. PLAN.md records each
such decision with "(user, date)". The author looked at the results in 3D Slicer and OHIF, and raised problems
the assistant had not, among them a frame size that would have caused trouble for segmentations made later
(Table 3). Messages to colleagues
and the IDC submission were prepared by the assistant at the author's request and sent from the author's accounts.

**How the work was steered.** Long jobs started from a written plan that the author approved. After the assistant
spent hours on one approach without reporting, on 20–21 October, the author set a standing rule: work in stages of
under 30 minutes with a report after each, and a review of the approach whenever something takes longer. Decisions
and their reasons went to PLAN.md, results and the commands that reproduce them to REPORT.md, and two lessons to
the assistant's persistent memory (the DICOMweb metadata limit below, and a preference for exact codes over near
misses). Each step was committed, and every released instance names the commit that wrote it.

**Review of the code.** The author did not review the source code. Its correctness was evaluated indirectly, in the
process of examining the results it produced:

* the reports of the DICOM validators dciodvfy and dcentvfy on every released file, and IDC's submission
  validators;
* voxel-for-voxel readback of the files with pydicom, highdicom and SimpleITK, and in 3D Slicer;
* the quality-control tables and figures of Technical Validation;
* the author's visual review of the volumes in 3D Slicer and OHIF.

The validators and readers are independent of the code, but the comparisons that use them were also written and
run by the assistant; only the visual review was the author's own. Confidence in the data therefore rests on these
checks, not on a reading of the code. An error that changes neither the validator reports, nor the readback, nor
the images, for example in a transform table or in an attribute no check looks at, could have gone unnoticed. The
code is public so that others can review it.

**Errors and problems, and who found them.** Table 3 lists the mistakes and problems found during the work that
bear on the data or on how they are described. The author found those that lay outside what the assistant
checked: how one viewer reads the files, what one DICOM store returns, and a frame size that would have caused
trouble for segmentations made later. The assistant found errors in its own methods by comparing them with
independent data.

| Date | What was wrong | Found by | Outcome |
|:--|:----------|:-------|:-------|
| 20–21 Oct | The assistant spent hours on one approach without reporting. | The author | Stages of under 30 minutes, each with a report. |
| 21 Oct | The assistant stated, from memory, that multi-frame Secondary Capture cannot carry a Frame of Reference or per-frame positions. | The author, who asked for a check against the current edition of the standard (2026d); it showed that both are allowed. | Corrected in the plan, before any colour DICOM was written. |
| 26 Nov | The Enhanced CT frames were stored head first, against the image-plane normal. This is valid DICOM, and pydicom, highdicom and SimpleITK read it correctly, but 3D Slicer 5.12.4 showed the volume upside down. | The author, in Slicer; the assistant traced the cause through slicer-skill. | Frames stored along the normal, a QC check added, Slicer's behaviour documented (Usage Notes). |
| 28 Nov | The fine CT grids, 996 × 991 (VHP-F) and 929 × 982 (VHP-M) pixels, had a number of pixels per frame that is not a multiple of 8. This is valid DICOM, but a binary segmentation on such a grid has frames that start mid-byte, which segmentation tools have repeatedly encoded or decoded wrongly. | The author, before any segmentation was made. | Rows added to the fine grids (the coarse grids already met this); the colour volumes, made afterwards, were cut to a multiple of 8 pixels from the start (Methods). |
| 29 Nov | The first estimator of the offsets at block boundaries compared frosted and stained slices and gave wrong shifts, e.g. (−11.5, −17.9) pixels at VHP-F 1977, where Denver's alignment moves about 2 mm. | The assistant, by comparison with Denver's alignment. | Replaced by the clean-slice estimator (Methods); the first pass is kept in the repository and not used. |
| 30 Nov | The moved slices were coded with the nearest code in CID 7203, DCM 125027 "Deformed for Registration", although the transform is rigid. | The author, who asked for a more suitable code. | NCIt C192383 "Rigid Image Registration" [@sioutos2007], found by the assistant and chosen by the author. |
| 2 Dec | OHIF could not display the Enhanced CT series from the Google DICOM store, whose metadata leaves out sequences larger than about 1 MiB. The files themselves were valid. | The author, in OHIF; the assistant traced the cause. | The four files rewritten with a shared Derivation Image (Technical Validation). |

Table: Mistakes and problems found during the work, from the session transcripts and PLAN.md. Dates are US Eastern, 2026. {#tbl:ai-errors}

**This descriptor.** The assistant drafted this descriptor on 11 December 2026 (Claude Code 2.1.340, same model)
from README.md, PLAN.md, REPORT.md, the files in `reports/`, the IDC submission and the session transcripts. Its
tables are generated by scripts from the released files and the reports, and the session counts in Appendix A were
taken from the transcripts, which are not released. The author set the scope of the
descriptor, checked and edited it, and takes responsibility for its content.

# Data Records

The dataset is the IDC analysis result VHP-WholeBody-Volumes (`analysis_result_id` `vhp_wholebody_volumes`), part
of the IDC collection `nlm_visible_human_project` from IDC data release v26 (4 December 2026)
[@vhp_wholebody_volumes]. It holds 22 DICOM series in 18,058 instances, 35.68 GB in all: 11 series of VHP-F (8,664
instances, 17.32 GB) and 11 of VHP-M (9,394 instances, 18.37 GB). Table 1 lists them, and Figure 1 shows how they relate. The series are in the IDC
studies of the images they were made from, so a study in IDC shows the derived series beside their sources. The
Zenodo record under the concept DOI 10.5281/zenodo.24544425 (this version: 10.5281/zenodo.24544426, 17 December
2026) describes the dataset and links to it. It holds the IDC download manifests: a DCF manifest, and s5cmd
manifests for IDC's AWS and Google Cloud buckets.

![The structure of the release, the same for each subject and with the same series numbers. Left: the IDC series it is made from, unchanged (dashed outline). Right: the 11 series added in IDC v26, in the IDC studies of their sources: the colour series and the Spatial Registration object (1107) in the cryosection study, the CT in the study of the first head-first CT series. Each card gives its series numbers (single-frame · multi-frame) and its Frame of Reference (FoR; the numbers are per subject). Solid arrows: what a series is made from. Dashed arrows: the relations that 1107 records into FoR 1, the CT's: from FoR 3 by the translation −t, and from FoR 4 by the identity. t is the translation of the shift to the CT, one per subject, with p~cryosection~ = p~CT~ + t (Methods, "Shift of the cryosection volumes to the CT"; Table 7).](figures/fig1_structure.png){#fig:structure width="100%"}

**Access.** IDC data are free to download, with no account, from IDC's public buckets. With idc-index
[@idc_index]:

```python
from idc_index import IDCClient
IDCClient().download_from_selection(downloadDir="vhp", analysis_result_id="vhp_wholebody_volumes")
```

This needs idc-index 0.14.0 or later, which indexes v26; with it, the selection is the 22 series, 35.68 GB, and
the two Spatial Registration objects downloaded this way are byte-identical to the files submitted. The series can also be viewed in the IDC
viewer, which opens from the IDC portal.

**Transformations.** The repository [@visible_human_derived] holds, in `reports/`, every transform that relates
the derived series to the IDC images:

* `ct_stitch_<subject>.csv`: for each IDC CT series, the NLM images it supplies and its translation into the
  whole-body CT, in pixels and in mm;
* `ct_grid_build.csv`: for each subject and grid, the source and grid pixel spacings, the smoothing applied, and
  whether the slices are copied exactly;
* `xc_realign_segments_<subject>.csv`: for each segment of the realigned cryosections, its slices and its rigid
  transform, as a 2 × 3 matrix on pixels and on patient coordinates;
* `xc_boundaries_<subject>.csv`: the transform across each event that the segment transforms are chained from,
  with the University of Denver values for VHP-F;
* `xc_ct_translation_<subject>.json`: the translation t to the CT, with the per-region fits.

Its README, under "Where the transformations are", explains each, and `scripts/46_xc_realign_apply.py` shows how
to apply the realignment transforms to the DICOM.

# Technical Validation

The checks below were run on the released files. They are scripted in the repository and their outputs are in
`reports/`. All 22 series were regenerated for release from one clean commit; the four Enhanced CT files were then
regenerated once more (see Code Availability). The checks were repeated on the final files and all passed.

**DICOM conformance.** Every instance was checked with dciodvfy, and with dcentvfy against the IDC source instances
(CT) or a sample of them (cryosections) [@dicom3tools]. Neither tool reported an error. The few warnings that
remain all come from the source data or from where IDC puts the dataset DOI. They are listed, with their reasons, in
Table 4.

```{.include}
tables/validators.md
```

**Voxels, geometry and sources.**

* **CT** (`27_ct_dicom_qc.py`). Each series was read back voxel for voxel against the grid volume it was written
  from, with origin, spacing and direction: with SimpleITK/GDCM [@lowekamp2013] for the single-frame series, and
  with highdicom [@bridge2022highdicom] and SimpleITK for the Enhanced CT. The frame positions step by +1 mm along
  the normal. Every single-frame slice references the IDC instance of its NLM image. Every Enhanced CT frame's
  Frame Label is its NLM image number. Source Image Evidence Sequence lists exactly the IDC instances used. The
  note on the duplicated source image is on VHP-M NLM image 1260 only. Every top-level sequence is under 0.9 MiB.
* **Colour, as acquired** (`35_xc_dicom_qc.py`). pydicom and SimpleITK read back the volume voxel for voxel, with
  every slice or frame at its position. The source references are those recorded during downsampling. In a local
  sample of 39 VHP-M photographs and two complete VHP-F triples, every slice equals the 3 × 3 block mean computed
  directly. The photographs left out as black are exactly NLM's all-zero files.
* **Colour, realigned** (`46_xc_realign_apply.py`). The segment transforms rebuilt from the published table equal
  those used for resampling to within 5 × 10^−7^. Their patient-coordinate form inverts to 10^−12^ mm. For 12
  randomly chosen moved slices per subject, applying the table to the as-acquired DICOM slice (1101) reproduces the
  realigned DICOM slice (1103) exactly. The released DICOM and the table are therefore enough to reproduce, or
  undo, the realignment. NCIt C192383 and Spatial Locations Preserved NO occur on exactly the moved slices.
* **Colour, shifted, and the registration object** (`35`, `45_xc_ct_registration.py`). Every position of
  1105/1106 equals the position in 1103/1104 minus t, and the pixels are those of the realigned volume. The
  matrices of 1107 map a slice of 1103 and the same slice of 1105 to the same point of the CT.

**Stitching.** Figure 2 shows the whole-body CT of both subjects; the junctions between the pieces are marked. The
NCC across each junction is in the range of adjacent slices within a series (Methods).

![The whole-body CT on the coarse grid (series 1001) of VHP-F (a–c) and VHP-M (d–f), at one scale: (a, d) coronal slice through the middle of the body and (b, e) midline sagittal slice, at −400 to 800 HU, and (c, f) coronal maximum intensity projection, at −400 to 1500 HU. Red lines mark the junctions between the IDC series. In the VHP-M feet-first series, blocks of packing material beside the knees are part of the source.](figures/fig2_wholebody_ct.png){#fig:wholebody width="100%"}

**The two CT grids.** Table 5 gives the round-trip error of each grid by source block, and Figure 3 shows crops of
VHP-F. The coarse grid copies the trunk exactly, and loses detail where it downsamples: the heads, and the VHP-F
legs, which were reconstructed at 0.72 mm. The fine grid copies the heads exactly. Elsewhere it upsamples, so its
round-trip error is blur from interpolating twice, not lost detail.

```{.include}
tables/grid_eval.md
```

![One IDC source slice of VHP-F in each of three blocks with different native pixel spacing (rows: head, NLM image 1125; leg, 2362; trunk, 1691), and the same slice on the coarse and fine grids (columns). Each panel is a 100 mm square centred on the densest bone, at −300 to 1500 HU, shown nearest-neighbour so that the pixels of each grid can be seen.](figures/fig3_ct_grids.png){#fig:grids width="100%"}

**Realignment.** Table 6 gives the transform across each event and the gradient NCC of the nearest clean pair of
slices across it, before and after. At the six VHP-M jumps the NCC rises from 0.22–0.50 to 0.59–0.89, and
reformatted views become continuous (Figure 4). At block boundaries it rises less, from 0.30–0.58 to 0.40–0.63,
because the slices nearest a boundary are frosted or damaged. The estimated uncertainty is a few hundredths of a
pixel for the shifts at the jumps in the trunk, and about 0.3° for the rotation at the jumps in the neck. At block
boundaries it is about 1 pixel and 0.2°, from the agreement of the clean-slice estimates with the University of
Denver transforms. The least certain value is dy at VHP-M 2435|2436, about ±1 pixel, because the anatomy changes
three times faster above the black slices there than below them.

```{.include}
tables/realign_events.md
```

![Realignment of VHP-M at NLM mm 1181–1460 (neck and upper chest): (a, b) coronal cut through row 200 and (c, d) sagittal cut through column 340 of the colour volume, (a, c) as acquired and (b, d) realigned. Dotted lines mark the events. The cervical and thoracic spine, broken into displaced pieces at the jumps, is continuous after realignment.](figures/fig4_realign.png){#fig:realign width="100%"}

**Shift to the CT.** Table 7 gives the translation and how far it is from the best translation for each body
region; Figures 5–7 overlay the two, region by region. For VHP-M the regional fits are within about 6 mm of the global translation.
For VHP-F they are within 20 mm, except at the thorax, where the fit failed. There the CT's reconstruction circle
cuts off the arms, which the cryosections show whole. The author inspected the shifted volumes over the CT in 3D
Slicer: VHP-M agreed well; VHP-F less well, and variably along the body, as the different state of the body
(fresh for the CT, frozen for the cryosections) leads one to expect.

```{.include}
tables/ct_shift.md
```

![The realigned cryosections moved by −t onto the coarse CT, by the body regions of Table 7: head (a–d) and thorax (e–h). Each panel is a checkerboard of 50 mm squares that alternate CT (grey, −200 to 400 HU) and cryosection (colour), at full resolution and cropped to the CT body with 15 mm around it. VHP-F is in a, b, e and f; VHP-M in c, d, g and h. For each subject there is an axial slice (a, c, e, g; NLM images 1102 and 1120 of the head, 1371 and 1412 of the thorax) and a long-axis slice through the centre of the body in the region, sagittal (b, d) or coronal (f, h), over at most 300 mm. A triangle beside a panel marks where the other slice of the pair cuts it. The panels of a row are at one scale; the thorax has a row for each subject. Where an outline or an organ continues across the edge of a square, CT and cryosection agree there. Black is air in the CT, or outside either volume. In Table 7, the best translation of the head is 19.8 mm from t for VHP-F and 6.1 mm for VHP-M; for the thorax, the fit failed for VHP-F and is 4.4 mm from t for VHP-M.](figures/fig5_xc_ct_head_thorax.png){#fig:shift-head width="100%"}

![The realigned cryosections moved by −t onto the coarse CT, as in Figure 5: abdomen and pelvis (a–d), with a row for each subject, and thighs (e–h). VHP-F is in a, b, e and f; VHP-M in c, d, g and h. Axial slices (a, c, e, g) at NLM images 1689 and 1757 (abdomen and pelvis) and 2047 and 2145 (thighs); coronal slices (b, d, f, h) through the centre of the body, and for the thighs through the right thigh, which alone is shown. In Table 7, the best translations of these regions are 4.5 and 3.5 mm from t for VHP-F, and 0.6 and 2.5 mm for VHP-M.](figures/fig6_xc_ct_abdomen_thighs.png){#fig:shift-trunk width="100%"}

![The realigned cryosections moved by −t onto the coarse CT, as in Figure 5: legs (a–d) and feet (e–h), right side only. VHP-F is in a, b, e and f; VHP-M in c, d, g and h. Axial slices (a, c, e, g) at NLM images 2405 and 2534 (legs) and 2667 and 2821 (feet); sagittal slices (b, d, f, h) through the centre of the right leg or foot. In Table 7, the best translations of these regions are 7.9 and 9.6 mm from t for VHP-F, and 4.3 and 6.0 mm for VHP-M.](figures/fig7_xc_ct_legs_feet.png){#fig:shift-legs width="100%"}

**Review copy.** Before the submission to IDC, the 22 series were put in a temporary Google Cloud Healthcare DICOM
store, so that the author and IDC colleagues could look at them in a web viewer without downloading 35.7 GB. The
store was imported from the same bucket that IDC later took the files from. A read-only DICOMweb proxy
[@gcp_dicomweb_proxy] made it readable without signing in, and a review page described the contribution: what
each volume is, a map of the slices of each volume and of its source pieces, the series of each study with a
viewer link per study, and where the files could be downloaded. Read through the proxy, the store held exactly the
22 series with every instance and frame, each stamped with the commit that wrote it. The review page was made by
the assistant as a Claude artifact; its source is `review/index.html` in the repository, and REPORT.md ("Review
copy in Google Cloud") records how the store and the proxy were set up and what was checked. The store, the proxy
and the page are for review only, not a way to get the data, and may be removed after the release.

**Viewers.**

* **3D Slicer.** The CT was checked in 3D Slicer 5.12.4 [@fedorov2012slicer; @slicer_software], driven through the slicer-skill
  MCP server [@slicer_skill]. All eight CT series were loaded from a DICOM database, and about 1,800 voxels per
  series were compared with the grid volume at known patient coordinates; all matched. This was done on files of
  the same geometry and content written before the final regeneration, and was not repeated on the released files.
  It showed that Slicer stacks the frames of a multi-frame file along the image-plane normal and ignores their
  individual positions, so the Enhanced CT frames are stored in that order (Usage Notes). The author inspected
  the colour volumes in Slicer, and the shift to the CT there before the shifted series were written. A scripted
  voxel check of the colour DICOM in Slicer, like that of the CT, was written but not run.
* **OHIF.** All 22 series were opened from the review copy in OHIF [@ziegler2020ohif; @ohif_software]. This found that the store's DICOMweb metadata left out the per-frame functional
  groups of the Enhanced CT, so OHIF could not place their frames. Google's DICOMweb metadata drops sequences larger
  than about 1 MiB [@google_dicom_conformance], and these were 1.70–1.88 MiB, mostly a Derivation Image item per
  frame. The four Enhanced CT files were rewritten with a shared Derivation Image (Methods). Their per-frame groups
  are now 0.71–0.79 MiB, and the store returns them. TODO: the outcome of the remaining OHIF review, including
  multiplanar reformats, or a statement that it is pending.

**Integrity.** The submitter manifest that IDC ingests lists all 18,058 instances with the MD5 of each file. Every
file in IDC's staging bucket was compared with the local file it was made from: none is missing, none differs and
none is extra. IDC's manifest validator also confirmed that no instance was already in IDC.

# Usage Notes

**Which CT grid.** Both grids hold the same slices in the same Frame of Reference, and differ only in plane. The
coarse grid (series 1001/1002) is about a quarter of the size and is exact over most of the trunk; it suits whole-body
work. The fine grid (1003/1004) is exact in the head and keeps the detail of the VHP-F legs. A segmentation that
references either grid lies in the patient space of both.

**Which cryosection version.** The version as acquired (1101/1102) is in register with the IDC photographs and
keeps their offsets. The realigned version (1103/1104) is for three-dimensional viewing and reformatting. The
shifted version (1105/1106) is for viewing the cryosections with the CT, overlaid or side by side. Its placement is
a translation only, rough by up to 6 mm (VHP-M) or 20 mm (VHP-F) by body region, and should not be used as a
registration of the anatomy, or as ground truth for one.

**Relating images.** Points map between the versions by the published transforms: from a realigned slice to the
same slice as acquired by that segment's patient-coordinate matrix (`reports/xc_realign_segments_<subject>.csv`),
and from the realigned to the shifted series by adding `ipp_shift_mm` of `reports/xc_ct_translation_<subject>.json`
(−t). The same relations are in the Spatial Registration object, series 1107. The CT slices and the cryosection
slices share NLM numbers: CT slice n and cryosection slice n are at the same level by NLM's numbering (assumed
for VHP-F). In the CT the number is in SliceLocation and, in the Enhanced CT, in each Frame Label. In the
cryosection series SliceLocation is the NLM millimetre; for VHP-F it is that of the middle photograph, n + 1/3.

**Viewers.**

* 3D Slicer (5.12) loads a multi-frame file by placing frame 1 at its position and stacking the others along the
  image-plane normal, ignoring their positions. The multi-frame series here store their frames in that order, so
  they load correctly. Other multi-frame files with frames in another order may not.
* Viewers that read frame positions from DICOMweb metadata, as OHIF does, need the per-frame functional groups in
  that metadata. Some DICOMweb servers, among them Google Cloud Healthcare, leave out large sequences. The Enhanced
  CT files here are within Google's limit.
* The files are uncompressed, and a fine-grid series is 3.4 GB. Retrieving a whole series from a DICOM store can be
  slow; frame-by-frame retrieval, as viewers do it, is fast.

**Limitations of the data.**

* At the level of the arms, the 480 mm reconstruction circle of the source CT cuts off the arms near the elbows:
  NLM images 1301–1705 of VHP-M and 1335–1655 of VHP-F. This is in the source.
* The stitch is an integer-pixel translation per piece, with no rotation. The VHP-M ankle junction is placed by
  the numbering, and may be off by up to 2 mm along z.
* The 1 mm slice thickness of the CT is the value in the 1993 headers. It was not measured.
* The VHP-M frozen-body CT shows blocks of packing material beside the knees. The VHP-F CT is of the fresh body and
  its cryosections of the frozen one, so the two differ in shape.
* The realignment corrects jumps and block boundaries only. It keeps the slow drift within a segment, and the
  frosted, stained and black slices at block boundaries.
* Each VHP-F photograph shows a hand-placed card with a running number, and averaging the three photographs of a
  millimetre superimposes three cards in each VHP-F slice.

**Not in this release.** The repository also holds work toward segmentations that are not part of this dataset:
the bone labels of BoneHub [@bonehub2026] mapped onto the whole-body CT, and the lower-limb musculoskeletal labels of
the University of Denver, which first need a registration between the cryosections and the CT. Conversions of the
University of Denver aligned cryosection volume, of the VOXEL-MAN segmented internal organs [@hohne2025sio], and of
the 70 mm film photographs are also planned. The MR images of the Visible Human Project are not used here.

# Code Availability

The code is at <https://github.com/ImagingDataCommons/visible-human-derived> under the Apache License 2.0
[@visible_human_derived]. TODO: the release tag and its DOI. Each step is a numbered Python script, run in a
Python 3.14 virtual environment from `requirements.txt`, which includes dicom3tools; REPORT.md gives the commands
in order, and PLAN.md the record of decisions. The source data are read from IDC's public buckets with idc-index,
with no credentials. SoftwareVersions in each instance names the commit that wrote it: `73d0131` for 18 series and
`e43bd2a` for the four Enhanced CT series. UIDs are deterministic: the final regeneration reproduced the UIDs of
the files written before it. A rerun from the release tag is therefore expected to reproduce every file except for
the SoftwareVersions value of the 18 series written from the earlier commit; this has not been tested as a whole. The tables and figures of this descriptor are
made by `scripts/49_descriptor_tables.py`, `50_descriptor_report_tables.py` and `51_descriptor_figures.py`, and the
descriptor itself by `paper/build.sh`.

# Author Contributions

A.F. conceived the work, directed it, made or approved the decisions on scope, content, encoding and release, reviewed the results
and edited the manuscript. The code was written and the manuscript drafted by an AI coding assistant, as described
in "Use of an AI coding assistant".

# Competing Interests

The author declares no competing interests.

# Acknowledgements

The author thanks the U.S. National Library of Medicine for the Visible Human Project; David Clunie for the DICOM
conversion of the Visible Human images for IDC and for reviewing this dataset; Steve Pieper for the slicer-skill
MCP server; and the University of Denver Center for Orthopaedic Biomechanics for their aligned VHP-F cryosection
stack, from which two block transforms of the realigned series are taken.

Research reported in this publication was supported by the National Cancer Institute of the National Institutes
of Health under Award Number U24CA306986. The content is solely the responsibility of the author and does not
necessarily represent the official views of the National Institutes of Health.

Imaging Data Commons team has been funded in whole or in part with Federal funds from the National Cancer
Institute, National Institutes of Health, under Task Order No. HHSN26110071 under Contract No. HHSN261201500003I.

# Appendix A: chronology of the AI-assisted work

Table 8 lists the ten sessions of the work, from the transcripts Claude Code keeps. Dates are US Eastern. Messages are the
author's, tool calls the assistant's; session time is defined in "Use of an AI coding assistant". Three unrelated
sessions in the same period (disk clean-up, and a review of unrelated pull requests) are left out, and so is the
session that drafted this descriptor.

| Session | Dates | Messages | Tool calls | Hours | Work |
|--:|:----|--:|--:|--:|:------------------|
| 1 | 20 Oct | 1 | 25 | 0.2 | Survey of the Visible Human CT series in IDC; first whole-body stitch of each subject. |
| 2 | 20 Oct | 6 | 96 | 3.4 | BoneHub bone segmentations placed on the stitched CT (not in this release); confirmation that IDC has no CT of the elbows. |
| 3 | 20–21 Oct | 17 | 283 | 12.1 | University of Denver segmentations and cryosection stack (not in this release); decision to build colour volumes from IDC's cryosections; choice of DICOM object. |
| 4 | 25–28 Nov | 13 | 189 | 2.7 | CT in DICOM, single- and multi-frame, on both grids; Enhanced CT frame order; move to this repository. |
| 5 | 28 Nov | 7 | 60 | 0.7 | Grids padded to a multiple of 8 pixels. |
| 6 | 28–30 Nov | 15 | 294 | 5.3 | Colour volumes; realignment, with Denver's block transforms recovered and the clean-slice estimator; NCIt code; repository renamed. |
| 7 | 1 Dec | 2 | 22 | 0.1 | Slice spacing and thickness documented. |
| 8 | 1–2 Dec | 31 | 569 | 7.3 | Review store, proxy and review page; shift to the CT and registration objects; final regeneration (`73d0131`); IDC submission. |
| 9 | 2 Dec | 5 | 116 | 1.1 | OHIF failure on the Enhanced CT traced and fixed (`e43bd2a`). |
| 10 | 3 Dec | 4 | 40 | 0.3 | Staging bucket moved to IDC's project. |
| **Total** | | **101** | **1,694** | **33.2** | |

Table: The sessions of the work. {#tbl:sessions}

# References

::: {#refs}
:::
