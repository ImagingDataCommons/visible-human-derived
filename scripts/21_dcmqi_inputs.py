"""Write the inputs dcmqi itkimage2segimage needs to encode the DU labels on the IDC grid
as one DICOM SEG per subject: one 3D labelmap per layer of <SUBJ>_msk_idc.seg.nrrd
(segments that overlap are on different layers, and a SEG holds them as separate
segments), and the segment attributes JSON, from msk_labels.csv: SNOMED CT category,
type and laterality modifier, the DU colour, algorithm type MANUAL.

The SEG must reference the image series it was drawn on. These labels are on the
stitched whole-body CT, which is not yet a DICOM series (see REPORT.md); once it is,
  itkimage2segimage --inputImageList <SUBJ>_msk_idc_layer0.nrrd,... \\
      --inputDICOMDirectory <stitched CT series> --inputMetadata <SUBJ>_msk_dcmqi.json \\
      --outputDICOM <SUBJ>_msk_seg.dcm
Output to <msk>/dcmqi/."""
import csv
import json
import re
import sys
from pathlib import Path

import nrrd
import numpy as np

msk = Path(sys.argv[1])
out = msk / "dcmqi"
out.mkdir(exist_ok=True)
labels = {int(r["label"]): r for r in csv.DictReader(open(msk / "msk_labels.csv"))}
CITATION = ("Andreassen TE et al. Three Dimensional Lower Extremity Musculoskeletal Geometry of the "
            "Visible Human Female and Male. Sci Data 10, 34 (2023). doi:10.1038/s41597-022-01905-2; "
            "data doi:10.56902/COB.vh.2022.0, CC BY 4.0")


def code(value, meaning):
    return {"CodeValue": value, "CodingSchemeDesignator": "SCT", "CodeMeaning": meaning}


for tag in ("VHP-F", "VHP-M"):
    lab, h = nrrd.read(str(msk / f"{tag}_msk_idc.seg.nrrd"))
    n = sum(1 for k in h if re.fullmatch(r"Segment\d+_Name", k))
    sd = np.asarray(h["space directions"], float)[1:]
    files, attrs = [], []
    for k in range(lab.shape[0]):
        f = f"{tag}_msk_idc_layer{k}.nrrd"
        nrrd.write(str(out / f), lab[k], {"type": "unsigned char", "space": h["space"], "encoding": "gzip",
                                          "kinds": ["domain"] * 3, "space directions": sd,
                                          "space origin": h["space origin"]}, compression_level=4)
        files.append(f)
        seg = []
        for i in range(n):
            if int(h[f"Segment{i}_Layer"]) != k:
                continue
            lv = int(h[f"Segment{i}_LabelValue"])
            r = labels[lv]
            assert r["name"] == h[f"Segment{i}_Name"]
            a = {"labelID": lv,
                 "SegmentLabel": r["name"][:64],
                 "SegmentDescription": r["name"].replace("_", " ").title()[:64],
                 "SegmentAlgorithmType": "MANUAL",
                 "SegmentedPropertyCategoryCodeSequence": code(r["category_code"], r["category_meaning"]),
                 "SegmentedPropertyTypeCodeSequence": code(r["type_code"], r["type_meaning"]),
                 "recommendedDisplayRGBValue": [int(round(255 * float(c))) for c in h[f"Segment{i}_Color"].split()]}
            if r["modifier_code"]:
                a["SegmentedPropertyTypeModifierCodeSequence"] = code(r["modifier_code"], r["modifier_meaning"])
            seg.append(a)
        attrs.append(sorted(seg, key=lambda a: a["labelID"]))
    # ContentCreatorName is whoever encodes the SEG; set it at conversion time
    meta = {"ContentCreatorName": "",
            "ClinicalTrialSeriesID": "DU-VHP-musculoskeletal",
            "ClinicalTrialTimePointID": "1",
            "ClinicalTrialCoordinatingCenterName": "University of Denver Center for Orthopaedic Biomechanics",
            "SeriesDescription": "DU lower extremity musculoskeletal segmentation",
            "SeriesNumber": "300", "InstanceNumber": "1",
            "ContentLabel": "MSK", "ContentDescription": "Andreassen 2023 doi:10.1038/s41597-022-01905-2",
            "segmentAttributes": attrs}
    json.dump(meta, open(out / f"{tag}_msk_dcmqi.json", "w"), indent=1)
    json.dump({"inputImageList": files, "citation": CITATION}, open(out / f"{tag}_msk_dcmqi_files.json", "w"), indent=1)
    print(f"{tag}: {lab.shape[0]} layer files, {sum(len(a) for a in attrs)} segments", flush=True)
