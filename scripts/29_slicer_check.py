"""Check one converted series in a running 3D Slicer: load it from the Slicer DICOM database, sample it
at known patient coordinates and compare with the grid volume of 25_ct_grid.py; save a screenshot.

    29_slicer_check.py <VHP-F|VHP-M> <coarse|fine> <sf|mf> <ctdicom dir> <out png> [--keep] [--port 2026]

Run from the repository root. Needs Slicer running the MCP server of the slicer-skill
(https://github.com/pieper/slicer-skill, `slicer-mcp-server.py`): paste
    exec(open('<path>/slicer-mcp-server.py').read())
into the Slicer Python console and allow the connection when Slicer asks.

The series folder is imported into the Slicer DICOM database by reference (no copies) unless the
database already indexes existing files of the series; loaded with the default DICOM plugins, and checked:
* about 3000 voxels of the grid volume (mostly inside the body, fixed random seed) are looked up in the
  Slicer volume at the same patient coordinates (LPS -> RAS -> Slicer IJK); all must be equal;
* the IJKToRAS matrix and any parent transform (Slicer adds one for irregular geometry) are printed.
The loaded node is shown in the slice views for the screenshot, then removed unless --keep.

This found that Slicer 5.12.4 stacks the frames of a multi-frame file along +normal from frame 1
(see REPORT.md, "3D Slicer reads a multi-frame file as if its frames run along the normal")."""
import argparse
import base64
import importlib.util
import json
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pydicom

spec = importlib.util.spec_from_file_location("ct2dcm", Path(__file__).parent / "26_ct_to_dicom.py")
ct2dcm = importlib.util.module_from_spec(spec); spec.loader.exec_module(ct2dcm)

ap = argparse.ArgumentParser()
ap.add_argument("subj", choices=["VHP-F", "VHP-M"])
ap.add_argument("grid", choices=["coarse", "fine"])
ap.add_argument("form", help="sf, mf, or a crop folder name such as mf_crop970-1000")
ap.add_argument("ctdicom", type=Path)
ap.add_argument("out_png", type=Path)
ap.add_argument("--keep", action="store_true")
ap.add_argument("--port", type=int, default=2026)
a = ap.parse_args()

folder = (a.ctdicom / a.subj / a.grid / a.form).resolve()
f0 = next(folder.glob("*.dcm"))
series_uid = pydicom.dcmread(f0, stop_before_pixels=True, specific_tags=["SeriesInstanceUID"]).SeriesInstanceUID
vol, sp, org = ct2dcm.read_grid(a.ctdicom, a.subj, a.grid)
k0, k1 = 0, vol.shape[0]
if "_crop" in a.form:
    k0, k1 = (int(v) for v in a.form.split("_crop")[1].split("-"))
rng = np.random.default_rng(0)
ks = rng.integers(k0, k1, 6000); js = rng.integers(0, vol.shape[1], 6000); is_ = rng.integers(0, vol.shape[2], 6000)
vals = np.array([vol[k, j, i] for k, j, i in zip(ks, js, is_)])
sel = np.r_[np.flatnonzero(vals > -500)[:2500], np.flatnonzero(vals <= -500)[:500]]
lps = np.c_[org[0] + is_[sel] * sp, org[1] + js[sel] * sp, org[2] - ks[sel]]
expected = vals[sel]


def call(name, args, timeout=1800):
    req = urllib.request.Request(f"http://localhost:{a.port}/mcp", data=json.dumps(
        {"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": name, "arguments": args}}).encode(),
        headers={"Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(req, timeout=timeout))["result"]["content"][0]


code = f"""
import json, numpy as np
from DICOMLib import DICOMUtils
folder, uid = {str(folder)!r}, {series_uid!r}
import os
if not any(os.path.exists(f) for f in slicer.dicomDatabase.filesForSeries(uid)):   # new, or moved
    DICOMUtils.importDicom(folder)
before = set(n.GetID() for n in slicer.util.getNodesByClass('vtkMRMLScalarVolumeNode'))
DICOMUtils.loadSeriesByUID([uid])
new = [n for n in slicer.util.getNodesByClass('vtkMRMLScalarVolumeNode') if n.GetID() not in before]
node = new[0]
m = vtk.vtkMatrix4x4(); node.GetRASToIJKMatrix(m)
R = np.array([[m.GetElement(i, j) for j in range(4)] for i in range(4)])
m2 = vtk.vtkMatrix4x4(); node.GetIJKToRASMatrix(m2)
I2R = np.array([[m2.GetElement(i, j) for j in range(4)] for i in range(4)])
a = slicer.util.arrayFromVolume(node)
lps = np.array(json.loads({json.dumps(lps.tolist())!r}))
ras = lps * [-1, -1, 1]
ijk = np.rint((R @ np.c_[ras, np.ones(len(ras))].T).T[:, :3]).astype(int)
ok = (ijk >= 0).all(1) & (ijk[:, 0] < a.shape[2]) & (ijk[:, 1] < a.shape[1]) & (ijk[:, 2] < a.shape[0])
vals = [int(a[k, j, i]) if o else None for (i, j, k), o in zip(ijk, ok)]
slicer.util.setSliceViewerLayers(background=node, fit=True)
ctr = I2R @ np.r_[(np.array(a.shape[::-1]) - 1) / 2.0, 1.0]
for name in ('Red', 'Yellow', 'Green'):
    slicer.app.layoutManager().sliceWidget(name).mrmlSliceNode().JumpSliceByCentering(*ctr[:3])
slicer.util.resetSliceViews()
tr = node.GetParentTransformNode()
__result = json.dumps(dict(id=node.GetID(), name=node.GetName(), loaded=len(new), dims=a.shape[::-1],
    IJKToRAS=np.round(I2R, 4).tolist(), transform=tr.GetName() if tr else None, values=vals))
"""
r = json.loads(call("execute_python", {"code": code})["text"])
got = np.array([np.nan if v is None else v for v in r["values"]], float)
match = float(np.mean(got == expected))
print(f"{a.subj} {a.grid} {a.form}: node {r['name']} dims {r['dims']} transform {r['transform']} "
      f"(volumes loaded: {r['loaded']})")
print("  IJKToRAS", r["IJKToRAS"][:3])
print(f"  sampled {len(expected)} voxels at known LPS points: {match:.4%} equal to the grid volume "
      f"({int(np.isnan(got).sum())} outside the Slicer volume)")
a.out_png.write_bytes(base64.b64decode(call("screenshot", {})["data"]))
if not a.keep:
    call("execute_python", {"code": f"slicer.mrmlScene.RemoveNode(slicer.mrmlScene.GetNodeByID({r['id']!r}))\n__result='removed'"})
print(f"  screenshot {a.out_png}{' (node kept)' if a.keep else ', node removed'}")
sys.exit(0 if match == 1.0 else 1)
