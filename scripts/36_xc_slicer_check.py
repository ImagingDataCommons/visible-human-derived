"""Check one colour cryosection series of 34_xc_to_dicom.py in a running 3D Slicer: load it from the Slicer
DICOM database, sample it at known patient coordinates and compare with the volume of 33_xc_downsample.py;
save a screenshot. Adapted from 29_slicer_check.py (same MCP server setup; see its docstring).

    36_xc_slicer_check.py <VHP-F|VHP-M> <sf|mf> <cryo dir> <xcdicom dir> <out png> [--keep] [--port 2026]

The series is imported by reference and loaded with the default DICOM plugins. The check reports what Slicer
made of it (node class, dimensions, components, IJKToRAS, any parent transform), and looks up about 3000
voxels of the volume (half inside the body) at the same patient coordinates (LPS -> RAS -> Slicer IJK):
all RGB triplets must be equal. If Slicer loads a single-component (gray) volume, or not a 3D volume (e.g.
an image sequence), the check fails and says so."""
import argparse
import base64
import json
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pydicom

ap = argparse.ArgumentParser()
ap.add_argument("subj", choices=["VHP-F", "VHP-M"])
ap.add_argument("form", choices=["sf", "mf"])
ap.add_argument("cryo", type=Path)
ap.add_argument("xcdicom", type=Path)
ap.add_argument("out_png", type=Path)
ap.add_argument("--keep", action="store_true")
ap.add_argument("--port", type=int, default=2026)
a = ap.parse_args()

folder = (a.xcdicom / a.subj / a.form).resolve()
f0 = next(folder.glob("*.dcm"))
series_uid = pydicom.dcmread(f0, stop_before_pixels=True, specific_tags=["SeriesInstanceUID"]).SeriesInstanceUID
stem = a.cryo / f"{a.subj}_xc_rgb_1mm"
meta = json.loads(stem.with_suffix(".json").read_text())
vol = np.memmap(stem.with_suffix(".u8"), dtype=np.uint8, mode="r", shape=tuple(meta["shape"]))
z = np.array([-s for s in meta["slice_location"]])
sp = meta["pixel_spacing"]
rng = np.random.default_rng(0)
n = 8000
ks, rs, cs = rng.integers(0, vol.shape[0], n), rng.integers(0, vol.shape[1], n), rng.integers(0, vol.shape[2], n)
vals = np.array([vol[k, r, c] for k, r, c in zip(ks, rs, cs)])
body = (vals[:, 0] > 100) & (vals[:, 0] > vals[:, 2])          # reddish/yellow tissue, not blue ice
sel = np.r_[np.flatnonzero(body)[:1500], np.flatnonzero(~body)[:1500]]
lps = np.c_[meta["ipp_xy"][0] + cs[sel] * sp, meta["ipp_xy"][1] - rs[sel] * sp, z[ks[sel]]]
expected = vals[sel]


def call(name, args, timeout=1800):
    req = urllib.request.Request(f"http://localhost:{a.port}/mcp", data=json.dumps(
        {"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": name, "arguments": args}}).encode(),
        headers={"Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(req, timeout=timeout))["result"]["content"][0]


code = f"""
import json, os, numpy as np
from DICOMLib import DICOMUtils
folder, uid = {str(folder)!r}, {series_uid!r}
if not any(os.path.exists(f) for f in slicer.dicomDatabase.filesForSeries(uid)):   # new, or moved
    DICOMUtils.importDicom(folder)
before = set(n.GetID() for n in slicer.mrmlScene.GetNodes())
DICOMUtils.loadSeriesByUID([uid])
new_nodes = [n for n in slicer.mrmlScene.GetNodes() if n.GetID() not in before]
vols = [n for n in new_nodes if n.IsA('vtkMRMLScalarVolumeNode')]
info = dict(new_nodes=[(n.GetClassName(), n.GetName()) for n in new_nodes], loaded=len(vols))
if vols:
    node = vols[0]
    m = vtk.vtkMatrix4x4(); node.GetRASToIJKMatrix(m)
    R = np.array([[m.GetElement(i, j) for j in range(4)] for i in range(4)])
    m2 = vtk.vtkMatrix4x4(); node.GetIJKToRASMatrix(m2)
    I2R = np.array([[m2.GetElement(i, j) for j in range(4)] for i in range(4)])
    a = slicer.util.arrayFromVolume(node)
    lps = np.array(json.loads({json.dumps(lps.tolist())!r}))
    ras = lps * [-1, -1, 1]
    ijk = np.rint((R @ np.c_[ras, np.ones(len(ras))].T).T[:, :3]).astype(int)
    ok = (ijk >= 0).all(1) & (ijk[:, 0] < a.shape[2]) & (ijk[:, 1] < a.shape[1]) & (ijk[:, 2] < a.shape[0])
    vals = [np.atleast_1d(a[k, j, i]).astype(int).tolist() if o else None for (i, j, k), o in zip(ijk, ok)]
    slicer.util.setSliceViewerLayers(background=node, fit=True)
    ctr = I2R @ np.r_[(np.array(a.shape[:3][::-1]) - 1) / 2.0, 1.0]
    for name in ('Red', 'Yellow', 'Green'):
        slicer.app.layoutManager().sliceWidget(name).mrmlSliceNode().JumpSliceByCentering(*ctr[:3])
    slicer.util.resetSliceViews()
    tr = node.GetParentTransformNode()
    info.update(id=node.GetID(), name=node.GetName(), cls=node.GetClassName(), shape=list(a.shape),
                IJKToRAS=np.round(I2R, 4).tolist(), transform=tr.GetName() if tr else None, values=vals,
                remove=[n.GetID() for n in new_nodes])
__result = json.dumps(info)
"""
r = json.loads(call("execute_python", {"code": code})["text"])
print(f"{a.subj} {a.form}: new nodes {r['new_nodes']}")
ok = False
if r.get("loaded"):
    print(f"  volume {r['name']} ({r['cls']}), array shape {r['shape']}, transform {r['transform']}")
    print("  IJKToRAS", r["IJKToRAS"][:3])
    got = r["values"]
    outside = sum(v is None for v in got)
    if len(r["shape"]) == 4 and r["shape"][3] == 3:
        eq = np.array([v is not None and v == list(map(int, e)) for v, e in zip(got, expected)])
        print(f"  sampled {len(expected)} voxels at known LPS points: {eq.mean():.4%} RGB-equal to the volume "
              f"({outside} outside the Slicer volume)")
        ok = eq.mean() == 1.0
    else:
        print(f"  not an RGB volume: Slicer made {r['shape']}; RGB check not possible")
    a.out_png.write_bytes(base64.b64decode(call("screenshot", {})["data"]))
    print(f"  screenshot {a.out_png}")
    if not a.keep:
        ids = json.dumps(r["remove"])
        call("execute_python", {"code": f"for i in {ids}:\n    n = slicer.mrmlScene.GetNodeByID(i)\n"
                                        f"    if n: slicer.mrmlScene.RemoveNode(n)\n__result='removed'"})
        print("  nodes removed")
else:
    print("  no volume node was created")
sys.exit(0 if ok else 1)
