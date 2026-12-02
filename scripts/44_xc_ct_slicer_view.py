"""Open the CT and the realigned colour cryosections of one subject in a running 3D Slicer, with the
translation of 43_xc_ct_translation.py applied, for checking the alignment by eye.

    44_xc_ct_slicer_view.py <VHP-F|VHP-M> <ctdicom dir> <xcct dir> <reports dir> <out png> [--inplane] [--port 2026]

Run from the repository root. Needs Slicer running the MCP server of the slicer-skill
(https://github.com/pieper/slicer-skill, `slicer-mcp-server.py`): paste
    exec(open('<path>/slicer-mcp-server.py').read())
into the Slicer Python console and allow the connection when Slicer asks.

Loads into the current scene (nothing is removed):
* <ctdicom dir>/<SUBJ>_coarse_ct.nrrd, the geometry of series 1001, as the background, window 400/40;
* <xcct dir>/<SUBJ>_xc_aligned.nhdr, the realigned RGB volume with the geometry of series 1103, as the
  foreground at 50 %;
* <xcct dir>/<SUBJ>_xc_to_ct_translation.tfm (or _inplane.tfm with --inplane) as the colour volume's parent
  transform. Switching the transform off shows the colour volume at its own coordinates; editing it in the
  Transforms module moves it.

It checks that Slicer reads the transform as moving the cryosections by -t (LPS), and saves a screenshot.
"""
import argparse
import base64
import json
import urllib.request
from pathlib import Path

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("subj", choices=["VHP-F", "VHP-M"])
ap.add_argument("ctdicom", type=Path)
ap.add_argument("xcct", type=Path)
ap.add_argument("reports", type=Path)
ap.add_argument("out_png", type=Path)
ap.add_argument("--inplane", action="store_true")
ap.add_argument("--port", type=int, default=2026)
a = ap.parse_args()
s = a.subj
rep = json.loads((a.reports / f"xc_ct_translation_{s}.json").read_text())
tfm = (a.xcct / f"{s}_xc_to_ct_{'inplane' if a.inplane else 'translation'}.tfm").resolve()
centre_ras = (np.array(rep["inplane_rotation"]["centre_mm"]) * [-1, -1, 1]).tolist()


def call(name, args, timeout=1800):
    req = urllib.request.Request(f"http://localhost:{a.port}/mcp", data=json.dumps(
        {"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": name, "arguments": args}}).encode(),
        headers={"Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(req, timeout=timeout))["result"]["content"][0]


code = f"""
import json
ct = slicer.util.loadVolume({str((a.ctdicom / f'{s}_coarse_ct.nrrd').resolve())!r}, {{'name': '{s} CT coarse (as series 1001)'}})
xc = slicer.util.loadVolume({str((a.xcct / f'{s}_xc_aligned.nhdr').resolve())!r}, {{'name': '{s} colour realigned (as series 1103)'}})
tf = slicer.util.loadTransform({str(tfm)!r})
tf.SetName('{s} cryosection to CT ({'translation + rotation about z' if a.inplane else 'translation'})')
xc.SetAndObserveTransformNodeID(tf.GetID())
ct.GetDisplayNode().SetAutoWindowLevel(False)
ct.GetDisplayNode().SetWindowLevel(400, 40)
slicer.app.layoutManager().setLayout(slicer.vtkMRMLLayoutNode.SlicerLayoutFourUpView)
slicer.util.setSliceViewerLayers(background=ct, foreground=xc, foregroundOpacity=0.5, fit=True)
for name in ('Red', 'Yellow', 'Green'):
    slicer.app.layoutManager().sliceWidget(name).mrmlSliceNode().JumpSliceByCentering(*{centre_ras!r})
m = vtk.vtkMatrix4x4()
tf.GetMatrixTransformToParent(m)
__result = json.dumps(dict(ct=ct.GetID(), xc=xc.GetID(), xc_class=xc.GetClassName(), tf=tf.GetID(),
    to_parent=[[m.GetElement(i, j) for j in range(4)] for i in range(3)]))
"""
r = json.loads(call("execute_python", {"code": code})["text"])
M = np.array(r["to_parent"])
t = np.array(rep["inplane_rotation"]["t_mm"] if a.inplane else rep["t_mm"])
expect = -t * [-1, -1, 1]                               # -t in LPS, as RAS
print(f"{s}: colour volume is a {r['xc_class']}; transform to parent, translation (RAS) = "
      f"{np.round(M[:, 3], 2)}; expected {np.round(expect, 2)}" + ("" if a.inplane else
      ("  OK" if np.allclose(M[:, 3], expect, atol=0.01) and np.allclose(M[:, :3], np.eye(3)) else "  MISMATCH")))
a.out_png.write_bytes(base64.b64decode(call("screenshot", {})["data"]))
print(f"nodes {r['ct']}, {r['xc']}, {r['tf']}; screenshot {a.out_png}")
