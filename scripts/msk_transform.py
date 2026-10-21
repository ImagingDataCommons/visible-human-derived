"""Map DU label coordinates to the DU CT (BoneHub CT/Image) with a transform file written by
18_du_register.py, 23_du_register_mi.py or 24_du_register_parts.py. label_mm = native label
index * spacing; ct_mm = CT/Image index * spacing (origin 0)."""
import numpy as np
from scipy.spatial.transform import Rotation

PARTS = ("thigh", "shank", "foot")


def affine(tr):
    """(A, t) of the global affine part of a transform file: ct_mm = A @ (F * label_mm) + t."""
    if "p" in tr:                                         # global-fit cache of 18: parameters
        p = np.array(tr["p"])
        return Rotation.from_euler("xyz", p[3:6], degrees=True).as_matrix() @ np.diag(np.exp(p[6:9])), p[:3]
    return np.array(tr["A"]), np.array(tr["t"])


def leg_weight(tr, q0):
    """Weight of the left leg's transform at CT points q0 (n, 3) of the global fit (left = +x)."""
    return np.clip((q0[:, 0] - tr["midline_x_mm"]) / tr["band_mm"] + 0.5, 0, 1)


def part_weights(leg, z):
    """(n, 3) weights of thigh, shank and foot at label z (n,), for one leg of a parts file:
    each joint plane is blended over leg["joint_band_mm"]; up = +1 if the thigh is at larger z."""
    u, b = leg["up"] * z, leg["joint_band_mm"]
    thigh = np.clip((u - leg["up"] * leg["knee_z_mm"]) / b + 0.5, 0, 1)
    foot = np.clip((leg["up"] * leg["ankle_z_mm"] - u) / b + 0.5, 0, 1)
    return np.stack([thigh, 1 - thigh - foot, foot], 1)


def forward(tr):
    """label_mm (n, 3) -> ct_mm (n, 3) for a transform file."""
    F = np.array(tr["F"])
    A, t = affine(tr)

    def f(x):
        q = (A @ (F * x).T).T + t
        if "d_nodes_left_mm" in tr:                       # 18: per-leg translation along z
            zn, dl, dr = (np.array(tr[k]) for k in ("z_nodes_label_mm", "d_nodes_left_mm", "d_nodes_right_mm"))
            w = leg_weight(tr, q)
            q = q + np.stack([w * np.interp(x[:, 2], zn, dl[:, k]) + (1 - w) * np.interp(x[:, 2], zn, dr[:, k])
                              for k in range(3)], 1)
        elif "legs" in tr:                                # 24: one affine per leg part, blended
            w, out = leg_weight(tr, q), np.zeros_like(q)
            for side, wl in (("LEFT", w), ("RIGHT", 1 - w)):
                leg = tr["legs"][side]
                pw = part_weights(leg, x[:, 2])
                for j, part in enumerate(PARTS):
                    Ap, tp = np.array(leg[part]["A"]), np.array(leg[part]["t"])
                    out += (wl * pw[:, j])[:, None] * ((Ap @ (F * x).T).T + tp)
            q = out
        return q
    return f
