#!/usr/bin/env python
"""Attach Sir Archibald's static groom to the animated body and write it as
an animated USD BasisCurves layer.

Each curve is attached at its root to the closest point of the rest-pose body
and then moved rigidly with the skin frame (position, smooth normal, triangle
tangent) at that point, frame by frame. This is the same idea as Houdini's
Guide Deform "Surface Deform" method. Curve shapes, widths and primvars are
left as authored; only points, normals and extent change.

Output layout (all paths relative to the top layer):

    <name>.usd                top layer: hierarchy, topology, widths, primvars,
                              stage metadata, value clip metadata
    <name>.manifest.usda      value clip manifest (which attributes clips carry)
    <name>_clips/<name>.<start>-<end>.usd
                              chunks of per-frame points/normals/extent; each
                              chunk also holds the first frame of the next
                              chunk so motion-blur samples between chunks
                              still interpolate.

Needs Python with USD (pxr), numpy and scipy, for example
`pip install usd-core numpy scipy`, or Gaffer's Python with numpy/scipy on
PYTHONPATH. With no arguments it reads this repo's stage.usd and
assets/sirArchibald/crv/fur.usd and writes into cfx/:
    python tools/attach_fur_to_body.py
    python tools/attach_fur_to_body.py --help
"""

import argparse
import os
import sys
import time

import numpy as np
from scipy.spatial import cKDTree
from pxr import Gf, Sdf, Usd, UsdGeom, Vt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ANIM_BODY = "/sirArchibald01/geo/sirArchibald/body_grp/body"
REST_BODY = "/__root/geo/sirArchibald/body_grp/body"
CRV_ROOT = "/__root/crv"
ANIMATED_ATTRS = ("points", "normals", "extent")


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def mesh_world(prim, t):
    mesh = UsdGeom.Mesh(prim)
    pts = np.asarray(mesh.GetPointsAttr().Get(t), dtype=np.float64)
    xf = np.asarray(UsdGeom.Xformable(prim).ComputeLocalToWorldTransform(t), dtype=np.float64)
    return pts @ xf[:3, :3] + xf[3, :3]


def triangulate(prim):
    mesh = UsdGeom.Mesh(prim)
    counts = np.asarray(mesh.GetFaceVertexCountsAttr().Get())
    idx = np.asarray(mesh.GetFaceVertexIndicesAttr().Get())
    tris, start = [], 0
    for c in counts:
        f = idx[start:start + c]
        for k in range(1, c - 1):
            tris.append((f[0], f[k], f[k + 1]))
        start += c
    return np.asarray(tris, dtype=np.int64)


def vertex_normals(P, tris):
    fn = np.cross(P[tris[:, 1]] - P[tris[:, 0]], P[tris[:, 2]] - P[tris[:, 0]])  # area weighted
    vn = np.zeros_like(P)
    for k in range(3):
        np.add.at(vn, tris[:, k], fn)
    return vn / np.maximum(np.linalg.norm(vn, axis=1, keepdims=True), 1e-20)


def closest_on_triangles(q, a, b, c):
    """Closest point on triangles (a,b,c) to points q, all (N,3). Returns
    barycentrics (N,3). Ericson, Real-Time Collision Detection 5.1.5."""
    ab, ac, ap = b - a, c - a, q - a
    d1, d2 = (ab * ap).sum(1), (ac * ap).sum(1)
    bp = q - b
    d3, d4 = (ab * bp).sum(1), (ac * bp).sum(1)
    cp = q - c
    d5, d6 = (ab * cp).sum(1), (ac * cp).sum(1)
    va = d3 * d6 - d5 * d4
    vb = d5 * d2 - d1 * d6
    vc = d1 * d4 - d3 * d2
    with np.errstate(divide="ignore", invalid="ignore"):
        denom = 1.0 / (va + vb + vc)
        v, w = vb * denom, vc * denom
        bary = np.stack([1 - v - w, v, w], 1)
        # vertex and edge regions
        reg = [
            ((d1 <= 0) & (d2 <= 0), lambda: np.stack([np.ones_like(d1), 0 * d1, 0 * d1], 1)),
            ((d3 >= 0) & (d4 <= d3), lambda: np.stack([0 * d1, np.ones_like(d1), 0 * d1], 1)),
            ((d6 >= 0) & (d5 <= d6), lambda: np.stack([0 * d1, 0 * d1, np.ones_like(d1)], 1)),
        ]
        t_ab = d1 / (d1 - d3)
        t_ac = d2 / (d2 - d6)
        t_bc = (d4 - d3) / ((d4 - d3) + (d5 - d6))
        edge = [
            ((vc <= 0) & (d1 >= 0) & (d3 <= 0), np.stack([1 - t_ab, t_ab, 0 * d1], 1)),
            ((vb <= 0) & (d2 >= 0) & (d6 <= 0), np.stack([1 - t_ac, 0 * d1, t_ac], 1)),
            ((va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0), np.stack([0 * d1, 1 - t_bc, t_bc], 1)),
        ]
    done = np.zeros(len(q), bool)
    out = np.empty_like(bary)
    for mask, val in reg:
        m = mask & ~done
        out[m] = val()[m]
        done |= m
    for mask, val in edge:
        m = mask & ~done
        out[m] = val[m]
        done |= m
    out[~done] = bary[~done]
    return out


def attach(roots, P_rest, tris, k=16):
    """For each root: closest triangle index and barycentrics on the rest mesh."""
    cent = P_rest[tris].mean(1)
    _, cand = cKDTree(cent).query(roots, k=k)
    best_d = np.full(len(roots), np.inf)
    best_t = np.zeros(len(roots), np.int64)
    best_b = np.zeros((len(roots), 3))
    for j in range(k):
        t = cand[:, j]
        a, b, c = (P_rest[tris[t, i]] for i in range(3))
        bc = closest_on_triangles(roots, a, b, c)
        p = bc[:, :1] * a + bc[:, 1:2] * b + bc[:, 2:] * c
        d = np.linalg.norm(p - roots, axis=1)
        m = d < best_d
        best_d[m], best_t[m], best_b[m] = d[m], t[m], bc[m]
    return best_t, best_b, best_d


def skin_frames(P, tris, tri_idx, bary):
    """Origin (N,3) and orthonormal frame (N,3,3), columns tangent/normal/bitangent."""
    vn = vertex_normals(P, tris)
    tv = tris[tri_idx]
    o = (bary[:, :, None] * P[tv]).sum(1)
    n = (bary[:, :, None] * vn[tv]).sum(1)
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-20)
    e = P[tv[:, 1]] - P[tv[:, 0]]
    t = e - (e * n).sum(1, keepdims=True) * n
    t /= np.maximum(np.linalg.norm(t, axis=1, keepdims=True), 1e-20)
    bt = np.cross(n, t)
    return o, np.stack([t, n, bt], axis=2)


def vec3f(a):
    return Vt.Vec3fArray.FromNumpy(np.ascontiguousarray(a, dtype=np.float32))


def extent(a):
    return Vt.Vec3fArray([Gf.Vec3f(*map(float, a.min(0))), Gf.Vec3f(*map(float, a.max(0)))])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", default=os.path.join(ROOT, "stage.usd"))
    ap.add_argument("--asset", default=os.path.join(ROOT, "assets/sirArchibald/assembly.usd"))
    ap.add_argument("--fur", default=os.path.join(ROOT, "assets/sirArchibald/crv/fur.usd"))
    ap.add_argument("--outdir", default=os.path.join(ROOT, "cfx"))
    ap.add_argument("--name", default="sirArchibald01_fur")
    ap.add_argument("--start", type=int, help="first frame (default: first body time sample)")
    ap.add_argument("--end", type=int, help="last frame (default: last body time sample)")
    ap.add_argument("--chunk", type=int, default=30, help="frames per clip file")
    args = ap.parse_args()

    log("opening stages")
    shot = Usd.Stage.Open(args.stage)
    anim_prim = shot.GetPrimAtPath(ANIM_BODY)
    samples = anim_prim.GetAttribute("points").GetTimeSamples()
    start = args.start if args.start is not None else int(samples[0])
    end = args.end if args.end is not None else int(samples[-1])

    asset = Usd.Stage.Open(args.asset)
    rest_prim = asset.GetPrimAtPath(REST_BODY)
    tris = triangulate(rest_prim)
    if UsdGeom.Mesh(anim_prim).GetFaceVertexIndicesAttr().Get() != UsdGeom.Mesh(rest_prim).GetFaceVertexIndicesAttr().Get():
        sys.exit("rest and animated body topology differ")
    P_rest = mesh_world(rest_prim, Usd.TimeCode.Default())

    fur = Usd.Stage.Open(args.fur)
    fur.SetEditTarget(fur.GetSessionLayer())
    fur.GetPrimAtPath(CRV_ROOT).SetActive(True)
    curves = [p for p in Usd.PrimRange(fur.GetPrimAtPath(CRV_ROOT)) if p.IsA(UsdGeom.BasisCurves)]

    # Gather every curve prim into one array set.
    items = []
    for prim in curves:
        c = UsdGeom.BasisCurves(prim)
        xf = np.asarray(UsdGeom.Xformable(prim).ComputeLocalToWorldTransform(Usd.TimeCode.Default()))
        if not np.allclose(xf, np.eye(4)):
            sys.exit(f"{prim.GetPath()} has a non-identity transform; not handled")
        pts = np.asarray(c.GetPointsAttr().Get(), dtype=np.float64)
        counts = np.asarray(c.GetCurveVertexCountsAttr().Get())
        nrm = c.GetNormalsAttr().Get()
        nrm = np.asarray(nrm, dtype=np.float64) if nrm is not None else None
        if nrm is not None and len(nrm) != len(counts):
            sys.exit(f"{prim.GetPath()}: only uniform normals are handled (got {len(nrm)} for {len(counts)} curves)")
        first = np.concatenate([[0], np.cumsum(counts)[:-1]])
        items.append(dict(path=prim.GetPath(), pts=pts, counts=counts, nrm=nrm, first=first))
        log(f"{prim.GetPath()}: {len(counts)} curves, {len(pts)} points")

    roots = np.concatenate([it["pts"][it["first"]] for it in items])
    log(f"attaching {len(roots)} roots to {len(tris)} rest triangles")
    tri_idx, bary, dist = attach(roots, P_rest, tris)
    log(f"root to rest skin distance: median {np.median(dist):.5f}, 99% {np.percentile(dist, 99):.5f}, max {dist.max():.5f}")

    o_r, F_r = skin_frames(P_rest, tris, tri_idx, bary)
    # Rest-space local coordinates of every point and normal, per item.
    off = 0
    for it in items:
        n = len(it["counts"])
        it["sl"] = slice(off, off + n)
        it["curve_of_pt"] = np.repeat(np.arange(n), it["counts"])
        local = it["pts"] - o_r[it["sl"]][it["curve_of_pt"]]
        it["local"] = np.einsum("pji,pj->pi", F_r[it["sl"]][it["curve_of_pt"]], local)  # F^T (p - o)
        if it["nrm"] is not None:
            it["nlocal"] = np.einsum("cji,cj->ci", F_r[it["sl"]], it["nrm"])
        off += n

    os.makedirs(os.path.join(args.outdir, args.name + "_clips"), exist_ok=True)
    top_path = os.path.join(args.outdir, args.name + ".usd")
    manifest_rel = f"./{args.name}.manifest.usda"
    clip_rel = []

    frames = list(range(start, end + 1))
    chunk_starts = frames[::args.chunk]
    for ci, cs in enumerate(chunk_starts):
        ce = min(cs + args.chunk, end)  # include next chunk's first frame for interpolation
        rel = f"./{args.name}_clips/{args.name}.{cs}-{ce}.usd"
        clip_rel.append((cs, rel))
        layer = Sdf.Layer.CreateNew(os.path.join(args.outdir, rel))
        for it in items:
            spec = Sdf.CreatePrimInLayer(layer, it["path"])
            spec.specifier = Sdf.SpecifierOver
            Sdf.AttributeSpec(spec, "points", Sdf.ValueTypeNames.Point3fArray)
            Sdf.AttributeSpec(spec, "extent", Sdf.ValueTypeNames.Float3Array)
            if it["nrm"] is not None:
                Sdf.AttributeSpec(spec, "normals", Sdf.ValueTypeNames.Normal3fArray)
        for f in range(cs, ce + 1):
            P = mesh_world(anim_prim, f)
            o_a, F_a = skin_frames(P, tris, tri_idx, bary)
            for it in items:
                s, cop = it["sl"], it["curve_of_pt"]
                pts = np.einsum("pij,pj->pi", F_a[s][cop], it["local"]) + o_a[s][cop]
                layer.SetTimeSample(it["path"].AppendProperty("points"), f, vec3f(pts))
                layer.SetTimeSample(it["path"].AppendProperty("extent"), f, extent(pts))
                if it["nrm"] is not None:
                    nrm = np.einsum("cij,cj->ci", F_a[s], it["nlocal"])
                    layer.SetTimeSample(it["path"].AppendProperty("normals"), f, vec3f(nrm))
        layer.Save()
        log(f"wrote clip {ci + 1}/{len(chunk_starts)}: frames {cs}-{ce}")

    # Manifest from the clip layers.
    clip_layers = [Sdf.Layer.FindOrOpen(os.path.join(args.outdir, r)) for _, r in clip_rel]
    manifest = Usd.ClipsAPI.GenerateClipManifestFromLayers(clip_layers, CRV_ROOT)
    manifest.Export(os.path.join(args.outdir, manifest_rel))

    # Top layer: copy the groom as authored, activate it, drop static points/
    # normals/extent (clips provide them) and add the clip metadata.
    src = Sdf.Layer.FindOrOpen(args.fur)
    if os.path.exists(top_path):
        os.remove(top_path)
    top = Sdf.Layer.CreateNew(top_path)
    Sdf.CopySpec(src, "/__root", top, "/__root")
    top.defaultPrim = "__root"
    top.startTimeCode, top.endTimeCode = start, end
    top.timeCodesPerSecond = top.framesPerSecond = shot.GetTimeCodesPerSecond()
    meta = top.pseudoRoot
    meta.SetInfo("metersPerUnit", UsdGeom.GetStageMetersPerUnit(shot))
    meta.SetInfo("upAxis", UsdGeom.GetStageUpAxis(shot))
    top.GetPrimAtPath(CRV_ROOT).active = True
    for it in items:
        spec = top.GetPrimAtPath(it["path"])
        for name in ANIMATED_ATTRS:
            a = spec.attributes.get(name)
            if a is not None:
                a.ClearDefaultValue()
    top.Save()

    stage = Usd.Stage.Open(top)
    clips = Usd.ClipsAPI(stage.GetPrimAtPath(CRV_ROOT))
    clips.SetClipAssetPaths(Sdf.AssetPathArray([r for _, r in clip_rel]))
    clips.SetClipPrimPath(CRV_ROOT)
    clips.SetClipActive(Vt.Vec2dArray([Gf.Vec2d(cs, i) for i, (cs, _) in enumerate(clip_rel)]))
    clips.SetClipTimes(Vt.Vec2dArray([Gf.Vec2d(start, start), Gf.Vec2d(end, end)]))
    clips.SetClipManifestAssetPath(Sdf.AssetPath(manifest_rel))
    stage.GetRootLayer().Save()
    log(f"wrote {top_path}")


if __name__ == "__main__":
    main()
