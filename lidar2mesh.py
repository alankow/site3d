#!/usr/bin/env python3
"""
lidar2mesh — IGN LiDAR HD tile (.copc.laz) -> clean 3D site model for SketchUp (.dae)

  Terrain   : ground + water + virtual points -> DTM grid -> decimated mesh
  Buildings : building points -> roof surface (real roof shapes) + vertical walls

Usage:
  python lidar2mesh.py TILE.copc.laz [-o out.dae] [--terrain-res 1.0] [--roof-res 0.5]

Coordinates: local metres, origin = south-west corner of the tile (Lambert-93 offset
written in the console and in the .dae asset). Z = IGN69 altitude.
"""
import argparse, time, sys
import numpy as np
import laspy
from scipy import ndimage
from scipy.interpolate import griddata
import pyfqmr

T0 = time.time()
def log(*a):
    print(f"[{time.time()-T0:6.1f}s]", *a, flush=True)

# IGN LiDAR HD classes
GROUND, WATER, VIRTUAL, BUILDING, BRIDGE = 2, 9, 66, 6, 17


# ---------------------------------------------------------------- rasters
def grid_stat(x, y, z, x0, y0, res, nx, ny, how):
    """Rasterise points: how = 'min' | 'max' | 'mean'. Returns array (ny, nx) with NaN where empty."""
    ix = np.clip(((x - x0) / res).astype(np.int64), 0, nx - 1)
    iy = np.clip(((y - y0) / res).astype(np.int64), 0, ny - 1)
    idx = iy * nx + ix
    out = np.full(nx * ny, np.nan)
    if how == 'mean':
        s = np.bincount(idx, weights=z, minlength=nx * ny)
        n = np.bincount(idx, minlength=nx * ny)
        m = n > 0
        out[m] = s[m] / n[m]
    else:
        fill = np.inf if how == 'min' else -np.inf
        acc = np.full(nx * ny, fill)
        (np.minimum if how == 'min' else np.maximum).at(acc, idx, z)
        m = np.isfinite(acc)
        out[m] = acc[m]
    return out.reshape(ny, nx)


def fill_holes(a):
    """Fill NaNs by linear interpolation (nearest outside the convex hull)."""
    m = np.isfinite(a)
    if m.all():
        return a
    yy, xx = np.nonzero(m)
    # thin the known cells to keep the triangulation light
    step = max(1, int(np.sqrt(m.sum() / 400_000)))
    keep = (yy % step == 0) & (xx % step == 0)
    border = m & ~ndimage.binary_erosion(m)          # always keep borders of holes
    keep |= border[yy, xx]
    pts = np.c_[xx[keep], yy[keep]]
    vals = a[yy[keep], xx[keep]]
    hy, hx = np.nonzero(~m)
    filled = griddata(pts, vals, (hx, hy), method='linear')
    bad = ~np.isfinite(filled)
    if bad.any():
        filled[bad] = griddata(pts, vals, (hx[bad], hy[bad]), method='nearest')
    out = a.copy()
    out[hy, hx] = filled
    return out


# ---------------------------------------------------------------- meshes
def grid_mesh(z, res, x0=0.0, y0=0.0):
    """Regular grid (cell centres) -> vertices, triangles."""
    ny, nx = z.shape
    xs = x0 + (np.arange(nx) + 0.5) * res
    ys = y0 + (np.arange(ny) + 0.5) * res
    X, Y = np.meshgrid(xs, ys)
    V = np.c_[X.ravel(), Y.ravel(), z.ravel()]
    i = np.arange(ny - 1)[:, None] * nx + np.arange(nx - 1)[None, :]
    i = i.ravel()
    F = np.r_[np.c_[i, i + 1, i + nx + 1], np.c_[i, i + nx + 1, i + nx]]
    return V, F


def decimate(V, F, target, preserve_border=True, aggressiveness=5):
    s = pyfqmr.Simplify()
    s.setMesh(V.astype(np.float64), F.astype(np.int32))
    s.simplify_mesh(target_count=int(target), aggressiveness=aggressiveness,
                    preserve_border=preserve_border, verbose=False)
    v, f, _ = s.getMesh()
    return v, f


# ---------------------------------------------------------------- small helpers
def remove_small_objects(mask, max_size):
    """Drop connected regions of at most max_size cells."""
    lab, n = ndimage.label(mask)
    if n == 0:
        return mask
    sizes = np.bincount(lab.ravel())
    keep = sizes > max_size; keep[0] = False
    return keep[lab]


def remove_small_holes(mask, max_size):
    """Fill holes (background regions not touching the border) of at most max_size cells."""
    holes = ~mask & ~_border_connected(~mask)
    small = holes & ~remove_small_objects(holes, max_size)
    return mask | small


def _border_connected(bg):
    lab, n = ndimage.label(bg)
    edge = np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])
    return np.isin(lab, edge[edge > 0])


# ---------------------------------------------------------------- buildings
def build_buildings(x, y, z, c, x0, y0, W, H, dtm, tr, args):
    import rasterio.features, rasterio.transform
    from shapely.geometry import shape, Polygon
    from shapely.geometry.polygon import orient
    import triangle as tri

    rr = args.roof_res
    nx, ny = int(round(W / rr)), int(round(H / rr))
    b = c == BUILDING
    roof = grid_stat(x[b], y[b], z[b], x0, y0, rr, nx, ny, 'max')   # max: ignores facade points

    # ground under each roof cell (from the DTM)
    def ground_at(px, py):
        ix = np.clip((px / tr).astype(int), 0, dtm.shape[1] - 1)
        iy = np.clip((py / tr).astype(int), 0, dtm.shape[0] - 1)
        return dtm[iy, ix]
    cx = (np.arange(nx) + 0.5) * rr; cy = (np.arange(ny) + 0.5) * rr
    CX, CY = np.meshgrid(cx, cy)
    hag = roof - ground_at(CX, CY)

    mask = np.isfinite(roof) & (hag > 2.0)
    mask = ndimage.binary_closing(mask, iterations=1)
    mask = remove_small_holes(mask, int(4 / rr**2))
    mask = remove_small_objects(mask, int(args.min_building / rr**2))

    # fill roof heights inside the mask (nearest measured cell), then denoise
    known = np.isfinite(roof) & mask
    idx = ndimage.distance_transform_edt(~known, return_distances=False, return_indices=True)
    roof_f = roof[idx[0], idx[1]]
    roof_f = ndimage.median_filter(roof_f, size=5)
    roof_f[~mask] = np.nan

    # split blocks where the roof height jumps (adjoining buildings of different heights)
    rmax = ndimage.maximum_filter(np.where(mask, roof_f, -1e9), size=3)
    rmin = ndimage.minimum_filter(np.where(mask, roof_f, 1e9), size=3)
    brk = mask & ((rmax - rmin) > args.step)
    lab, n = ndimage.label(mask & ~brk)
    sizes = ndimage.sum(np.ones_like(lab), lab, index=np.arange(1, n + 1))
    small = np.r_[False, sizes < int(args.min_building / rr**2)]
    lab[small[lab]] = 0
    # give step cells / small pieces back to the nearest region
    idx = ndimage.distance_transform_edt(lab == 0, return_distances=False, return_indices=True)
    lab = np.where(mask, lab[idx[0], idx[1]], 0).astype(np.int32)

    core = (lab > 0) & (ndimage.minimum_filter(lab, size=3) == lab) & (ndimage.maximum_filter(lab, size=3) == lab)

    # sample roof height of label k near (px, py), from core cells only (edge cells mix in facades)
    def roof_z(px, py, k):
        ix = (px / rr).astype(int); iy = (py / rr).astype(int)
        zs = np.zeros(len(px)); ns = np.zeros(len(px))
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                jx = np.clip(ix + dx, 0, nx - 1); jy = np.clip(iy + dy, 0, ny - 1)
                ok = (lab[jy, jx] == k) & core[jy, jx]
                zs += np.where(ok, roof_f[jy, jx], 0); ns += ok
        out = np.full(len(px), np.nan); m = ns > 0
        out[m] = zs[m] / ns[m]
        if (~m).any():  # fall back to a wider search
            for i in np.nonzero(~m)[0]:
                sl = (slice(max(0, iy[i]-4), iy[i]+5), slice(max(0, ix[i]-4), ix[i]+5))
                jy, jx = np.nonzero((lab[sl] == k) & core[sl])
                if not len(jy):
                    jy, jx = np.nonzero(lab[sl] == k)
                if len(jy):
                    out[i] = np.nanmean(roof_f[max(0, iy[i]-4) + jy, max(0, ix[i]-4) + jx])
        return out

    # water mask (1 m), slightly grown: an outline mostly surrounded by water is a boat
    wtr = c == WATER
    wmask = np.isfinite(grid_stat(x[wtr], y[wtr], z[wtr], x0, y0, 1.0, int(W), int(H), 'min'))
    wmask = ndimage.binary_dilation(wmask, iterations=3)
    ortho_img = None
    if args.ortho:                       # the LiDAR sees little of calm harbour water: use the photo too
        import cv2
        ortho_img = cv2.imread(args.ortho)
    def on_water(px, py):
        ix = np.clip(px.astype(int), 0, wmask.shape[1] - 1); iy = np.clip(py.astype(int), 0, wmask.shape[0] - 1)
        wet = wmask[iy, ix]
        if ortho_img is not None:
            h, w = ortho_img.shape[:2]
            u = np.clip((px / W * w).astype(int), 0, w - 1); v = np.clip(((1 - py / H) * h).astype(int), 0, h - 1)
            b, g, r = [ortho_img[v, u, i].astype(int) for i in range(3)]
            wet = wet | ((b > r + 15) & (r < 90) & (g < 120))    # dark blue = water
        return wet

    transform = rasterio.transform.Affine(rr, 0, 0, 0, rr, 0)   # local metres, y up
    interior = ndimage.binary_erosion(lab > 0, iterations=2)
    roofV, roofF, wallV, wallF, outlines = [], [], [], [], []
    nroof = nwall = 0; nb = 0
    for geom, k in rasterio.features.shapes(lab, mask=lab > 0, transform=transform):
        k = int(k)
        poly = clean_polygon(shape(geom).simplify(args.simplify, preserve_topology=True), args.min_building)
        if poly is None:
            continue
        # drop "buildings" floating on water (moored yachts are classified as buildings)
        ring = poly.buffer(2.5).exterior
        rp = np.array([ring.interpolate(d).coords[0] for d in np.arange(0, ring.length, 1.0)])
        if np.median(ground_at(rp[:, 0], rp[:, 1])) < args.sea_level or on_water(rp[:, 0], rp[:, 1]).mean() > 0.5:
            continue
        poly = orient(poly, 1.0)
        nb += 1
        outlines.append(poly)
        rings = [np.asarray(poly.exterior.coords)[:-1]] + [np.asarray(r.coords)[:-1] for r in poly.interiors]

        # --- roof: constrained triangulation of the outline + interior roof samples
        verts, segs, holes = [], [], []
        for r in rings:
            s0 = sum(len(v) for v in verts)
            verts.append(r)
            m = len(r)
            segs.append(np.c_[np.arange(m), (np.arange(m) + 1) % m] + s0)
        for r in poly.interiors:
            holes.append(np.asarray(Polygon(r).representative_point().coords)[0])
        minx, miny, maxx, maxy = poly.bounds
        jx0, jx1 = int(minx / rr), int(np.ceil(maxx / rr)); jy0, jy1 = int(miny / rr), int(np.ceil(maxy / rr))
        sub = (lab[jy0:jy1, jx0:jx1] == k) & interior[jy0:jy1, jx0:jx1]
        gy, gx = np.nonzero(sub)
        keep = (gx % 2 == 0) & (gy % 2 == 0)                  # 1 m spacing inside the roof
        ipts = np.c_[(jx0 + gx[keep] + 0.5) * rr, (jy0 + gy[keep] + 0.5) * rr]
        if len(ipts):
            from shapely import contains_xy
            ipts = ipts[contains_xy(poly.buffer(-0.3), ipts[:, 0], ipts[:, 1])]
        V2 = np.vstack(verts + ([ipts] if len(ipts) else []))
        if len(np.unique(np.round(V2, 3), axis=0)) != len(V2):
            continue                                            # duplicate points would crash Triangle
        A = dict(vertices=V2, segments=np.vstack(segs))
        if holes:
            A['holes'] = np.array(holes)
        try:
            T = tri.triangulate(A, 'pQ')
        except Exception:
            continue
        P = T['vertices']; F = T['triangles']
        Z = roof_z(P[:, 0], P[:, 1], k)
        if np.isnan(Z).any():
            Z[np.isnan(Z)] = np.nanmedian(Z)
        roofV.append(np.c_[P, Z]); roofF.append(F + nroof); nroof += len(P)

        # --- walls: each outline edge, from the roof down into the ground
        nring = 0
        for r in rings:
            m = len(r)
            zt = Z[nring:nring + m]; nring += m
            zb = ground_at(r[:, 0], r[:, 1]) - 0.3
            zb = np.minimum(zb, zt - 0.5)
            Vq = np.vstack([np.c_[r, zb], np.c_[r, zt]])        # 0..m-1 bottom, m..2m-1 top
            a = np.arange(m); b2 = (a + 1) % m
            Fq = np.r_[np.c_[a, b2, b2 + m], np.c_[a, b2 + m, a + m]]
            wallV.append(Vq); wallF.append(Fq + nwall); nwall += len(Vq)

    Vr = np.vstack(roofV); Fr = np.vstack(roofF)
    log(f'toits bruts {len(Fr):,} triangles')
    Vr, Fr = decimate(Vr, Fr, len(Fr) * args.roof_keep, preserve_border=True, aggressiveness=7)
    return Vr, Fr, np.vstack(wallV), np.vstack(wallF), nb, outlines


def clean_polygon(poly, min_area):
    """Valid, single, non-degenerate polygon with clean rings (or None)."""
    from shapely.geometry import Polygon
    from shapely.validation import make_valid
    if poly.is_empty:
        return None
    if not poly.is_valid:
        poly = make_valid(poly)
    if poly.geom_type != 'Polygon':
        polys = [g for g in getattr(poly, 'geoms', []) if g.geom_type == 'Polygon']
        if not polys:
            return None
        poly = max(polys, key=lambda g: g.area)
    holes = [h for h in poly.interiors if Polygon(h).area >= 4.0]
    poly = Polygon(poly.exterior, holes).buffer(0)
    if poly.is_empty or poly.geom_type != 'Polygon' or poly.area < min_area:
        return None
    return poly



# ---------------------------------------------------------------- roads
DEFAULT_WIDTH = {'Route à 1 chaussée': 5.0, 'Route à 2 chaussées': 7.0, 'Rond-point': 7.0,
                 'Bretelle': 5.0, 'Type autoroutier': 10.0, 'Chemin': 3.0, 'Escalier': 2.0,
                 'Sentier': 1.5, 'Piste cyclable': 2.0}
NO_SIDEWALK = {'Escalier', 'Sentier', 'Chemin', 'Piste cyclable'}


def bilinear(a, res, px, py):
    """Sample a grid of cell centres (spacing res) at points px, py."""
    fx = np.clip(px / res - 0.5, 0, a.shape[1] - 1.001); fy = np.clip(py / res - 0.5, 0, a.shape[0] - 1.001)
    ix = fx.astype(int); iy = fy.astype(int); tx = fx - ix; ty = fy - iy
    return (a[iy, ix] * (1 - tx) * (1 - ty) + a[iy, ix + 1] * tx * (1 - ty)
            + a[iy + 1, ix] * (1 - tx) * ty + a[iy + 1, ix + 1] * tx * ty)


def load_roads(path, origin, W, H, outlines, sidewalk):
    """BD TOPO road centrelines (GeoJSON, Lambert-93) -> road area, sidewalk area (local metres)."""
    import json
    from shapely.geometry import shape, box
    from shapely.ops import unary_union
    from shapely.affinity import translate
    tile = box(0, 0, W, H)
    roads, walks = [], []
    for f in json.load(open(path, encoding='utf-8'))['features']:
        pr = f['properties']; nature = pr.get('nature') or ''
        if nature not in DEFAULT_WIDTH or str(pr.get('position_par_rapport_au_sol', '0')) not in ('0', '1'):
            continue                                    # ferries, tunnels...
        w = pr.get('largeur_de_chaussee') or DEFAULT_WIDTH[nature]
        g = translate(shape(f['geometry']), -origin[0], -origin[1])
        g = shape({'type': g.geom_type, 'coordinates': np.asarray(g.coords)[:, :2].tolist()}) \
            if g.geom_type == 'LineString' else g
        a = g.buffer(w / 2, cap_style='flat', join_style='round')
        roads.append(a)
        if nature not in NO_SIDEWALK:
            walks.append(g.buffer(w / 2 + sidewalk, cap_style='flat', join_style='round'))
    if not roads:
        return None, None
    bld = unary_union([p.buffer(0.05) for p in outlines]) if outlines else None
    road = unary_union(roads).buffer(0.3).buffer(-0.3)            # merge crossings, clean slivers
    road = road.intersection(tile)
    if bld is not None:
        road = road.difference(bld)
    walk = None
    if sidewalk > 0 and walks:
        walk = unary_union(walks).difference(road.buffer(0.01)).intersection(tile)
        if bld is not None:
            walk = walk.difference(bld)
        walk = walk.buffer(-0.2).buffer(0.2)                      # drop slivers thinner than 40 cm
        walk = walk.difference(road)
    return road.simplify(0.1), (walk.simplify(0.1) if walk is not None and not walk.is_empty else None)


def polys_of(g):
    if g is None or g.is_empty:
        return []
    return [g] if g.geom_type == 'Polygon' else [p for p in getattr(g, 'geoms', []) if p.geom_type == 'Polygon']


def terrain_with_roads(Vt, dtm, tr, W, H, road, walk, curb):
    """Re-mesh the terrain so its edges follow road and sidewalk outlines.
    Returns parts: terrain, roads, sidewalks (raised slabs) and curbs."""
    import triangle as tri
    from shapely.ops import unary_union
    from shapely.geometry import box
    from shapely import contains_xy
    from scipy.spatial import cKDTree
    areas = polys_of(road) + polys_of(walk)
    from shapely import set_precision
    lines = unary_union([box(0, 0, W, H).boundary] + [p.boundary for p in areas]).segmentize(2.0)
    lines = unary_union(set_precision(lines, 0.01))       # snap to 1 cm, then node again: no crossings
    pts, index, segs = [], {}, set()
    def vid(xy):
        k = (round(xy[0], 2), round(xy[1], 2))
        if k not in index:
            index[k] = len(pts); pts.append(k)
        return index[k]
    for ln in (lines.geoms if hasattr(lines, 'geoms') else [lines]):
        c = list(ln.coords)
        for a, b in zip(c[:-1], c[1:]):
            ia, ib = vid(a), vid(b)
            if ia != ib:
                segs.add((min(ia, ib), max(ia, ib)))
    P = np.array(pts)
    # terrain detail points, away from the constraints
    tp = Vt[:, :2]
    tp = tp[(tp[:, 0] > 0.05) & (tp[:, 0] < W - 0.05) & (tp[:, 1] > 0.05) & (tp[:, 1] < H - 0.05)]
    d, _ = cKDTree(P).query(tp)
    tp = tp[d > 0.4]
    tp = np.unique(np.round(tp, 2), axis=0)
    V2 = np.vstack([P, tp])
    T = tri.triangulate(dict(vertices=V2, segments=np.array(sorted(segs))), 'pQ')
    V = T['vertices']; F = T['triangles']
    Z = bilinear(dtm, tr, V[:, 0], V[:, 1])
    cen = V[F].mean(axis=1)
    in_road = np.zeros(len(F), bool); in_walk = np.zeros(len(F), bool)
    for p in polys_of(road):
        in_road |= contains_xy(p, cen[:, 0], cen[:, 1])
    for p in polys_of(walk):
        in_walk |= contains_xy(p, cen[:, 0], cen[:, 1])
    V3 = np.c_[V, Z]
    parts = {'Terrain': (V3, F[~in_road & ~in_walk]), 'Routes': (V3, F[in_road])}
    # sidewalks: same triangles, raised; vertical curb along every outline
    if in_walk.any():
        parts['Trottoirs'] = (V3 + [0, 0, curb], F[in_walk])
        cv, cf, n = [], [], 0
        for p in polys_of(walk):
            for ring in [p.exterior] + list(p.interiors):
                r = np.asarray(ring.segmentize(2.0).coords)[:-1]
                m = len(r)
                if m < 3:
                    continue
                z = bilinear(dtm, tr, r[:, 0], r[:, 1])
                cv.append(np.vstack([np.c_[r, z - 0.02], np.c_[r, z + curb]]))
                a = np.arange(m); b = (a + 1) % m
                cf.append(np.r_[np.c_[a, b + m, b], np.c_[a, a + m, b + m]] + n); n += 2 * m
        if cv:
            parts['Bordures'] = (np.vstack(cv), np.vstack(cf))
    return parts


# ---------------------------------------------------------------- export
def export_dae(path, origin, size, parts, ortho=None):
    """parts: (name, V, F, rgb, textured). Textured parts get the orthophoto, projected from above."""
    import collada, os
    from collada import source, geometry, material, scene, asset
    mesh = collada.Collada()
    mesh.assetInfo.unitname = 'meter'; mesh.assetInfo.unitmeter = 1.0
    mesh.assetInfo.upaxis = asset.UP_AXIS.Z_UP
    mesh.assetInfo.title = f'Lambert-93 origin {origin[0]:.0f} {origin[1]:.0f} (IGN69)'
    tex_mat = None
    if ortho:
        img = material.CImage('ortho-img', os.path.basename(ortho))
        surf = material.Surface('ortho-surface', img)
        samp = material.Sampler2D('ortho-sampler', surf)
        tmap = material.Map(samp, 'UVSET0')
        eff = material.Effect('ortho-effect', [surf, samp], 'lambert', diffuse=tmap, double_sided=False)
        tex_mat = material.Material('ortho-material', 'Orthophoto', eff)
        mesh.images.append(img); mesh.effects.append(eff); mesh.materials.append(tex_mat)
    nodes = []
    for name, V, F, rgb, textured in parts:
        V = np.asarray(V, dtype=np.float64); F = np.asarray(F, dtype=np.int32)
        used, F = np.unique(F, return_inverse=True)          # keep only the vertices this part uses
        V = V[used]; F = F.reshape(-1, 3).astype(np.int32)
        V = np.round(V, 3)                                    # mm precision: smaller file
        use_tex = textured and tex_mat is not None
        if use_tex:
            mat = tex_mat
        else:
            eff = material.Effect(f'{name}-effect', [], 'lambert', diffuse=(*rgb, 1.0), double_sided=False)
            mat = material.Material(f'{name}-material', name, eff)
            mesh.effects.append(eff); mesh.materials.append(mat)
        srcs = [source.FloatSource(f'{name}-verts', V.ravel(), ('X', 'Y', 'Z'))]
        il = source.InputList(); il.addInput(0, 'VERTEX', f'#{name}-verts')
        if use_tex:
            uv = np.c_[V[:, 0] / size[0], V[:, 1] / size[1]]            # orthogonal projection from above
            srcs.append(source.FloatSource(f'{name}-uv', uv.ravel(), ('S', 'T')))
            il.addInput(0, 'TEXCOORD', f'#{name}-uv', set='0')
        geom = geometry.Geometry(mesh, f'{name}-geom', name, srcs)
        ts = geom.createTriangleSet(F.ravel(), il, f'{name}-mat')
        geom.primitives.append(ts); mesh.geometries.append(geom)
        mn = scene.MaterialNode(f'{name}-mat', mat, inputs=[('UVSET0', 'TEXCOORD', '0')] if use_tex else [])
        nodes.append(scene.Node(name, children=[scene.GeometryNode(geom, [mn])]))
    root = scene.Node('Site', children=nodes)
    mesh.scenes.append(scene.Scene('scene', [root])); mesh.scene = mesh.scenes[0]
    mesh.write(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('laz')
    ap.add_argument('-o', '--out', default=None)
    ap.add_argument('--terrain-res', type=float, default=1.0, help='DTM cell size (m)')
    ap.add_argument('--roof-res', type=float, default=0.5, help='roof raster cell size (m)')
    ap.add_argument('--terrain-faces', type=int, default=120_000, help='target triangles for the terrain')
    ap.add_argument('--roof-keep', type=float, default=0.3, help='share of roof triangles kept after simplification')
    ap.add_argument('--ortho', default=None,
                    help='orthophoto image covering exactly the tile (north up), draped on terrain and roofs')
    ap.add_argument('--roads', default=None, help='BD TOPO troncon_de_route GeoJSON (Lambert-93)')
    ap.add_argument('--sidewalk', type=float, default=2.0, help='sidewalk width (m), 0 = none')
    ap.add_argument('--curb', type=float, default=0.15, help='sidewalk height (m)')
    ap.add_argument('--flat-roads', action='store_true', help='plain asphalt colour instead of the orthophoto')
    ap.add_argument('--min-building', type=float, default=12.0, help='smallest building kept (m²)')
    ap.add_argument('--step', type=float, default=2.0, help='roof height jump that splits two buildings (m)')
    ap.add_argument('--sea-level', type=float, default=0.5,
                    help='buildings whose ground is below this altitude are dropped (boats), use -100 to keep all')
    ap.add_argument('--simplify', type=float, default=0.7, help='outline simplification (m)')
    args = ap.parse_args()
    out = args.out or args.laz.replace('.copc.laz', '.dae').replace('.laz', '.dae')

    log('lecture', args.laz)
    las = laspy.read(args.laz)
    x = np.asarray(las.x); y = np.asarray(las.y); z = np.asarray(las.z)
    c = np.asarray(las.classification)
    x0 = np.floor(las.header.mins[0]); y0 = np.floor(las.header.mins[1])
    W = np.ceil(las.header.maxs[0]) - x0; H = np.ceil(las.header.maxs[1]) - y0
    log(f'{len(x):,} points, emprise {W:.0f} x {H:.0f} m, origine Lambert-93 ({x0:.0f}, {y0:.0f})')

    # ---------------- terrain
    tr = args.terrain_res
    nx, ny = int(round(W / tr)), int(round(H / tr))
    g = np.isin(c, [GROUND, WATER, VIRTUAL])
    dtm = grid_stat(x[g], y[g], z[g], x0, y0, tr, nx, ny, 'mean')
    log(f'MNT {nx}x{ny}, {np.isfinite(dtm).mean()*100:.0f}% de cellules mesurées')
    dtm = fill_holes(dtm)
    Vt, Ft = grid_mesh(dtm, tr)
    log(f'terrain brut {len(Ft):,} triangles')
    Vt, Ft = decimate(Vt, Ft, args.terrain_faces)
    log(f'terrain simplifié {len(Ft):,} triangles')

    # ---------------- buildings
    Vr, Fr, Vw, Fw, nb, outlines = build_buildings(x, y, z, c, x0, y0, W, H, dtm, tr, args)
    log(f'{nb} bâtiments : toits {len(Fr):,} triangles, murs {len(Fw):,} triangles')

    # ---------------- export
    ortho = args.ortho
    if ortho:
        import os, shutil
        dst = os.path.join(os.path.dirname(os.path.abspath(out)), os.path.basename(ortho))
        if os.path.abspath(ortho) != dst:
            shutil.copy(ortho, dst)                     # the .dae references the image by file name
    ground = [('Terrain', Vt, Ft, (0.80, 0.80, 0.78), True)]
    if args.roads:
        road, walk = load_roads(args.roads, (x0, y0), W, H, outlines, args.sidewalk)
        if road is not None:
            pr = terrain_with_roads(Vt, dtm, tr, W, H, road, walk, args.curb)
            log(f'voirie {road.area:,.0f} m², trottoirs {walk.area if walk is not None else 0:,.0f} m², '
                f'terrain re-maillé {sum(len(f) for _, f in pr.values()):,} triangles')
            look = {'Terrain': ((0.80, 0.80, 0.78), True), 'Routes': ((0.45, 0.45, 0.47), not args.flat_roads),
                    'Trottoirs': ((0.78, 0.76, 0.72), not args.flat_roads), 'Bordures': ((0.70, 0.70, 0.70), False)}
            ground = [(k, v, f, *look[k]) for k, (v, f) in pr.items()]
    export_dae(out, (x0, y0), (W, H), ground + [
        ('Toitures', Vr, Fr, (0.97, 0.97, 0.97), True),
        ('Facades', Vw, Fw, (0.90, 0.90, 0.90), False),
    ], ortho=ortho)
    log('écrit', out)


if __name__ == '__main__':
    main()
