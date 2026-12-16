#!/usr/bin/env python3
"""
Site 3D — address -> IGN LiDAR HD tile -> 3D site model for SketchUp.

  python server.py            then open http://localhost:8765

Downloads (IGN Géoplateforme, open data): LiDAR HD tile (.copc.laz), BD ORTHO image,
BD TOPO road centrelines. Everything is cached in ./data/<tile>/.
"""
import io, json, math, os, re, subprocess, sys, threading, time, uuid, zipfile
from pathlib import Path

import requests
from flask import Flask, jsonify, request, send_file, send_from_directory, abort
from pyproj import Transformer

HERE = Path(__file__).resolve().parent
DATA = Path(os.environ.get('SITE3D_DATA', HERE / 'data'))
DATA.mkdir(parents=True, exist_ok=True)

GEOPF = 'https://data.geopf.fr'
TILE_INDEX = GEOPF + '/tms/1.0.0/IGNF_NUAGES-DE-POINTS-LIDAR-HD-produit/{z}/{x}/{y}.pbf'
WMS = (GEOPF + '/wms-r/wms?SERVICE=WMS&VERSION=1.3.0&REQUEST=GetMap&LAYERS=ORTHOIMAGERY.ORTHOPHOTOS'
       '&STYLES=&CRS=EPSG:2154&BBOX={x0},{y0},{x1},{y1}&WIDTH={px}&HEIGHT={px}&FORMAT=image/jpeg')
WFS = (GEOPF + '/wfs/ows?SERVICE=WFS&VERSION=2.0.0&REQUEST=GetFeature&TYPENAMES=BDTOPO_V3:troncon_de_route'
       '&SRSNAME=EPSG:2154&BBOX={x0},{y0},{x1},{y1},EPSG:2154&OUTPUTFORMAT=application/json'
       '&COUNT=5000&STARTINDEX={start}')
UA = {'User-Agent': 'site3d/1.0 (lidar2mesh)'}

to_l93 = Transformer.from_crs('EPSG:4326', 'EPSG:2154', always_xy=True)
to_wgs = Transformer.from_crs('EPSG:2154', 'EPSG:4326', always_xy=True)

app = Flask(__name__, static_folder=None)
JOBS = {}


# ---------------------------------------------------------------- tile lookup
def tile_name(x, y):
    """IGN LiDAR HD tiles are 1 km squares named by their north-west corner (km)."""
    return f'LHD_FXX_{int(x // 1000):04d}_{int(y // 1000) + 1:04d}'


def lonlat_to_xyz(lon, lat, z):
    n = 2 ** z
    x = int((lon + 180) / 360 * n)
    y = int((1 - math.asinh(math.tan(math.radians(lat))) / math.pi) / 2 * n)
    return x, y


def find_tile_url(lon, lat, name):
    """Read the IGN vector-tile index around (lon, lat) and return the download URL of `name`."""
    import mapbox_vector_tile
    for z in (13, 12, 14):
        tx, ty = lonlat_to_xyz(lon, lat, z)
        r = requests.get(TILE_INDEX.format(z=z, x=tx, y=ty), headers=UA, timeout=30)
        if r.status_code != 200 or not r.content:
            continue
        for layer in mapbox_vector_tile.decode(r.content).values():
            for f in layer['features']:
                p = f.get('properties', {})
                if str(p.get('name', '')).startswith(name) and p.get('url'):
                    return p['url'], p.get('metadata')
    return None, None


def tile_info(lon, lat):
    x, y = to_l93.transform(lon, lat)
    name = tile_name(x, y)
    x0 = int(x // 1000) * 1000; y0 = int(y // 1000) * 1000
    corners = [to_wgs.transform(cx, cy) for cx, cy in
               [(x0, y0), (x0 + 1000, y0), (x0 + 1000, y0 + 1000), (x0, y0 + 1000)]]
    return dict(name=name, x0=x0, y0=y0, corners=[[la, lo] for lo, la in corners],
                cached=(DATA / name / 'model.dae').exists())


@app.get('/api/tile')
def api_tile():
    lon = float(request.args['lon']); lat = float(request.args['lat'])
    info = tile_info(lon, lat)
    try:
        url, meta = find_tile_url(lon, lat, info['name'])
    except Exception as e:
        return jsonify(info | dict(available=False, error=f'Index IGN injoignable : {e}'))
    info['available'] = bool(url)
    info['url'] = url
    if meta:
        try:
            m = json.loads(meta)
            info['acquisition'] = m.get('date_fin_acquisition')
            info['points'] = m.get('nombre_points')
        except Exception:
            pass
    return jsonify(info)


# ---------------------------------------------------------------- build job
def download(url, dest, job, label, expect_mb=None):
    if dest.exists() and dest.stat().st_size > 0:
        job['log'].append(f'{label} : déjà en cache')
        return
    tmp = dest.with_suffix(dest.suffix + '.part')
    with requests.get(url, headers=UA, stream=True, timeout=120) as r:
        r.raise_for_status()
        total = int(r.headers.get('Content-Length') or 0) or (expect_mb or 0) * 1e6
        done = 0; last = 0
        with open(tmp, 'wb') as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk); done += len(chunk)
                if time.time() - last > 0.5:
                    job['step'] = f'{label} : {done / 1e6:.0f} Mo' + (f' / {total / 1e6:.0f} Mo' if total else '')
                    last = time.time()
    if dest.suffix in ('.jpg',) and not open(tmp, 'rb').read(3) == b'\xff\xd8\xff':
        raise RuntimeError(f'{label} : le serveur a renvoyé autre chose qu\'une image')
    tmp.replace(dest)
    job['log'].append(f'{label} : {dest.stat().st_size / 1e6:.1f} Mo')


def fetch_roads(x0, y0, dest, job):
    if dest.exists():
        job['log'].append('Routes BD TOPO : déjà en cache')
        return
    feats, start = [], 0
    while True:
        job['step'] = f'Routes BD TOPO : {len(feats)} tronçons'
        r = requests.get(WFS.format(x0=x0, y0=y0, x1=x0 + 1000, y1=y0 + 1000, start=start), headers=UA, timeout=120)
        r.raise_for_status()
        page = r.json().get('features', [])
        feats += page
        if len(page) < 5000:
            break
        start += 5000
    dest.write_text(json.dumps({'type': 'FeatureCollection', 'features': feats}), encoding='utf-8')
    job['log'].append(f'Routes BD TOPO : {len(feats)} tronçons')


def run_build(job, lon, lat, opts):
    try:
        info = tile_info(lon, lat)
        name, x0, y0 = info['name'], info['x0'], info['y0']
        folder = DATA / name; folder.mkdir(parents=True, exist_ok=True)
        job['tile'] = name
        job['step'] = 'Recherche de la dalle dans l\'index IGN'
        url, _ = find_tile_url(lon, lat, name)
        if not url:
            raise RuntimeError('Pas de dalle LiDAR HD publiée ici pour l\'instant.')
        laz = folder / 'tile.copc.laz'
        ortho = folder / 'ortho.jpg'
        roads = folder / 'routes.geojson'
        download(url, laz, job, 'Nuage de points LiDAR HD', expect_mb=150)
        download(WMS.format(x0=x0, y0=y0, x1=x0 + 1000, y1=y0 + 1000, px=opts.get('ortho_px', 5000)),
                 ortho, job, 'Orthophoto BD ORTHO')
        fetch_roads(x0, y0, roads, job)

        job['step'] = 'Génération du modèle 3D'
        out = folder / 'model.dae'
        cmd = [sys.executable, str(HERE / 'lidar2mesh.py'), str(laz), '-o', str(out),
               '--ortho', str(ortho), '--roads', str(roads),
               '--sidewalk', str(opts.get('sidewalk', 2.0))]
        if opts.get('flat_roads'):
            cmd.append('--flat-roads')
        p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                             encoding='utf-8', errors='replace')
        for line in p.stdout:
            line = line.rstrip()
            if line:
                job['step'] = 'Génération : ' + re.sub(r'^\[\s*[\d.]+s\]\s*', '', line)
                job['log'].append(line)
        if p.wait() != 0:
            raise RuntimeError('La génération a échoué (voir le journal).')
        (folder / 'origine.txt').write_text(
            f'Dalle {name}\nOrigine du modèle (coin sud-ouest) en Lambert-93 : X={x0} Y={y0}\n'
            f'Altitudes : IGN69 (m)\nCentre : {lat:.6f}, {lon:.6f}\n', encoding='utf-8')
        job['files'] = ['model.dae', 'ortho.jpg']
        job['state'] = 'done'; job['step'] = 'Terminé'
    except Exception as e:
        job['state'] = 'error'; job['step'] = str(e); job['log'].append(f'ERREUR : {e}')


@app.post('/api/build')
def api_build():
    d = request.get_json(force=True)
    jid = uuid.uuid4().hex[:8]
    JOBS[jid] = dict(state='running', step='Démarrage', log=[], tile=None)
    threading.Thread(target=run_build, args=(JOBS[jid], float(d['lon']), float(d['lat']), d.get('options', {})),
                     daemon=True).start()
    return jsonify(id=jid)


@app.get('/api/job/<jid>')
def api_job(jid):
    j = JOBS.get(jid) or abort(404)
    return jsonify(j)


@app.get('/files/<name>/<path:fname>')
def files(name, fname):
    if not re.fullmatch(r'LHD_FXX_\d{4}_\d{4}', name):
        abort(404)
    return send_from_directory(DATA / name, fname)


@app.get('/zip/<name>')
def zip_tile(name):
    if not re.fullmatch(r'LHD_FXX_\d{4}_\d{4}', name):
        abort(404)
    folder = DATA / name
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w', zipfile.ZIP_DEFLATED) as z:
        for f in ('model.dae', 'ortho.jpg', 'origine.txt'):
            if (folder / f).exists():
                arc = f'{name}.dae' if f == 'model.dae' else f
                if f == 'model.dae':      # keep the texture reference valid inside the zip
                    z.writestr(arc, (folder / f).read_text(encoding='utf-8'))
                else:
                    z.write(folder / f, arc)
    buf.seek(0)
    return send_file(buf, mimetype='application/zip', as_attachment=True, download_name=f'{name}_site3d.zip')


@app.get('/')
def index():
    return send_from_directory(HERE / 'static', 'index.html')


if __name__ == '__main__':
    port = int(os.environ.get('PORT', 8765))
    host = os.environ.get('HOST', '127.0.0.1')
    print(f'Site 3D : http://localhost:{port}   (données : {DATA})')
    app.run(host=host, port=port, threaded=True)
