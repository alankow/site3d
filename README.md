# Site 3D

Tape une adresse, choisis la dalle LiDAR HD de l'IGN (1 km²), clique sur **Générer** :
le serveur télécharge le nuage de points, l'orthophoto et les routes, puis produit un
modèle 3D pour SketchUp (`.dae`) avec :

- le terrain (MNT LiDAR), re-maillé le long des routes ;
- les bâtiments avec leurs vraies toitures et des façades verticales ;
- les routes (BD TOPO) et des trottoirs surélevés ;
- l'orthophoto plaquée sur le sol et les toits.

Aperçu 3D dans la page et téléchargement d'un `.zip` (`.dae` + `ortho.jpg` + `origine.txt`).

## Windows
Double-clic sur `start.bat`. Le premier lancement installe l'environnement Python
(Python 3.11 à 3.13 ; installé automatiquement s'il manque). La page s'ouvre sur
http://localhost:8765. Les fichiers générés sont dans `data\<dalle>\`.

## Docker (Unraid, NAS…)
L'image est construite automatiquement à chaque mise à jour du dépôt :
```
docker run -d --name site3d --restart unless-stopped \
  -p 8765:8765 -v /mnt/user/appdata/site3d:/data ghcr.io/alankow/site3d:latest
```
Unraid : *Docker → Add Container*, Repository `ghcr.io/alankow/site3d:latest`,
port 8765 → 8765, chemin `/data` → `/mnt/user/appdata/site3d`.

Pour construire l'image soi-même : `docker build -t site3d .`

## En ligne de commande
```
python lidar2mesh.py dalle.copc.laz --ortho ortho.jpg --roads routes.geojson [--flat-roads] [--sidewalk 2]
```

## Import dans SketchUp
Fichier → Importer → COLLADA (.dae), en gardant `ortho.jpg` à côté du `.dae`.
Origine du modèle = coin sud-ouest de la dalle en Lambert-93 (voir `origine.txt`), Z = altitude IGN69.

Données : IGN — LiDAR HD, BD ORTHO, BD TOPO (Licence Ouverte Etalab 2.0).
