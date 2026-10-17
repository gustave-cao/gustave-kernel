# Provenance des fichiers de test STEP

Tous les fichiers de ce dossier ont été **écrits à la main** pour le projet Gustave
(licence Apache-2.0, comme le dépôt), à partir de la connaissance publique du format
(ISO 10303-21) et des schémas EXPRESS diffusés librement. Aucun fichier tiers, aucun
texte de la norme.

| Fichier | Contenu |
|---|---|
| `cylinder.stp` | Cylindre r = 10, h = 20 : deux plans, une face cylindrique bornée par les deux cercles et une arête de couture |
| `sphere.stp` | Sphère r = 10 en deux hémisphères partageant l'équateur (fermeture par les pôles) |
| `cone.stp` | Tronc de cône r = 5 → 10 sur h = 10, angles en degrés (unité convertie) |
| `torus.stp` | Tore R = 20, r = 5 : une face bornée par une boucle-sommet (domaine paramétrique entier), en-tête AP242 |
| `bspline_box.stp` | Cube de 10 mm dont la face supérieure est un dôme B-spline rationnel bi-quadratique (instance complexe), une arête B-spline |
| `assembly.stp` | Assemblage en pouces : deux occurrences (NAUO + ITEM_DEFINED_TRANSFORMATION) d'une cheville en FACETED_BREP |
| `tube.stp` | Tube r = 10 / r = 4, h = 20 : faces planes annulaires (trous circulaires), cylindre intérieur de sens inversé |
