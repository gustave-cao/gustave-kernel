# gustave-kernel

Interface du noyau géométrique de la suite Gustave, premier backend Rust (polyédrique)
et suite de conformance. Spécification : `docs/01-ARCHITECTURE.md` §2–§3 et
`docs/adr/0002-noyau-geometrique.md` du dépôt méta.

- Licence : Apache-2.0
- Statut : `kernel-api`, `kernel-mesh` et `kernel-conformance` utilisables ; backend OCCT
  (`kernel-occt-sys`, `kernel-occt`) à venir.

## Crates

| Crate | Rôle |
|---|---|
| `kernel-api` | Trait `Kernel` indépendant du backend, `Profile` (régions planes validées), nommage topologique persistant (`TopoId`, `TopoHistory`, `resolve`), `Mesh`, formats d'échange (STL binaire/ASCII, OBJ, glTF binaire `.glb`, 3MF ; lecture STL). |
| `kernel-mesh` | Backend polyédrique : solides = maillages triangulés fermés. Extrusion, révolution, booléens BSP, transformations, propriétés de masse exactes pour le maillage. |
| `kernel-conformance` | Cas de conformance génériques (`run_all(&impl Kernel)`) : volumes analytiques, booléens, nommage persistant, exports relisibles, erreurs typées. |

Dépendances : `gustave-math` et `gustave-geom` (dépôt `gustave-core`, par chemin + version),
`thiserror`, `serde`, `serde_json`, `zip` — toutes sous licences permissives
(MIT/Apache-2.0/Zlib/BSD), voir `deny.toml`.

## Conception

### Profils
Un `Profile` = boucle extérieure + trous, chacun formé de segments `Curve2` (lignes, arcs,
cercles, polylignes à renflements, NURBS) placés par un repère `Transform3` (plan
d'esquisse, rigide). La construction valide : boucles fermées à la tolérance près,
segments non dégénérés, absence d'auto-intersection et d'intersection entre boucles,
trous intérieurs et non imbriqués. L'orientation est normalisée (extérieur trigonométrique,
trous horaires) **sans changer les étiquettes** (`tag`) des segments, qui servent au
nommage persistant. `Profile::from_curves` retrouve les boucles dans un ensemble de
courbes non ordonnées (appariement des extrémités), les imbrique par inclusion et produit
un profil par contour extérieur (les îlots dans un trou deviennent des profils).

### Nommage topologique persistant
Chaque face reçoit un `TopoId { feature, role }` dérivé de son **origine** :
`StartCap`, `EndCap`, `Side { loop_index, segment_index }` (extrusion),
`Revolved { … }` (révolution), `FromInput { input, original }` (booléens),
`Imported { index }`. Chaque opération renvoie un `TopoHistory`
(généré / modifié / supprimé). `resolve` retrouve la face courante d'une référence avec la
priorité : origine exacte → descendance (historiques et emboîtement `FromInput`) →
correspondance géométrique (normale + centroïde) → échec explicite.

### Backend polyédrique (`kernel-mesh`)
Approximatif **par construction** et honnête là-dessus : les courbes et la révolution sont
discrétisées à une tolérance cordale configurable (0,01 mm par défaut ; la révolution
répartit ce budget entre profil et angle), donc l'écart de volume au solide exact est
borné par `aire × tolérance` (valeur exposée par `Kernel::approximation_tolerance`).

- **Triangulation** maison des profils : découpe d'oreilles avec ponts vers les trous,
  prédicat exact `orient2d`, sommets colinéaires conservés (pas de jonction en T avec les
  faces latérales), tolérance de planéité optionnelle pour les booléens.
- **Extrusion / révolution** : maillages fermés, orientés vers l'extérieur, un `TopoId`
  par triangle ; sommets sur l'axe partagés (pas de triangles dégénérés).
- **Booléens** : algorithme classique d'arbres BSP (autopartition, plans des polygones,
  epsilon de coupe), écrit ici. Accélérations : les triangles loin de la frontière de
  l'autre solide (boîtes englobantes disjointes, grille uniforme) sont classés par
  composante connexe avec un seul nombre d'enroulement ; les triangles proches sont
  regroupés en grappes compactes, chacune découpée par un arbre BSP **local**
  construit à partir des polygones de l'autre solide rognés à la boîte de la grappe
  (ce qui garde la classification exacte dans cette boîte). Ensuite : soudure des
  sommets, suppression des éclats, insertion des sommets en jonction en T, fusion des
  fragments coplanaires d'une même face, suppression des sommets colinéaires et
  re-triangulation → maillage fermé 2-variété (vérifié ; sinon `BooleanFailed`).
- **Propriétés de masse** exactes pour le maillage : tétraèdres signés depuis le centre de
  la boîte englobante, moments d'ordre 2 par la formule des moments barycentriques,
  tenseur d'inertie ramené au centre de gravité.
- **Non pris en charge** (réponse `KernelError::Unsupported`) : congés, chanfreins, coques,
  dépouille.

### Formats d'échange (`kernel_api::io`)
Écrits à partir des spécifications publiques : STL binaire et ASCII, OBJ (un groupe par
face nommée), glTF 2.0 binaire minimal (positions, normales, indices `u32`, segments
JSON/BIN alignés sur 4 octets, mise à l'échelle mm → m optionnelle), 3MF (archive ZIP :
`[Content_Types].xml`, `_rels/.rels`, `3D/3dmodel.model`). Lecteur STL binaire/ASCII avec
limites (taille, nombre de triangles), ne panique jamais (tests de propriétés).

## Utilisation

```sh
cargo test                                     # tests unitaires, propriétés, conformance
cargo clippy --all-targets -- -D warnings
cargo run --release -p kernel-mesh --example plate -- /tmp/sortie   # plaque + exports
cargo run --release -p kernel-mesh --example perf                   # mesures
```

## Performances mesurées (release, machine de CI 4 cœurs)

| Cas | Temps |
|---|---|
| Validation d'un profil de 1000 segments | ≈ 2 ms |
| Extrusion d'un profil non convexe de 1000 segments | ≈ 1,5 ms (budget : 50 ms, testé) |
| Plaque 100×50 avec 4 trous moins une rainure (exemple `plate`) | ≈ 5 ms |
| Booléens de deux sphères de 10 200 triangles (union / différence / intersection) | ≈ 115 / 80 / 50 ms |

## Limites connues
- Géométrie approchée (facettes) ; pas de B-rep exact, pas de congés/chanfreins/coques.
- `tessellate` renvoie le maillage du solide : une tolérance plus fine que celle du noyau
  ne peut pas être honorée sans la géométrie exacte.
- Les configurations en contact par une arête ou un sommet seulement donnent un résultat
  non 2-variété, signalé par `BooleanFailed` plutôt que renvoyé silencieusement.
- Le nommage des arêtes (`EdgeRef`) est défini par paire de faces adjacentes ; le backend
  polyédrique ne l'exploite pas encore.
