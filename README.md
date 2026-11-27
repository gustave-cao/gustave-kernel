<img src="assets/logo.svg" width="88" align="right" alt="Logo Gustave">

# gustave-kernel

Interface du noyau géométrique de la suite Gustave, premier backend Rust (polyédrique)
et suite de conformance. Spécification : `docs/01-ARCHITECTURE.md` §2–§3 et
`docs/adr/0002-noyau-geometrique.md` du dépôt méta.

- Licence : Apache-2.0
- Copyright 2026 Gustave contributors — Apache-2.0 (`LICENSE`, `NOTICE`)
- Statut : `gustave-topo-naming`, `kernel-api`, `kernel-mesh` (avec chanfreins et congés),
  `kernel-conformance` (avec le corpus de nommage topologique) et `kernel-step` (STEP)
  utilisables ; backend OCCT (`kernel-occt-sys`, `kernel-occt`) à venir.

## Crates

| Crate | Rôle |
|---|---|
| `gustave-topo-naming` | Nommage topologique persistant, indépendant du backend : `TopoId` (faces), `EdgeId` (arêtes), `VertexId` (sommets), forme texte aller-retour (`Display` / `FromStr`), `TopoHistory`, descripteurs géométriques, résolution en 4 étapes (`Resolver` : nom exact → lignée → géométrie → `NeedsRepair` avec candidats). |
| `kernel-api` | Trait `Kernel` indépendant du backend (dont `edges`, `vertices`, `chamfer_edges`, `fillet_edges`), `Profile` (régions planes validées), réexport du nommage (`gustave-topo-naming`), topologie nommée d'un maillage (`Mesh::topology` : arêtes et sommets nommés), `Mesh`, formats d'échange (STL binaire/ASCII, OBJ, glTF binaire `.glb`, 3MF ; lecture STL, OBJ, 3MF et glTF). |
| `kernel-mesh` | Backend polyédrique : solides = maillages triangulés fermés. Extrusion, révolution, booléens BSP, chanfreins (exacts) et congés (facettés), balayage hélicoïdal de filetage, transformations, propriétés de masse exactes pour le maillage. |
| `kernel-conformance` | Cas de conformance génériques (`run_all(&impl Kernel)`) : volumes analytiques, booléens, chanfreins / congés, nommage persistant, **corpus de régression du nommage** (`corpus`), exports relisibles, erreurs typées. |
| `kernel-step` | STEP (ISO 10303-21, schémas AP214 / AP242) : analyseur/écrivain du format d'échange, export des solides polyédriques en B-rep à faces planes, import des B-rep (plans, cylindres, cônes, sphères, tores, B-splines) en maillages fermés, unités, structure produit, assemblages. |

Dépendances : `gustave-math` et `gustave-geom` (dépôt `gustave-core`, par chemin + version),
`thiserror`, `serde`, `serde_json`, `zip` — toutes sous licences permissives
(MIT/Apache-2.0/Zlib/BSD), voir `deny.toml`. `kernel-step` n'ajoute aucune dépendance
externe (`kernel-api`, `kernel-mesh` pour la triangulation, `thiserror`) ;
`gustave-topo-naming` ne dépend que de `gustave-math`, `serde` et `thiserror` (le plan,
doc 02, le plaçait dans `gustave-core` : il vit ici, à côté de son seul utilisateur, et
s'en extraira tel quel).

## Conception

### Profils
Un `Profile` = boucle extérieure + trous, chacun formé de segments `Curve2` (lignes, arcs,
cercles, polylignes à renflements, NURBS) placés par un repère `Transform3` (plan
d'esquisse, rigide). La construction valide : boucles fermées à la tolérance près,
segments non dégénérés, absence d'auto-intersection et d'intersection entre boucles,
trous intérieurs et non imbriqués. L'orientation est normalisée (extérieur trigonométrique,
trous horaires) **sans changer les étiquettes** (`tag`) des segments, qui servent au
nommage persistant. Chaque segment stocke sa courbe **dans le sens de parcours** : un arc
ou un cercle parcouru en sens horaire devient un `Curve2::ArcCw` (`Curve2::reversed`,
exact). L'ancien drapeau `ProfileSegment::reversed` (contournement d'avant les arcs
horaires) est déprécié : toujours faux après construction, replié dans la courbe par
`Profile::new` / `ProfileSegment::normalized` et à la lecture des données sérialisées qui
le portent encore ; il n'est plus jamais écrit. `Profile::from_curves` retrouve les boucles dans un ensemble de
courbes non ordonnées (appariement des extrémités), les imbrique par inclusion et produit
un profil par contour extérieur (les îlots dans un trou deviennent des profils).

### Nommage topologique persistant (`gustave-topo-naming`)
Chaque face reçoit un `TopoId { feature, role }` dérivé de son **origine** :
`StartCap`, `EndCap`, `Side { loop_index, segment_index }` (extrusion),
`Revolved { … }` (révolution), `FromInput { input, original }` (booléens),
`Imported { index }`, `Fillet { edge }` / `Chamfer { edge }` (face créée à la place d'une
arête), `Corner { vertex }` (coin sphérique d'un congé), `Instance { index, original }`
(copie `k` d'une répétition ou d'un miroir), `Offset { original }` (paroi intérieure
d'une coque, parallèle à la face d'origine), `Thread { part }` (faces d'un filetage
modélisé : `flank[+]`, `flank[-]`, `crest`, `root`, `runout`). Forme texte :
`Extrude1/side[2:5]`, `Extrude1/end`, `Cut1/in0(Extrude1/side[2:5])`,
`Fillet1/fillet[Extrude1/end & Extrude1/side[2:5]]`, `Pattern1/i3(Extrude2/end)`,
`Shell1/offset(Extrude1/start)`, `Thread1/flank[+]`, relue par `FromStr` (grammaire
documentée dans `parse`, récursion bornée, jamais de panique — test de propriétés).

Une **arête** (`EdgeId`) est nommée par ses deux faces triées, `A & B`, plus un rang
`#k` quand ces deux faces se touchent en plusieurs morceaux (rang déterminé par les noms
des sommets d'extrémité, donc topologique) ; un **sommet** (`VertexId`) par ses faces,
`A & B & C`. `Mesh::topology` extrait d'un maillage nommé les arêtes nommées (chaînes
d'arêtes de maillage entre deux faces, coupées aux sommets où se rencontrent au moins trois
faces ; boucles fermées pour le bord d'un cylindre), leur convexité, et les sommets.

Chaque opération renvoie un `TopoHistory` (généré / modifié / supprimé). Le `Resolver`
retrouve une référence mémorisée (nom + signature géométrique) en **quatre étapes** :
1. nom exact ;
2. **même lignée génératrice** : historiques, emboîtement `in<k>(…)` des booléens et même
   générateur (`TopoId::root`, ce qui survit au réordonnancement des booléens) ; une arête
   scindée par un enlèvement de matière se résout en tous ses morceaux ;
3. correspondance géométrique : normale / centroïde / aire (face), direction / milieu /
   longueur (arête), position (sommet) ;
4. erreur typée `NeedsRepair` (« à réparer ») avec les candidats classés (les entités de
   la même lignée d'abord, puis les plus proches).

L'ancienne fonction `resolve` (faces seulement) reste disponible.

**Corpus de régression** (`kernel_conformance::corpus`, exécuté par `run_all`) : pour
chaque scénario, quelles références survivent et à quelle étape — changement de cote
(tout exact), ajout puis retrait d'un segment d'esquisse (faces exactes, arête et sommet
du coin coupé « à réparer » avec les arêtes du nouveau segment en tête des candidats),
réordonnancement de deux booléens (tout par lignée, même géométrie), face et arêtes
scindées par une rainure (l'arête se résout en deux morceaux rangés), congé puis
changement de rayon (faces exactes, arête arrondie « à réparer », arêtes du congé
exactes d'un rayon à l'autre).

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
- **Chanfreins et congés** (`blend`) sur les arêtes droites (toute arête nommée d'un
  solide polyédrique est une chaîne de segments droits entre faces planes), construits
  comme un **outil** retiré (arête convexe) ou ajouté (arête concave) par booléen :
  section dans le plan perpendiculaire au segment — corde du chanfrein (distances égales,
  ou distance + angle depuis la face de référence : `λ = d·sin α / sin(φ + α)` sur l'autre
  face), arc du congé (boule roulante tangente aux deux plans, recul `r / tan(φ/2)`,
  `N` cordes inscrites telles que l'écart cordal reste sous la tolérance) — prolongée d'une
  marge hors de la matière pour éviter toute face coplanaire. Les segments qui se suivent
  en partageant une face et la même convexité forment une **chaîne** balayée d'un seul
  tenant avec des **onglets** (plan bissecteur) : arêtes facettées tangentes (bord d'un
  cylindre, chaîne fermée), contour d'une face. Extrémités : plan de la seule autre face du
  sommet (prolongé au-delà si elle est devant, coupé exactement si c'est un mur), sinon plan
  perpendiculaire. **Coins** : là où trois arêtes convexes congées de même rayon se
  rencontrent (coin de boîte), les tubes s'arrêtent sur les plans perpendiculaires passant
  par le centre de la boule tangente aux trois faces et une cellule de coin (cône polaire
  privé de la boule, triangle sphérique maillé en grille de même pas que les arcs) ferme le
  tout — le coin est donc l'octant de sphère du solide arrondi exact. Deux arêtes traitées
  qui se rencontrent sur une face commune donnent un onglet (intersection des deux
  cylindres, l'arête non traitée reste vive) ; trois arêtes chanfreinées donnent un coin
  en pointe de diamant (`V = abc − 2d²(a + b + c) + 6d³` pour toutes les arêtes d'une
  boîte, vérifié). Arêtes convexes et concaves ensemble : les concaves d'abord, puis les
  convexes sur le résultat, la chaîne convexe continuant sur le nouveau congé concave.
  Les faces modifiées gardent leur nom ; nouvelles faces `<fonction>/fillet[<arête>]`,
  `<fonction>/chamfer[<arête>]`, `<fonction>/corner[<sommet>]`. Erreurs typées : taille
  trop grande pour une face (vérifiée), tube qui se replierait, faces à moins de 18°.
- **Balayage hélicoïdal** (`helical_sweep`) : outil de filetage. Un profil fermé
  `(dz, dr)`, chaque arête portant sa partie (`ThreadPart`), est balayé le long d'une
  hélice cylindrique ou conique (`taper` = dr/dz). Options :
  - plusieurs filets (`starts`, une spire par filet, avance = pas × filets) ;
  - pas à gauche ;
  - sortie de filet : le profil est décalé radialement hors de la matière sur la fin ;
  - nombre de segments par tour tiré de la tolérance cordale, avec un minimum
    (`segments_per_turn`).

  Les extrémités sont fermées par le profil triangulé. Le maillage est fermé, orienté et
  **déterministe** (mêmes entrées, mêmes bits). Un profil plus large que le pas est
  refusé (les spires se toucheraient). Le filetage est ensuite soustrait au corps par le
  booléen.

  Utilitaires :
  - `chamfer_ring` : chanfrein d'entrée, extérieur ou intérieur ;
  - `axial_section` : section par un demi-plan contenant l'axe, utilisée pour mesurer
    flancs, pas et diamètres ;
  - `point_in_solid` : classement d'un point par parité.
- **Propriétés de masse** exactes pour le maillage : tétraèdres signés depuis le centre de
  la boîte englobante, moments d'ordre 2 par la formule des moments barycentriques,
  tenseur d'inertie ramené au centre de gravité.
- **Dépouille** (`ExtrudeParams::draft_angle`, |angle| < 89°) : chaque boucle du profil est
  décalée vers l'intérieur de la matière (onglets aux sommets, côté matière déduit de
  l'orientation de la boucle) d'une distance proportionnelle à la hauteur ; les faces
  gardent les noms de l'extrusion droite. Refus (`InvalidParameter`) si un côté
  disparaîtrait ou si deux côtés se croiseraient. Sans dépouille, le chemin de calcul est
  inchangé (résultats identiques au bit près).
- **Coque** (`shell`) d'épaisseur uniforme avec faces ouvertes : solide intérieur obtenu
  en déplaçant chaque sommet de la solution de norme minimale des décalages des faces qui
  s'y rencontrent (−t pour une face fermée, +t pour une face ouverte, qui traverse donc la
  paroi), vérifié (résidu, aucun triangle retourné, distance ≥ t aux faces extérieures),
  puis soustrait. Une face plane trouée dont un triangle se retournerait (trou agrandi,
  contour resserré) est retriangulée sur ses contours décalés : la coque d'une pièce
  percée garde un tube d'épaisseur t autour de chaque trou. Faces planes et courbes
  facettées (cylindre, cône) ; parois
  intérieures `<fonction>/offset(<face>)`, le bord d'une face ouverte garde le nom de la
  face. Refus localisé : `Unsupported` pour un sommet où plus de trois plans ne se
  rejoignent pas, `InvalidParameter` si l'épaisseur fait se croiser les parois.
- **Caches** : `MeshSolid` partage son maillage (`Arc`) et calcule une seule fois sa
  topologie (arêtes, sommets) et ses statistiques d'arêtes ; `tessellate` renvoie
  `Arc<Mesh>` sans copie.

### Formats d'échange (`kernel_api::io`)
Écrits à partir des spécifications publiques : STL binaire et ASCII, OBJ (un groupe par
face nommée), glTF 2.0 binaire minimal (positions, normales, indices `u32`, segments
JSON/BIN alignés sur 4 octets, mise à l'échelle mm → m optionnelle), 3MF (archive ZIP :
`[Content_Types].xml`, `_rels/.rels`, `3D/3dmodel.model`). Lecteurs avec limites (taille,
nombre de triangles, profondeur d'imbrication), qui ne paniquent jamais (tests de
propriétés) : STL binaire/ASCII (`read_stl`), OBJ (`read_obj` : un objet par `o`, polygones
en éventail, indices négatifs), 3MF (`read_3mf` : partie modèle désignée par
`_rels/.rels`, composants et transformations, unité convertie en mm, objets de support
ignorés) et glTF 2.0 (`read_glb` / `read_gltf` : scène par défaut, transformations des
nœuds, primitives triangulaires, tampon binaire, URI `data:` base64 ou résolu par
l'appelant, mètres convertis en mm). Ils rendent des `MeshPart` (soupe de triangles
nommée) ; la fermeture et le nommage des faces sont laissés à l'appelant.

### STEP (`kernel-step`)
Écrit à partir de la connaissance publique du format ISO 10303-21 et des schémas EXPRESS
diffusés librement (doc 05 du dépôt méta : format 🟢) ; aucun texte de la norme, aucun
code d'une autre implémentation, fichiers de test écrits à la main
(`crates/kernel-step/tests/fixtures/PROVENANCE.md`).

- **Format d'échange** (`part21`) : lexique complet (chaînes avec `''`, `\\`, `\S\`,
  `\P?\`, `\X\hh`, `\X2\…\X0\`, `\X4\…\X0\` ; commentaires ; réels `1.E-07` ;
  énumérations ; binaires ; mots-clés utilisateur `!`), en-tête, sections DATA multiples,
  sections ANCHOR/REFERENCE/SIGNATURE ignorées, instances complexes `(A() B() …)`,
  paramètres typés `LENGTH_MEASURE(…)`. Un premier passage découpe les instances, chacune
  n'est décodée qu'au premier accès (`StepFile::get`, mise en cache) ; les références sont
  résolues à la demande (références en avant permises). `validate()` décode tout et liste
  les références pendantes. Limites (`Limits`) : taille, nombre d'instances, profondeur,
  longueur de chaîne. Écrivain `Part21Writer` (identifiants consécutifs, réels relus à
  l'identique, chaînes échappées en ASCII).
- **Export** (`write_step`) : les triangles adjacents coplanaires **portant le même nom de
  face** sont regroupés (union-find, vérification de planéité), les bords chaînés en
  boucles (boucle extérieure + trous), les sommets colinéaires partagés par exactement deux
  faces retirés. Sortie `MANIFOLD_SOLID_BREP` / `CLOSED_SHELL` / `ADVANCED_FACE` (PLANE,
  EDGE_LOOP, ORIENTED_EDGE, EDGE_CURVE + LINE, VERTEX_POINT partagés) ou, en option,
  `FACETED_BREP` (POLY_LOOP) ; PRODUCT / PRODUCT_DEFINITION / SHAPE_DEFINITION_REPRESENTATION,
  millimètres, radians, stéradians, incertitude, couleurs (`STYLED_ITEM` + `COLOUR_RGB`),
  plusieurs solides → assemblage (NEXT_ASSEMBLY_USAGE_OCCURRENCE, ITEM_DEFINED_TRANSFORMATION,
  CONTEXT_DEPENDENT_SHAPE_REPRESENTATION). En-tête AP214 (`AUTOMOTIVE_DESIGN`) ou AP242.
- **Import** (`read_step`) : `MANIFOLD_SOLID_BREP`, `FACETED_BREP`, `BREP_WITH_VOIDS`
  (coques orientées), faces `ADVANCED_FACE` / `FACE_SURFACE` / `FACE` / `ORIENTED_FACE`,
  boucles d'arêtes, polygonales et sommets. Surfaces : plan, cylindre, cône, sphère, tore,
  B-spline (avec nœuds, rationnelle, instance complexe ; évaluation de de Boor écrite ici),
  `RECTANGULAR_TRIMMED_SURFACE`. Courbes : droite, cercle, ellipse, polyligne, B-spline,
  `TRIMMED_CURVE`, `SURFACE_CURVE` / `SEAM_CURVE`. Chaque arête est échantillonnée **une
  seule fois** (étanchéité) ; chaque face est triangulée dans son plan paramétrique : boucles
  déroulées sur les surfaces périodiques, boucles faisant le tour refermées par couture ou
  par le pôle, sommets aux pôles, triangulation de Delaunay contrainte (bascules de Lawson),
  points intérieurs espacés selon la courbure, raffinement jusqu'à la tolérance cordale.
  Unités converties en mm (SI préfixées, unités converties comme le pouce ou le degré),
  noms de produit, couleurs, placements d'assemblage (relations avec transformation et
  `MAPPED_ITEM`, une occurrence = un solide placé). Les entités non prises en charge sont
  comptées dans `ImportReport::unsupported` et les approximations décrites dans `issues`.

## Utilisation

```sh
cargo test                                     # tests unitaires, propriétés, conformance
cargo clippy --all-targets -- -D warnings
cargo run --release -p kernel-mesh --example plate -- /tmp/sortie   # plaque + exports
cargo run --release -p kernel-mesh --example perf                   # mesures
cargo run --release -p kernel-step --example step_info -- piece.stp  # contenu d'un STEP
cd crates/kernel-step/fuzz && cargo +nightly fuzz run read           # fuzzing du lecteur
```

## Performances mesurées (release, machine de CI 4 cœurs)

| Cas | Temps |
|---|---|
| Validation d'un profil de 1000 segments | ≈ 2 ms |
| Extrusion d'un profil non convexe de 1000 segments | ≈ 1,5 ms (budget : 50 ms, testé) |
| Plaque 100×50 avec 4 trous moins une rainure (exemple `plate`) | ≈ 5 ms |
| Booléens de deux sphères de 10 200 triangles (union / différence / intersection) | ≈ 115 / 80 / 50 ms |
| Import STEP d'un cylindre / d'une sphère (r = 10, tolérance 0,01 mm) | ≈ 3 / 39 ms (280 / 9 200 triangles) |
| Import STEP d'un tore complet R = 20, r = 5 | ≈ 290 ms (28 500 triangles) |
| Congé des 12 arêtes d'une boîte 20 × 30 × 40, r = 4 (profil de test, `opt-level = 1`) | ≈ 24 ms (1 450 triangles) |
| Chanfrein des 12 arêtes de la même boîte (profil de test) | ≈ 3 ms |
| Congé du bord d'un cylindre R = 10, r = 2 (chaîne fermée de facettes, profil de test) | ≈ 22 ms |
| Filetage modélisé M10 × 1,5 sur 12 mm d'un cylindre (balayage + booléen, profil de test) | ≈ 80 ms (6 600 triangles) |

## Limites connues
- Géométrie approchée (facettes) ; pas de B-rep exact. Coque : épaisseur uniforme
  seulement, sommets « pointus » (plus de trois plans non concourants) refusés. Les congés sont
  facettés (écart ≤ tolérance cordale, volume vérifié contre les formules analytiques :
  arête seule, boîte entièrement arrondie `a'b'c' + 2r(a'b' + b'c' + c'a') + πr²(a' + b' + c')
  + 4/3 πr³`, contour en onglets, bord de cylindre par Pappus) ; les chanfreins sont exacts.
- Congés/chanfreins : coin sphérique seulement au sommet convexe de trois arêtes de même
  rayon ayant exactement trois faces planes ; ailleurs, intersection des outils (onglet,
  pointe de diamant) ; à un sommet de plus de trois faces, la chaîne s'arrête sur le plan
  perpendiculaire (approximation). Rayon variable, recul (setback) et congé sur faces
  courbes exactes : à venir avec le noyau B-rep. Une sélection qui fait se replier l'outil
  (rayon plus grand que la courbure d'une chaîne) ou des sommets très mêlés peuvent
  échouer avec `InvalidParameter` / `BooleanFailed` (jamais de solide invalide renvoyé).
- `tessellate` renvoie le maillage du solide : une tolérance plus fine que celle du noyau
  ne peut pas être honorée sans la géométrie exacte.
- Les configurations en contact par une arête ou un sommet seulement donnent un résultat
  non 2-variété, signalé par `BooleanFailed` plutôt que renvoyé silencieusement.
- Balayage hélicoïdal : facettes planes, à la tolérance cordale près. Le booléen BSP
  (epsilon fixe) peut échouer (`BooleanFailed`) quand une arête de l'outil frôle les
  facettes de la face filetée. L'appelant (Poncelet) écarte les sommets du profil de la
  face et réessaie avec d'autres phases de départ de l'hélice ; un échec reste possible.
- Le rang `#k` d'un morceau d'arête est topologique dans les cas courants, positionnel
  pour des boucles fermées identiques ; une référence à un morceau précis passe alors par la
  signature géométrique.
- STEP : l'export est polyédrique (faces planes ; pas de cylindres exacts tant qu'il n'y a
  pas de noyau B-rep) ; pas de PMI AP242. Non lus (signalés) : `SURFACE_OF_REVOLUTION`,
  `SURFACE_OF_LINEAR_EXTRUSION`, `OFFSET_SURFACE`, B-splines sans nœuds explicites, solides
  CSG ou maillés (`TESSELLATED_SOLID`), modèles surfaciques. Une B-spline fermée bordée sans
  arête de couture, ou une boucle passant exactement par un pôle à mi-chemin d'un demi-tour
  ambigu, peuvent ne pas se refermer (solide signalé « non fermé »).
