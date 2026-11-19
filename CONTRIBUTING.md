# Contribuer

> **English summary.** This repository is part of Gustave, a free CAD/ECAD suite
> (organisation [`gustave-cao`](https://github.com/gustave-cao)). Contributions are welcome
> under the **DCO** (sign every commit with `git commit -s`; no CLA). Code is Apache-2.0
> (see `LICENSE`). **Clean-room rules are mandatory** for file formats: never decompile
> proprietary software, never use leaked or NDA documents or proprietary SDKs, never read
> GPL implementations to write equivalent Apache-2.0 code, and declare the provenance of
> every sample file and every data table. Before opening a pull request, run `cargo fmt`,
> `cargo clippy --all-targets -- -D warnings`, `cargo test` and `cargo deny check`. Report
> vulnerabilities privately (Security tab, "Report a vulnerability"), never in a public
> issue. Design docs and comments are in French; code identifiers and rustdoc in English.

Ce dépôt fait partie de la suite Gustave. Les documents de conception (architecture,
feuille de route, ADR) vivent dans le dépôt méta du projet, qui n'est pas encore public ;
ce fichier en résume les règles qui s'appliquent ici. Ouvrir une issue avant un travail
important.

## Licences et DCO (pas de CLA)

Le code est sous licence Apache-2.0 (`LICENSE`). Chaque commit porte une ligne
`Signed-off-by` attestant le
[Developer Certificate of Origin 1.1](https://developercertificate.org/) (seul le texte
anglais fait foi) :

```sh
git commit -s -m "fix(sketch): solveur plus robuste sur les cas quasi dégénérés"
```

Oubli ? `git commit --amend -s` ou `git rebase --signoff <base>`.

## Règles de salle blanche (formats de fichiers et données)

**En cas de doute, demander avant d'écrire du code.**

Interdit :

- décompiler, désassembler, tracer ou déboguer un logiciel propriétaire, ou l'analyser en
  violation de son contrat de licence ;
- utiliser une spécification fuitée, sous NDA ou obtenue de façon illicite, ou un SDK
  propriétaire, même pour des tests ;
- lire le code d'un projet GPL pour écrire du code Apache-2.0 équivalent (un programme GPL
  peut seulement être *utilisé* comme processus séparé) ;
- copier code, documentation, icônes, textes d'aide, tableaux ou textes de normes de tiers ;
  utiliser un nom ou un logo tiers dans un identifiant.

Autorisé : implémenter une spécification publique (STEP, STL, DXF…), écrire un lecteur à
partir de fichiers d'exemple redistribuables analysés avec des outils génériques.

Provenance : tout fichier d'exemple et toute table de données (filetages, perçages…) a sa
provenance écrite à côté (`PROVENANCE.md` : sources publiques, licence, date de
consultation) ; une valeur saisie est recoupée entre au moins deux sources publiques.

## Vérifications avant une pull request

```sh
cargo fmt --all --check
cargo clippy --workspace --all-targets --locked -- -D warnings
cargo test --workspace --locked
cargo deny check
```

Pas de `unwrap()` ni de `panic!` sur des données utilisateur, rustdoc des éléments publics,
chaînes d'interface en français et en anglais, nouvelle dépendance justifiée (licence de la
liste de `deny.toml`). Le fichier `deny.toml` est le même dans tous les dépôts de la suite.

Les crates partagées des autres dépôts (`gustave-core`, `gustave-kernel`, `gustave-ui`,
`cuvier`) sont des dépendances Git étiquetées. Pour développer avec une copie locale, ajouter un
`[patch."https://github.com/gustave-cao/<dépôt>"]` vers les chemins locaux dans
`.cargo/config.toml` (non versionné).

## Commits

[Conventional Commits](https://www.conventionalcommits.org/fr/), message en français,
portée = crate ou domaine (`feat(sketch): …`, `fix(cli): …`, `docs: …`), terminé par
`Signed-off-by`.

## Validation humaine

Une pull request qui modifie le format `.gustave` / `.gustaveproj`, touche une question
juridique (format tiers, source de données, nom ou marque) ou ajoute une dépendance LGPL ou
un processus GPL demande l'accord explicite d'un mainteneur.

## Sécurité

Ne pas ouvrir d'issue publique pour une vulnérabilité : onglet **Security**, **Report a
vulnerability** (signalement privé de GitHub).
