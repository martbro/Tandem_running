# Classification des SNV constitutionnels — ACGS 2026

Application d’aide à l’interprétation des substitutions codantes ou d’épissage
sur les chromosomes nucléaires primaires GRCh38. Le navigateur local et la
commande VCF utilisent le même moteur Python. Les fichiers sont lus sur le poste
de travail. Aucune connexion Internet ni installation de dépendances ne sont
nécessaires à l’exécution.

## Comparer Tandem et GeneBe en recherche

[Protocole, mesures et commandes](catalogue/benchmark/README.md) pour
10 462 classifications publiques et des injections de variants sur fonds
GIAB. La collecte facultative GeneBe est séparée du traitement local.
Les rapports se consultent et se recalculent hors ligne.

## Prioriser les variants d’un exome ou d’un génome

La version **0.20.0** ajoute un atlas hors ligne de 1 812 substitutions
canoniques sur 11 gènes. Elle explique le saut d’exon envisagé, la force
proposée pour PVS1 et les situations qui nécessitent une revue. Pour
rejouer le test SSD, extraire le kit dans un dossier distinct et lancer
`Comparer-indexes.cmd`. Les index existants sont réutilisés.

[Épissage et exemple PAH](docs/exome.md#épissage-canonique-en-020) ·
[Audit PVS1](catalogue/benchmark/audit-0.20.md)

La version 0.19.0 ajoute 13 profils partiels de perte de fonction.
Les rapports expliquent la position du codon stop, la prédiction de
dégradation de l’ARN et les situations à examiner. Pour répéter le test
sur les index existants, exécuter `Comparer-indexes.cmd`.

[Règles PVS1](docs/exome.md#pvs1-et-dégradation-de-larn-en-019) ·
[Résultats et limites](catalogue/benchmark/audit-0.19.md)

La version 0.18.0 évalue des seuils de fréquence pour 16 indications
ClinGen. Pour sept gènes, elle croise les index du SSD avec un atlas de
26 160 positions pour examiner PM2 hors ligne. Les index 0.16 et 0.17
sont réutilisables directement avec `Comparer-indexes.cmd`.

[Profils et limites](docs/exome.md#fréquences-par-indication-en-018) ·
[Résultats et protocole](catalogue/benchmark/audit-0.18.md)

La version 0.16.0 prépare ClinVar, les associations HPO et AlphaMissense
en une fois avec `setup-ssd`. La comparaison peut réutiliser les 24 index
gnomAD et masquer les assertions ClinVar locales. Un filtre montre les
ex æquo au seuil du Top 50. Le calcul des points reste inchangé.

[Installer et comparer sur SSD](docs/exome.md#comparaison-sur-ssd) ·
[Audit des 86 cibles manquées](catalogue/benchmark/audit-0.15/README.md)

La version 0.15.0 utilise aussi les index locaux gnomAD lors de la
saisie d’un SNV. Elle réserve jusqu’à trois rangs dans la liste principale
à des candidats de recherche sans indication établie. Sur 244 simulations
de développement sans index gnomAD complet, le Top 50 passe de 200 à 222
cibles retrouvées. La plupart des gains concernent des allèles connus.
Les points ACMG restent indépendants de cette règle de tri.

[Comparer avec et sans les 24 index](docs/exome.md#comparaison-sur-ssd) ·
[Résultats et limites](catalogue/benchmark/README.md#tandem-0150)

La version 0.14.0 étend les mécanismes gène–maladie et les propositions
PVS1, PS1, PM5 et PM1. Les discordances avec les archives ClinGen sont
signalées pour revue. Sur 214 simulations par groupe sans index gnomAD
complet, le Top 50 complété par dix faux-sens retrouve 151 cibles P/LP
et 2 témoins B/LB. Les 63 cibles manquées restent consultables.

[Profils et précautions](docs/exome.md#examiner-les-profils-de-la-version-014) ·
[Résultats et protocole](catalogue/exome/calibration-0.14.0.md) ·
[Audit des 102 cibles précédentes](catalogue/exome/audit-0.13.0.tsv)

La version 0.13.0 ajoute une liste facultative de dix faux-sens au maximum
hors Top 50 et des propositions PP3 ou BP4 pour 21 gènes supplémentaires.
À budget égal sur 276 simulations par groupe sans index gnomAD complet,
la revue ciblée retrouve 174 cibles P/LP et 9 témoins B/LB, contre 161 et 6
pour le Top 60. Les résultats restent exploratoires.

[Utiliser la liste et vérifier les seuils](docs/exome.md#revoir-les-faux-sens-hors-top-50) ·
[Reproduire la comparaison hors ligne](catalogue/exome/calibration-0.13.0.md)

La version 0.12.0 reconnaît les VCF de sites gnomAD exomes v4.1.1 GRCh38.
Sous Windows, fermer Tandem et ouvrir PowerShell dans le dossier du kit.
Si les 24 fichiers officiels sont dans `D:\Gnomad.exomes.v4.1.1`, lancer
une seule fois la commande suivante. Elle fonctionne sans réseau.

```powershell
.\Tandem.cmd index-population --require-all --resume
```

[Installation, reprise et comparaison des listes](docs/exome.md#préparer-les-fréquences-gnomad-pour-les-exomes) ·
[Résultats sur extraits et revue des cibles manquées](catalogue/exome/calibration-0.12.0.md)

La version 0.11.0 affine le tri par fréquence et le départage des faux-sens.
Elle ajoute seize profils partiels PP3 et une similarité HPO facultative
avec `index-hpo`. Sur 487 gènes supplémentaires, 392 cibles P/LP figurent
dans les 50 premiers rangs, contre 389 auparavant.
[Protocole, résultats et limites](catalogue/exome/calibration-0.11.0.md)

La version 0.10.0 ajoute la comparaison du tri avec et sans index gnomAD,
la revue des paires récessives alternatives et sept profils partiels de
cardiomyopathie supplémentaires.
[Résultats et limites des essais de priorisation](catalogue/exome/calibration-0.10.0.md)

La version 0.9.0 ajoute les index locaux gnomAD exomes et SpliceAI,
les projections de décalage du cadre et la revue des jonctions.
[Résultats de 3 357 simulations masquées](catalogue/exome/calibration-0.9.0.md)

Tandem propose une revue d’exome locale à partir du VCF. Les
rangs de recherche et les points ACMG sont séparés. Les 50 premières
hypothèses ne suffisent pas à exclure un diagnostic.
[Installer les ressources et analyser un exome](docs/exome.md) ·
[Essais publics et limites](catalogue/exome/README.md)

La version 0.7.0 ajoute un score régional de dépistage. La commande `rank` produit une liste de revue par patient à partir du rapport VCF. La commande `calibrate` compare le rappel et le nombre de revues supplémentaires sur des dossiers résolus. [Utiliser et calibrer le tri régional hors ligne](docs/tri-regional.md)

## Installer sans droits administrateur

Les kits portables Windows x64 et Linux x86-64 embarquent Python, le moteur et ses données. Extraire le kit dans un dossier personnel, exécuter le contrôle puis ouvrir le lanceur. [Installation, vérification et ressources facultatives](docs/kit-portable.md)

La version 0.6.0 inclut un atlas PM1 hors ligne pour tous les loci HGNC du catalogue. On peut consulter la couverture par gène et télécharger les substitutions GRCh38 associées aux règles régionales des panels. [Atlas PM1 et téléchargements](catalogue/pm1/README.md)

La version 0.5.0 embarque des variables réutilisables par allèle et par indication. Pour GJB2 p.Met34Thr, le rapport de surdité récessive explique les quatre critères cotés et l’exception de fréquence. [Variables distribuées et préparation d’un panel hors ligne](docs/precalcul-acmg.md)

## Classer un variant sans connexion

Dans le navigateur local, saisir les coordonnées GRCh38 au format `CHROM-POS-REF-ALT` et cliquer sur **Évaluer le variant**. La version 0.4.0 embarque les séquences des exons MANE et de leurs huit bases flanquantes, les fiches gène–maladie et les évaluations publiques ClinGen correspondantes. Le rapport présente chaque indication plausible et le détail des 28 critères. En ligne de commande, le même exemple fonctionne directement depuis le dépôt.

```sh
python3 -m acmg_snv classify --variant 22-19724087-C-T
```

La version 0.4.1 inclut l’index de littérature Varaico. Le rapport signale les allèles référencés, relie les articles relus aux critères et indique les observations utilisées pour leur force. [Exemple PS4 et mise à jour Varaico](docs/litterature-varaico.md)

Le guide décrit la couverture exacte, le calcul PVS1 et le raccordement des fichiers facultatifs de grande taille. [Guide du mode hors ligne](docs/variant-seul-hors-ligne.md)

Pour préparer un dossier, consulter le [manuel des fichiers d’annotation et de contexte](docs/manuel-annotation-contexte.md). Il détaille chaque champ et montre comment reproduire une classification, interpréter son score et vérifier son statut de revue.

Depuis la version 0.3.0, le navigateur, `classify` et le traitement VCF consultent automatiquement les fiches gène–maladie incluses. À partir du gène annoté et du contexte déjà renseigné, le moteur complète les champs utilisables pour les critères ACMG. Le rapport indique les valeurs retenues et les suggestions à examiner. [Exemple de préremplissage](docs/manuel-annotation-contexte.md#prefill) · [Catalogue et sources](catalogue/genes-maladies/README.md)

## Démarrer

**Windows x64.** Extraire l’archive dans un dossier utilisateur, puis ouvrir
`launch_windows.cmd`. L’archive inclut CPython x64 avec sa licence. Le navigateur
ouvre `http://127.0.0.1:8765`. Laisser la console ouverte pendant l’utilisation.
Les champs navigateur restent dans la session. L’export JSON s’effectue à la
demande. Utiliser le bouton de validation après avoir relu les preuves.

Pour essayer l’interface, saisir `chr1:123:A:G` avec la transmission AD et coller
`examples/annotation_a_coller.json` dans les annotations. Le résultat simulé est
VUS à 3 points (PM2 et PP3). Renseigner ensuite l’affection
`Affection mendélienne simulée`, choisir le mécanisme « Perte de fonction »
et ajouter `examples/ps3.tsv`. L’essai PS3 du gène `GENE_DEMO` apporte
4 points pour cette affection et porte la proposition à LP (7 points).
Les exemples sont entièrement simulés.

**Linux.** Depuis le dossier extrait, utiliser Python 3.10 ou plus récent.

```sh
python3 -m acmg_snv --help
python3 -m acmg_snv web --no-browser
python3 -m unittest discover -s tests -v
```

La commande `web` est également disponible sous Linux. Le serveur Web accepte
uniquement les requêtes locales et n’est pas destiné à un déploiement partagé.

## Configurer les données du laboratoire

Les fiches publiques gène–maladie, le catalogue ClinGen et les jeux de démonstration sont inclus. Préparer les
ressources du laboratoire dans un dossier accessible en lecture. Utiliser la même
version de GRCh38 pour la référence, l’annotation et les variants.

```sh
python3 -m acmg_snv index-fasta reference.fa
python3 -m acmg_snv index-mane MANE.GRCh38.refseq_genomic.gff.gz mane.sqlite
python3 -m acmg_snv index annotations.jsonl annotations.sqlite
```

La référence est un FASTA **non compressé** avec index `.fai`. Réutiliser un index
existant ou le créer avec `index-fasta`. L’index MANE utilise le **GFF3 RefSeq
génomique GRCh38** de la version MANE du laboratoire. Le couple FASTA/index
MANE permet de vérifier REF et de calculer la conséquence et la nomenclature
pour les transcrits MANE couverts. Un annotateur externe peut fournir des
conséquences ou des éléments d’épissage supplémentaires.

L’index d’annotations est facultatif. Il accepte du JSONL, JSON ou TSV préparé à
partir des annotations du pipeline, avec une ligne par allèle et transcrit.
Les quatre champs `chrom`, `pos`, `ref`, `alt` identifient l’allèle
(orientation génomique, position à partir de 1). Ajouter `gene`, `transcript`
(avec version), `mane`, `consequence` (terme Sequence Ontology), `source` et
`version` quand ils sont disponibles. Les champs de fréquences peuvent aussi
être fournis sur une ligne par allèle, sans gène ni transcrit.

Dans le navigateur ou via `classify --annotation`, coller également un objet
JSON, un TSV normalisé, ou l’en-tête `##INFO=<ID=CSQ,...>` suivi de la ligne VCF
annotée avec VEP. Les colonnes et les allèles VEP sont interprétés d’après
l’en-tête. Les formats propriétaires et les bases brutes doivent être
convertis. La référence FASTA brute et les bases gnomAD et prédicteurs peuvent
provenir de votre pipeline local. Une annotation ClinVar sert de piste de
revue et n’attribue aucun point à la seule assertion publiée.

Démarrer Windows depuis l’invite de commandes avec les ressources configurées.

```bat
launch_windows.cmd --reference reference.fa --mane-db mane.sqlite ^
  --annotation-db annotations.sqlite
```

Sur Linux, passer les mêmes options à `python3 -m acmg_snv web`, `classify`
ou `vcf`. Depuis le dossier racine, le lanceur Windows accepte également
les sous-commandes Python.

```bat
launch_windows.cmd index-fasta reference.fa
```

## Traitement VCF et SLURM

```sh
python3 -m acmg_snv index examples/annotations.jsonl demo.sqlite
python3 -m acmg_snv vcf examples/variants.vcf -o demo-result.vcf.gz \
  --context examples/context.json --annotation-db demo.sqlite
```

`vcf` accepte le VCF en texte, gzip ou BGZF. Il conserve les colonnes et
ajoute par ALT `ACMG_CLASS`, `ACMG_SCORE` et `ACMG_STATUS`. Les ALT hors
périmètre ou sans données exploitées sont identifiables. Les sorties `.gz`
sont en BGZF. Le JSONL (par défaut `SORTIE.jsonl`) contient les justifications,
les données manquantes, la force, les points et les alertes. Un flux explicite
sur entrée ou sortie standard utilise `-`. Avec la sortie standard, fournir
`--report` vers un autre fichier. Les modes de transmission AD, AR, XL, XLD,
XLR, YL et OTHER sont acceptés. La classe est suspendue si la transmission
reste indéterminée après consultation des fiches. Pour des maladies différentes selon l’allèle, fournir `--contexts`
avec un objet JSON dont les clés sont les coordonnées normalisées.

```sh
sbatch slurm.sh variants.vcf.gz -o resultat.vcf.gz \
  --contexts contextes_par_allele.json --annotation-db annotations.sqlite \
  --reference reference.fa --mane-db mane.sqlite
```

La commande hors ligne `vcep --gene BRCA1` expose le détail du catalogue.

Le script SLURM demande un seul CPU et réutilise
les options de la commande `vcf`. Exécuter depuis la racine de l’application.
Adapter les ressources de la tâche à la taille du VCF et au stockage du cluster.

## Preuves et interprétation

- Les forces pathogènes supporting, moderate, strong et very strong valent
  +1, +2, +4 et +8. Les niveaux bénins correspondants ont le signe opposé.
  Le score SNV de 2026 donne P à partir de 10, LP de 6 à 9, VUS de 0 à 5,
  LB de −1 à −6 et B à partir de −7 vers le bas. Il faut des preuves
  corroborantes pour classer hors VUS. BA1 est autonome et n’a pas de valeur
  numérique. BS1 fort peut être autonome pour une affection AD hautement
  pénétrante dans le référentiel général.
- Les critères calculés sont des propositions à partir des données explicites.
  Les preuves de littérature et les essais ne sont pas interprétés à partir
  de texte libre. Une même preuve ne peut être comptée deux fois.
  Les plafonds et incompatibilités documentés sont indiqués dans le rapport.
  Un désaccord entre preuves pathogènes et bénignes demande une revue motivée.
- Les propositions générales couvrent notamment les fréquences
  BA1/BS1/PM2, les prédictions PP3/BP4/BP7, des branches de PVS1, les
  comparaisons PS1/PM5 documentées et les données cliniques structurées
  PS2/PM6, PM3, PP1 et PP4. Autres situations à documenter en revue.
- En cotation générique, PM1 fort demande une preuve propre au résidu
  critique d’un variant faux-sens. Documenter la source et la justification
  et confirmer `critical_residue: true` dans la modification de critère.
  Par exemple, `classify --overrides modifications.json` lit une liste JSON
  de la forme suivante (données simulées).

  ```json
  [
    {
      "code": "PM1", "strength": "strong", "critical_residue": true,
      "reason": "Le résidu modifié est indispensable à la fonction du domaine étudié.",
      "source": "Étude simulée du résidu", "evidence_ids": ["residu-demo"]
    }
  ]
  ```
- Pour PM4, une troncation avec gain de fonction dans le dernier exon du
  transcrit clinique peut être cotée avec `consequence: "stop_gained"` dans
  l’annotation et `mechanism: "GOF"` dans le contexte. Renseigner la même
  maladie dans `context.disease` et dans `lof.disease`. Le bloc `lof` documente
  `transcript_relevant`, `last_exon` et `truncation_causes_gof` (tous à
  `true`), ainsi que la `source` et l’`evidence_id`. La force est modérée
  et passe à forte avec `truncation_gof_established: true` lorsque les
  données établissent ce mécanisme pour le gène et la maladie considérés.
- En cotation générique, le logiciel écarte BS3 pour un essai protéique
  lorsqu’un effet d’épissage est prédit ou que le variant touche l’une des
  trois premières ou dernières bases d’un exon. Les champs booléens
  `splice_effect_predicted` et `exon_boundary_3bp` permettent de fournir
  ces informations. Le moteur exploite aussi un score SpliceAI applicable
  d’au moins 0,2 et, lorsqu’il est disponible, le positionnement MANE.
- Le résumé clinique et la ségrégation en texte libre sont conservés dans la
  fiche. Pour une proposition cotée, ajouter des observations structurées,
  ou sélectionner le critère et sa force avec une justification et une
  source. Utiliser des identifiants de preuve stables pour repérer les
  observations réutilisées.
- Le fichier fonctionnel PS3 est un TSV ou CSV UTF-8. Pour coter un essai
  protéique validé, renseigner `variant`, `gene`, `disease`, `mechanism`,
  `strength` et `reason`. `source` et `evidence_id` identifient sa provenance.
  Un même allèle peut avoir plusieurs lignes pour des contextes différents.
  Utiliser le même identifiant de maladie dans le fichier et dans la fiche.
  Les mécanismes reconnus pour la cotation automatique sont `LOF`, `GOF` et
  `DN` (perte de fonction, gain de fonction et effet dominant négatif).
  Une ligne du laboratoire correspondant au contexte a priorité sur une
  preuve de littérature applicable. Fournir également `gene`, `disease` et
  `mechanism` dans une preuve importée sous `functional_ps3`. Les anciens
  fichiers restent lisibles. Pour réutiliser leurs essais, documenter leur
  contexte ou justifier explicitement une cotation manuelle. Les essais
  d’épissage ARN relèvent de l’évaluation PVS1(RNA) ou BP7(RNA) selon S4.
- Pour un gène associé à plusieurs maladies compatibles avec les données fournies,
  préciser l’affection étudiée. Le moteur peut alors reprendre le mécanisme de
  la fiche correspondante si son niveau d’appui le permet. Quand plusieurs gènes ou transcrits sont candidats,
  sélectionner le contexte clinique. MANE Select est prioritaire par défaut,
  avec MANE Plus Clinical et autres transcrits disponibles selon les données.
- `provisional` signifie proposition non validée. Les cas `needs_context`,
  `not_evaluable`, `out_of_scope` et `review_required` peuvent avoir une classe
  vide. `approved` correspond à la validation explicitement saisie par
  l’utilisateur dans cette session. Pour valider, renseigner l’affection et
  la zygosité du patient (`zygosity` dans le contexte JSON, avec la valeur
  `heterozygous`, `homozygous`, `hemizygous` ou `mosaic`).
  Lorsqu’une description HGVS d’ADNc est fournie,
  indiquer le transcrit clinique avec sa version. Une proposition peut être
  calculée avant que ces éléments de compte rendu soient disponibles.
  En traitement VCF, utiliser `--contexts` pour préciser la zygosité
  propre à chaque allèle du patient.

## ClinGen VCEP

L’instantané du CSpec contient les documents détaillés des 127 entrées
`Released` récupérées le 1er décembre 2026. Les versions explicitement
remplacées sont exclues de la sélection active. Les spécifications sont
identifiées par gène, maladie et transmission. Utiliser si possible
l’identifiant MONDO du contexte et confirmer la spécification dans la
fiche. L’interface affiche les règles CSpec disponibles hors ligne et
contrôle les forces explicitement exclues.

Lorsqu’un VCEP s’applique, ses règles priment sur les propositions génériques.
La majorité de ces règles requiert une lecture et une cotation par le
biologiste. Les [huit profils cardiaques](docs/exome.md) évaluent BA1 et BS1 dans les contextes
MONDO et AD couverts, lorsque les données FAF gnomAD qualifiées et la
confirmation de comparabilité des cohortes sont explicites. La décision
VCEP reste soumise à la validation du profil. Une version de catalogue ou
des profils de seuils partiels validés localement sont chargeables avec
`--vcep-dir`.

## Références

Durkie et al., *Association for Clinical Genomic Science Best Practice
Guidelines for Variant Classification in Rare Disease*, 2026,
recommandations 6, 10 et 12, figures 1 et 2, suppléments S2, S3 et S4.
[DOI 10.1136/jmg-2026-111835](https://doi.org/10.1136/jmg-2026-111835)
· [Tables supplémentaires](https://jmg.bmj.com/content/jmedgenet/early/2026/11/16/jmg-2026-111835/DC1/embed/inline-supplementary-material-1.pdf?download=true)

[ClinGen CSpec](https://cspec.genome.network/cspec/ui/svi/srvc) ·
[Catalogue ClinGen](https://cspec.genome.network/cspec/api/svis) ·
[Conditions d’utilisation des données ClinGen](https://clinicalgenome.org/about/terms-of-use/)

[MANE GRCh38](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/) ·
[Python 3.14.10 Windows embarqué](https://www.python.org/downloads/release/python-31410/)
