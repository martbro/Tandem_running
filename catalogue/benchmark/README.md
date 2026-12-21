# Comparer Tandem et GeneBe sur des données publiques

Ce banc de recherche s’utilise depuis la racine du dépôt avec Python 3.12
et la bibliothèque standard. Il ne modifie ni les règles ACMG ni le tri
de production. Seule la commande `genebe` effectue des requêtes réseau.
Elle vérifie l’empreinte de toute la cohorte avant de transmettre les quatre
champs GRCh38 de chaque allèle public, sans classe, contexte ni génotype.
Ne jamais envoyer de données du laboratoire. Consulter les conditions
d’accès de [GeneBe](https://genebe.net/api) avant des séries volumineuses.

## Tandem 0.20.0

[Bilan SSD 0.19 et mesures sur l’épissage](audit-0.20.md).
Dans `series.clingen.audit.clingen.pvs1.canonical`, `model_available`
compte les prédictions consultées. Les compteurs `splice_*` séparent les
projections avant contrôle (`projected`), la règle antérieure (`GN120`),
un problème de site (`site`), un autre site possible (`gain`), une perte
incertaine (`loss`), les conflits (`conflict`), les limites de projection
(`boundary`) et les autres branches à examiner (`panel`). Un compteur
absent vaut zéro pour cette version.

## Tandem 0.19.0

[Bilan SSD 0.18 et comparaison de PVS1](audit-0.19.md).
Les champs de `series.clingen.audit.clingen.pvs1` et le tableau HTML
distinguent non-sens, pertes d’initiateur, atteintes canoniques, autres
conséquences et contextes non résolus. Les suspensions PVS1 dues aux
avis ClinGen sont également comptées avant et après contrôle.

## Tandem 0.18.0

[Bilan SSD 0.17 et essai ciblé de couverture PM2](audit-0.18.md).
Le fichier `bilan.json` permet de comparer les neuf gènes initiaux
(`panel_017`) et les seize gènes actuels (`panel_genes`). Le champ
`missed_targets` précise la meilleure hypothèse principale ou, à défaut,
une hypothèse hors classement, les critères et les indices de tri.

## Tandem 0.17.0

[Bilan SSD 0.16 et essai ciblé des règles 0.17](audit-0.17.md).
Le nouveau bilan sépare les propositions avant contrôle des discordances
et les critères retenus. Les identifiants des cibles publiques manquées
sont inclus pour permettre l’analyse à partir du seul bilan.

## Tandem 0.16.0

L’[audit de la version 0.15 avec gnomAD complet](audit-0.15/README.md)
détaille les cibles manquées, les témoins bénins et les critères ClinGen.
Le [protocole SSD](../../docs/exome.md#comparaison-sur-ssd) ajoute une
comparaison avec masquage des assertions ClinVar locales.

## Tandem 0.15.0

[Exécuter le test sur le SSD](../../docs/exome.md#comparaison-sur-ssd).
Les chiffres ci-dessous mesurent le changement du tri **sans index gnomAD
complet**, sur les mêmes deux fonds GIAB, avec les mêmes index ClinVar et
AlphaMissense et le même départage que pour la version 0.14.0.

| Cibles du Phenopacket Store | Top 10 | Top 20 | Top 50 | Top 100 |
|---|---:|---:|---:|---:|
| Tandem 0.14 sur 244 | 185 | 194 | 200 | 205 |
| Tandem 0.15 sur 244 | 185 | 214 | 222 | 227 |
| Score GeneBe sur 244 | 182 | 198 | 221 | 235 |
| Tandem 0.14 sur les 44 hors index ClinVar | 28 | 32 | 34 | 37 |
| Tandem 0.15 sur ces 44 | 28 | 32 | 35 | 38 |
| Score GeneBe sur ces 44 | 18 | 19 | 31 | 40 |

[Évolution de Tandem](results-0.15/external-evo.json) ·
[Comparaison au score GeneBe](results-0.15/external-gene.json)

Chaque injection met un seul allèle en concurrence avec les candidats du
fond, y compris les six ou huit pistes de recherche éligibles. Les triplets
de score des indications principales sont identiques entre versions.
Le nombre de cibles sans rang passe de 27 à 5. Au Top 20, 21 entrent et
DST passe du rang 20 au rang 21. Au Top 50, 22 entrent et aucune ne sort.
Parmi ces gains, 21 ont une assertion P/LP et un seul est absent de
l’index ClinVar. Il faut 126 rangs pour atteindre 95 % avec ce départage.

Le choix des places a été étudié sur cette série. Ces mesures décrivent
le développement du tri, sans validation indépendante ni preuve de
supériorité sur GeneBe. Les classes de référence ne sont pas fournies au
moteur mais des assertions publiques peuvent les recouper. Sur le
[jeu des faux-sens connus](results-0.15/exome-evo.json), les deux versions
retrouvent 214/214 cibles P/LP au Top 10 et 0/214 témoins B/LB au Top 100.
[Comparaison sur ce jeu](results-0.15/exome-gene.json).
La sensibilité en diagnostic et le nombre de faux positifs par patient
restent à mesurer sur d’autres séries.

## Résultats de Tandem 0.14.0

Expériences des 16 et 17 décembre 2026, moteur du commit `939aaa9`.
Le critère principal du tri est le rappel à budget de revue égal.

| Cibles du Phenopacket Store | Top 10 | Top 20 | Top 50 | Top 60 | Top 100 |
|---|---:|---:|---:|---:|---:|
| Tandem sur 244 | 185 | 194 | 200 | 200 | 205 |
| Score GeneBe sur 244 | 182 | 198 | 221 | 223 | 235 |
| Tandem sur les 44 absentes de l’index ClinVar local | 28 | 32 | 34 | 34 | 37 |
| Score GeneBe sur ces 44 | 18 | 19 | 31 | 32 | 40 |

[Mesures sur les 244 cibles](results/external.json) ·
[Simulation sur les faux-sens connus](results/exome.json)

Le tri GeneBe utilisé ici ordonne les SNV par score ACMG décroissant.
Il s’agit d’un classement construit pour ce test. Tandem utilise le meilleur
triplet priorité, départage, score d’une indication principale par allèle.
Le SHA-256 de la clé sérialisée en JSON départage les égalités dans les deux
bras. Le fichier `rangs.tsv` donne également les rangs extrêmes possibles.
Au Top 100, changer le départage donne de 205 à 210 cibles pour Tandem et
de 231 à 238 pour GeneBe. Sur les 44 absentes de ClinVar, les intervalles
se chevauchent (37 à 39 et 36 à 42). Prudence sur ce petit sous-groupe.

Au Top 100, 201 cibles sont communes, 4 propres à Tandem, 34 propres au score
GeneBe et 5 manquées des deux côtés. Pour atteindre 95 % avec le départage
choisi, le score GeneBe demande 78 rangs. Tandem ne peut pas atteindre 95 %
en allongeant simplement sa liste principale. Pour 27 allèles sur 11 gènes,
aucune indication clinique n’a été retenue et toutes les lignes ont été
dirigées vers `research`. Le tri GeneBe en retrouve 25 dans le Top 100.
Une piste à tester sur une nouvelle série est de réserver quelques places
aux candidats de recherche sans modifier leurs points ACMG.

### Classification de variants isolés

| Série | Classes Tandem | Propositions Tandem à revoir¹ | Classes GeneBe | Accord GeneBe par groupe | Accord GeneBe à cinq classes |
|---|---:|---:|---:|---:|---:|
| [Pilote](results/pilot.json) | 0/462 | 0 | 462 | 452/462 | non mesurable |
| [ClinGen](results/clingen.json) | 0/5 000 | 225 | 5 000 | 4 467/5 000 | 2 572/5 000 |
| [ClinVar](results/clinvar.json) | 0/5 000 | 3 | 5 000 | 4 606/5 000 | 2 702/5 000 |

¹ Au moins une hypothèse avec `provisional_classification` suspendue.
Le test prend `classification` en sortie du moteur, y compris au statut
`provisional`. En présence de plusieurs hypothèses, toutes doivent retourner
la même classe. Les autres cas restent au dénominateur, sans conversion en
VUS ou en bénin. Le module de classification isolée couvre les SNV.
Les 1 535 autres allèles ClinVar restent en dépistage seul. Les scores du
tri exomique ne sont jamais transformés en classifications.

La couverture nulle de Tandem avec le kit seul interdit toute estimation de
son exactitude conditionnelle sur ces séries. Sur 1 492 des 1 604 contextes
du pilote, les justifications PM2 et PP3 indiquent une fréquence ou une
qualité insuffisamment documentée et l’absence de prédicteur utilisable.
Aucun index complet gnomAD, VEP fourni par l’utilisateur, HPO, dossier familial
ou base interne n’a été utilisé. L’analyse exomique a en plus utilisé les
index publics ClinVar et AlphaMissense.

Les groupes sont P/LP, VUS et B/LB. Les faux-sens du pilote étaient déjà
connus. GeneBe utilise PP5 ou BP6 sur 462/462, 3 981/5 000 et 4 340/5 000
allèles respectivement. Tandem laisse ces deux critères inactifs. ClinGen
sert aussi de source de contrôle à Tandem. Ces chiffres mesurent un accord
avec des archives partiellement partagées. Ils ne valident pas la capacité
à prédire la pathogénicité de variants inédits.

### Critères et force face aux experts

| Critère | Experts positifs | Appliqué aussi par Tandem | Même force | Appliqué aussi par GeneBe | Même force |
|---|---:|---:|---:|---:|---:|
| PVS1 | 694 | 46 | 46 | 615 | 477 |
| PM1 | 495 | 164 | 162 | 417 | 232 |

Les 28 critères sont détaillés dans [le JSON ClinGen](results/clingen.json).
L’audit rapproche les contextes Tandem par gène, maladie et transmission.
Un contexte absent ou ambigu est signalé par `?`, un critère non appliqué
par `-`. L’indication GeneBe ne peut pas être garantie identique. Un critère
expert non rapporté reste inconnu. Seul un rejet explicite alimente
`against_negative`. Les forces implicites suivent les préfixes ACMG.
Une force tronquée ou ambiguë reste inconnue. Les désaccords nécessitent une
revue des spécifications et du transcrit avant toute modification des règles.

## Reproduire sur Windows ou Linux

Depuis le dépôt, utiliser un dossier neuf par expérience. Exemple PowerShell
pour le pilote sans aucune base externe locale.

```powershell
python -m catalogue.benchmark prepare D:/bench/pilot pilot
python -m catalogue.benchmark tandem D:/bench/pilot
python -m catalogue.benchmark genebe D:/bench/pilot
python -m catalogue.benchmark report D:/bench/pilot D:/bench/pilot/compare
```

Ouvrir `compare/rapport.html`. Les colonnes A et B désignent le premier et
le second instantané. Le rapport contient les effectifs, les intervalles
de Wilson à 95 %, les matrices de confusion, le kappa quadratique sur les
paires à cinq classes renseignées et un test exact de McNemar sur les succès
appariés. Les intervalles et tests sont descriptifs. Les simulations partagent
des fonds, des gènes ou des publications et ne sont pas indépendantes.

La commande `genebe` utilise le [protocole du client](https://pypi.org/project/genebe/)
avec RefSeq hg38. Définir si nécessaire les variables d’environnement locales
`GENEBE_USERNAME` et `GENEBE_API_KEY`. Les identifiants ne sont pas enregistrés.
Après interruption ou quota HTTP 429, conserver le dossier et relancer la même
commande après renouvellement. Les lots terminés sont réutilisés. Ne pas
versionner le cache ni les réponses individuelles. Les paramètres et dates de
chaque lot sont archivés. Une mise à jour du service entre deux lots reste
possible. Un allèle transformé ou dupliqué provoque un arrêt.

### Références, fonds et ressources

```powershell
python -m catalogue.benchmark prepare D:/bench/clingen clingen
python -m catalogue.benchmark prepare D:/bench/clinvar clinvar --clinvar D:/sources/clinvar.vcf.gz
python -m catalogue.benchmark prepare D:/bench/exome exome --giab D:/Tandem/ressources/giab
python -m catalogue.benchmark prepare D:/bench/external external --study D:/bench/exome/references.json --old D:/sources/packets27.zip --new D:/sources/packets28.zip
```

- Le pilote utilise 231 paires de faux-sens MANE. ClinGen utilise 1 000
  SNV par classe du fichier expert embarqué, hors pilote et allèles ambigus.
- ClinVar utilise le [VCF GRCh38](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/)
  du 8 décembre 2026, avec [empreinte figée](../exome/sources.sha256).
  Avis de panel, origine germinale, un gène, hors pilote et archives ClinGen.
  Échantillonnage déterministe par classe et première conséquence MC,
  sans chercher à reproduire une prévalence clinique.
- [GIAB](../exome/giab.tsv) fournit HG004 et HG006 sous les noms
  `HG004.vcf.gz` et `HG006.vcf.gz`. Les deux fonds comprennent 19 707 et
  19 489 SNV codants PASS. Injection d’un seul allèle à la fois, sans paire,
  sans contexte HPO, à position libre. Pour le pilote, 17 paires sont exclues
  par collision. Les 214 cibles P/LP sont toutes retrouvées au Top 50 par
  les deux outils. Elles sont toutes dans ClinVar, également utilisé au tri.
  Le protocole masqué de la version 0.14 répond à une autre question.
- Les archives Phenopacket Store
  [0.1.27](https://github.com/monarch-initiative/phenopacket-store/releases/download/0.1.27/all_phenopackets.zip)
  et [0.1.28](https://github.com/monarch-initiative/phenopacket-store/releases/download/0.1.28/all_phenopackets.zip)
  fournissent les cas résolus monoalléliques ou homozygotes avec PMID.
  Les 244 cibles sur 79 gènes excluent les allèles et PMID déjà repérés dans
  la première archive ainsi que les allèles ClinGen et des séries 0.13 et
  0.14. Ces injections sur deux fonds publics restent des simulations.
- Préparer les [index locaux](../../docs/exome.md) dont AlphaMissense.
  Avec `research.sqlite` et `alpha.sqlite` dans le même répertoire,
  désactiver les index gnomAD supplémentaires avec `--no-gnomad` ajouté à
  la commande `tandem` de tri. Pour le bras complet, les 24 index v4.1.1
  sont vérifiés avant le calcul. Désigner le répertoire des index préparés,
  distinct de celui des VCF bruts.

```powershell
python -m catalogue.benchmark tandem D:/bench/exome --directory D:/Tandem/ressources
python -m catalogue.benchmark genebe D:/bench/exome
python -m catalogue.benchmark report D:/bench/exome D:/bench/exome/compare
python -m catalogue.benchmark tandem D:/bench/external --directory D:/Tandem/ressources
python -m catalogue.benchmark genebe D:/bench/external --reuse D:/bench/exome/genebe.json
python -m catalogue.benchmark report D:/bench/external D:/bench/external/compare
```

Pour ClinGen et ClinVar, reprendre les commandes du pilote en changeant le
dossier. Pour mesurer une nouvelle version hors ligne, conserver les fichiers
antérieurs et écrire la nouvelle sortie dans un autre fichier. Exemple avec
le dossier `external` du lot de reprise.

```powershell
python -m catalogue.benchmark tandem D:/bench/external --directory D:/Tandem/ressources --output D:/bench/avec-gnomad.json
python -m catalogue.benchmark report D:/bench/external D:/bench/controle --first D:/bench/avec-gnomad.json
python -m catalogue.benchmark report D:/bench/external D:/bench/evolution --second D:/bench/avec-gnomad.json
```

Le contrôle compare la nouvelle sortie à GeneBe. L’évolution compare les
deux versions de Tandem. Vérifier les variables modifiées et les empreintes
dans `resultats.json` avant d’attribuer un changement à une règle précise.

### Validation prospective

La cohorte est constituée de 5 000 faux-sens VUS à plusieurs déposants
concordants. Conserver les fichiers figés et leurs empreintes séparément.

```powershell
python -m catalogue.benchmark prepare D:/bench/prospective prospective --clinvar D:/sources/clinvar.vcf.gz
python -m catalogue.benchmark tandem D:/bench/prospective
python -m catalogue.benchmark freeze D:/bench/prospective --solo
python -m catalogue.benchmark genebe D:/bench/prospective
python -m catalogue.benchmark freeze D:/bench/prospective
```

Le [gel Tandem](results/prospective-tandem-freeze.json) couvre les 5 000
allèles. Après interruption pour quota, `freeze --available` a sauvegardé
[les 1 200 premières comparaisons](results/paired-1200-freeze.json)
dans `paired-1200`. Aucun résultat de performance prospective n’est encore
disponible. Pour compléter les 3 800 réponses manquantes dans l’archive de
reprise, relancer seulement les deux dernières commandes après renouvellement.

Lors d’une future publication ClinVar, utiliser le VCF GRCh38 ultérieur.
Le rapport inclut uniquement les mêmes allèles et gènes avec avis de panel
dans ce fichier. Sa date de publication doit être postérieure au gel.
Cela ne garantit pas la date de première expertise. Contrôler les archives
intermédiaires et toute exposition antérieure avant interprétation.

```powershell
python -m catalogue.benchmark report D:/bench/prospective/paired-1200 D:/bench/suivi --later D:/sources/clinvar-futur.vcf.gz
```

Les tests hors ligne sont lancés par `python -B -m unittest discover -s tests`.
Les tests `test_exome*.py` du dépôt exécutent le pilote et détectent les
inversions de classe majeure. La commande `python -m catalogue.benchmark.archive`
accepte la racine des cinq rapports et un dossier neuf de destination.
Elle extrait les agrégats destinés au dépôt.
