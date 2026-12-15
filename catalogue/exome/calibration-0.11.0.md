# Priorisation 0.11.0 · Contrôle sur 487 gènes supplémentaires

Dans les 50 premières hypothèses, **392 cibles P/LP sur 487** sont
retrouvées, contre 389 avec 0.10.0. Trois entrent et aucune ne sort.
Un même témoin B/LB figure dans cette tranche avec les deux versions.
Le gain de 0,6 point de pourcentage est faible. Il reste 95 cibles hors
Top 50. Ne pas utiliser cette limite pour exclure un diagnostic.

[Indicateurs agrégés](resultats-0.11.0.json) ·
[Résultats antérieurs](resultats-0.10.0.json) · [Manuel](../../docs/exome.md)

| Essai | Effectif | Top 20 en 0.11 | Top 50 en 0.10 | Top 50 en 0.11 |
|---|---:|---:|---:|---:|
| Nouveaux gènes, P/LP | 487 | 74 | 389 | 392 |
| Nouveaux gènes, B/LB | 487 | 0 | 1 | 1 |
| Panels d’experts, P/LP | 340 | 36 | 220 | 226 |
| Panels d’experts, B/LB | 340 | 4 | 8 | 8 |
| Phenopackets, sans HPO | 3 357 | 888 | 2 429 | 2 431 |
| Phenopackets, avec HPO | 3 357 | 891 | 2 759 | 2 759 |
| Paires AR de calibration, avec HPO | 48 | 42 | 46 | 46 |
| Paires AR de réplication, avec HPO | 91 | 67 | 76 | 76 |

La similarité HPO plafonnée conserve les effectifs du rapprochement exact
aux six rangs mesurés avec HPO sur les trois séries Phenopackets. Le rappel
sur une cible reste à 82,2 % au rang 50. L’objectif de 95 % n’est pas atteint.
Des effectifs égaux n’impliquent pas des classements individuels identiques.

## Ce que mesure le contrôle

Les essais reprennent les [simulations masquées](calibration-0.9.0.md)
et les [paires et témoins précédents](calibration-0.10.0.md). Les cibles
sont injectées dans des fonds publics. Le moteur utilise notamment les
associations gène–maladie, dbSNP, AlphaMissense et le départage des faux-sens.
Les assertions cliniques par allèle, points ACMG, données internes et index
externes gnomAD et SpliceAI sont absents de ces simulations. Les résultats
ne valident donc ni les profils PP3 ni les seuils de fréquence.

Pour le contrôle supplémentaire, exclure les gènes et allèles des sélections
Phenopackets et du contrôle des panels d’experts. Dans le même
[instantané ClinVar](sources.sha256), retenir des allèles germinaux
autosomiques codants attribués à un seul gène et portant le statut
`criteria_provided,_multiple_submitters,_no_conflicts`. Les soumissions
concordantes n’ont pas le même niveau de revue qu’un panel d’experts.

Par gène, prendre le premier P/LP et le premier B/LB après tri SHA-256 des
clés dans chaque classe. Prendre ensuite les 500 premiers gènes selon le
SHA-256 du symbole, avant tout calcul de rang. Treize appariements rencontrent
des collisions sur les fonds. Injecter séparément les deux allèles de chaque
appariement retenu sur le même fond HG004 ou HG006, en 0/1 sans HPO.
Exiger le bon gène et le bon allèle. Comparer les mêmes injections avec le
tri du commit `5c666ecbc05e` et le nouveau tri.

Les fonds, les prédicteurs et des sources d’annotation restent partagés.
Les observations ne sont pas indépendantes. La proportion de témoins bénins
retrouvés ne donne pas le nombre de faux positifs par exome. La performance
clinique et la charge quotidienne de revue restent à mesurer.

## Fréquences sur extraits ciblés

Sur les [165 allèles du pilote](calibration-0.10.0.md), les extraits
gnomAD exomes v4.1 retrouvent 138 allèles PASS. Parmi les lignes retenues,
115 reçoivent le poids « fréquent », une le poids FAF_AD et deux le poids
FAF_AR. Avec `--compare-population`, 34 des 50 premiers allèles changent
par rapport au passage sans index. Ce résultat porte sur un VCF synthétique
enrichi en allèles fréquents. Il faut encore répéter la comparaison sur des
exomes entiers avec les [24 fichiers complets](../../docs/exome.md).

## Reproduire les essais

Réutiliser les chemins et dossiers du [protocole 0.10](calibration-0.10.0.md),
reconstruire les caches avec le code de la version évaluée et conserver les
mêmes sources. Préparer le contrôle des panels d’experts dans `$C` avant
d’utiliser son fichier d’exclusion. Pour la référence 0.10, utiliser le
script de sélection actuel avec le moteur historique dans une copie séparée.

```powershell
$H = "D:/controle-487"
python catalogue/exome/masked.py $H --directory $R --giab D:/sources/HG004.vcf.gz D:/sources/HG006.vcf.gz
python catalogue/exome/expert_trial.py $H HG004 HG006 --directory $R --clinvar D:/sources/clinvar.vcf.gz --packets $P --pairs $A $B --holdout "$C/controls.json"
```

Pour isoler l’effet HPO, exécuter `replay.py` et `pair_trial.py` avant et
après `index-hpo --directory $R` dans les ressources de test. L’ontologie
testée porte la version `hp/releases/2026-12-09` et l’empreinte SHA-256
`af1b95a96840e915d9560005d736443c106d3fc6274f1e88b4536e8089ea53b4`.
L’index contient 5 276 gènes, 259 779 liens directs et 629 767 indirects.

## Reconstruire les segments de contrainte régionale

Le kit inclut 5 759 segments sur 1 687 transcrits MANE. Seules les
correspondances de gène, d’identifiant ENST stable, de séquence protéique
complète et de résidus aux deux bornes sont retenues. Il n’y a aucune
conversion de coordonnées génomiques entre assemblages. La couverture est
partielle et les segments qui se chevauchent au résidu interrogé sont ignorés.

Pour reconstruire la table, télécharger le
[TSV RMC gnomAD v2.1.1](https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/regional_missense_constraint/gnomAD_v2.1.1_transcripts_with_rmc.tsv)
et les [traductions GENCODE 19](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.pc_translations.fa.gz).
Le script vérifie les empreintes des deux sources.

```powershell
python catalogue/exome/build_rmc.py D:/sources/rmc.tsv D:/sources/g19.fa.gz acmg_snv/data/rmc-v2.1.1.json.gz
```
