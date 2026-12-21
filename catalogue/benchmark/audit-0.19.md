# Bilan SSD 0.18 et évaluation de PVS1 en 0.19

## Résultats du SSD

Les empreintes des index sont inchangées depuis la 0.17. Les mesures
des 1 976 références des 16 gènes de fréquence reproduisent intégralement
[la simulation 0.18](panel-0.18.json). Sur les 5 000 références ClinGen,
Tandem retrouve 616 utilisations de PM2 sur 2 862, dont 386 à force
identique, 88 BA1 sur 819 et 60 BS1 sur 463. En revanche, il ne retrouve
que 46 des 694 utilisations de PVS1.

| Top 50 | Avec les index | Avec les index et ClinVar local masqué |
|---|---:|---:|
| Cibles externes | 231/244 | 210/244 |
| Faux-sens P/LP | 209/214 | 182/214 |
| Témoins B/LB | 11/214 | 12/214 |

Le nombre de cibles retrouvées reste stable. Parmi les 13 manquées,
8 sont au-delà de la zone d’égalité, 3 restent en recherche et les deux
variants NFKB1 sont à égalité au seuil (rangs 51 et 53). Le Top 50 externe
varie de 228 à 233 succès selon le départage. Le Top 100 atteint 239/244.
Les séries pilote, ClinGen et ClinVar rendent respectivement 201, 40 et
47 classes globales, toutes VUS. Les propositions propres à une indication
et les priorités de revue doivent être analysées séparément.

## Comparaison à ressources constantes

L’essai de développement reprend les 5 000 SNV publics de
`bench/clingen/references.json`. Les deux versions utilisent le même
répertoire local avec ClinVar et AlphaMissense, sans les 24 index gnomAD
et sans SpliceAI. Les connexions réseau ont été bloquées pendant les appels.
Les critères retenus sont comparés après calcul dans l’indication précise
de la référence, y compris les contextes non résolus au dénominateur.

Les indications ont été choisies après analyse des lacunes de la 0.18.
Les archives qui servent de référence interviennent aussi pour suspendre
une proposition discordante. Cet essai mesure la couverture des critères
dans ce périmètre et ne permet pas de déduire une sensibilité clinique.
Le nouveau bilan sépare les propositions avant contrôle et celles après
contrôle. La version 0.18 ne dénombrait pas les suspensions PVS1 dans
son export agrégé. Les zéros historiques de ce champ sont non informatifs.

| Conséquence | Mentions positives ClinGen | Retrouvées en 0.18 | Retrouvées en 0.19 | Suspendues en 0.19 |
|---|---:|---:|---:|---:|
| Non-sens isolé | 340 | 43 | 127 | 2 |
| Perte de l’initiateur | 24 | 3 | 9 | 4 |
| Donneur ou accepteur canonique | 232 | 0 | 4 | 0 |
| Autre effet ou conséquence combinée | 71 | 0 | 0 | 0 |
| Indication non résolue | 27 | 0 | 0 | 0 |
| **Total** | **694** | **46** | **140** | **6** |

Le taux de mentions positives retrouvées passe de 6,6 % à 20,2 %.
Avant contrôle des discordances, 146 propositions comprennent 145 accords
sur la présence de PVS1 et 140 sur la force. Un rejet explicite et cinq
désaccords de force sont suspendus. Les 140 accords après contrôle sont
donc en partie déterminés par le filtre lui-même. Les six suspensions
portent sur PAH (4), IDUA (1) et ITGB3 (1). Les résultats agrégés
sont disponibles dans [le fichier de comparaison](pvs1-0.19.json).

Les 228 mentions canoniques restantes demandent notamment une meilleure
prise en compte des conséquences possibles d’épissage. Sans règle
explicite du panel ou preuve du produit ARN, une simulation de saut
d’exon ne suffit pas pour décider de la force. Le changement de rappel
du Top 50 reste à mesurer sur les fonds complets du SSD.

## Traçabilité des versions de transcrits

Les séquences codantes de GCK et HNF4A ont été comparées à partir de
[NCBI RefSeq](https://www.ncbi.nlm.nih.gov/nuccore/) par EFetch, avec
`db=nuccore`, `rettype=fasta_cds_na` et `retmode=text`. Les empreintes
SHA-256 correspondent aux bases concaténées dans le sens du transcrit,
sans en-tête ni retour à la ligne, codon stop inclus. La reconstruction
depuis le génome GRCh38 et MANE 1.5 du kit donne les mêmes valeurs.

| Référence citée | Référence du kit | SHA-256 de la séquence codante |
|---|---|---|
| NM_000545.8 (HNF1A) | NM_000545.8 | Même version |
| NM_175914.4 (HNF4A) | NM_175914.5 | `f042d46da0659106d1ecfb803c77391a1d57819ffbe7530929356f93f9cadf6b` |
| NM_000162.3 (GCK) | NM_000162.5 | `0198665b67209b894588d8a34c76ef6895f6b45c2527db00ef22395725ac6957` |

L’identité des séquences valide les coordonnées codantes utilisées ici.
Elle ne suffit pas pour transposer des observations d’épissage entre
transcrits. Voir les [profils et limites](../../docs/exome.md#pvs1-et-dégradation-de-larn-en-019).

## Refaire l’essai sur le SSD

Dans le kit extrait, lancer `Comparer-indexes.cmd`. Le nouveau
`bilan.json` conserve le groupe de 5 000 références et permet de consulter
`series.clingen.audit.clingen.pvs1` et
`series.clingen.audit.clingen.all.retained.PVS1`. Examiner en particulier
les suspensions, les avis explicitement négatifs et la concordance de force.
Les 24 index peuvent apporter d’autres annotations, notamment LOFTEE,
qui bloquent certaines cotations automatiques. Comparer les Top 50
avec et sans ClinVar local à la version précédente.
