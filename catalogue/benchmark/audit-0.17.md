# Priorisation sur SSD et essai ciblé des règles 0.17

## Bilan reçu pour la version 0.16

Le fichier agrégé comporte les mêmes 24 index gnomAD exomes 4.1.1
que l’[audit précédent](audit-0.15/README.md), avec ClinVar/HPO et
AlphaMissense installés. Aucun index SpliceAI n’est déclaré.

| Top 50 | Sans les 24 index | Avec les 24 index | Avec les 24 index et ClinVar local masqué |
|---|---:|---:|---:|
| Cibles externes | 222/244 | 231/244 | 210/244 |
| Faux-sens connus P/LP | 214/214 | 209/214 | 182/214 |
| Témoins B/LB parmi les cas simulés | non renseigné | 11/214 | 12/214 |

Parmi les 244 cibles, 184 sont dans le Top 10, 215 dans le Top 20 et
239 dans le Top 100 avec les index. Les 13 manquées au Top 50 comprennent
8 cibles au-delà du groupe à égalité, 3 en recherche et 2 à égalité au
seuil. Le résultat varie de 228 à 233 selon le départage. Le fichier reçu
ne contient pas leurs identifiants. Le taux de 94,67 % ne démontre pas
95 % de rappel sur des données indépendantes. Les mêmes fonds GIAB sont
réutilisés et les sources de connaissances peuvent se recouper.

Les séries de variants isolés comptent toujours 201, 40 et 47 classes
rendues, toutes VUS. L’efficacité du tri ne mesure pas celle de la
classification. Les témoins dans le Top 50 donnent une indication sur
la charge de revue et ne mesurent pas la spécificité clinique.

## Essai de développement 0.17

Le sous-ensemble comprend les 1 663 entrées des neuf gènes parmi les
5 000 références publiques ClinGen du kit. Tous les contextes sont évalués
sans transmettre les classes de référence au moteur. La comparaison
sélectionne ensuite le gène, la maladie et la transmission de la référence.
Les indications non résolues restent au dénominateur.

Les mesures de 940 allèles PASS ont été relues directement dans 26
intervalles des VCF publics gnomAD exomes 4.1.1 GRCh38 sur sept chromosomes.
La liste correspond exactement aux 940 appariements enregistrés lors
du test SSD 0.15 sur ces 1 663 variants. Pour simuler le chemin des index
complets, le test a injecté ces mesures ponctuelles dans le moteur avec
le statut de chromosome complet. Les 723 autres variants ont été évalués
sans mesure locale de fréquence. Cette simulation ne valide ni la couverture
ni l’absence d’un allèle. Le logiciel refuse les extraits pour les nouvelles
cotations populationnelles. Les sorties agrégées sont dans
[le rapport de l’essai](panel-0.17.json).

| Critère | Experts positifs | Attributions avant contrôle | Contre un rejet explicite | Suspendues | Retenues | Retrouvées chez les experts positifs | Même force |
|---|---:|---:|---:|---:|---:|---:|---:|
| BA1 | 158 | 68 | 1 | 2 | 66 | 62 | 62 |
| BS1 | 93 | 57 | 13 | 14 | 43 | 39 | 39 |
| PM2 | 1 153 | 304 | 7 | 7 | 297 | 295 | 136 |
| PP3 | 528 | 211 | 15 | 15 | 196 | 195 | 139 |
| BP4 | 572 | 0 | 0 | 0 | 0 | 0 | 0 |

Les chiffres avant contrôle réintègrent les propositions suspendues par
le nouveau contrôle de discordance. Les autres contrôles restent actifs.
Parmi 38 suspensions, deux concernent une proposition bénigne opposée à
une classification P/LP publiée sans rejet explicite du critère.
Cette protection consulte les archives d’expertise utilisées aussi comme
référence. L’accord après suspension ne mesure donc pas une performance
indépendante. Certaines archives et les profils CSpec intégrés reposent
sur des versions différentes. Les écarts de force nécessitent une revue,
notamment pour PM2 dans PAH et GAA. BP4 manque de données d’épissage.

Pour l’indication précise de la référence et en incluant les propositions
provisoires, le moteur produit 62 B, 11 LP et 505 VUS. Les 1 085 autres
entrées restent sans proposition. Cette ventilation ne se compare pas
directement aux classes globales d’un variant sans indication. Elle ne
justifie aucune utilisation diagnostique sans validation.

## Reproduire sur les index complets

Lancer `Comparer-indexes.cmd` dans le kit 0.17. Consulter le nouveau
`bilan.json` sous `series.clingen.audit.clingen.panel_genes` pour les
neuf gènes et sous `series.clingen.audit.clingen.all` pour la série entière.
Les clés `before_panel_guard` et `retained` séparent les deux décomptes.
La matrice `scoped_matrix` inclut les propositions provisoires.
Dans les séries simulées, `audit.missed_targets` et `masked.missed_targets`
donnent les coordonnées publiques des cibles hors Top 50 et leur motif.
