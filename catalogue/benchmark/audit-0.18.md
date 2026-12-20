# Priorisation sur SSD en 0.17 et essai de PM2 en 0.18

## Résultats transmis pour la version 0.17

Les empreintes des ressources sont identiques au [bilan 0.16](audit-0.17.md).
Le sous-ensemble des neuf gènes reproduit les agrégats publiés lors de
l’essai 0.17 sur 1 663 variants. Les résultats du tri restent stables.

| Série | Top 50 avec les 24 index | Avec les index et ClinVar local masqué |
|---|---:|---:|
| Phenopacket Store | 231/244 | 210/244 |
| Faux-sens P/LP | 209/214 | 182/214 |
| Témoins B/LB | 11/214 | 12/214 |

Pour les cibles externes, 184 sont dans le Top 10, 215 dans le Top 20,
233 dans le Top 60 et 239 dans le Top 100. Le rappel au Top 50 atteint
94,67 % (intervalle nominal à 95 % de 91,10 à 96,86 %). Le départage
des égalités fait varier le nombre de succès de 228 à 233. Les deux
fonds GIAB sont réutilisés. Masquer ClinVar local laisse les autres
sources publiques actives. Les résultats restent exploratoires.

Les séries de variants isolés pilote, ClinGen et ClinVar rendent
respectivement 201/462, 40/5 000 et 47/5 000 classes globales, toutes
VUS. Le rang de revue et la classe clinique mesurent des choses différentes.

### Les 13 cibles publiques hors du Top 50

Les allèles, gènes et fonds ont été vérifiés dans la série publique
`bench/external/references.json`. Les rangs sont ceux du bilan 0.17.
Les conséquences proviennent d’une nouvelle projection locale des cibles
avec la version 0.18, sans les 24 index.

| GRCh38 | Gène | Protéine prédite | Rang 0.17 |
|---|---|---|---:|
| chr4:102567003:G:T | NFKB1 | Gly92Val | 52, égalité au seuil |
| chr4:102582886:T:A | NFKB1 | Tyr286Asn | 54, égalité au seuil |
| chr1:223004096:G:A | DISP1 | Ser900Asn | 63 |
| chr1:223004654:C:G | DISP1 | Ala1086Gly | 68 |
| chr19:45494855:C:T | RTN2 | Gly77Asp | 69 |
| chr5:177135624:T:A | NSD1 | Val174Asp | 72 |
| chr9:105471973:T:G | FSD1L | Leu137Val | 73 |
| chr1:223004630:G:A | DISP1 | Arg1078His | 88 |
| chr9:87969194:C:T | CDK20 | Lys281= | 114 |
| chr16:11255271:C:G | SOCS1 | Ala70Pro | 162 |
| chr1:216677138:C:T | ESRRG | Gly137Glu | recherche |
| chr13:51451092:G:A | INTS6 | Ser91Phe | recherche |
| chr19:49398101:G:A | KASH5 | Arg196His | recherche |

Les trois dernières projections n’ont aucune indication résolue. Les deux
projections NFKB1 n’ont pas de score AlphaMissense directement apparié.
Pour CDK20, une prédiction d’épissage serait utile. Ces observations
ne suffisent pas à expliquer les rangs du SSD. Aucun bonus spécifique à
ces cibles n’a été introduit.

## Comparaison ciblée à périmètre constant

Les deux versions ont été rejouées sur les mêmes 1 976 références des
16 gènes. Pour les deux versions, les mesures PASS de 1 163 allèles
ont été relues dans des plages publiques des VCF gnomAD exomes 4.1.1.
La liste reproduit exactement les correspondances du test SSD 0.15.
L’essai simule le statut d’index complet dans le moteur. Il ne teste
ni les 24 fichiers SQLite ni le classement de fonds entiers. La version
distribuée refuse les extraits pour ces cotations. Les classes de référence
servent à l’évaluation et la comparaison utilise l’indication précise
après calcul. Les archives ClinGen interviennent aussi dans la suspension
des discordances. L’évaluation n’est donc pas indépendante.

| Critère | Experts positifs | Retrouvés 0.17 | Retrouvés 0.18 | Même force 0.17 | Même force 0.18 |
|---|---:|---:|---:|---:|---:|
| BA1 | 193 | 62 | 88 | 62 | 88 |
| BS1 | 127 | 39 | 60 | 39 | 60 |
| PM2 | 1 339 | 295 | 616 | 136 | 386 |

Sur 635 propositions PM2 en 0.18, 18 sont suspendues, dont 17 face à
un rejet explicite. Parmi les 617 retenues, 250 concernent des positions
sans ligne dans le VCF public, avec contrôle de couverture. Parmi les 616
accords sur l’usage, 230 diffèrent sur la force. Examiner la version
des règles appliquées avant toute validation.

Lors d’un essai initial, la branche appliquant PM2 aux allèles RUNX1
observés d’après la FAF et la couverture a rencontré 80 rejets explicites.
Cette branche reste en revue sans point automatique. Les choix ont été
affinés sur la série elle-même. Une validation indépendante reste nécessaire.

En incluant les propositions provisoires dans l’indication de référence,
on passe de 62 B, 11 LP et 573 VUS à 87 B, 19 LP et 814 VUS. Il reste
1 056 entrées sans proposition. Deux références LB reçoivent B.
Consulter les [matrices et décomptes](panel-0.18.json) et les
[conditions de couverture](../../docs/exome.md#fréquences-par-indication-en-018).

## Vérification sur le SSD

Lancer `Comparer-indexes.cmd` dans le nouveau dossier extrait.
Comparer `series.clingen.audit.clingen.panel_genes` du fichier
`bilan.json` à la section `0.18` des matrices. Le champ `panel_017`
conserve le périmètre des neuf gènes. Comparer ensuite les deux Top 50,
les témoins et `series.external.audit.missed_targets`. Les champs
`weights` détaillent le tri et `criteria` les critères ACMG retenus.
Le contrôle masqué conserve un indicateur de présence dans la base
ClinVar pour l’audit après calcul.
