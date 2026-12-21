# PVS1 et épissage en 0.20

## Mesures du SSD en 0.19

Les 24 index gnomAD exomes 4.1.1, ClinVar et AlphaMissense sont
inchangés par rapport au bilan 0.18. L’index SpliceAI facultatif est
absent. Sur les 694 mentions positives de PVS1 des panels ClinGen,
137 sont retrouvées en 0.19 contre 46 en 0.18. Parmi les 143 propositions
initiales de la 0.19, le contrôle des avis suspend cinq forces discordantes
et une proposition face à un rejet explicite.

| Top 50 | Avec les index | Avec ClinVar local masqué |
|---|---:|---:|
| Cibles externes | 231/244 | 210/244 |
| Faux-sens P/LP | 209/214 | 182/214 |
| Témoins B/LB | 11/214 | 12/214 |

Ces mesures de tri sont stables depuis la 0.18. Sur les cibles externes,
184 figurent dans les 10 premières, 215 dans les 20 premières et 239 dans
les 100 premières. À 50, huit cibles sont au-delà de la zone d’égalité,
deux à égalité au seuil et trois en recherche. Selon le départage,
228 à 233 cibles peuvent être retenues.

La couverture en classes globales demeure faible (201/462, 40/5 000 et
47/5 000 sur les séries pilote, ClinGen et ClinVar). La série ClinGen
compte 1 189 propositions provisoires en 0.19. Ces résultats justifient
de distinguer l’aide à la revue, la présence d’un critère dans une
indication et la classification globale.

## Comparaison de développement sans les index gnomAD

Le test utilise les 5 000 références publiques de
`bench/clingen/references.json`, les mêmes index locaux ClinVar et
AlphaMissense et les ressources intégrées de chaque version. Aucun
SpliceAI externe n’est fourni. Les connexions réseau sont bloquées
pendant la classification. Les appels sont comparés dans l’indication,
le gène et le mode de transmission de référence. Les indications
non résolues restent au dénominateur.

| Conséquence | Mentions PVS1 positives | SSD 0.19 | Local 0.19 | Local 0.20 |
|---|---:|---:|---:|---:|
| Non-sens isolé | 340 | 124 | 127 | 127 |
| Perte de l’initiateur | 24 | 9 | 9 | 15 |
| Épissage canonique | 232 | 4 | 4 | 20 |
| Autre effet ou conséquence combinée | 71 | 0 | 0 | 0 |
| Indication non résolue | 27 | 0 | 0 | 0 |
| **Total** | **694** | **137** | **140** | **162** |

La comparaison à ressources identiques porte sur les deux dernières
colonnes. L’écart de trois non-sens entre les exécutions 0.19 reste
inexpliqué dans le bilan agrégé.

Sur 238 variants canoniques, 94 ont une mesure consultée dans le profil
retenu. Quatre relèvent de la règle RPE65 antérieure. Parmi les 90 autres,
36 présentent un gain voisin possible, 19 une perte trop incertaine,
8 une réserve sur le site, 3 une limite de projection et 7 une branche
de panel laissée en revue. Sur 17 propositions nouvelles, une force est
suspendue pour HNF1A. Les 16 autres s’ajoutent aux quatre précédentes.

Parmi les 232 mentions positives canoniques, 138 restent sans mesure
consultée. CDH1 (17), RPGR (14), RUNX1 (9) et ATM (7) en représentent
47. Avant d’élargir l’atlas, vérifier les transcrits pertinents pour
chaque maladie, les exons alternatifs et les exigences des panels.

Les trois nouvelles règles de perte d’initiateur ajoutent six accords.
Sur les deux catégories modifiées, les 265 variants donnent 40 propositions
avant contrôle, dont 39 concordent sur la présence du critère et 35 sur la
force. Quatre écarts de force et un rejet explicite restent suspendus.

Sur la série complète, le moteur propose initialement PVS1 pour 169
références, dont 168 concordent sur la présence et 162 sur la force.
Sept propositions sont suspendues. Les 23 modifications de critères ou
de suspensions concernent toutes les deux catégories ciblées. Les
classes disponibles dans l’indication de référence, en incluant les
propositions provisoires, passent de 312 à 334 et restent toutes VUS.
Le gain de 22 accords PVS1 n’établit donc aucun diagnostic supplémentaire.

## Ce que le test permet de conclure

Les profils ont été choisis après examen de la série. Les avis archivés
servent aussi à suspendre des propositions. L’accord après contrôle
dépend donc en partie des références. Le modèle court ne démontre aucun
produit ARN et les seuils locaux restent expérimentaux. La couverture
du critère ne mesure ni la spécificité clinique ni le gain de rang.
Une évaluation indépendante reste nécessaire.

Pour mesurer l’effet sur le SSD, exécuter `Comparer-indexes.cmd` puis
comparer le Top 50 avec et sans ClinVar local, les témoins B/LB et le
détail de `series.clingen.audit.clingen.pvs1` avec le bilan 0.19.
Les priorités suivantes sont les sites de secours, les conséquences
combinées et la revue des règles PP3/BP4 sans double comptage.

[Résultats agrégés](epissage-0.20.json) ·
[Règles et seuils](../../docs/exome.md#épissage-canonique-en-020) ·
[Provenance de l’atlas](../exome/epissage.md)
