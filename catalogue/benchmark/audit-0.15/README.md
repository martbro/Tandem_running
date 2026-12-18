# Audit du benchmark SSD 0.15

Les dix rapports ont été recalculés à partir des prédictions enregistrées
et des cinq cohortes publiques figées. Les empreintes des cohortes et des
prédictions concordent. Les tableaux et les résultats JSON concordent
après normalisation des fins de ligne. Il s’agit d’un contrôle des rapports.
L’annotation des 24 VCF gnomAD n’a pas été relancée pour cet audit.

## Priorisation à budget constant

Chaque simulation injecte un allèle dans un fond GIAB HG004 ou HG006.
La version SSD évaluée disposait des 24 index gnomAD exomes 4.1.1 complets,
sans index local ClinVar/HPO, AlphaMissense ou SpliceAI. Le socle fourni
reste disponible dans les deux bras. Le classement GeneBe est construit à
partir du score ACMG renvoyé par son API. Les deux outils peuvent avoir
déjà rencontré certains de ces variants.

| Série | Sans les 24 index | Avec les 24 index | Score GeneBe |
|---|---:|---:|---:|
| Phenopacket Store, cibles dans le Top 50 | 74/244 | 158/244 | 221/244 |
| Faux-sens connus, P/LP dans le Top 50 | 0/214 | 110/214 | 214/214 |
| Faux-sens connus, témoins B/LB dans le Top 50 | 0/214 | 21/214 | 0/214 |

Pour les cibles externes, 146 sont retrouvées par les deux classements,
12 par Tandem seul, 75 par le score GeneBe seul et 11 par aucun.
Les témoins B/LB mesurent des entrées en revue dans ces simulations.
Ils ne permettent pas d’estimer la spécificité du logiciel en diagnostic.

- [86 cibles externes manquées](external.tsv). 57 à égalité au seuil,
  23 restées en recherche et 6 au-delà du groupe à égalité.
- [104 faux-sens P/LP manqués](exome.tsv). 99 à égalité au seuil et
  5 au-delà. Les 214 témoins proviennent de la série des faux-sens connus.

A est le rang Tandem avec les 24 index et B le rang dérivé de GeneBe.
Une cellule de rang vide désigne une absence de rang principal.
A_min et A_max délimitent les positions possibles à score identique.
Le champ clinvar vide indique que cet index était indisponible.
Le départage par empreinte donne 158/244. Selon l’ordre des égalités, de
155 à 215 cibles peuvent entrer dans les 50 premières. Cette plage ne
constitue pas un intervalle de confiance. La revue d’exome interactive
départage par coordonnées et peut regrouper les paires récessives.

## Classification des variants isolés

| Série | Entrées | Classes rendues | Dont VUS |
|---|---:|---:|---:|
| Pilote | 462 | 201 | 201 |
| ClinGen | 5 000 | 40 | 40 |
| ClinVar | 5 000 | 47 | 47 |

Les séries se recoupent. Parmi les 10 462 entrées figurent 1 535 non-SNV
réservés au tri. Les sorties sans classe incluent des contextes multiples,
des demandes de revue et des variants hors périmètre. Une absence de classe
ne doit être assimilée ni à un VUS ni à une conclusion bénigne.

[Comparaison critère par critère sur les 5 000 références ClinGen](experts.tsv).
Le dénominateur est le nombre de mentions positives du critère par les
experts. La colonne « même force » est incluse dans « retrouvé ».
« Contre négatif » compte les attributions face à un rejet explicite.
Les références avec sortie Tandem indisponible restent au dénominateur.
Les indications et les transcrits des outils ne sont pas toujours identiques.

Tandem retrouve 46/694 PVS1, 164/495 PM1, 224/1 502 PP3 et 29/1 298 BP4.
Il ne retrouve aucun des 2 862 PM2, 819 BA1 ou 463 BS1 des experts.
Le score GeneBe retrouve 2 821 PM2 dont 611 à force identique. Il attribue
également PM2 dans 601 cas où les experts l’ont explicitement écarté.
Une absence de site PASS ne démontre ni couverture ni absence de l’allèle.
Le groupe de fréquence maximal ne suffit pas à valider le seuil d’une maladie.

## Expériences complémentaires sans les 24 index

Les essais ci-dessous utilisent les mêmes fonds et les versions de sources
[documentées](../../exome/sources.sha256). Les 44 cibles absentes sont
identifiées après calcul dans un même instantané ClinVar GRCh38.

| Index complémentaires | Top 50 externe | Dont hors ClinVar | P/LP connus | B/LB connus |
|---|---:|---:|---:|---:|
| Aucun | 74/244 | 10/44 | 0/214 | 0/214 |
| AlphaMissense | 182/244 | 33/44 | 134/214 | 2/214 |
| ClinVar/HPO sans termes patient | 181/244 | 13/44 | 214/214 | 0/214 |
| Les deux | 222/244 | 35/44 | 214/214 | 0/214 |

Les 428 faux-sens connus figurent tous dans cet instantané ClinVar.
Le résultat avec ClinVar est exposé à la circularité. Le masquage de
l’index local ne supprime pas les recouvrements avec les autres ressources
ou les données d’entraînement. Ces chiffres ne prédisent pas le résultat
de la combinaison avec les 24 index. L’objectif de 95 % sur un échantillon
indépendant n’est pas démontré.
