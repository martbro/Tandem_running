# Réplication et audit des faux-sens · 0.14.0

## Décision de tri

Garder le Top 50 puis les dix faux-sens supplémentaires. Consulter les
correspondances entre isoformes dans le détail uniquement. Sur la série
de réplication, leur prise en compte dans le classement fait perdre neuf
cibles P/LP en valeur nette. Le classement principal et les critères
cliniques n’utilisent jamais ces correspondances partielles.

| Liste | P/LP sur 214 | B/LB sur 214 |
|---|---:|---:|
| Top 20 | 11 | 0 |
| Top 50 | 103 | 0 |
| Top 60 | 136 (63,6 %) | 2 (0,9 %) |
| Top 50 et dix faux-sens, retenu | 151 (70,6 %) | 2 (0,9 %) |
| Même budget avec correspondances locales, écarté | 142 (66,4 %) | 2 (0,9 %) |

Le complément retenu retrouve les 136 cibles du Top 60 et 15 autres.
Une ligne peut contenir une paire. Les deux témoins bénins retrouvés
ne mesurent pas les faux positifs par exome. L’écart par rapport aux
63,0 % de la série 0.13 reflète aussi le changement de série. Il ne
mesure pas un progrès entre versions.

### Deux séries de variants, deux fonds génétiques partagés

La [sélection figée](missense-0.14.0.json) reprend le
[protocole 0.13](calibration-0.13.0.md) en excluant en plus tous les
gènes de cette série, même ceux non évaluables. Il restait 231 gènes
avec une paire de SNV faux-sens sur un même transcrit MANE. Les deux
groupes sont injectés séparément sur le même fond pour chaque gène.
Dix-sept paires ont une position déjà occupée sur chacun des deux fonds.
Elles sont exclues avant mesure.

Les gènes et allèles de réplication sont distincts. Les deux fonds
GIAB HG004 et HG006 et l’instantané ClinVar sont réutilisés.
Les prédicteurs ont pu rencontrer certains allèles. Le tri est masqué
aux étiquettes cliniques sur le fond et les cibles. Le test utilise
AlphaMissense et le catalogue du kit, sans HPO, index gnomAD complet,
données privées ni cotation clinique des nouveaux profils. Le choix de
conserver le classement initial a été fait après cette comparaison.
Une nouvelle validation externe sera nécessaire pour tout usage clinique.

[Résultats et empreintes](resultats-0.14.0.json)

## Pourquoi les cibles sont-elles manquées ?

| Étape qui écarte la cible | [Série 0.13](audit-0.13.0.tsv) | [Série 0.14](audit-0.14.0.tsv) |
|---|---:|---:|
| Aucun signal retenu malgré une mesure | 49 | 32 |
| Ni AlphaMissense directement utilisable ni REVEL admissible | 28 | 15 |
| Éligible mais après les dix premiers faux-sens supplémentaires | 23 | 16 |
| Hors liste principale faute d’indication retenue | 2 | 0 |
| Total | 102 | 63 |

Le rang est celui de l’hypothèse portant l’allèle et le gène attendus.
Le rang complémentaire est calculé sans le plafond de dix pour rendre
visible l’effet du budget. Les champs descriptifs concernent la meilleure
ligne individuelle du gène et ne présument pas de la maladie du patient.
Les colonnes `alpha` et `motif` distinguent les mesures directes et
exploratoires. Les classes haut, intermédiaire et bas correspondent
respectivement à ≥ 0,792, ≥ 0,564 et < 0,792, et < 0,564. Vide signifie
indisponible. Sur les 28 cas sans score de 0.13, 20 ont une correspondance
locale, dont 14 de niveau haut. Sur les 15 cas de réplication, on en
compte 12, dont 6 de niveau haut.

## Comparaison descriptive aux archives ClinGen

Sur 1 130 entrées d’experts correspondant aux 12 profils de mécanisme,
Tandem a proposé 97 cotations PVS1. Sept forces divergeaient et un avis
indiquait le critère non rempli. Ces huit cotations ont été suspendues.
Les 89 restantes concordent avec les forces archivées. Les panels avaient
retenu PVS1 pour 265 entrées. Pour PM1, sur 13 propositions, 12 concordent
et une n’est pas renseignée dans l’archive. Les panels avaient retenu PM1
pour 68 entrées. Des comparateurs sont proposés pour 7 des 26 entrées PS1
et 128 des 143 entrées PM5 où le panel a retenu le critère.

Cette comparaison porte sur la couverture des règles. Les archives
participent aux contrôles de discordance et à la recherche de comparateurs.
Elles peuvent décrire un ancien guide ou un autre type de preuve.
La concordance après suspension n’est donc pas une mesure indépendante
de performance. Les propositions de comparateurs ne sont pas des cotations.
Aucune des deux séries ne valide une utilisation diagnostique.

[Comptages](panels-0.14.0.json) · [Périmètre des quatre critères](../../docs/exome.md#examiner-les-profils-de-la-version-014)

## Reproduire sur le SSD

Reprendre les [étapes d’installation](calibration-0.13.0.md#reproduire-sur-un-poste-windows).
Conserver les index existants. `setup-validation` ne télécharge que les
deux VCF publics manquants et vérifie leur empreinte. Les commandes de
validation s’exécutent ensuite hors ligne. Pour le test publié, placer
`alpha.sqlite` seul dans le dossier témoin et préciser le chemin des fonds.

```powershell
.\Tandem.cmd setup-validation
.\Tandem.cmd validate-missense --series 014 --no-gnomad --directory D:\Tandem\temoin --giab D:\Tandem\ressources\giab -o D:\Tandem\temoin-014.json
```

Avec les 24 index complets gnomAD exomes v4.1.1 et AlphaMissense préparés
dans le dossier de ressources normal, lancer les commandes suivantes.
Le test ne lit aucun exome du laboratoire.

```powershell
.\Tandem.cmd validate-missense --series 014 --audit -o D:\Tandem\validation-014.json
.\Tandem.cmd validate-missense --series 013 --audit -o D:\Tandem\audit-013.json
```

Comparer `without` et `with` dans chaque fichier. Ces deux passages
conservent le REVEL de l’index lorsqu’il est exploitable.
`window_test` contient l’essai écarté pour 0.14. L’option `--audit` ajoute
les cibles manquées dans `missed`. Choisir un nouveau nom à chaque exécution.

### Reconstruction facultative avec le dépôt

Pour la sélection, reprendre les variables du protocole 0.13. Pour la
projection, le [protéome humain revu](https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta&query=%28proteome%3AUP000005640%29%20AND%20%28reviewed%3Atrue%29)
est fourni par [UniProt, CC BY 4.0](https://www.uniprot.org/help/license).
L’empreinte de l’entrée compressée est vérifiée par le script. Les
versions en ligne peuvent évoluer. Les intervalles livrés couvrent
1 320 012 positions de 1 760 transcrits, avec un motif de 17 résidus
unique dans chaque séquence et une seule protéine revue pour le symbole.
Ils ne contiennent ni le modèle ni la table AlphaMissense.

```powershell
python catalogue/exome/select_missense.py --clinvar D:/sources/clinvar.vcf.gz --packets $P --expert "$C/controls.json" --previous "$H/controls.json" --exclude catalogue/exome/missense-0.13.0.json --pairs $A $B D:/essai/controls014.json
python catalogue/exome/build_windows.py D:/sources/human.fasta.gz D:/essai/mane-windows.tsv.gz
python -m catalogue.exome.panel_audit
```
