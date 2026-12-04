# Variables ACMG disponibles hors ligne

Avec le kit 0.5.0, exécuter `./tandem classify --variant 13-20189481-A-G` ou `.\Tandem.cmd classify --variant 13-20189481-A-G`. L’interface Web et le traitement VCF utilisent les mêmes ressources. Un fournisseur d’annotations peut fournir son VCF VEP avec l’en-tête CSQ, l’allèle, le gène, la conséquence et le transcrit MANE versionné. Ajouter HGVSc, HGVSp et les scores disponibles facilite le rapprochement. Le kit inclut l’annotation MANE des SNV couverts pour les utilisateurs qui entrent seulement les coordonnées.

## Résultat pour GJB2 p.Met34Thr

Pour `NM_004004.6:c.101T>C`, ouvrir **surdité non syndromique, MONDO:0019497, AR**. L’évaluation locale utilise la spécification GN005 v2.0. Les fourchettes de force viennent de la spécification exacte et les observations de l’étude de Shen et al. [Publication, tableaux 2–3 et supplément S2](https://pmc.ncbi.nlm.nih.gov/articles/PMC7235630/) · [ClinGen GN005 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN005?version=2.0)

| Critère | Calcul et contrôle du recoupement | Résultat |
|---|---|---|
| PS4 | Tableau 2, homozygotes européens. 14/7 962 cas et 69/382 842 témoins. OR publié de 9,8. | Fort, +4 |
| PM3 | 138 proposants hétérozygotes composites. La phase est parfois présumée. Les auteurs ont plafonné la force à modérée compte tenu de la fréquence des allèles. Le contraste PS4 porte uniquement sur les homozygotes. | Modéré, +2 |
| PP1 | Au moins 16 frères ou sœurs atteints partagent le génotype biallélique du proposant. Ces apparentés sont exclus de la comparaison cas–témoins. GN005 retient la force forte à partir de trois apparentés atteints en récessif. | Fort, +4 |
| PP3 | REVEL 0,702. GN005 retient ≥ 0,7 pour un faux-sens. Le logiciel vérifie le transcrit et signale une discordance qui change le côté du seuil. | Soutien, +1 |
| PM2, BA1, BS1 | Le panel documente une fréquence filtrante historique de 1,46 % dans les génomes européens non finlandais. PM2 échoue au seuil de rareté. La pénétrance incomplète et les données cliniques motivent l’exception de fréquence. Le rapport d’annotation contient séparément les valeurs des exomes gnomAD v4.1 disponibles. | 0 point |
| PS3 | Certains essais conservent une activité partielle. L’évaluation publiée juge les résultats insuffisamment concordants pour PS3. | 0 point |

Total local **11 points**, proposition **pathogène, en attente de revue**. La classe publiée par le panel apparaît séparément. Les données de 2019 sont réexaminées sous la version de spécification indiquée dans le rapport. La cotation de PM3 suit la décision explicitée dans l’étude, même si le champ abrégé du TSV ClinGen contient `PM3_Very`. La comparaison avec p.Val37Ile illustre l’effet du seuil REVEL. Son score de 0,657 ne donne pas PP3 par cette branche. [Évaluation experte de p.Met34Thr](https://erepo.genome.network/evrepo/ui/classification/e8b1ce82-bc97-4baf-b442-294c2a6849cd)

## Données livrées sur GitHub

| Ressource | Couverture de cet instantané | Utilisation |
|---|---|---|
| [Index ClinGen](../acmg_snv/data/clingen-evidence.sqlite) | Export du 3 décembre 2026. 10 198 évaluations publiques non rétractées pour 10 185 SNV et 136 gènes. 2 266 entrées P/LP indexées par résidu avec transcrit RefSeq versionné. | Afficher les justifications originales et proposer les candidats PS1/PM5 sur le même transcrit, acide aminé de référence, position, maladie et transmission. Le logiciel exclut l’allèle lui-même. La cote exige encore la revue de l’indépendance, de l’épissage et du mécanisme. |
| [Mesures gnomAD](../acmg_snv/data/gnomad-exomes-sites.sqlite) | Exomes v4.1 GRCh38, chr13:20188905–20189605 et chr22:19723410–19724571, bornes inclusives. 1 417 SNV PASS avec au moins une mesure. 1 387 ont des comptages, 610 un score REVEL rattaché à un transcrit. | AC/AN du groupe grpmax, FAF95 maximale avec le dénominateur de son propre groupe quand il est publié. Le maximum REVEL v1.3 est exploité seulement si tous les transcrits faux-sens MANE/canoniques qui peuvent l’avoir fourni désignent un même gène, transcrit NM versionné et changement protéique. Les mesures d’ascendance n’établissent pas l’admissibilité clinique d’un groupe pour toutes les maladies. |
| [Variables primaires GJB2](../acmg_snv/data/gjb2-shen-2019.json) | Deux SNV, une indication récessive, un transcrit. Fratries, hétérozygotes composites, cap PM3, score REVEL, provenance, effectifs historiques, exceptions et limites des essais. | Les variables sont intégrées à la base ClinGen à la construction. Elles se rattachent à l’allèle, au transcrit et à la spécification. |
| [Seuils faux-sens vérifiés](../acmg_snv/data/missense-specifications.json) | Sept versions ClinGen, GN003, GN005, GN011, GN013, GN082, GN127 et GN128. | Seuils inclusifs ou stricts, force et condition SpliceAI quand elle est requise. L’empreinte du document CSpec doit correspondre. Les autres branches restent à examiner selon la spécification. |
| [Variables attendues pour les 28 critères](../acmg_snv/data/criterion-inputs.fr.json) | Chaque code ACMG, y compris les codes désactivés et ceux hors périmètre SNV. | Dans le détail d’un critère non évaluable, **Données à vérifier** décrit les mesures, les sources et la préparation pertinentes. |

Les positions des deux extraits gnomAD encadrent les SNV de GJB2 et GP1BB de l’index expert utilisé. L’absence d’un allèle de cet extrait ne produit aucune preuve de rareté. Les décisions nécessitant des données individuelles revues restent visibles. [Téléchargements gnomAD](https://gnomad.broadinstitute.org/downloads) · [Conditions de gnomAD](https://gnomad.broadinstitute.org/terms) · [Source ClinGen](https://erepo.clinicalgenome.org/evrepo/api/summary/classifications/download)

## Préparation unique pour un laboratoire

**Socle distribué.** Aucun téléchargement supplémentaire pour les exemples ci-dessus. Pour mettre à jour l’index expert, télécharger le TSV public sur le poste connecté, puis exécuter `./tandem index-experts export.tsv ressources/experts.sqlite`. Cette commande reconstruit les correspondances par résidu, les justifications, les variables primaires distribuées et l’empreinte SHA-256 du TSV. Déclarer `experts_db` dans le manifeste. Pour de nouvelles études, mettre à jour les observations et vérifier leur portée clinique avant de reconstruire. Le format général `index-evidence` accepte aussi des fiches de transcrits/exons, des familles et des observations expérimentales. Les notes textuelles d’un panel sont consultables hors ligne.

**Panel à partir de fichiers locaux.** Sur le poste de préparation, fournir les fichiers gnomAD/VCF prédictifs BGZF, leurs index et tabix, puis créer un manifeste avec les champs INFO correspondant à la version et à la population étudiée. Pour un panel MANE, écrire un variant GRCh38 par ligne dans `variants.txt`. Un gène et un transcrit versionné peuvent être ajoutés en deuxième et troisième colonnes, séparées par une tabulation, pour préparer les scores associés à ce transcrit. Une couverture indépendante et documentée est nécessaire pour interpréter une absence en population. [Sources, index, couverture et exemple de manifeste](variant-seul-hors-ligne.md#ajouter-des-ressources-sur-le-poste-déconnecté)

```sh
./tandem prepare-panel variants.txt ressources/panel.sqlite --resources preparation.json
```

Transférer la base produite. À côté du lanceur sur le poste déconnecté, créer **tandem-resources.json** avec `{"assembly":"GRCh38","release":"Panel du laboratoire 1","tracks_db":"ressources/panel.sqlite"}`. Cette configuration utilise l’index du laboratoire à la place de l’extrait gnomAD distribué. Prévoir dans la liste l’ensemble des variants qui doivent y figurer. Les annotations MANE, les études incluses et les autres bases embarquées restent accessibles. VEP ou un index d’annotations peut compléter la couverture des conséquences. Un score explicitement fourni pour le transcrit a priorité sur une valeur précalculée. Un fichier inaccessible ou l’absence de ligne est conservé comme information manquante. Les ressources brutes du laboratoire peuvent dépasser 1 Go et sont à récupérer sur le poste de préparation. L’évaluation avec le manifeste compact ne lance ni VEP ni tabix.

**Reproduire l’extrait distribué ou l’étendre.** Télécharger dans la rubrique gnomAD v4.1 les VCF de *sites exomes* GRCh38 et leurs index. Une installation de tabix se trouve seulement sur le poste de préparation. Conserver les en-têtes et employer des intervalles disjoints. Le préparateur accepte les extraits VCF ou les fichiers complets `.bgz`. Les extensions ne changent pas la version de données prise en charge par cette commande.

```sh
tabix -h gnomad.exomes.v4.1.sites.chr13.vcf.bgz chr13:20188905-20189605 > GJB2.vcf
tabix -h gnomad.exomes.v4.1.sites.chr22.vcf.bgz chr22:19723410-19724571 > GP1BB.vcf
./tandem index-gnomad-exomes ressources/mesures.sqlite GJB2.vcf GP1BB.vcf
```

Utiliser le chemin de cette base dans `tracks_db`. Les références cliniques et les conditions du groupe doivent être validées avant d’appliquer un seuil de fréquence. Pour une nouvelle livraison, créer une nouvelle base, lancer `verifier`, puis contrôler des variants témoins avant de basculer le manifeste. [VCF sources gnomAD v4.1](https://gnomad.broadinstitute.org/downloads)

## Critères dont les entrées dépassent l’annotation VEP

| Critères | Préparation de la décision |
|---|---|
| PVS1, PM4, BP7 | Calculer l’effet sur l’exon/transcrit MANE et la NMD lorsque c’est pertinent. Constituer par indication les fiches LoF, les exons pertinents, les mécanismes de sauvetage et les résultats ARN. Documenter les limites d’une prédiction et la version des références. |
| PS1, PM5 | Générer les candidats par résidu, vérifier la substitution protéique, l’indépendance de la classification du comparateur et les effets ADN/ARN. Importer les comparateurs revus pour le moteur. |
| PM1, PP2, BP1 | Versionner les domaines/résidus et leur enrichissement, la contrainte et le spectre pathogène pour le mécanisme de la maladie. Les fiches revues peuvent être indexées en amont. |
| BA1, BS1, PM2, PP3, BP4 | Préparer les mesures par population et transcrit, les seuils validés et leurs exceptions. Conserver le groupe, le dénominateur et la couverture. Les seuils GN005 et ceux des six autres profils livrés couvrent les branches faux-sens documentées. |
| PS3, BS3 | Indexer les essais par allèle avec protocole, témoins, calibration, direction et pertinence du mécanisme. Un article contradictoire ou un score prédictif seul ne valide pas un essai. |
| PS4 | Indexer les tableaux cas/témoins ou les proposants indépendants. Distinguer les contrastes et les populations ; garder les identifiants de cohorte pour éviter une réutilisation avec PM3 ou PS2. |
| PS2, PM6, PM3, PP1, BS4, BP2 | Indexer les observations publiées avec identifiants de cas/famille, filiation, phase, génotypes et apparentés informatifs. Les pedigrees du patient s’ajoutent après vérification des doublons et de la pénétrance. |
| PP4, BS2, BP5 | Préparer les exigences de phénotypage et diagnostics différentiels du VCEP. Une observation publiée qualifiée peut documenter BS2 ; le phénotype et l’autre diagnostic du patient dépendent de son dossier. |
| PP5, BP6, BP3 | PP5 et BP6 sont désactivés. BP3 concerne des indels hors périmètre du logiciel. |

Les comptages ou seuils exécutables sont fournis pour les ressources décrites ci-dessus. Le génome humain entier ne dispose pas d’une curation exhaustive des essais, cas et familles. Pour ces observations, le guide décrit le travail de curation et le format du laboratoire. [Formats d’annotation et de contexte](manuel-annotation-contexte.md) · [Fiches et observations indexables](variant-seul-hors-ligne.md#fiches-pvs1-et-observations-cliniques-réutilisables)
