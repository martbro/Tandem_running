# Prioriser la revue d’un exome ou d’un génome

Tandem 0.7.0 calcule une priorité régionale pour les SNV GRCh38 nucléaires. Le rapport individuel affiche **Priorité régionale** dans chaque indication. Le rapport VCF permet ensuite de produire une liste de revue par patient. Les points de tri sont expérimentaux et la classification ACMG conserve son propre score.

## Obtenir une liste courte

Partir du VCF de candidats après les filtres usuels du laboratoire (qualité, fréquence, phénotype, transmission). Les filtres appliqués à l’amont font partie du protocole à calibrer. La commande VCF conserve les enregistrements et les génotypes d’origine. Pour un VCF familial, préciser le proposant. Dans un VCF mono-échantillon, Tandem le sélectionne automatiquement. Le classement retient les ALT présents dans son GT, y compris au sein d’un site multiallélique. Un GT absent ou entièrement manquant fournit zéro allèle porté. Pour un VCF sans échantillon, fournir uniquement les candidats du dossier. Les SNV hors périmètre et les indels restent identifiables dans le rapport VCF.

Depuis le kit Linux, exécuter les commandes suivantes. Sous Windows, remplacer `./tandem` par `.\Tandem.cmd`. Depuis le dépôt, utiliser `python3 -m acmg_snv`. Toutes les étapes fonctionnent hors ligne.

```sh
./tandem vcf famille.vcf.gz --sample Proposant -o annote.vcf.gz --report dossier.jsonl.gz
./tandem rank dossier.jsonl.gz --top 10 -o revue.tsv
```

Pour garder les 10 premiers allèles du classement clinique initial et consacrer **au plus 3 revues supplémentaires** aux signaux régionaux, utiliser le mode additif. La liste peut contenir moins de 13 allèles éligibles.

```sh
./tandem rank dossier.jsonl.gz --baseline-size 10 --extra 3 -o revue-elargie.tsv
```

Omettre le budget exporte tout le classement éligible. Le TSV présente une ligne par allèle GRCh38, le gène, l’indication et la transmission retenus, la justification, la source, le rang initial et le rang après tri. Les autres hypothèses restent consultables dans le JSONL. Les champs INFO `TANDEM_TRIAGE` et `TANDEM_TIE` du VCF décrivent chaque ALT dans sa meilleure indication éligible. Ils décrivent l’allèle indépendamment de son portage par le proposant. La sélection des allèles portés intervient dans `rank`.

## Lire les points

| Signal le plus précis retenu dans l’indication | Points régionaux | Usage par défaut |
|---|---:|---|
| Règle experte de l’atlas ayant effectivement attribué PM1 | 2 | Si le score clinique contient déjà PM1, le bonus ajouté vaut zéro. |
| Glycine en première position d’un triplet collagénique documenté pour une indication Alport compatible, ou intervalle avec enrichissement répliqué et relu | 1 | Le bonus compte une fois, même si plusieurs indices se recouvrent. |
| Glycine en bordure de segment Alport, ou annotation régionale contenant au moins cinq faux-sens ClinVar P/LP et zéro B/LB après retrait de l’allèle | 0 | Départage des candidats à égalité. Les comptages incluent le reste du transcrit à titre de comparaison. Le seuil de cinq est un choix de tri à tester localement. |
| Domaine sans signal correspondant, ou PM1 déclaré non applicable dans le contexte clinique | 0 | Aucun départage. |

Le rang initial utilise le meilleur score ACMG disponible parmi les indications éligibles. Un score absent prend la valeur zéro pour le **classement uniquement** et reste vide dans la colonne `baseline` de l’indication. Le rang de revue utilise `rank_score = (baseline ou 0) + additional` au sein d’une même indication, puis le départage régional. Les égalités restantes sont ordonnées de manière déterministe selon le meilleur score initial puis la clé de l’allèle. Les indications hors périmètre, en attente d’un contexte requis, incompatibles avec un panel ou classées B/LB sont écartées du classement. La liste complète des évaluations reste dans le JSONL. Le fichier temporaire de tri est une base SQLite sur disque.

| Exemple GRCh38 | Effet attendu dans l’indication concernée |
|---|---|
| `2-227077911-C-A`, COL4A4 p.Gly657Val | **+1 au tri** pour un syndrome d’Alport compatible. Gly657 ouvre le triplet GLK dans le segment 633–665. PM1 clinique reste non coté. |
| `12-102894918-C-T`, PAH p.Glu57Lys | **Départage** dans la phénylcétonurie. L’atlas embarqué compte 54 P/LP et 0 B/LB dans ACT, contre 370 et 1 ailleurs, allèle interrogé retiré. |
| `13-20189481-A-G`, GJB2 p.Met34Thr | **0 bonus** en surdité récessive. La spécification ne définit aucune région PM1 pour GJB2. |
| `22-19724120-T-A`, GP1BB p.Cys93Ser | Signal expert de niveau 2 dans le syndrome de Bernard-Soulier récessif. Les deux points PM1 déjà présents dans le score clinique entraînent **0 bonus ajouté**. |

## Ressources et mise à jour

L’index Alport distribué couvre 7 166 SNV faux-sens possibles sur 1 282 glycines de COL4A3, COL4A4 et COL4A5. Les coordonnées des tableaux 5 à 7 du consensus Alport découpent les protéines MANE en segments, en excluant les interruptions et les extrémités non collagéniques. La construction vérifie les glycines et les codons GRCh38 et énumère uniquement les triplets complets. Au plus deux positions entre la glycine et une borne du segment donnent un signal de bordure. Le moteur vérifie l’allèle, les accessions versionnées, le changement d’acide aminé, la maladie et la transmission. Les motifs de cet index concernent les collagènes IV du consensus Alport. [Consensus et tableaux sources](https://pmc.ncbi.nlm.nih.gov/articles/PMC8384871/) · [Atlas régional et sources ClinVar/UniProt](../catalogue/pm1/README.md)

Pour régénérer cet index, récupérer le XML intégral de l’article puis, depuis le dépôt, lancer la commande suivante. [XML JATS de la publication](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8384871/fullTextXML)

```sh
python3 catalogue/pm1/build_alport.py consensus.xml alport-screening.tsv.gz
```

Pour utiliser des régions répliquées validées localement, renseigner `screening_regions` dans le manifeste habituel des ressources. Le fichier JSON associé contient une liste d’objets avec `gene`, `transcript` et `protein` MANE versionnés, `start` et `end` protéiques inclusifs, `disease`, `inheritance`, `reviewer`, `release`, `cohort_sources` (au moins deux références distinctes) et `independence_reviewed: true`. La revue doit avoir établi l’enrichissement, l’indépendance des cohortes et l’applicabilité à l’indication. Le logiciel vérifie les coordonnées et les champs. L’installation standard utilise le motif Alport et les règles expertes distribuées ; les régions de deux cohortes sont fournies par le laboratoire.

## Calibrer sur les dossiers résolus

Constituer des dossiers indépendants avec les mêmes filtres qu’en production. Séparer exomes et génomes, apprentissage et validation. Utiliser un instantané antérieur aux diagnostics lorsque c’est possible, retirer du jeu d’apprentissage les familles de validation et vérifier que les classements de référence et les régions répliquées ne contiennent pas de preuves provenant des cas tests. Les effectifs ClinVar régionaux retirent déjà l’allèle interrogé. Inclure des diagnostics établis sans PM1 et des gènes sans règle experte afin de mesurer la couverture effective.

Le manifeste JSON suivant illustre le format avec des identifiants fictifs. Chaque fichier JSONL contient les candidats d’un seul dossier. Mettre les deux allèles nécessaires dans `causal` pour une hétérozygotie composite. Un diagnostic compte comme retrouvé uniquement si tous les allèles attendus figurent dans la sélection. Un allèle causal GRCh38 absent du rapport reste un échec au dénominateur.

```json
[
  {"case":"E001","assay":"exome","report":"E001.jsonl.gz","causal":["2-227077911-C-A"]},
  {"case":"G002","assay":"genome","report":"G002.jsonl.gz","causal":["13-20189481-A-G","13-20189473-C-T"]}
]
```

```sh
./tandem calibrate dossiers.json --baseline-size 10 --budgets 1 3 5 10 --counts-mode tie
```

Pour chaque budget K, comparer le **rappel à K candidats**, les dossiers gagnés et perdus à budget constant, puis les diagnostics supplémentaires obtenus en conservant la liste initiale et en ajoutant au plus K allèles régionaux. La charge additionnelle est donnée en nombre total de revues, médiane et 90ᵉ percentile par dossier. Le classement initial utilisé pour la comparaison est celui du score ACMG de Tandem.

Rejouer les mêmes rapports avec `--counts-mode off`, `tie` et `point` pour comparer l’effet des concentrations ClinVar exploratoires (ignorées, départage, ou +1 au tri). Le mode retenu peut ensuite être utilisé en production avec `screening_counts` dans le manifeste de ressources. Les résultats d’un dossier précisent le barème utilisé. `rank --counts-mode` permet aussi de rejouer ces choix. Les valeurs par défaut correspondent à un barème expérimental ; les performances cliniques et le budget optimal dépendent de la cohorte du laboratoire.
