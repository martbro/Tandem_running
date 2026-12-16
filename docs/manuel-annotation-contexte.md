# Manuel Tandem Running — préparer et classer un variant

Ce manuel décrit les entrées et les résultats de **Tandem Running 0.4.0**, moteur d’aide à la classification ACGS 2026 des substitutions constitutionnelles d’un nucléotide (SNV), codantes ou touchant l’épissage, sur les chromosomes nucléaires primaires de GRCh38.

La saisie de coordonnées GRCh38 suffit pour consulter les données embarquées et obtenir les évaluations par indication. Les fichiers ci-dessous permettent de compléter un dossier. [Mode variant seul et ressources hors ligne](variant-seul-hors-ligne.md)

Pour un variant, l’**annotation** décrit l’allèle et ses conséquences sur chaque transcrit. Le fichier JSON de **contexte** est facultatif. Il sert à préciser l’indication clinique et à fournir les observations propres au patient ou à sa famille. Si un même allèle est évalué pour deux maladies, effectuer deux évaluations et conserver deux rapports.

[Prise en main](#demarrer) · [Formats et traitement VCF](#formats) · [Dictionnaire de l’annotation](#annotation) · [Dictionnaire du contexte](#contexte) · [Preuves manuelles](#preuves) · [Lire le rapport](#rapport)

<a id="prefill"></a>

## Préremplissage à partir des fiches gène–maladie

L’interface locale, `classify` et `vcf` consultent le catalogue embarqué pour chaque allèle. Le rapport JSON détaille dans `gene_catalog` les valeurs appliquées (`applied`), les propositions à examiner (`suggested`), les fiches candidates et les références. Les valeurs explicitement fournies gardent la priorité. Une association ambiguë peut nécessiter un choix de maladie. Un mode uniquement décrit au niveau de la maladie par Orphanet reste documentaire.

Parmi les niveaux gradués de « limited » à « definitive », le moteur retient le plus faible publié pour le contexte. Si GenCC indique uniquement « supportive », le rapport conserve ce terme et le mécanisme reste à vérifier. Un mécanisme G2P documenté peut compléter le contexte. Un mécanisme uniquement inféré y entre si une évaluation Orphanet concordante le corrobore dans le contexte univoque. Le moteur tient compte des avis opposés et des restrictions de variants ou de génotypes. Les correspondances OMIM/ORPHA utilisent les équivalences exactes de MONDO (version du 3 novembre 2026, Monarch Initiative, CC BY 4.0). La correspondance MANE s’appuie sur l’accession observée sur l’annotation. Une version incertaine reste à vérifier.

**Exemple simulé sous Linux**, depuis la racine du dépôt. La fiche ADK permet de retrouver le déficit en adénosine kinase, sa transmission AR, le mécanisme LOF et une validité forte.

```sh
echo '{"gene":"ADK","transcript":"NM_006721.4","consequence":"stop_gained"}' | python3 -m acmg_snv classify --variant chr10:123:A:G --annotation -
```

Dans cet exemple, PVS1 reste non évaluable car les données sur le transcrit pertinent, le sauvetage et la dégradation de l’ARN sont absentes. Pour une maladie explicitement choisie, un périmètre VCEP peut fournir la transmission et présélectionner une spécification de version concordante. La revue de la spécification, les essais fonctionnels, les fréquences, le phénotype et les observations familiales gardent leurs propres exigences. [Catalogue et méthode](../catalogue/genes-maladies/README.md)

<a id="demarrer"></a>

## De quelles données a-t-on besoin ?

| Objectif | Données à fournir |
| --- | --- |
| Identifier l’allèle | Chromosome 1–22, X ou Y, position génomique comptée à partir de 1, REF et ALT d’une base différente parmi A, C, G et T, sur le brin de référence GRCh38. Par exemple `chr1:123:A:G`. Une expression HGVS génomique sur une accession RefSeq primaire GRCh38 versionnée est aussi acceptée. |
| Obtenir une proposition | Ajouter la transmission et une annotation qui identifie sans ambiguïté un gène, un transcrit et une conséquence admise. Cette annotation peut provenir du fichier, de l’index local, du VCF VEP ou du couple FASTA/MANE. Au moins un critère doit pouvoir être coté. Les seules coordonnées, même avec la transmission, ne donnent pas de classe. |
| Interpréter le bon contexte | Préciser la maladie (de préférence son identifiant MONDO), le mécanisme, le transcrit clinique versionné et la zygosité observée. Documenter le phénotype, la validité du lien gène–maladie et le périmètre VCEP applicable. Le choix du gène ou du transcrit devient indispensable lorsque plusieurs candidats sont à égalité. |
| Étayer la classification | Fournir les **preuves pertinentes pour cette hypothèse**. Par exemple, pour un faux-sens, joindre les comptes alléliques et leurs contrôles qualité, un prédicteur protéique applicable et, selon le site, une évaluation de l’épissage. Pour un variant tronquant, documenter l’effet sur le transcrit, le mécanisme et les données de sauvetage dans `lof`. Pour un cas familial, saisir les observations structurées avec des identifiants stables. |
| Valider après relecture | Déclarer la revue, renseigner maladie et zygosité. Si un HGVS d’ADNc est fourni, le transcrit clinique doit être versionné et cohérent avec lui. Vérifier l’applicabilité du VCEP, résoudre les conflits recevables et relire les alertes. Une déclaration `reviewed: true` seule ne suffit pas. |

Pour les entrées JSON, conserver les nombres comme nombres, les booléens comme `true` ou `false` et les listes comme tableaux. Omettre une donnée inconnue. Par exemple, `population_ac: 0` signifie qu’un comptage a observé zéro allèle alternatif, et `lof.rescue_possible: false` qu’une possibilité de sauvetage a été évaluée et écartée. Des valeurs de remplissage changeraient le sens clinique de l’entrée.

### Reproduire un premier cas

Depuis la racine du dépôt, exécuter ces commandes avec Python 3.10 ou ultérieur. Les données de ce cas sont **simulées**. Ouvrir les trois fichiers pour suivre chaque donnée du variant jusqu’au critère qui l’utilise. [Annotation](../examples/annotation_a_coller.json) · [Contexte](../examples/context.json) · [Essai PS3 du laboratoire](../examples/ps3.tsv)

```sh
python3 -m acmg_snv classify --variant chr1:123:A:G \
  --annotation examples/annotation_a_coller.json --context examples/context.json
```

Le résultat attendu est **VUS, 3 points, `provisional`**. L’absence vérifiée dans un groupe éligible (0 allèle alternatif sur 82 000) apporte PM2 modéré (+2). Le score REVEL de 0,91 sur le faux-sens apporte PP3 de soutien (+1). Une preuve protéique indépendante, pour le même allèle, gène, mécanisme et la même maladie, peut ensuite être fournie.

```sh
python3 -m acmg_snv classify --variant chr1:123:A:G \
  --annotation examples/annotation_a_coller.json --context examples/context.json \
  --ps3 examples/ps3.tsv
```

Le résultat devient **LP, 7 points, `provisional`**. Le critère PS3 fort ajoute 4 points. Si l’on remplace `--context examples/context.json` par `--inheritance AD`, le moteur connaît le gène grâce à l’annotation, mais ne peut plus faire correspondre la maladie et le mécanisme de l’essai. Le résultat reste alors **VUS, 3 points**, même avec le TSV PS3.

Dans l’interface locale, lancer `launch_windows.cmd` sous Windows x64 ou `python3 -m acmg_snv web` sous Linux. Saisir le variant et la transmission, coller l’annotation dans **Annotations du variant**, puis sélectionner **Évaluer le variant**. Pour reproduire le second résultat, saisir l’affection et le mécanisme du contexte d’exemple, charger le TSV dans **Données fonctionnelles PS3**, puis relancer l’évaluation. Le **Contexte clinique avancé (JSON)** accepte les paramètres supplémentaires. Les champs renseignés du formulaire sont prioritaires et les confirmations se saisissent dans **Relecture de la classification**.

<a id="formats"></a>

## Choisir le format et le mode de traitement

| Entrée | Format lu | Utilisation |
| --- | --- | --- |
| Un allèle, en ligne de commande ou par collage | Objet JSON, tableau JSON de lignes correspondant au même allèle, TSV normalisé avec en-tête, ou VCF VEP avec en-tête `##INFO=<ID=CSQ,...>` et ligne de variant | `classify --variant … --annotation …` ou champ **Données d’annotation**. Un tableau permet de décrire plusieurs transcrits. En JSON, les coordonnées omises sont reprises de l’allèle demandé. Chaque coordonnée fournie doit correspondre. |
| Index d’annotations | Fichier `.json`, `.jsonl` / `.ndjson` ou `.tsv`, éventuellement comprimé avec `.gz` | `index ENTREE SORTIE.sqlite`, puis `--annotation-db SORTIE.sqlite`. Donner `chrom`, `pos`, `ref`, `alt` sur **chaque ligne**. Préférer JSONL pour de nombreux allèles, une ligne par couple allèle–transcrit. Le fichier SQLite de destination doit être nouveau. |
| Contexte clinique | Un objet JSON, avec les clés directement à la racine | `--context contexte.json` pour `classify` ou `vcf`. `--inheritance AD`, par exemple, remplace `inheritance` dans le contexte commun. |
| Contextes distincts dans un lot VCF | Un objet JSON associant une clé d’allèle à un objet de contexte | `vcf --contexts contextes_par_allele.json`. Les clés présentes pour un allèle remplacent celles du contexte commun. Le remplacement se fait au premier niveau, y compris pour les listes et les objets. |
| Ressources du laboratoire | FASTA GRCh38 non compressé et index `.fai`, base MANE dérivée du GFF3 génomique RefSeq GRCh38, annotations indexées, éventuelle table PS3 | `--reference` vérifie REF. Avec `--mane-db`, la référence permet aussi d’établir des annotations sur les transcrits MANE couverts. Les données de population et de prédiction proviennent du pipeline du laboratoire. [Configuration et commandes d’indexation](../README.md#configurer-les-données-du-laboratoire) |

Pour un même gène et transcrit compatible, le moteur combine successivement les annotations MANE, celles de l’index, puis les lignes fournies pour ce variant. Les valeurs renseignées les plus tardives remplacent les précédentes à la même clé. Une valeur telle que `lof` est un objet complet lors de ce remplacement. Avant de valider, consulter `annotation` dans le rapport pour vérifier le transcrit et les données finalement retenus.

### Évaluer plusieurs allèles d’un VCF

```sh
python3 -m acmg_snv index examples/annotations.jsonl demo.sqlite
python3 -m acmg_snv vcf examples/variants.vcf -o demo-result.vcf.gz \
  --context examples/context.json --annotation-db demo.sqlite
```

Le VCF d’exemple contient trois ALT sur la même ligne. Chaque ALT reçoit son propre `ACMG_CLASS`, `ACMG_SCORE` et `ACMG_STATUS`, dans l’ordre du VCF. Le rapport détaillé est écrit dans `demo-result.vcf.gz.jsonl`. Pour une sortie VCF sur la sortie standard (`-o -`), donner un fichier distinct avec `--report`. [VCF simulé](../examples/variants.vcf) · [Annotations du lot](../examples/annotations.jsonl)

| ALT du VCF d’exemple | Classe | Score | Statut |
| --- | --- | --- | --- |
| `G` (faux-sens) | VUS | 3 | `provisional` |
| `T` (synonyme) | LB | −2 | `provisional` |
| `GG` (insertion) | `.` | `.` | `out_of_scope` |

Pour préciser la zygosité des deux SNV de cet exemple, un fichier `contextes_par_allele.json` aurait la forme suivante. Utiliser `--contexts contextes_par_allele.json` en plus du contexte commun. Le moteur ne déduit pas la zygosité des colonnes d’échantillon `GT`. Associer les contextes au patient étudié lorsqu’un VCF comporte plusieurs échantillons.

```json
{
  "chr1:123:A:G": {"zygosity": "heterozygous"},
  "chr1:123:A:T": {"zygosity": "heterozygous"}
}
```

<a id="annotation"></a>

## Référence du fichier d’annotation

Préparer un objet par allèle et par transcrit clinique. Les noms de champs sont sensibles à la casse.

### Identité, transcrit et conséquence

| Champ | Type ou valeurs | Utilisation |
|---|---|---|
| `chrom` | Chaîne, `1` à `22`, `X`, `Y` | Chromosome nucléaire primaire. Le préfixe `chr` et les accessions RefSeq GRCh38 versionnées reconnues sont admis. |
| `pos` | Entier ≥ 1 | Position génomique à partir de 1. |
| `ref`, `alt` | Une base chacun, `A`, `C`, `G` ou `T` | Allèles distincts, dans l’orientation de la référence génomique, y compris pour un transcrit sur le brin négatif. |
| `assembly` | Chaîne | `GRCh38` par défaut. `GRCh38.pN` (N numérique) et `hg38` sont acceptés et normalisés en `GRCh38`. |
| `gene` | Chaîne | Symbole du gène, converti en majuscules. Sert à la sélection de l’annotation et à la recherche d’une spécification ClinGen. |
| `transcript` | Chaîne | Accession du transcrit clinique, de préférence avec version. Si le rapport comprend un `hgvsc`, la validation demande un transcrit versionné, cohérent avec l’accession et la version éventuelles du HGVS. |
| `mane` | Chaîne | `MANE Select`, `MANE Plus Clinical` ou champ omis. Les formes `select` et `plus clinical` sont admises, ainsi que les variantes de casse, espaces, tirets et traits de soulignement. |
| `consequence` | Chaîne Sequence Ontology | Terme exact ou plusieurs termes séparés par `&` ou une virgule. Le moteur retient une conséquence principale. |
| `hgvsc`, `hgvsp` | Chaînes HGVS | Descriptions ADNc et protéique. `hgvsc` intervient aussi dans l’identification des substitutions au site donneur +2. Un HGVS protéique faux-sens peut fournir le changement de résidu pour PS1/PM5. |
| `protein_reference`, `protein_position`, `protein_alternate` | Acide aminé, entier ≥ 1, acide aminé | Pour PS1/PM5, saisir les deux acides aminés en code à une ou trois lettres. Si le triplet est incomplet, le moteur tente de lire une substitution dans `hgvsp`, par exemple `p.(Arg123Gly)`. |
| `disease` | Chaîne | Maladie associée à cette ligne. Complète le contexte si celui-ci ne précise aucune maladie. Utiliser le même identifiant dans les différentes sources de preuves. |
| `source`, `version` | Chaînes | Provenance et version de l’annotation. Lors de l’indexation, le nom du fichier sert de source par défaut. Chaque preuve peut demander sa propre source. |

Les termes codants admis sont `missense_variant`, `synonymous_variant`, `stop_gained`, `stop_lost`, `start_lost`, `stop_retained_variant`, `start_retained_variant`, `coding_sequence_variant`, `protein_altering_variant`, `initiator_codon` et `incomplete_terminal_codon_variant`. Les termes d’épissage admis sont `splice_acceptor_variant`, `splice_donor_variant`, `splice_region_variant`, `splice_polypyrimidine_tract_variant`, `splice_donor_5th_base_variant` et `splice_donor_region_variant`. Une conséquence isolée `intron_variant`, `5_prime_UTR_variant`, `3_prime_UTR_variant` ou `non_coding_transcript_exon_variant` aboutit à `out_of_scope`.

Si plusieurs annotations conviennent, le logiciel applique les filtres de gène et de transcrit du contexte, puis privilégie les conséquences couvertes. Lorsque plusieurs gènes restent candidats, il demande un choix. Pour un même gène, MANE Select précède MANE Plus Clinical, puis les autres transcrits. Une égalité de rang demande un choix explicite.

### Fréquences de population

| Champ | Type ou valeurs | Utilisation |
|---|---|---|
| `population_source`, `population_group` | Chaînes | Base et version utilisées, puis groupe de population concerné. Les deux sont nécessaires aux critères génériques de fréquence. |
| `population_ac`, `population_an` | Entiers | Nombre d’allèles alternatifs observés et nombre d’allèles évalués au site dans le même groupe. Le moteur calcule AC/AN et exige 0 ≤ AC ≤ AN, avec AN > 0. |
| `population_pass`, `population_eligible` | Booléens | Le site passe le contrôle qualité et le groupe convient à l’analyse. Les deux doivent être à `true` pour BA1, BS1 ou PM2 génériques. |
| `population_absence_verified` | Booléen | Avec AC = 0 et AN ≥ 50 000, `true` documente l’absence vérifiée dans les données pertinentes pour PM2. |
| `population_af` | Nombre, fraction | Fréquence déjà calculée, conservée à titre informatif. Les règles génériques calculent leur fréquence avec AC et AN. |
| `popmax_faf`, `popmax_an` | Nombre de 0 à 1, entier | FAF du groupe popmax et nombre d’allèles correspondant. Chacun des [huit profils cardiaques](exome.md) demande une source contenant « gnomAD », `population_pass: true`, AN ≥ 10 000 et la confirmation de comparabilité dans le contexte. |
| `ba1_threshold`, `bs1_threshold` | Nombres, fractions | Le lecteur TSV reconnaît ces noms dans l’annotation. Pour que les seuils modifient la cotation générique, les renseigner dans **le contexte** avec `population_threshold_source`. |

Pour PM2 générique, la règle automatique utilise le décompte d’allèles et la qualification fournie. Quand la rareté est interprétée en contexte récessif, l’examen des homozygotes ou des hémizygotes relève du biologiste. Le logiciel ne lit pas ces décomptes.

Une ligne de données de site peut omettre `gene` et `transcript`. Elle complète les lignes de transcrit pour les clés `population_*`, `popmax_faf`, `popmax_an`, `phylop`, `phylop_source` et les trois champs ClinVar ci-dessous. En cas de collision, la valeur de la ligne de transcrit prévaut.

### Prédictions et épissage

| Champ | Type ou valeurs | Utilisation générique |
|---|---|---|
| `missense_predictor` | `revel`, `bayesdel` ou `alphamissense` | Choix d’un seul prédicteur de faux-sens. Le contexte a priorité, puis l’annotation, puis REVEL par défaut. |
| `revel`, `revel_source`, `revel_applicable` | Nombre de 0 à 1, chaîne, booléen | Pour un faux-sens, PP3 à partir de 0,644 ou BP4 jusqu’à 0,290 inclus. En contexte GOF ou pour PKD1 et DSG2, l’utilisation de REVEL demande une applicabilité explicitement confirmée. |
| `bayesdel`, `bayesdel_source`, `bayesdel_applicable` | Nombre de −1 à 1, chaîne, booléen | Si BayesDel est sélectionné, PP3 à partir de 0,130. |
| `cadd_phred`, `cadd_phred_source`, `cadd_phred_applicable` | Nombre de 0 à 99, chaîne, booléen | Score PHRED pour les [profils ClinGen partiels](exome.md#vérifier-les-21-profils-supplémentaires-de-la-version-013). Le score brut est ignoré. |
| `alphamissense`, `alphamissense_source`, `alphamissense_applicable` | Nombre de 0 à 1, chaîne, booléen | Si AlphaMissense est sélectionné, PP3 à partir de 0,792. |
| `spliceai`, `spliceai_source`, `spliceai_applicable` | Nombre de 0 à 1, chaîne, booléen | Score delta SpliceAI. Sur les conséquences testées, un score ≥ 0,20 peut apporter PP3. Un score ≤ 0,10 peut contribuer à BP4 ou BP7 selon la conséquence. |
| `phylop`, `phylop_source` | Nombre fini, chaîne | BP7 computationnel demande PhyloP < 0,10, SpliceAI ≤ 0,10 et une conséquence admissible. Le moteur ne consulte aucun indicateur `phylop_applicable`. |
| `splice_offset` | Entier signé | Distance intronique en bases, orientée selon le transcrit. Dans une branche intronique admissible, BP7 computationnel exige un décalage ≥ +7 ou ≤ −21. |
| `bp7_rna_used` | Booléen | Signaler que l’ARN a déjà été utilisé pour BP7. Cette valeur limite la réutilisation des prédictions d’épissage. La cotation de BP7(RNA) se documente en revue. |
| `splice_effect_predicted` | Booléen | Un effet d’épissage documenté à `true` exclut BS3 générique et intervient dans l’éligibilité de PM1 fort. Un SpliceAI applicable ≥ 0,20 déclenche aussi ces contrôles. Le booléen seul ne cote pas PP3. |
| `exon_boundary_3bp` | Booléen | `true` si le variant touche une des trois premières ou dernières bases d’un exon. Exclut BS3 générique. Une conséquence codante associée à `splice_region_variant` entraîne également cette exclusion. |
| `protein_splice_impact_excluded` | Booléen | Pour comparer l’effet protéique en PS1/PM5, indiquer `true` si l’impact d’épissage a été évalué et écarté. Documenter aussi ce champ chez le comparateur. |

Pour REVEL, BayesDel, AlphaMissense et SpliceAI, `*_applicable: false` désactive le prédicteur correspondant dans les règles de prédiction. Renseigner la source et sa version permet de retrouver le calcul exact. Sur un faux-sens, un SpliceAI applicable ≥ 0,20 a priorité pour PP3 lorsque l’ARN n’a pas déjà servi à BP7.

### Objet `lof` — perte de fonction, épissage et troncations

Fournir uniquement les sous-champs qui correspondent à la branche étudiée. Pour PVS1, le moteur demande une perte de fonction établie pour la maladie, une validité gène–maladie au moins modérée dans le contexte, un transcrit pertinent et une évaluation explicite du sauvetage. NMD désigne la dégradation des ARNm portant un codon d’arrêt prématuré, NSD celle des ARNm dépourvus de codon d’arrêt.

| Sous-champ de `lof` | Type ou valeurs | Signification |
|---|---|---|
| `source`, `evidence_id` | Chaînes non vides | Référence vérifiable et identifiant stable de la preuve. |
| `transcript_relevant`, `rescue_possible` | Booléens | Pertinence du transcrit pour la maladie et existence d’un mécanisme de sauvetage plausible. PVS1 demande respectivement `true` et `false`. |
| `nmd_region` | `standard`, `5prime_escape`, `3prime_escape` | Région du codon d’arrêt prématuré, dans le transcrit retenu. |
| `predicted_nmd` | Booléen | Dégradation par NMD prévue ou échappement documenté. |
| `critical_domain`, `protein_fraction_lost` | Booléen, nombre de 0 à 1 | Domaine critique perdu et fraction de protéine perdue. Pour une perte de 10 %, saisir `0.10`. |
| `alternative_functional_transcript` | Booléen | Un transcrit fonctionnel alternatif préserve le codon d’initiation. |
| `alternative_start_before_critical`, `pathogenic_upstream` | Booléens | Codon d’initiation alternatif en amont des domaines critiques, puis existence d’un variant pathogène en amont de cet initiateur. |
| `stop_before_polya`, `nsd_confirmed` | Booléens | Après une perte du codon stop, présence d’un arrêt en phase avant la polyadénylation et confirmation expérimentale d’une NSD. Un arrêt alternatif en phase permet d’évaluer l’allongement en PM4. |
| `rna_confirmed` | Booléen | Un essai ARN confirme l’effet d’épissage modélisé. Permet d’examiner PVS1(RNA) pour les conséquences couvertes. |
| `splice_dinucleotide_change`, `spliceai_donor_loss` | Chaîne telle que `+2T>C`, nombre de 0 à 1 | Substitution au dinucléotide donneur et score spécifique de perte du donneur. Le code lit d’abord la substitution +2 dans `hgvsc` lorsqu’elle y figure. |
| `splice_cautions_reviewed`, `splice_out_of_frame` | Booléens | Vérification des particularités du site et des sites cryptiques, puis effet hors cadre (`true`) ou en phase (`false`). |
| `leaky_splicing` | Booléen | Épissage partiellement conservé. Intervient dans le contrôle de combinaison de PVS1 et PS3, plafonnée à huit points dans les cas permis. |
| `disease`, `last_exon`, `truncation_causes_gof`, `truncation_gof_established` | Chaîne, puis trois booléens | Pour PM4 sur `stop_gained` avec mécanisme GOF, renseigner la même maladie que dans le contexte, le dernier exon et la preuve que la troncation entraîne un gain de fonction. Avec traçabilité et transcrit pertinent, PM4 est modéré. La confirmation que ce mécanisme est établi pour le gène et la maladie permet la force forte. |

### Liste `comparators` — SNV de comparaison pour PS1 et PM5

Chaque objet décrit un **autre** allèle déjà classé sur preuves indépendantes. Le variant étudié doit être faux-sens et disposer de sa propre description protéique. Un score SpliceAI applicable ≥ 0,20 écarte la comparaison protéique automatique.

| Champ de chaque comparateur | Type ou valeurs | Utilisation |
|---|---|---|
| `variant_id`, ou `chrom`, `pos`, `ref`, `alt` | Identifiant génomique reconnu, ou coordonnées | Identité du comparateur. Utiliser par exemple `chr1:124:C:T` pour la forme `variant_id`. |
| `gene`, `disease`, `transcript` | Chaînes | Doivent correspondre au gène, à la maladie et au transcrit du cas. Donner la même version du transcrit. |
| `classification`, `source` | `P` ou `LP`, chaîne non vide | Classe du comparateur et source soutenant son évaluation indépendante. |
| `independently_curated`, `protein_splice_impact_excluded` | Booléens | Pour appliquer la comparaison, les deux évaluations doivent être documentées à `true`. |
| `protein_reference`, `protein_position`, `protein_alternate`, ou `hgvsp` | Code d’acide aminé, entier ≥ 1, code d’acide aminé, ou HGVS protéique | Le résidu de référence et sa position doivent correspondre à la cible. Si l’acide aminé alternatif est identique, le moteur examine PS1. S’il diffère, il examine PM5. |
| `comparison_method`, `target_score`, `comparator_score` | `revel`, `grantham` ou `blosum62`, puis deux nombres | Pour PM5, score de la cible puis du comparateur. REVEL exige 0 ≤ comparateur ≤ cible ≤ 1 et la cohérence avec le REVEL de la cible s’il est disponible. Grantham exige 0 < comparateur ≤ cible ≤ 215. BLOSUM62 exige −4 ≤ cible ≤ comparateur ≤ 11. |
| `mechanism_concordant` | Booléen | Pour PM5 dans un contexte de gain de fonction, la concordance du mécanisme doit être explicitement confirmée. |

Les [profils de comparaison 0.14](exome.md#ps1-et-pm5) pour IDUA,
BMPR2, OTC et GUCY2D exigent aussi le champ `inheritance` du comparateur.
Ajouter `specification` pour OTC ou GUCY2D et `spliceai` pour la branche
PM5 de GUCY2D. La comparaison d’impact du tableau concerne le chemin
générique. Ces quatre profils vérifient directement les deux projections
MANE et la classe du comparateur documenté selon le panel.

### Objet `functional_ps3` — essai protéique

| Sous-champ | Type ou valeurs | Utilisation |
|---|---|---|
| `variant` | Chaîne, facultative | L’annotation identifie déjà l’allèle. Si renseigné, cet identifiant doit décrire le même variant génomique. |
| `gene`, `disease`, `mechanism` | Chaînes | Périmètre propre à l’essai. Gène, maladie et mécanisme doivent tous correspondre au cas. Préférer `LOF`, `GOF` ou `DN` pour le mécanisme. |
| `validated` | Booléen | Doit être à `true` pour soumettre l’essai à la cotation. |
| `strength` | `supporting`, `moderate`, `strong`, `very_strong` | Force documentée. Le maximum PS3 générique est `strong`. Lorsqu’une spécification VCEP s’applique, la force doit y être autorisée. |
| `reason`, `source`, `evidence_id` | Chaînes non vides | Justification de la force, référence de l’essai et identifiant de preuve. |

Un essai du fichier PS3 du laboratoire qui correspond au contexte a priorité sur `functional_ps3`. Un essai validé et documenté dont le périmètre manque ou diffère figure parmi les observations à revoir si aucun autre essai ne correspond. Documenter les essais d’épissage dans la branche ARN appropriée.

### Provenance, champs générés et import

| Champ | Origine et rôle |
|---|---|
| `clinvar_id`, `clinvar_significance`, `clinvar_review_status` | Métadonnées pour retrouver l’entrée ClinVar, son assertion et le niveau de revue. Une assertion seule ne donne aucun point. |
| `key`, `variant_id` | Le moteur renseigne par défaut les deux avec la clé canonique de l’allèle sélectionné. `key` sert au contrôle des observations de phase et `variant_id` aux comparaisons protéiques. Laisser le moteur les dériver des coordonnées évite les identités discordantes. |
| `all_consequences` | Écrit par le moteur à partir de `consequence` au moment de la sélection. Conserve les termes initiaux pour l’interprétation du résultat. |
| `vep` | Objet généré lors d’un import VEP. Contient les valeurs CSQ non vides pour la traçabilité. Pour fournir directement un prédicteur en JSON, utiliser le champ normalisé du tableau des prédictions. |
| `annotation_json` | Colonne facultative du TSV. Contient un objet JSON pour les valeurs complexes ou additionnelles. Les colonnes TSV explicites et non vides priment sur les valeurs du même nom dans cet objet. |

Dans un TSV, encoder `lof`, `comparators` et `functional_ps3` en JSON dans leur cellule. Écrire les nombres avec un point décimal et les booléens avec `true` ou `false`. Dans une colonne ordinaire, une cellule vide ou `.` est ignorée. Laisser vide une cellule `annotation_json` inutilisée. Le lecteur conserve les clés JSON supplémentaires, mais seules les clés exploitées par une règle peuvent agir sur la cotation.

Pour VEP, l’en-tête CSQ doit annoncer au moins `Allele` et `Consequence`. L’import utilise `ALLELE_NUM` lorsqu’il est renseigné, sinon la valeur de `Allele`. Il extrait le gène de `SYMBOL` et le transcrit de `MANE_SELECT`, puis à défaut de `MANE_PLUS_CLINICAL` ou de `Feature`. Il reprend aussi `HGVSc` et `HGVSp`. Il importe directement `CADD_PHRED`, `REVEL` ou `REVEL_score`, `am_pathogenicity` ou `AlphaMissense`, et le maximum des scores `SpliceAI_pred_DS_*` ou `SpliceAI_DS_*` pour AG, AL, DG et DL, sous réserve de concordance du symbole `SpliceAI_pred_SYMBOL` s’il est fourni. Pour les autres prédicteurs ou les décomptes de population, fournir les champs normalisés.

[Lecteur des annotations](../acmg_snv/annotations.py) · [Import VEP](../acmg_snv/ann_vcf.py) · [Arbre PVS1 et PM4](../acmg_snv/rule_lof.py) · [Comparateurs](../acmg_snv/rule_comparison.py)

<a id="contexte"></a>

## Référence du fichier `context.json`

Le contexte décrit **l’hypothèse clinique pour laquelle on classe l’allèle**. Fournir un objet JSON. Les clés de premier niveau figurent dans les tableaux ci-dessous. La notation `[]` désigne un élément de liste.

### Hypothèse clinique et choix du transcrit

| Clé | Type et valeurs | Utilisation |
| --- | --- | --- |
| `inheritance` | Texte. `AD`, `AR`, `XL`, `XLD`, `XLR`, `YL`, `OTHER` | Requis pour la cotation. Le catalogue peut le fournir automatiquement. Transmission autosomique dominante ou récessive, liée à l’X non précisée, dominante ou récessive liée à l’X, liée à l’Y, ou autre. Le moteur convertit la valeur en majuscules. |
| `gene` | Texte, symbole du gène | Filtre les annotations et participe à la sélection du VCEP et des preuves comparables. Le moteur le reprend de l’annotation si elle désigne un seul gène pertinent. |
| `target_genes` | Liste de symboles ou chaîne séparée par des espaces ou des virgules | Restreint les candidats aux gènes étudiés. Si plusieurs gènes restent éligibles, fixer `gene`. |
| `transcript` | Texte, accession clinique, de préférence versionnée | Filtre les annotations. Deux accessions avec version doivent correspondre exactement. Fournir la version pour la relecture du HGVS d’ADNc. L’annotation sélectionnée peut aussi apporter cette version. |
| `disease` | Texte, de préférence un identifiant `MONDO:…` | Affection évaluée, nécessaire à l’approbation. Le moteur peut la reprendre de l’annotation ou d’une fiche univoque. Une équivalence exacte permet de rapprocher les identifiants MONDO, OMIM et ORPHA du contexte et des preuves comparables. Le rapport conserve la désignation saisie. |
| `mechanism` | Texte. Le formulaire propose `LOF`, `GOF`, `DN`, `OTHER` | Perte de fonction, gain de fonction, effet dominant négatif ou autre mécanisme. Oriente les règles PVS1, PM4, PM5, le choix de REVEL et la concordance PS3. Les règles reconnaissent des synonymes différents. Privilégier les codes du formulaire. Par exemple, `activating` ouvre la vérification spécifique de PM5, et les synonymes français reconnus pour PS3 ne se généralisent pas aux autres règles. Pour PS3, seuls les mécanismes reconnus comme LOF, GOF ou DN permettent une concordance automatique. |
| `gene_disease_validity` | Texte. `moderate`, `strong`, `definitive` | Niveaux recevables pour la validité du lien gène–maladie dans l’arbre PVS1 générique, en présence d’un mécanisme de perte de fonction documenté. |
| `zygosity` | Texte exact. `heterozygous`, `homozygous`, `hemizygous`, `mosaic` | Zygosité du patient, requise pour le statut `approved`. En traitement VCF, la préciser dans le contexte du patient et de l’allèle, car le moteur ne la déduit pas du génotype `GT`. |
| `phenotype` | Texte libre | Description clinique conservée dans le rapport. Utiliser aussi `phenotype_evidence` pour l’évaluation automatique de PP4. |
| `segregation` | Texte libre | Observations familiales conservées dans le rapport. Utiliser aussi `segregation_evidence` pour l’évaluation automatique de PP1. |

### Choix du prédicteur et seuils de population génériques

| Clé | Type et valeurs | Utilisation |
| --- | --- | --- |
| `missense_predictor` | Texte. `revel`, `bayesdel`, `alphamissense` | Choisit le prédicteur protéique pour les faux-sens. Priorité au contexte, puis à l’annotation, puis à REVEL par défaut. Le score et son applicabilité viennent de l’annotation. |
| `ba1_threshold` | Nombre, supérieur à 0 et inférieur ou égal à 1 | Seuil BA1. Par défaut, 0,05 dans le cadre générique. BA1 est proposé si la fréquence qualifiée AC/AN dépasse strictement le seuil. |
| `bs1_threshold` | Nombre, supérieur à 0 et inférieur ou égal à 1 | Seuil BS1 propre à la maladie, sans valeur par défaut. BS1 exige un dépassement strict. Si les deux seuils sont définis, BS1 doit être inférieur à BA1. |
| `population_threshold_source` | Texte non vide | Référence ou justification des seuils spécifiques. Chaque seuil fourni par l’utilisateur requiert cette provenance. Exprimer les fréquences en fractions, par exemple `0.001` pour 0,1 %. |
| `ba1_exception` | Booléen | `true` désactive le BA1 générique par défaut. Un seuil BA1 particulier et sourcé peut alors être appliqué. |
| `high_penetrance` | Booléen | `true` pour une affection à forte pénétrance. En AD, dans le cadre générique, permet à BS1 fort de suffire à une proposition « probablement bénin » si le score atteint cette classe. |
| `pm2_rare_compatible` | Booléen | Confirme la compatibilité clinique d’une fréquence non nulle extrêmement faible. La branche générique PM2 attend alors AD, AR ou XLR, des effectifs qualifiés avec AN ≥ 50 000 et une fréquence ≤ BS1/10. Pour une absence vérifiée, la branche PM2 utilise `population_absence_verified` dans l’annotation. |

### Observations de novo, PS2 et PM6

| Clé | Type et valeurs | Utilisation |
| --- | --- | --- |
| `denovo` | Liste d’objets | Une observation par cas. Le moteur agrège les cas recevables pour proposer PS2 si au moins une filiation est confirmée, sinon PM6. |
| `denovo_unrelated` | Booléen | Doit valoir `true` pour agréger plusieurs cas recevables indépendants. Les identifiants doivent être distincts. |
| `denovo[].case_id` | Texte | Identifiant stable du cas. Valeur par défaut si la clé est absente, `proband`. Utiliser le même identifiant dans PP4 pour le même patient. |
| `denovo[].parental_relationships` | Texte. `confirmed` ou `assumed` | Statut de la filiation. |
| `denovo[].parents_tested`, `denovo[].denovo_established` | Booléens | Les deux doivent valoir `true` pour retenir le cas. |
| `denovo[].phenotype_fit` | Texte. `specific`, `consistent`, `heterogeneous`, `inconsistent` | Un phénotype spécifique, concordant ou concordant et génétiquement hétérogène peut contribuer. L’interface accepte `inconsistent` pour décrire un cas discordant, qui apporte zéro point. |
| `denovo[].germline_mosaicism` | Booléen | Si `true`, le cas requiert une filiation confirmée. |
| `denovo[].additional_plp` | Booléen | En AR, indique qu’un autre allèle pathogène ou probablement pathogène a été identifié. Si aucun cas ne le confirme, le moteur réduit la force d’un niveau. Un ensemble mixte reste à examiner individuellement. |
| `denovo[].reason`, `denovo[].source` | Textes | Justification obligatoire et source facultative de l’observation. |

Avec filiation confirmée, un cas spécifique, concordant ou hétérogène vaut respectivement 2, 1 ou 0,5 point *de novo*. Avec filiation présumée, ces valeurs sont divisées par deux. La contribution cumulée des cas hétérogènes est plafonnée à 1 point. Avant ajustement AR, les seuils 0,5, 1, 2 et 4 correspondent aux forces `supporting`, `moderate`, `strong` et `very_strong`. Ce barème détermine la force du critère, qui est ensuite convertie en points de classification.

**Exemple de contexte familial.** Pour le variant fictif du premier exemple, un trio peut être décrit dans un fichier `contexte-trio.json`. Le gène et le transcrit proviennent ici de l’annotation. Le cas a un phénotype concordant et une filiation confirmée.

```json
{
  "inheritance": "AD",
  "disease": "Affection mendélienne simulée",
  "mechanism": "LOF",
  "zygosity": "heterozygous",
  "denovo": [
    {
      "case_id": "cas-simule-01",
      "parental_relationships": "confirmed",
      "parents_tested": true,
      "denovo_established": true,
      "phenotype_fit": "consistent",
      "reason": "Dans ce trio simulé, le variant est absent chez les deux parents testés et la filiation est confirmée.",
      "source": "Compte rendu simulé du trio"
    }
  ]
}
```

Avec l’annotation d’exemple et ce contexte, sans table PS3, le rapport attribue **PS2 modéré (+2)**, en plus de PM2 (+2) et PP3 (+1). Le résultat est **VUS, 5 points**. Ce résultat illustre la différence entre le point de novo utilisé pour déterminer la force et les deux points de classification attribués à un critère modéré.

### Phase et observations bialléliques, PM3

| Clé | Type et valeurs | Utilisation |
| --- | --- | --- |
| `phase` | Liste d’objets | Observations de phase. PM3 est évalué automatiquement en AR. Pour XLR, le moteur demande une interprétation manuelle. |
| `phase_unrelated` | Booléen | Doit valoir `true` si plusieurs familles ou groupes de cas contribuent. |
| `phase[].case_id`, `phase[].family_id` | Textes | Le moteur regroupe les observations par famille, à défaut par cas. `case_id` vaut `proband` si absent. Il retient l’observation la mieux pondérée de chaque groupe. |
| `phase[].relationship` | Texte. `homozygous`, `trans`, `unknown`, `cis` | Homozygotie, phase en trans, inconnue ou en cis. La phase en cis peut être consignée dans l’interface et ne contribue pas à PM3. |
| `phase[].affected`, `phase[].rare` | Booléens | À `true` pour toute observation cotée. Ils confirment que le cas est atteint avec un phénotype concordant et que l’allèle étudié est rare pour la maladie. |
| `phase[].phase_confirmed` | Booléen | À `true` pour retenir l’homozygotie ou une observation en trans confirmée. |
| `phase[].variant` | Texte | Identité de l’autre allèle lorsqu’il existe. Utiliser de préférence la clé génomique GRCh38 pour le distinguer de l’allèle évalué et retrouver le même partenaire entre cas. |
| `phase[].classification` | Texte. `P` ou `LP` pour la cotation | Classification indépendante du partenaire. Les autres classes affichées dans le formulaire ne contribuent pas à PM3. |
| `phase[].partner_rare`, `phase[].independent_classification`, `phase[].same_condition` | Booléens | Les trois doivent valoir `true` pour coter un partenaire. Ils attestent sa rareté, l’indépendance de sa classification et la concordance du gène et de l’affection. |
| `phase[].predominantly_cis` | Booléen | Pour une phase inconnue, doit être explicitement `false` après vérification. |
| `phase[].reason`, `phase[].source` | Textes | Justification obligatoire et source facultative de l’observation. |

Une observation en trans confirmée apporte 1 point de phase. Une homozygotie confirmée apporte 0,5 point, avec un plafond cumulé de 1 point pour les homozygoties. En phase inconnue, un partenaire P apporte 0,5 point et un partenaire LP 0,25 point. Le moteur retient la meilleure contribution par partenaire en phase inconnue. Les seuils de force sont 0,5, 1, 2 et 4 points, comme pour le barème de novo.

### Concordance phénotypique, PP4

| Clé | Type et valeurs | Utilisation |
| --- | --- | --- |
| `phenotype_evidence` | Objet | Preuve structurée relative à un cas. |
| `phenotype_evidence.case_id` | Texte | Identifiant du cas, `proband` si absent. Le moteur écarte PP4 si la spécificité du même cas a déjà contribué à PS2 ou PM6. |
| `phenotype_evidence.specificity` | Texte. `specific`, `additional_features`, `pathognomonic` | Phénotype spécifique, signes discriminants supplémentaires ou tableau pathognomonique. Forces respectives `supporting`, `moderate`, `strong` si les validations correspondantes sont réunies. |
| `phenotype_evidence.majority_causes_tested` | Booléen | Doit valoir `true` pour confirmer l’exploration des principales causes du phénotype. |
| `phenotype_evidence.mdt_confirmed` | Booléen | Confirmation en réunion de concertation pluridisciplinaire, requise pour les forces modérée et forte. |
| `phenotype_evidence.reason` | Texte | Justification clinique obligatoire. |

### Coségrégation, PP1

| Clé | Type et valeurs | Utilisation |
| --- | --- | --- |
| `segregation_evidence` | Objet | Dossier de coségrégation. |
| `segregation_evidence.definitive_gene_disease`, `segregation_evidence.cosegregation` | Booléens | Les deux doivent valoir `true` pour confirmer le lien gène–maladie définitif et la coségrégation observée. |
| `segregation_evidence.independent_families` | Booléen | Doit valoir `true` si plusieurs familles sont combinées. |
| `segregation_evidence.reason` | Texte | Justification obligatoire des observations et du calcul. |
| `segregation_evidence.families` | Liste d’objets | Un élément par famille. |
| `families[].family_id` | Texte non vide | Identifiant unique de la famille dans `segregation_evidence.families`. |
| `families[].probability` | Nombre ou fraction en texte, p. ex. `"1/8"` | Probabilité de la coségrégation observée sous l’hypothèse nulle, strictement comprise entre 0 et 1. Si renseignée, elle est évaluée en priorité. |
| `families[].informative_meioses`, `families[].jarvik_simple_assumptions` | Entier de 1 à 100 et booléen | En l’absence de probabilité explicite et en AD, le moteur calcule (1/2)<sup>n</sup> si les hypothèses du calcul simplifié sont confirmées par `true`. |

Le moteur multiplie les probabilités des familles indépendantes. Pour une seule famille, PP1 atteint les forces `supporting`, `moderate` et `strong` aux seuils respectifs ≤ 1/8, ≤ 1/16 et ≤ 1/32. Pour plusieurs familles indépendantes, ces seuils sont ≤ 1/4, ≤ 1/8 et ≤ 1/16.

### Spécifications ClinGen VCEP et relecture

| Clé | Type et valeurs | Utilisation |
| --- | --- | --- |
| `vcep_specification` | Texte exact, sous la forme `ID@version`, par exemple `GN002@2.0` | Identifie la spécification relue parmi les correspondances exactes du rapport. En présence de plusieurs versions ou spécifications éligibles, reprendre la clé indiquée par le logiciel. |
| `vcep_reviewed` | Booléen | Confirme la relecture de la spécification applicable. Si le catalogue trouve une correspondance, il faut aussi une maladie et une correspondance exacte choisie, ou unique. |
| `vcep_population_confirmed` | Booléen | Confirme la comparabilité de la population pour les seuils BA1/BS1 d’un profil VCEP implémenté, avec ses exigences de FAF popmax, d’AN, de qualité et de source gnomAD. |
| `vcep_exclusion_reason` | Texte non vide | Motif permettant l’évaluation générique si un VCEP du gène concerne une autre indication et qu’aucune correspondance n’est retenue. Une maladie reconnue avec une transmission incompatible demande de revoir le contexte. |
| `reviewed` | Booléen | Atteste la relecture du dossier. L’approbation exige aussi la maladie, la zygosité, la concordance du transcrit versionné si un HGVS d’ADNc est fourni, et la résolution des alertes bloquantes. |
| `conflict_resolution` | Texte | Justification de la décision en présence de preuves pathogènes et bénignes. La résolution exige aussi `reviewed: true`. Certaines incompatibilités de combinaison ou un conflit avec BA1 maintiennent la relecture obligatoire. |

Dans le formulaire web, les contrôles simples renseignés et les rubriques cliniques structurées utilisées prennent la priorité sur les mêmes clés du JSON avancé. Les trois cases `reviewed`, `vcep_reviewed` et `vcep_population_confirmed` transmettent toujours leur état.

[Sélection du transcrit](../acmg_snv/selection.py) · [Observations familiales](../acmg_snv/family.py) · [Règles de population](../acmg_snv/rule_population.py)

<a id="preuves"></a>

## Ajouter une preuve ou modifier un critère

**Essai fonctionnel du laboratoire.** Charger un TSV ou un CSV UTF-8 avec `--ps3`, ou via le formulaire. Les colonnes `variant`, `strength` et `reason` sont nécessaires à la lecture. Pour qu’un essai soit coté, fournir aussi `gene`, `disease` et `mechanism`, en accord avec l’évaluation. Renseigner `source` et `evidence_id` pour assurer la traçabilité. Un seul essai par allèle et par combinaison gène–maladie–mécanisme est accepté dans un fichier. Une preuve de laboratoire correspondante est prioritaire sur `annotation.functional_ps3`. Les forces génériques PS3 utilisables sont `supporting`, `moderate` et `strong`. La spécification applicable peut restreindre ce choix. [Exemple de TSV](../examples/ps3.tsv)

**Intervention du biologiste.** Pour un seul variant, `classify --overrides modifications.json` accepte un **tableau** JSON. Dans le navigateur, utiliser **Critères évalués manuellement**. Ces modifications sont séparées de l’annotation et du contexte. La commande `vcf` n’expose pas l’option `--overrides`.

| Clé d’une modification | Type et usage |
| --- | --- |
| `code` | Chaîne, code de critère. Une seule modification par code. `PP5`, `BP6` et `BP3` sont inactifs dans ce moteur. |
| `action` | `"apply"` par défaut ou `"remove"` pour retirer le critère. |
| `reason` | Texte justifiant l’application ou le retrait. Obligatoire dans les deux cas. |
| `strength` | Pour appliquer le critère, fournir une force autorisée pour ce code et ce référentiel, parmi `supporting`, `moderate`, `strong`, `very_strong` ou `standalone` pour BA1. |
| `source`, `evidence_ids` | Pour appliquer le critère, la source doit être renseignée. Utiliser une liste de chaînes pour les identifiants de preuves. Si elle est omise ou vide, le code produit un identifiant à partir de la source. Réutiliser le même identifiant si deux critères invoquent effectivement la même observation. |
| `critical_residue` | Booléen. Pour PM1 fort générique, il faut confirmer `true`, documenter la criticité **du résidu modifié** et disposer d’un faux-sens sans effet d’épissage prédit ni effet ARN confirmé dans `lof`. |

Exemple simulé de `modifications.json` pour un résidu étudié expérimentalement. Le rapport garde la décision précédente et la justification de la modification.

```json
[
  {
    "code": "PM1",
    "strength": "strong",
    "critical_residue": true,
    "reason": "La substitution atteint le résidu dont l’activité a été démontrée dans l’étude simulée.",
    "source": "Étude simulée du résidu",
    "evidence_ids": ["residu-demo"]
  }
]
```

<a id="rapport"></a>

## Lire le rapport de classification

Commencer par `status` et `alerts`. Si une classe est proposée, lire `classification`, `score`, `score_reason` et `criteria`. Chaque critère expose son statut, sa force, ses points, sa justification, sa source et ses identifiants de preuve. Une classe peut rester vide (`null` en JSON, `.` dans le VCF) alors qu’un score a déjà été calculé.

| Statut | Interprétation et donnée à contrôler |
| --- | --- |
| `needs_context` | La transmission manque, le gène ou le transcrit reste ambigu, ou la transmission est incompatible avec le VCEP de la maladie. Consulter les candidats et l’alerte. |
| `not_evaluable` | L’annotation, la conséquence ou les preuves exploitables manquent. Un dossier sans critère coté ne reçoit pas automatiquement la classe VUS. |
| `out_of_scope` | Le variant sort du périmètre du traitement VCF ou sa conséquence sort du périmètre codant/épissage. En saisie unitaire, une coordonnée ou un type d’allèle invalide produit une erreur. |
| `provisional` | Le moteur propose une classe. Vérifier les critères retenus, leur indépendance, les données manquantes et les conditions de validation. |
| `review_required` | Une spécification doit être relue ou son exclusion justifiée, des preuves s’opposent, ou une combinaison est bloquée. Consulter les raisons par critère avant de modifier le dossier. |
| `approved` | La revue a été explicitement déclarée et les contrôles de validation du logiciel sont satisfaits. L’identité du relecteur, la signature et les procédures du compte rendu relèvent du laboratoire. |

En cotation SNV 2026, les forces de soutien, modérée, forte et très forte valent 1, 2, 4 et 8 points avec un signe positif pour les critères pathogènes et négatif pour les bénins. Les classes suivant le total sont **P** (pathogène, ≥ 10), **LP** (probablement pathogène, 6 à 9), **VUS** (signification incertaine, 0 à 5), **LB** (probablement bénin, −6 à −1) et **B** (bénin, ≤ −7). Une sortie hors VUS requiert en principe deux critères corroborants. Par exemple, PVS1 très fort seul peut produire un score de +8 et une classe VUS. BA1 est autonome sans poids numérique. BS1 fort peut suffire pour LB en contexte générique AD à forte pénétrance.

L’outil applique des règles de combinaison en plus du total. Il repère les identifiants de preuve partagés, exclut certaines associations et plafonne certaines sommes, dont PP1 + PP4 à 5 points en cotation générique. Des preuves de signes opposés déclenchent une revue. Consulter le motif du score pour comprendre une différence entre le total numérique et la classe affichée.

### Portée des recommandations ACGS 2026

Le moteur couvre les SNV constitutionnels nucléaires décrits ci-dessus. Il applique une partie des arbres de décision et des recommandations de combinaison pour ce périmètre. Les CNV, les indels, les variants mitochondriaux et l’interprétation générale du non-codant nécessitent d’autres approches. La revue des données primaires, l’interprétation clinique et la décision de signaler un VUS dans le compte rendu restent du ressort du laboratoire.

Pour les cas couverts par un **VCEP** (groupe d’experts ClinGen), les critères relèvent de la spécification correspondant au gène, à la maladie et à la transmission. Le catalogue fourni est un instantané local. La plupart des règles s’évaluent en revue. Les [huit profils cardiaques partiels](exome.md) peuvent proposer BA1 et BS1 pour les contextes AD couverts, à partir de fréquences FAF qualifiées. L’absence de proposition automatique pour un critère justifie de lire la spécification applicable. [Catalogue et profils](../acmg_snv/vcep.py)

Les décisions propres à cette version incluent la correspondance des essais PS3 au contexte clinique, les conditions de PM1 fort pour un résidu critique, la branche PM4 pour certaines troncations avec gain de fonction du dernier exon, et l’exclusion générique de BS3 en présence d’un effet d’épissage prédit ou d’une atteinte des trois premières ou dernières bases exoniques. Ces conditions et leurs champs d’entrée figurent dans les dictionnaires ci-dessus.

**Références.** Durkie et al., recommandations ACGS 2026 pour les maladies rares, figures 1 et 2 et tableaux supplémentaires S2 à S4. [Article](https://doi.org/10.1136/jmg-2026-111835) · [Matériel supplémentaire](https://jmg.bmj.com/content/jmedgenet/early/2026/11/16/jmg-2026-111835/DC1/embed/inline-supplementary-material-1.pdf?download=true) · [Moteur de classification](../acmg_snv/engine.py) · [Règles de combinaison](../acmg_snv/combination.py)
