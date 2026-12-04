# Mode variant seul hors ligne

## Première classification

Extraire le dépôt complet sur le poste, y compris le répertoire `acmg_snv/data`. Sous Windows x64, ouvrir `launch_windows.cmd`. Sous Linux, exécuter `python3 -m acmg_snv web` depuis la racine du dépôt. Saisir `22-19724087-C-T` puis **Évaluer le variant**. La position est comptée à partir de 1 sur le brin génomique de GRCh38. La même analyse peut être enregistrée directement en JSON.

```sh
python3 -m acmg_snv classify --variant 22-19724087-C-T > rapport.json
```

Cet exemple réel donne `GP1BB`, `NM_000407.5:c.244C>T`. Ouvrir les résultats par indication. L’évaluation experte publiée pour le syndrome de Bernard-Soulier (MONDO:0009276) concerne la transmission récessive. Les rubriques donnent le statut de chaque critère, la force, les points, le motif et les références. La **classe publiée par un panel** et la **proposition calculée sur le poste** ont chacune leur libellé et leur provenance. Une preuve insuffisante produit une évaluation non cotée. La classe VUS exige une évaluation effective. Une proposition sous spécification experte reste soumise à la revue du VCEP.

Autre exemple reproductible : `X-18647303-C-A`. Pour la rétinoschisis liée à l’X, `RS1 NM_000330.4:c.214G>T` est un variant non-sens dans la plage définie par `GN126@1.0`. Le moteur propose PVS1 très fort, +8, et une VUS provisoire en attente de revue. Les règles propres à une indication sont évaluées séparément.

Le rapport inclut aussi le signalement Varaico et les références primaires utilisées pour la cotation. [Littérature et mise à jour de l’export](litterature-varaico.md)

La version 0.5.0 fournit également des observations primaires et des variables de population et de prédiction précalculées. [Couverture, reconstruction et plan par critère](precalcul-acmg.md)

## Ressources distribuées

| Ressource | Contenu et utilisation |
|---|---|
| Référence et modèles MANE | 19 303 modèles RefSeq MANE 1.5 sur les chromosomes primaires. Les séquences génomiques GRCh38 des exons et des huit bases flanquantes couvrent 73 736 362 bases distinctes. Les bases sont contrôlées sur le brin génomique, y compris pour un transcrit du brin négatif. Hors couverture, le rapport signale l’absence d’annotation locale. |
| Catalogue gène–maladie et ClinGen CSpec | Maladie, transmission, mécanisme et validité selon les données disponibles. Le moteur conserve chaque indication plausible et la version de sa spécification. |
| ClinGen Evidence Repository | Instantané préparé le 3 décembre 2026 à partir de l’export public. L’index retient 10 198 évaluations publiées, explicitement non rétractées et rattachées à un SNV GRCh38 univoque, une maladie et un mode de transmission reconnus. Le rapport rattache les codes publiés, leur statut, les PMID et le lien du panel à l’indication correspondante. Cet export ne fournit pas systématiquement la version du référentiel ni les preuves primaires par critère. Ses codes restent des observations documentaires. |

Les trois nouveaux fichiers SQLite occupent environ 84 Mio au total. Ils s’utilisent immédiatement. Sources et formats : [NCBI MANE 1.5](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/) · [séquence UCSC hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit) · [export ClinGen Evidence Repository](https://erepo.clinicalgenome.org/evrepo/api/summary/classifications/download) · [catalogue embarqué](../catalogue/genes-maladies/README.md).

Pour reproduire le jeu distribué, les SHA-256 des fichiers sources sont les suivants.

| Fichier source | SHA-256 |
|---|---|
| MANE.GRCh38.v1.5.refseq_genomic.gff.gz | `040f0d4056de2e9a416cd52bc20ff07ef403baadf5f5968faf188907893f6002` |
| hg38.2bit (UCSC, 835 393 456 octets) | `1f67aaa17a77b327738fe750ab37430a85dddf73c7d9189385ad1839259acec0` |
| Export ClinGen Evidence Repository TSV | `a5c5ae461ca18a52a23a416a3805846db62f7770099b8c97e045d37778c88162` |

## Ajouter des ressources sur le poste déconnecté

**Les collections génomiques complètes dépassent 1 Go.** Les téléchargements se font au choix de l’utilisateur, sur un poste connecté. Copier ensuite les fichiers, leurs index et les éventuels exécutables sur la machine d’analyse. Aucun téléchargement ne se déclenche pendant la classification. Vérifier les sommes publiées par les distributeurs et garder la version utilisée.

Créer `tandem-resources.json` à la racine du dépôt avec les seules rubriques installées. Les chemins relatifs sont résolus depuis le dossier du manifeste. On peut aussi passer `--resources chemin/manifeste.json` aux commandes `web`, `classify` et `vcf`, ou définir `TANDEM_RESOURCES`. Sous Windows, les commandes `python3 -m acmg_snv` ci-dessous peuvent être remplacées par `launch_windows.cmd` suivi de la sous-commande.

| Données facultatives | Où les obtenir et comment les installer |
|---|---|
| Génome GRCh38 complet | Télécharger `Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz`, le décompresser, puis exécuter `python3 -m acmg_snv index-fasta ressources/GRCh38.fa`. Le fichier `.fai` reste à côté du FASTA. Déclarer `reference` dans le manifeste. Le FASTA Ensembl 115 pèse environ 882 Mo compressé et plusieurs Go après extraction. [FASTA Ensembl](https://ftp.ensembl.org/pub/release-115/fasta/homo_sapiens/dna/) |
| VEP hors ligne | Installer VEP et ses dépendances pour le système utilisé, puis extraire le cache `homo_sapiens_vep_115_GRCh38.tar.gz` dans le dossier du cache. Vérifier que `vep --help` fonctionne sur le poste déconnecté. La version du logiciel doit correspondre à celle du cache. Mettre `vep.cache` sur le dossier contenant `homo_sapiens/115_GRCh38` et fournir le FASTA complet. Sous Windows, VEP peut tourner avec Tandem dans le même environnement WSL. [Installation VEP](https://www.ensembl.org/info/docs/tools/vep/script/vep_download.html) · [caches version 115](https://ftp.ensembl.org/pub/release-115/variation/indexed_vep_cache/) |
| gnomAD GRCh38 | Récupérer pour chaque chromosome souhaité le VCF BGZF des sites et son index officiel `.tbi` ou `.csi`. Le VCF exomes v4.1 du chromosome 22 seul pèse environ 5,06 Go. Configurer les noms INFO propres à la version et au groupe interprété. Installer `tabix` ou fournir son chemin absolu dans `executable`. [gnomAD Downloads](https://gnomad.broadinstitute.org/downloads) · [fichier chr22](https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr22.vcf.bgz) · [HTSlib/tabix](https://www.htslib.org/download/) |
| Prédictions de séquence | Fournir un VCF BGZF SpliceAI GRCh38 au format natif `SpliceAI=ALT|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL`, ou un VCF VEP-CSQ portant des scores REVEL, AlphaMissense ou SpliceAI. Trier, compresser avec `bgzip` si nécessaire puis lancer `tabix -p vcf fichier.vcf.gz`. Respecter la licence des données. [SpliceAI](https://github.com/Illumina/SpliceAI) · [plugins VEP](https://www.ensembl.org/info/docs/tools/vep/script/vep_plugins.html) |
| ClinVar | Télécharger `variant_summary.txt.gz`. L’import en flux filtre les SNV GRCh38 et indexe l’allèle ainsi que les comparateurs potentiels au même résidu. Prévoir de la place pour la base SQLite décompressée. Déclarer `clinvar_db`. [Fichiers NCBI ClinVar](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/) |
| Preuves du laboratoire ou de publications | Importer des observations revues au format JSONL décrit ci-dessous. Le fichier historique PS3 du laboratoire reste utilisable avec la clé `ps3`. Les dossiers de patients sont fournis, si nécessaire, avec le contexte habituel. |

Exemple de configuration pour un poste équipé de VEP, de gnomAD et d’un index ClinVar. Les outils et fichiers cités doivent être présents. Pour utiliser uniquement les données distribuées, lancer le logiciel directement.

```json
{
  "assembly": "GRCh38",
  "release": "Laboratoire — GRCh38, VEP 115, gnomAD exomes 4.1",
  "reference": "ressources/GRCh38.fa",
  "vep": {"version": "115", "executable": "vep", "cache": "ressources/vep"},
  "gnomad": {
    "version": "exomes 4.1",
    "file": "ressources/gnomad/gnomad.exomes.v4.1.sites.chr{chrom}.vcf.bgz",
    "chrom_prefix": "chr", "executable": "tabix",
    "ac": "AC_grpmax", "an": "AN_grpmax", "group": "grpmax"
  },
  "clinvar_db": "ressources/clinvar.sqlite"
}
```

```sh
python3 -m acmg_snv index-clinvar ressources/variant_summary.txt.gz ressources/clinvar.sqlite
python3 -m acmg_snv classify --resources tandem-resources.json --variant 22-19724087-C-T
python3 -m acmg_snv web --resources tandem-resources.json
python3 -m acmg_snv vcf --resources tandem-resources.json variants.vcf -o resultats.vcf --report resultats.jsonl
```

Le groupe gnomAD configuré reste documentaire tant que le laboratoire n’a pas renseigné `"eligible": true` et `eligibility_source` avec la justification de son emploi. Choisir les seuils adaptés à la maladie. Les champs `popmax_faf` et `popmax_an` désignent, si configurés, **les noms INFO du FAF et de l’AN de la même population**. Le contrôle de comparabilité du profil VCEP reste applicable. Un VCF manquant ou une absence de ligne dans le VCF des sites laisse la rareté inconnue.

Pour évaluer une absence vérifiée, choisir un groupe **fixe** avec ses champs AC et AN. Ajouter dans `gnomad` une rubrique `coverage` contenant `file`, le nom de champ `an` et `scope_review`. Fournir un VCF local de sites appelables, BGZF et indexé, construit pour les mêmes échantillons, le même groupe et la même version. Le moteur exige le chromosome dans l’index des sites gnomAD et, à la position exacte, une ligne de couverture avec le même REF, ALT égal à `.`, `<NON_REF>` ou `<*>`, filtre `PASS` et AN positif. `scope_review` documente la couverture des jeux pertinents et les exclusions. Un fichier de profondeur moyenne ne fournit pas ce dénominateur.

Pour ajouter des prédictions, déclarer par exemple `"predictions": [{"version":"SpliceAI local GRCh38", "format":"spliceai", "file":"ressources/spliceai.vcf.gz", "chrom_prefix":"chr", "executable":"tabix"}]`. Utiliser `"format":"csq"` pour un VCF annoté par VEP. Préciser le préfixe vide si les chromosomes sont nommés `1` à `22`, `X` et `Y`. Les annotations sont rapprochées par allèle, gène et, pour CSQ, par transcrit.

## Fiches PVS1 et observations cliniques réutilisables

La géométrie MANE permet de calculer le cadre de lecture, la position du stop, la distance à la dernière jonction, la fraction de protéine perdue et les régions d’échappement à la NMD. Le moteur laisse en revue les zones de transition 5′ et les exons longs. Il recherche les ATG en phase en cas de perte d’initiation ou de stop précoce et le stop en aval d’une perte de terminaison. Le saut d’exon est une hypothèse de séquence. Son résultat ne contribue à PVS1 que si une observation identifie ce saut et documente la vérification des autres sites. Une confirmation ARN ou NSD provient d’un essai. Les régions et exceptions propres à la maladie peuvent être conservées dans une fiche réutilisable. [Arbre ACGS 2026, figure 1 et supplément](https://doi.org/10.1136/jmg-2026-111835)

Créer un fichier JSONL UTF-8 avec **un objet complet par ligne**. Tout enregistrement coté exige `assembly`, `framework`, `reviewed`, `source`, `version`, `evidence_id`, `gene`, `transcript` versionné, `disease` et `inheritance`. Le laboratoire doit pouvoir retrouver la preuve primaire à partir de son identifiant. Les enregistrements se rattachent à un allèle ou à un exon dans l’indication correspondante.

| `kind` | Contenu |
|---|---|
| `card` | `exon` en numérotation transcriptique à partir de 1 et `consequence` peuvent restreindre le périmètre. `lof` accepte `transcript_relevant`, `rescue_possible`, `alternative_functional_transcript`, `alternative_start_before_critical` et `pathogenic_upstream`. `critical_residues` liste les positions dont la perte est établie comme critique. `polya_site_validated` confirme la pertinence de l’extrémité annotée. `policy` peut porter les seuils BA1/BS1, leur source et les paramètres de rareté ou de pénétrance. |
| `observation` | `variant` cible l’allèle. `lof` accepte aussi la NMD, la fraction perdue, les observations ARN et les paramètres d’épissage. `splice_event: "exon_skip"` peut relier un saut documenté au calcul. `functional_ps3` suit le format de l’annotation et exige le `mechanism` du périmètre. `family` accepte les blocs de novo, de phase et de ségrégation du manuel. Attribuer des `case_id` et `family_id` stables entre publications. |
| `comparator` | Fournir le `variant` comparateur, son `hgvsp`, sa classification `P` ou `LP`, la revue indépendante et l’exclusion de l’effet d’épissage. La recherche porte sur le même transcrit et le même résidu. Pour PM5 avec REVEL, indiquer `comparison_method: "revel"` et `comparator_score`. Le score de l’allèle étudié vient de sa propre annotation. |

Pour une évaluation de PS4, PM1, PP2, BS2, BS3, BS4, BP1, BP2 ou BP7 déjà revue, utiliser `observation.evaluation` avec `code`, `strength`, `reason` et `specification`, et préciser `mechanism` dans l’observation. `specification` vaut `ACGS 2026` ou la clé versionnée du VCEP applicable. Les contrôles de force, d’incompatibilité et de double comptage restent actifs. Pour PP4 ou BP5 lié au patient actuel, le contexte clinique individuel reste nécessaire.

Exemple **strictement simulé** pour tester l’installation dans une base de démonstration isolée. Les propriétés biologiques indiquées ne constituent pas une fiche clinique ADK validée.

```json
{"kind":"card","assembly":"GRCh38","framework":"ACGS 2026","reviewed":true,"gene":"ADK","transcript":"NM_006721.4","disease":"MONDO:0100255","inheritance":"AR","exon":4,"consequence":"stop_gained","lof":{"transcript_relevant":true,"rescue_possible":false},"source":"Simulation de test","version":"demo-1","evidence_id":"demo:exon4"}
```

```sh
python3 -m acmg_snv index-evidence ressources/demo.jsonl ressources/demo.sqlite
```

Ajouter `"evidence_db":"ressources/demo.sqlite"` à un manifeste de démonstration. Avec `10-74314674-G-T`, la référence et MANE calculent `NM_006721.4:c.202G>T` et une NMD prédite. La fiche de démonstration complète les deux champs cliniques de l’exon. Le résultat attendu est PVS1 très fort seul, +8 et VUS. Sans cette fiche, l’impact sur le transcrit pertinent ou le sauvetage reste à établir. Pour les formats complets des essais et familles, consulter le [dictionnaire d’annotation et de contexte](manuel-annotation-contexte.md).

## Mettre à jour les ressources

Créer une nouvelle base et changer le chemin dans le manifeste après vérification. Les commandes d’indexation préservent les bases existantes. `index-mane` prend le GFF RefSeq MANE GRCh38 et produit une nouvelle base pour `mane_db` (avec FASTA complet). `index-experts` prend le TSV public et produit la base pour `experts_db`. La fonction `build_panel_reference` du module `acmg_snv.panel_reference` permet de reconstruire les intervalles fournis avec le dépôt à partir de l’index MANE et du fichier UCSC hg38.2bit. Conserver les rapports avec la version logicielle, la version du manifeste et les références des preuves.
