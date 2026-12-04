# Atlas PM1 humain pour Tandem Running

**Instantané du 4 décembre 2026, GRCh38, MANE v1.5.** L’index permet de rechercher une substitution à partir de ses coordonnées, de voir les observations disponibles au résidu concerné et de connaître la règle PM1 applicable à l’indication. Il contient les 45 470 gènes et autres loci approuvés du catalogue HGNC, y compris les gènes non codants et les pseudogènes. Une règle de cotation régionale est actuellement exécutable pour 13 gènes.

## Consulter l’atlas

| Fichier | Comment l’utiliser |
|---|---|
| [Tableau par gène](genes.tsv.gz?raw=true) | Décompresser et ouvrir le TSV dans un tableur. Filtrer par symbole ou identifiant HGNC pour connaître les nombres d’indications, de transcrits, d’annotations UniProt, de périmètres VCEP et de spécifications exécutables. Une valeur zéro décrit la couverture de cet instantané. |
| [Tableau des allèles](alleles.tsv.gz?raw=true) | Filtrer par `allele_GRCh38` au format `CHROM-POS-REF-ALT`. Chaque ligne donne le transcrit, la substitution protéique, la maladie, la transmission, la spécification et la force régionale correspondante. Un même allèle peut avoir plusieurs indications. |
| [Spécifications PM1 des panels](specifications.tsv.gz?raw=true) | Consulter le texte original, les forces et le lien du panel pour chaque périmètre. `excluded` signifie que le panel exclut toutes les forces, `no_gene_rule` qu’il ne définit aucune région pour ce gène, et `review` que le texte doit être consulté. La colonne distincte `regle_proteique` indique si une partie au moins a été codée. |
| [Index SQLite complet](../../acmg_snv/data/pm1-atlas.sqlite?raw=true) | 64 380 928 octets. L’application interroge directement cet index en lecture seule. La table `resource` fournit les empreintes SHA-256 des dix entrées. L’index et les tableaux sont inclus dans les kits portables. |

Dans l’interface, entrer les coordonnées et ouvrir le rapport de la maladie étudiée. La ligne **PM1** présente la décision et sa source. Le volet **Atlas PM1** affiche les observations disponibles. La même analyse est accessible en ligne de commande, sans compte, connexion ni téléchargement de référence supplémentaire.

```sh
python3 -m acmg_snv classify --variant 22-19724120-T-A
```

| Exemple GRCh38 | Indication | Résultat pour PM1 |
|---|---|---|
| `22-19724120-T-A`, GP1BB p.Cys93Ser | Syndrome de Bernard-Soulier, MONDO:0009276, AR | Modéré (+2). La cystéine 93 figure parmi les cinq résidus désignés. [GN082 v1.1](https://cspec.genome.network/cspec/ui/svi/doc/GN082?version=1.1) |
| `21-34886874-C-A`, RUNX1, résidu 107 | MONDO:0011071, AD | Fort (+4). Le panel nomme explicitement Arg107. [GN008 v3.1](https://cspec.genome.network/cspec/ui/svi/doc/GN008?version=3.1) |
| `13-20189481-A-G`, GJB2 p.Met34Thr | Surdité non syndromique, MONDO:0019497, AR | Non applicable (0 point). Dans cette spécification multigène, la région PM1 est définie pour KCNQ4. [GN005 v2.0](https://cspec.genome.network/cspec/ui/svi/doc/GN005?version=2.0) |

## Couverture et décision

| Ressource précalculée | Couverture de l’instantané |
|---|---|
| Catalogue gène–maladie | 45 470 loci, dont 19 299 gènes protéocodants. 23 198 entrées d’indication pour 6 181 gènes ou loci. |
| Séquences MANE | 19 314 transcrits protéiques pour 19 240 gènes. |
| UniProtKB/Swiss-Prot humain | 128 541 annotations fonctionnelles sources sur 14 875 gènes. 113 230 couples annotation–transcrit projetables pour 13 082 gènes. La projection exige l’identité de la séquence protéique entière et du gène HGNC. Pour un pont disulfure, chaque extrémité est traitée séparément. |
| ClinVar germinal | 66 341 substitutions faux-sens P/LP ou B/LB, sur le transcrit MANE versionné, pour 7 310 gènes. L’index contient aussi 13 828 observations non codantes identifiées par leur HGVS. |
| Paralogues humains | 1 164 correspondances entre résidus, pour 198 gènes cibles. Le résidu du paralogue porte au moins une observation ClinVar P/LP. |
| ClinGen CSpec | 144 périmètres gène–maladie–transmission pour 120 gènes, issus de 108 spécifications actives. 60 périmètres excluent PM1 et 12 ne définissent aucune région pour le gène considéré. |
| Règles protéiques codées | 106 entrées de résidu ou d’intervalle, pour 14 spécifications et 13 gènes. 5 831 substitutions faux-sens distinctes, soit 6 846 lignes allèle–indication dans le tableau. |

Les gènes avec règle protéique exécutable sont **ABCD1, CYP1B1, DICER1, GAA, GALT, GCK, GP1BB, HNF1A, KCNQ4, PTEN, RUNX1, RYR1 et SERPINC1**. Le résultat dépend de la maladie et de la transmission. Les myopathies RYR1 dominantes et récessives ont des spécifications distinctes. Pour SERPINC1, seule la partie concernant les cystéines des ponts disulfure est automatisée. Pour ACADVL, la numérotation de la protéine mature et celle du précurseur appellent une revue, notamment au résidu cité comme Arg326. [Règles codées et versions](regles.json) · [ClinGen ACADVL](https://cspec.genome.network/cspec/ui/svi/doc/GN021?version=2.2)

Le moteur vérifie l’indication, le mode de transmission, le transcrit, la version de la spécification et son empreinte. Pour attribuer PM1, il vérifie aussi la conséquence faux-sens et la concordance entre l’allèle GRCh38 et les deux acides aminés. Si plusieurs régions d’une spécification couvrent le même résidu, il conserve la force applicable la plus élevée. Un effet d’épissage signalé ou une cotation PVS1, PM5 ou PP2 impose une revue de l’indépendance avant de cumuler les preuves. Une absence de correspondance donne « critère non rempli » uniquement pour une liste faux-sens codée comme complète sur le transcrit concerné. Dans les autres cas, les éléments manquants relèvent de la revue. [Cadre ACGS 2026](https://doi.org/10.1136/jmg-2026-111835) · [ClinGen CSpec](https://cspec.genome.network/cspec/ui/svi/)

### Examiner les observations

- **Variation régionale.** Les observations ClinVar ont au moins deux étoiles, une origine germinale et une assertion agrégée P/LP ou B/LB. Le calcul retire l’allèle interrogé avant de compter les variants dans la région et dans le reste du transcrit. Si chacune des quatre cellules contient au moins cinq variants, le JSON donne aussi l’odds ratio descriptif et son intervalle de confiance de Wald à 95 %. L’interprétation doit tenir compte du recrutement de ClinVar, du mélange des indications et de la possible utilisation préalable de PM1 dans les assertions. Une recherche de variation bénigne en population exige aussi une couverture et des fréquences appropriées. Les régions UniProt et ces statistiques servent à la revue, sans attribution automatique de points.
- **Paralogues.** La correspondance exige une paire de paralogues humains Ensembl Compara, un transcrit MANE Select de chaque côté et un motif identique de 15 acides aminés, unique dans chaque séquence, centré sur le résidu et comportant au moins sept acides aminés distincts. Le rapport permet de retrouver le variant et l’indication du paralogue. L’équivalence fonctionnelle exige une évaluation indépendante.
- **Régions non codantes.** L’index conserve les sites promoteurs HNF1A et la boîte TATA de HBB décrits par leurs panels. Le repérage demande un HGVS c. compatible sur le transcrit attendu. La spécification RMRP porte sur des insertions ou duplications et figure dans la base à titre documentaire. La cotation automatique de cet atlas porte sur les SNV faux-sens. Pour un locus sans protéine ou sans donnée dans ces sources, le tableau par gène reste consultable.

## Reconstruire ou mettre à jour les données

L’utilisateur du kit dispose directement de l’atlas. Pour le reconstruire, télécharger une fois les cinq archives ci-dessous (environ 693 Mo au total), garder les fichiers compressés et exécuter les commandes depuis la racine du dépôt. Python utilise sa bibliothèque standard. Le fichier SQLite de sortie doit avoir un nom disponible.

| Fichier local suggéré | Source utilisée |
|---|---|
| `mane.gz` | [NCBI MANE GRCh38 v1.5, tableau](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz) |
| `proteins.gz` | [NCBI MANE GRCh38 v1.5, protéines RefSeq](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.refseq_protein.faa.gz) |
| `swissprot.gz` | [UniProtKB/Swiss-Prot humain, fichier du 4 novembre 2026](https://ftp.expasy.org/databases/uniprot/current_release/knowledgebase/taxonomic_divisions/uniprot_sprot_human.dat.gz) |
| `clinvar.gz` | [NCBI ClinVar, variant_summary du 30 novembre 2026](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz) |
| `compara.gz` | [Ensembl Compara, homologies humaines, version 115](https://ftp.ensembl.org/pub/release-115/tsv/ensembl-compara/homologies/homo_sapiens/Compara.115.protein_default.homologies.tsv.gz) |

```sh
python3 catalogue/pm1/build_atlas.py --mane mane.gz --proteins proteins.gz --uniprot swissprot.gz --clinvar clinvar.gz --paralogs compara.gz --output nouvel-atlas.sqlite
python3 catalogue/pm1/export_tables.py nouvel-atlas.sqlite catalogue/pm1
```

Pour installer la mise à jour, fermer l’application et remplacer `acmg_snv/data/pm1-atlas.sqlite` par le nouvel index. Les URL de ClinVar et Swiss-Prot suivent leur version courante. Pour comparer deux constructions, consulter `SELECT source, sha256 FROM resource ORDER BY source`. Toute modification des coordonnées ou de la version d’une spécification exécutable demande de relire la règle source, mettre à jour `regles.json`, puis reconstruire l’atlas et exécuter les tests.

Les annotations protéiques proviennent du consortium UniProt. L’atlas en extrait des positions et des qualifications et les projette sur MANE. Les homologies proviennent d’Ensembl Compara, les transcrits de NCBI/EMBL-EBI MANE, les assertions de NCBI ClinVar et les spécifications des panels ClinGen. Les sources et attributions du catalogue gène–maladie s’appliquent aux indications réutilisées. [UniProt et licence CC BY 4.0](https://www.uniprot.org/help/license) · [Ensembl](https://www.ensembl.org/info/about/legal/disclaimer.html) · [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) · [Attributions du catalogue](../genes-maladies/README.md)
