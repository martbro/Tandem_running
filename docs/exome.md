# Prioriser un exome GRCh38 avec Tandem 0.20.0

**Usage de recherche.** La liste initiale organise la revue. Un rang bas ou
une liste vide ne permettent pas d’écarter un diagnostic. Sur 91 paires de réplication,
15 restent hors des 50 premiers rangs avec HPO.
[Méthode et résultats](../catalogue/exome/calibration-0.11.0.md).

## Démarrer sous Windows

Extraire le [kit Windows x64](kit-portable.md) dans un dossier accessible en
écriture, par exemple `D:\Tandem\app`. Dans le dossier qui contient
`Tandem.cmd`, ouvrir PowerShell. Le Python du kit suffit.

```powershell
.\Tandem.cmd verifier
.\Tandem.cmd exome examples\exome.vcf -o D:\Tandem\essai
```

Le test synthétique doit afficher deux hypothèses principales. Choisir un
nouveau dossier de résultat à chaque essai. Pour
[préparer le SSD en un clic](#comparaison-sur-ssd), utiliser le kit SSD
ou la commande `setup-ssd`. Pour installer uniquement ClinVar et les
associations HPO sur un poste connecté, exécuter la commande suivante.

```powershell
.\Tandem.cmd setup-exome
```

La commande télécharge
[ClinVar GRCh38](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz)
et les [associations HPO](https://purl.obolibrary.org/obo/hp/hpoa/genes_to_phenotype.txt).
Elle construit `D:\Tandem\ressources\research.sqlite` et affiche les empreintes
SHA-256 et les effectifs. L’index testé occupe environ 548 Mio. Pour le mettre
à jour, fermer le serveur et relancer la commande. L’ancien index n’est
remplacé qu’après la construction. Garder une copie pour reproduire une analyse.

Sur un poste sans accès réseau, copier le dossier de ressources préparé
ailleurs ou fournir les deux fichiers téléchargés sur un autre ordinateur.

```powershell
.\Tandem.cmd setup-exome --clinvar D:\sources\clinvar.vcf.gz --hpo D:\sources\genes_to_phenotype.txt
```

### Activer la similarité HPO

Après `setup-exome`, lancer une fois la commande suivante. Si les
associations sont déjà installées, conserver les index existants.

```powershell
.\Tandem.cmd index-hpo
```

Elle télécharge [hp.obo](https://purl.obolibrary.org/obo/hp.obo) (environ
11 Mo) et construit `D:\Tandem\ressources\phenotype.sqlite` (environ 41 Mio).
Pour installer depuis un fichier local et lancer un essai hors ligne, utiliser
les commandes suivantes. Le dossier de sortie doit être neuf.

```powershell
.\Tandem.cmd index-hpo --ontology D:\sources\hp.obo
.\Tandem.cmd exome D:\cas\essai.vcf.gz --hpo HP:0001250 -o D:\essais\revue11
```

Si le chemin des ressources est personnalisé, utiliser le même `--directory`
que pour `setup-exome`. Après modification de `genes_to_phenotype.txt`, refaire
`setup-exome` puis `index-hpo`. Une analyse avec termes HPO refuse un index
incompatible. Sans cet index, le rapprochement exact reste disponible.

Avec l’index, seuls les descendants de HP:0000118 sont retenus, y compris
leurs identifiants alternatifs. Pour une correspondance indirecte, Tandem
suit les liens `is_a` et retient l’ancêtre commun le plus informatif associé
à au plus 2 % des gènes annotés. Son contenu informationnel est −ln(n/N),
où n compte les gènes du terme et de ses descendants et N tous les gènes
annotés de cette branche. Le détail affiche le terme saisi, l’ancêtre, n
et le contenu informationnel. Un recoupement au niveau du gène peut
concerner une autre maladie du même gène.

### Compléter les scores de faux-sens

Après vérification des [conditions AlphaMissense](https://github.com/google-deepmind/alphamissense)
pour le projet de recherche (données sous CC BY-NC-SA 4.0), récupérer
[AlphaMissense_hg38.tsv.gz](https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz).
L’import est facultatif. Le kit ne redistribue ni cette table ni le modèle.

```powershell
.\Tandem.cmd index-alpha D:\sources\AlphaMissense_hg38.tsv.gz
```

L’index local testé occupe 762 Mio. La correspondance requiert le même
allèle, le même changement protéique et la correspondance du transcrit
avec l’accession UniProt de l’atlas. Un échec laisse la mesure inconnue.
Les deux index occupent environ 1,3 Gio. Prévoir aussi de la place pour les
sources, les mises à jour temporaires, les résultats et les sauvegardes.

### Préparer les fréquences gnomAD pour les exomes

Le kit couvre les exons MANE et huit bases flanquantes. Il contient deux
petits extraits historiques de gnomAD. Pour étendre la couverture, utiliser
les **24 VCF de sites gnomAD exomes v4.1.1 GRCh38** (199,24 Go compressés).
[Liens, tailles et MD5 officiels](../acmg_snv/data/gnomad-v4.1.1.tsv) ·
[Source gnomAD](https://gnomad.broadinstitute.org/downloads).

Si les fichiers sont déjà sur le SSD, aucun téléchargement n’est nécessaire.
Laisser les fichiers compressés et conserver leurs noms officiels tels que
`gnomad.exomes.v4.1.1.sites.chr13.vcf.bgz`. Les fichiers .tbi sont ignorés.
L’import attend les VCF, pas une table Hail ou une base SQLite tierce.

Fermer le serveur Tandem. Dans PowerShell, depuis le dossier contenant
`Tandem.cmd`, lancer la commande suivante. Sans chemin explicite, elle cherche
dans `D:\Gnomad.exomes.v4.1.1` et ses sous-dossiers.

```powershell
.\Tandem.cmd index-population --require-all --resume
```

Le contrôle des noms, doublons et tailles précède toute écriture.
Pour effectuer uniquement ce contrôle, utiliser la première commande
ci-dessous. La seconde illustre un autre emplacement de la source.

```powershell
.\Tandem.cmd index-population --require-all --check
.\Tandem.cmd index-population "E:\sources\exomes" --require-all --resume
```

Pendant l’import, chaque VCF est vérifié par MD5, puis lu en flux. L’index
est construit dans un répertoire temporaire sur le SSD et installé par
chromosome. Prévoir de la place pour les fichiers sources, les index, un
éventuel ancien jeu d’index et la construction temporaire. Après interruption,
relancer la même commande. La reprise vérifie le SHA-256 et la cohérence
SQLite des chromosomes terminés et reprend au début du chromosome interrompu.
Pour remplacer volontairement un index, fournir son VCF avec `--replace`
à la place de `--resume`, sans `--require-all`.

La v4.1.1 est indexée dans `D:\Tandem\ressources\gnomad-v4.1.1`, ou sous le
dossier défini par `--directory` ou `TANDEM_EXOME_DATA`. L’ancienne
[v4.1](../acmg_snv/data/gnomad-v4.1.tsv) reste lisible au niveau supérieur.
Si les deux existent, Tandem conserve la v4.1 jusqu’à ce que les 24 index
v4.1.1 soient complets. Le bilan signale alors la version en attente dans
`gnomad.pending`. Les versions ne sont jamais combinées entre chromosomes.
Sans anciens index, une importation partielle est utilisable en omettant
`--require-all`. Vérifier la version active et **24/24 chromosomes complets**
dans l’interface avant d’interpréter une comparaison à couverture étendue.

Pour tester un extrait volontaire, conserver les en-têtes et le nom du
chromosome et employer `--extract`, idéalement dans un dossier de test.
Cette option désactive le contrôle de taille et MD5 du VCF complet.
L’interface distingue les chromosomes complets des extraits. Dans les deux
cas, elle donne le nombre d’allèles retrouvés et le bilan conserve les sources.
Un chromosome complet ne garantit pas la couverture de chaque position.

Seuls les allèles bialléliques PASS de séquence explicite sont indexés.
L’appariement est exact, y compris pour les indels. Le détail et le TSV
distinguent AC/AN global, AC/AN du groupe de fréquence maximale, FAF95 et
son propre groupe avec son AN, ainsi que le nombre d’homozygotes disponible.
Les fréquences alimentent le tri. L’index seul n’établit ni l’admissibilité
clinique d’un groupe ni un seuil propre à la maladie. Une absence dans l’index
ne suffit pas à activer PM2. Les données cliniques déjà qualifiées restent prioritaires pour la
classification. L’ancien [index de mesures SNV et REVEL](precalcul-acmg.md)
reste disponible pour les manifestes personnalisés.

Les nouveaux index conservent aussi des annotations VEP pour les SNV PASS.
REVEL est récupéré si le maximum MANE ou canonique correspond à un unique
changement protéique, avec le même gène, le même transcrit NM versionné et
la même substitution que l’annotation de travail. Un score déjà fourni
reste prioritaire. Les anciens index restent lisibles. Leur reconstruction
est nécessaire pour obtenir ces annotations supplémentaires.

Les champs `pvs1_review`, `revel`, `revel_source` et `gnomad_source` complètent
les exports. LOFTEE HC ou LC, ses filtres et ses avertissements sont indiqués
lorsque l’allèle, le gène, le transcrit MANE et la conséquence concordent.
La fiche recherche aussi les autres transcrits MANE du gène et les régions
UniProt potentiellement perdues à partir du stop prématuré, ou avant le
premier ATG en phase en cas de perte du codon initiateur. Pour un décalage
du cadre, la zone avant le nouveau stop peut déjà être altérée. La fiche
abrège à quatre régions, le champ `observations.rescue` du JSON garde la liste.
Ces indices ne démontrent ni un sauvetage fonctionnel, ni le caractère
critique de la région, ni la force de PVS1.

Les colonnes `comparators`, `reviewed_publications` et `varaico` distinguent
les comparateurs du panel à vérifier pour PS1 ou PM5, les publications
revues avec leur statut d’utilisation et les liens bibliographiques.
Pour PS4, vérifier l’indépendance des cas et l’enrichissement. Une mention
dans Varaico ne suffit pas à compter un cas ni à augmenter la force.

### Comparer le classement avec et sans l’index d’exomes

```powershell
.\Tandem.cmd exome D:\cas\essai.vcf.gz --compare-population -o D:\essais\comparaison
```

Cette option en ligne de commande traite deux fois le même VCF local.
Les deux passages utilisent les mêmes options, VEP, extraits du kit et
ressources complémentaires, y compris les scores REVEL et LOFTEE disponibles.
Seules les fréquences des index construits avec `index-population` sont
masquées lors du passage de référence. Fermer les
outils de mise à jour pendant l’essai. Prévoir de la place pour une copie
temporaire du VCF décompressé et les bases de travail.

Les résultats habituels correspondent au passage avec l’index.
`comparaison.tsv` donne les deux rangs par allèle présent dans au moins une
liste principale. Une case vide signale une absence de cette liste.
`population_comparison` dans `bilan.json` mesure les entrées, sorties et
maintiens aux rangs 20, 50 et 100. Une paire compte pour deux allèles de même
rang. `complete` exige les 24 index sans extrait. En l’absence de tout index,
la comparaison s’arrête. Une sortie du Top 50 ne démontre pas un faux positif.

Le fichier agrégé `charge_revue.json` indique, avant et après utilisation
des fréquences, le nombre d’allèles, le nombre retrouvé avec PASS et le
nombre fréquent selon **le même index** aux rangs 20, 50 et 100. Le seuil
est AC/AN ≥ 1 % avec AN ≥ 10 000 dans le groupe maximal ou ≥ 50 000 au
global. Ce comptage ignore les autres sources et les exceptions de tri.
Les allèles sans correspondance ont une fréquence inconnue. Ce fichier ne
contient ni identifiant du proposant, ni coordonnées de variant. Les autres
fichiers du dossier peuvent contenir des données individuelles.

### Fréquences et spécifications des cardiomyopathies

Les profils ci-dessous exigent une correspondance exacte avec la version
ClinGen, la maladie et la transmission autosomique dominante. CMH désigne
MONDO:0005045 et CMD désigne MONDO:0005021.

| Gène | CSpec | Maladie | BS1 fort, FAF minimale |
|---|---|---|---:|
| MYH7 | GN002 v2.0 | CMH, CMD | 0,0001 |
| MYBPC3 | GN095 v1.0 | CMH | 0,0002 |
| TNNI3 | GN098 v1.0 | CMH | 0,0001 |
| TNNT2 | GN099 v1.0 | CMH, CMD | 0,0001 |
| TPM1 | GN100 v1.0 | CMH | 0,0001 |
| ACTC1 | GN101 v1.0 | CMH | 0,0001 |
| MYL2 | GN102 v1.0 | CMH | 0,0001 |
| MYL3 | GN103 v1.0 | CMH | 0,0001 |

BA1 est prioritaire dès 0,001. Les deux critères utilisent la FAF à 95 %
du groupe maximal dans gnomAD, avec PASS et AN du groupe ≥ 10 000 par
prudence. Une fréquence brute ne remplace pas la FAF. La fiche du critère
montre le seuil atteint et la force candidate sans attribuer de point
avant confirmation de comparabilité (`vcep_population_confirmed`).
Vérifier la prévalence dans la population, la plateforme, la représentativité
et les preuves discordantes, notamment avant une conclusion fondée sur BS1.
La validation du profil complet reste nécessaire. Les sources CSpec
versionnées sont indiquées dans le détail des critères.

### Fréquences par indication en 0.18

Les profils partiels demandent un index vérifié pour le
chromosome complet gnomAD exomes 4.1.1 GRCh38. Le moteur vérifie l’allèle,
la référence, le gène, la maladie, la transmission, la version CSpec,
le jeu de règles et son empreinte. Un profil de laboratoire est prioritaire.
L’absence de ligne PASS exige des contrôles supplémentaires. Les données des anciens
index restent utilisables. Il suffit de relancer le benchmark.

AF est AC/AN du groupe maximal. FAF est la fréquence filtrante maximale
à 95 % avec son propre groupe et son propre AN. Les seuils sont des fractions
et les comparaisons portent sur les valeurs non arrondies. Les seuils de
la colonne BA1/BS1 s’appliquent dans cet ordre. BA1 est autonome, BS1 fort.

| Gène | CSpec | MONDO | Mode | BA1 / BS1 | PM2 |
|---|---|---|---|---|---|
| RUNX1 | GN008@3.1 | 0011071 | AD | AF ≥ 0,0015 / ≥ 0,00015 | FAF ≤ 0,00005, en revue |
| PAH | GN006@2.1 | 0009861 | AR | AF ≥ 0,015 / ≥ 0,002 | AF < 0,0002 |
| GAA | GN010@2.0 | 0009290 | AR | AF > 0,01 / > 0,005 | AF < 0,001, modéré |
| ACADVL | GN021@2.2 | 0008723 | AR | AF ≥ 0,007 / ≥ 0,0035 | AF < 0,001 |
| IDUA | GN091@1.2 | 0001586 | AR | FAF > 0,005 / > 0,0025 | AF < 0,00025 |
| HNF1A | GN017@3.1 | 0015967 | AD | FAF ≥ 0,0001 / ≥ 0,000033 | FAF ≤ 0,000003 |
| HNF4A | GN085@4.0 | 0015967 | AD | FAF ≥ 0,0001 / ≥ 0,000033 | FAF ≤ 0,000003 |
| GCK | GN086@3.1 | 0015967 | semi-dominant | FAF ≥ 0,0001 / ≥ 0,00004 | FAF ≤ 0,000003 |
| MYOC | GN019@2.1 | 0005338 | AD | AF ≥ 0,01 / ≥ 0,001 | AF ≤ 0,0001 |
| KCNQ1 | GN112@1.0 | 0100316 | AD | AF ≥ 0,004 / ≥ 0,0004 | AF < 0,00001 |
| SERPINC1 | GN084@1.1 | 0013144 | AD | AF ≥ 0,002 / > 0,0002 | AF < 0,00002 |
| RPE65 | GN120@1.0 | 0100368 | AR | FAF ≥ 0,008 / ≥ 0,0008 | FAF ≤ 0,0002 |
| VHL | GN078@1.1 | 0008667 | AD | FAF ≥ 0,000156 / ≥ 0,0000156 | FAF ≤ 0,00000156 |
| ABCA4 | GN164@1.0 | 0800406 | AR | AF > 0,163 / > 0,0163 | AF totale < 0,0001 |
| SCN1A | GN067@2.0 | 0100135 | AD | AF > 0,0002 / > 0,000004 | AC total ≤ 1 |
| DICER1 | GN024@1.5 | 0100216 | AD | AF > 0,003 / > 0,0003 | AF totale < 0,000005 et couverture |

PM2 est d’appui sauf mention contraire. ABCA4 admet aussi BS1 d’appui
si AF > 0,00163 et ≤ 0,0163. Pour BA1 et BS1, RUNX1, SCN1A et DICER1
exigent AC ≥ 5 dans le groupe. Minimum de 2 000 allèles pour RUNX1,
10 000 pour SCN1A. Pour DICER1, le logiciel limite PM2 observé à un seul
allèle global, faute de détail par sous-population, et contrôle la couverture.
Pour RUNX1 observé, le moteur indique le seuil et la couverture disponible
mais laisse PM2 en revue. Les données de fréquence filtrante manquantes
restent inconnues, même pour VHL. Pour les autres profils,
Tandem impose AN > 2 000 par prudence. Les seuls groupes acceptés sont
afr, amr, eas, nfe et sas. Cette sélection conservatrice et l’utilisation
du maximum fourni par gnomAD ne reconstituent pas chaque sous-population.
Pour HNF1A et GAA le catalogue ne précise pas le mode, Tandem le restreint
respectivement à AD et AR. Toute exception BA1 déclarée ou comparabilité
explicitement refusée bloque les nouvelles cotations de fréquence.

Pour les faux-sens de PAH, GAA, HNF1A, HNF4A et GCK, les tests REVEL
sont dans [les profils](../acmg_snv/data/frequency-specifications.json).
Pour PAH, la plage non spécifiée entre 0,733 et 0,773 reste sans décision
PP3. BP4 requiert aussi une prédiction d’épissage rassurante, par prudence
SpliceAI ≤ 0,1 et strictement < 0,1 pour PAH. Vérifier les effets d’ARN et
l’indépendance des arguments. Une force différente de l’archive est signalée
dans la justification. Un rejet explicite ou une preuve bénigne face à une
classification P/LP du même contexte suspend la proposition avant cotation.
Les classifications restent soumises à la revue VCEP.

### Vérifier PM2 en l’absence de correspondance PASS

Pour **ABCA4, DICER1, MYOC, PAH, RUNX1, SCN1A et VHL**, le kit comprend
un [atlas](../acmg_snv/data/pm2-coverage.json.gz) des segments codants
MANE 1.5 et de dix bases de chaque côté. Le même contrôle s’applique
aux SNV isolés et au traitement par exome. Parmi 26 160 positions,
13 661 respectent les trois conditions techniques suivantes.

- La position appartient aux régions d’appel Broad et UKB, avec au moins
  1 300 000 allèles examinés selon la table gnomAD exomes 4.1.
- Au moins 90 % des exomes atteignent 20× selon les profondeurs 4.0.
- Le VCF des sites exomiques 4.1.1 ne contient aucune ligne à la
  position. Même un autre allèle ou une ligne filtrée bloque la proposition.

Ces seuils de qualité sont des choix conservateurs de Tandem. Les trois
sources proviennent de versions distinctes. Elles documentent la position
dans les exomes publiés et ne démontrent ni une absence dans les génomes
ni une couverture suffisante de chaque population. Vérifier la comparabilité
avec le cas étudié et les zones difficiles à séquencer.

PM2 d’appui (+1) exige aussi le contexte ClinGen exact, une référence
contrôlée et un chromosome complet 4.1.1. Un rejet explicite ou un avis
B/LB sans PM2 retenu dans la même indication suspend la proposition.
La justification indique les mesures. Le compteur PASS reste inchangé.
Aucune fréquence n’est imputée. Les extraits et le témoin sans gnomAD
ne permettent pas d’activer cette branche.

Pour reconstruire l’atlas sur un poste connecté, depuis le dépôt source,
lancer `python -m catalogue.exome.build_coverage`. Le [générateur](../catalogue/exome/build_coverage.py)
lit des plages des fichiers gnomAD publics épinglés et de leurs index
Tabix. Le moteur vérifie l’empreinte SHA-256 du contenu décompressé.
Cette opération est inutile pour le kit distribué.

### Préparer l’épissage

Tandem lit directement les deltas SpliceAI dans INFO/SpliceAI ou VEP CSQ.
Un index externe local est facultatif. Vérifier les
[conditions de SpliceAI et l’accès aux scores](https://github.com/Illumina/SpliceAI)
pour le projet avant utilisation. Le logiciel ne fournit pas ces données.
Sur le poste de préparation, réunir les VCF de scores autorisés, avec GRCh38
déclaré dans l’en-tête et une entrée par couple allèle–gène.

```powershell
.\Tandem.cmd index-splice D:\sources\snv.vcf.gz D:\sources\indel.vcf.gz
```

L’import remplace `splice.sqlite` par l’ensemble fourni. Rassembler toutes
les sources à conserver dans une même commande. Le format INFO attendu est
`SpliceAI=ALT|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL`.
Les quatre deltas sont requis pour ce format. Les sources sont appariées à
l’allèle et au gène. Les scores déjà annotés ont priorité, puis viennent
INFO/SpliceAI du cas et l’index. Pour le donneur +2T>C, c’est DS_DL qui
renseigne la perte du donneur, même si une autre composante est plus élevée.

### Épissage canonique en 0.20

Le ZIP contient les mesures de 1 812 SNV GRCh38 sur 11 transcrits MANE
Select. Les trois substitutions possibles en +1, +2, −1 et −2 de chaque
intron sont couvertes, y compris les jonctions pour lesquelles aucun
point n’est automatique. Les autres gènes et les variants non canoniques
restent hors de cette extension. Aucune installation supplémentaire
n’est nécessaire.

Exemple à saisir hors connexion dans Tandem, `12-102852814-C-T` (PAH).
Dans l’indication GN006@2.1, le variant correspond à
`NM_000277.3:c.842+1G>A`. La perte minimale du donneur vaut 0,959 et le
gain maximal voisin 0,009. Si l’exon 7 est sauté, le cadre change, un arrêt
apparaît au codon 295 et le NMD est prédit. Tandem propose PVS1 très fort
(8 points) pour revue. Vérifier le produit ARN, les autres transcrits et
la possibilité de sauvetage avant toute conclusion clinique.

**Comment lire la proposition**

1. Le profil de perte de fonction, l’indication, la transmission et le
   transcrit versionné doivent correspondre. La projection MANE locale
   vérifie la référence et le motif GT ou AG sur le bon brin. Les
   substitutions +2T>C, les donneurs GC dont celui de l’intron 8
   d’ACADVL et les projections incompatibles restent en revue.
2. Pour les sept nouveaux profils ci-dessous, le filtre expérimental
   demande une probabilité moyenne du site natif ≥ 0,80 avant et ≤ 0,20
   après substitution. Chacun des cinq modèles doit prédire une perte
   ≥ 0,80 au site attendu et aucun gain ≥ 0,20 dans les 50 bases de
   chaque côté. Ces seuils internes ne sont pas des recommandations
   ClinGen. Un gain évoque un site concurrent sans prouver un sauvetage.
3. Si SpliceAI est fourni, les quatre deltas AG, AL, DG et DL doivent
   être complets, avec perte du bon type de site ≥ 0,80 et gains < 0,20.
   Les scores VEP sont conservés séparément. La donnée OpenSpliceAI
   n’alimente ni PP3 ni BP4. Elle ne démontre ni un saut d’exon ni
   l’absence d’un site cryptique plus éloigné.
4. Tandem simule le retrait de l’exon interne adjacent, entièrement
   codant, en préservant les extrémités de la séquence codante. Il
   recalcule les jonctions et recherche le premier arrêt en cas de
   décalage. La force dépend de la conséquence projetée et du profil.
   Les branches absentes du tableau restent à examiner.

| Profil CSpec | Saut d’exon hypothétique retenu pour PVS1 |
|---|---|
| PAH GN006@2.1 | Très fort si décalage et NMD prédit. Fort en phase pour les exons 9 et 10. |
| IDUA GN091@1.2 et ACADVL GN021@2.2 | Très fort si décalage, arrêt prématuré et NMD prédit. |
| GAA GN010@2.0 | Décalage avec arrêt avant le codon 916 très fort, après 916 modéré si échappement, borne en revue. En phase, exons 8, 10 et 18 très fort, 6 et 9 fort, 17 et 19 modéré si perte < 10 %. |
| HNF1A GN017@3.1 | Très fort si décalage pour les exons 2 à 6, 8 et 9, ou perte en phase > 10 % en exon 7. |
| HNF4A GN085@4.0 | Très fort si décalage en exon 2, 3, 4 ou 6. Fort si perte en phase > 10 % en exon 5, 7, 8 ou 9. |
| GCK GN086@3.1 | Très fort si décalage en exon 2, 3, 6 ou 7, ou perte en phase < 10 % pour les exons 4 et 5 (site de liaison) ou > 10 % pour 8 et 9. |

L’atlas informe aussi la revue de GAMT, ITGA2B et ITGB3. Aucune force
supplémentaire n’est attribuée dans ces trois profils. Pour GAMT, examiner
notamment les sites de secours à ±20 nt avec SpliceAI selon GN026.
RPE65 conserve sa règle GN120 décrite ci-dessous, indépendante de
l’atlas. Les pertes d’initiateur bénéficient par ailleurs des branches
HNF1A et IDUA (très fort) et GAMT (modéré).

Dans le JSON, `splice_prediction` du critère PVS1 conserve le modèle,
le transcrit, les probabilités moyennes, la perte minimale au site natif,
le gain maximal, les quatre deltas et le motif de décision. En cas de
désaccord avec un avis expert du même contexte, la proposition suspendue
reste visible sans ses points. Un indice de tri exploratoire peut rester
visible pour un saut incertain. Il est séparé du score ACMG.

[Construction et provenance](../catalogue/exome/epissage.md) ·
[Mesures et limites](../catalogue/benchmark/audit-0.20.md)

### PVS1 et dégradation de l’ARN en 0.19

Pour chaque arrêt prématuré, lire la justification du critère et la colonne
`pvs1_review` du TSV. Tandem mesure la distance entre le début du nouveau
codon stop et la dernière jonction du transcrit épissé. Pour les petits
indels, il reconstruit les jonctions après modification de la séquence.

- Dans le dernier exon ou les 50 nucléotides avant la dernière jonction,
  un échappement à la dégradation de l’ARN (NMD) est prédit.
- De 51 à 55 nucléotides, le calcul général reste indéterminé. Un codon
  réparti sur deux exons reste également en revue.
- Plus en amont, Tandem signale les arrêts dans les 200 premiers
  nucléotides codants et les exons de plus de 400 nucléotides. Ces
  précautions logicielles laissent la possibilité d’une réinitiation
  ou d’un échappement. Ailleurs, le modèle prédit le NMD.

Un seuil explicite du panel peut fixer la force indépendamment du NMD.
Les forces très forte, forte, modérée et d’appui valent respectivement
8, 4, 2 et 1 points. Les règles ci-dessous concernent les **SNV**
avec conséquence concordante, dans l’indication précise des
[profils versionnés](../acmg_snv/data/mechanisms.json). La colonne MONDO
donne le suffixe de l’identifiant. Les règles restent partielles.

| Gène | CSpec | MONDO et transmission | Branche implémentée |
|---|---|---|---|
| GAA | GN010@2.0 | 0009290 AR | Arrêt avant le codon 916 très fort. Après 916, modéré si échappement prédit. Codon 916 en revue. Perte de l’initiateur forte. |
| HNF1A | GN017@3.1 | 0015967 AD | Non-sens avant c.1768 très fort, de c.1769 à c.1803 fort, puis d’appui. Limite c.1768 en revue. |
| HNF4A | GN085@4.0 | 0015967 AD | Arrêt jusqu’au codon 419 très fort, puis d’appui. Perte de l’initiateur forte. |
| GCK | GN086@3.1 | 0015967 semi-dominant | Non-sens avec NMD prédit ou en exon 10 très fort. Perte de l’initiateur d’appui. |
| RPE65 | GN120@1.0 | 0100368 AR | Codons 2 à 528 très fort, 529 à 533 fort. Perte de l’initiateur forte. Atteinte canonique admissible très forte. |
| GAMT | GN026@2.0 | 0012999 AR | Avec NMD prédit très fort. Si échappement prédit, perte > 10 % forte, < 10 % modérée. |
| ACADVL | GN021@2.2 | 0008723 AR | Avec NMD prédit très fort. Perte de l’initiateur forte. |
| ITGA2B et ITGB3 | GN011@2.1 | 0100326 AR | Non-sens avec NMD prédit très fort, uniquement dans la thrombasthénie de Glanzmann. |
| IL2RG | GN129@2.2 | 0010315 XL | Non-sens avec NMD prédit très fort. |
| ADA | GN114@2.2 | 0007064 AR | Non-sens avec NMD prédit très fort. |
| DCLRE1C | GN116@2.2 | 0011225 AR | Non-sens avec NMD prédit très fort. |
| DICER1 | GN024@1.5 | 0100216 AD | Non-sens avec NMD prédit avant Pro1850 très fort. |

Pour GAA, HNF1A, GAMT, ITGA2B et ITGB3, le champ de transmission
du catalogue CSpec est vide. Tandem limite chaque règle au mode indiqué
ci-dessus. Pour HNF4A et GCK, les séquences codantes des versions citées
et des versions embarquées ont été comparées à RefSeq. Les empreintes
figurent dans l’[audit](../catalogue/benchmark/audit-0.19.md).

Pour RPE65, Tandem vérifie le motif GT ou AG de référence sur le brin
du transcrit et la position intronique ±1 ou ±2. Le changement +2T>C
reste en revue. Si SpliceAI est fourni, la perte du site concerné doit
atteindre 0,2. Un maximum isolé ne suffit pas. Le saut de l’exon demeure
une hypothèse. Les nouveaux profils de la 0.20 sont détaillés
dans la section précédente.

Un signal d’épissage concurrent pour un non-sens, une réserve LOFTEE,
un transcrit de secours fonctionnel signalé ou une discordance avec
l’expertise du même contexte demandent une revue. Une proposition
suspendue reste visible sans point ni bonus PVS1. Les résultats restent
provisoires et ne remplacent pas la validation du laboratoire.

### Examiner PVS1 et les variants courts

Pour les décalages de cadre et les MNV avec arrêt prématuré projetables,
Tandem reconstruit le transcrit modifié, recherche le premier codon stop,
ajuste les positions des jonctions et évalue la dégradation de l’ARN (NMD).
Le rapport donne le numéro d’exon, le début du stop, la distance à la
dernière jonction et, si calculable, la fraction de longueur perdue. Cette
fraction ne quantifie pas la fonction d’une protéine décalée. La géométrie
peut rester indéterminée, par exemple si le nouveau stop est introuvable.

Pour une atteinte des deux bases canoniques, le saut d’exon est un scénario
à vérifier avec les sites cryptiques et les données ARN. Les alternatives
d’initiation, le sauvetage et la pertinence du transcrit doivent être revus.
Un mécanisme de gain de fonction ou dominant négatif identifié écarte le
bonus de perte de fonction. Une discordance de conséquence MANE/VEP sur le
même transcrit versionné d’un indel ou MNV déclenche une alerte et suspend
ce bonus. Ces propositions ne constituent pas une attribution clinique de
PVS1. Le tri d’un indel ou MNV reste exploratoire.

[FASTA, VEP hors ligne et prédictions](variant-seul-hors-ligne.md).
Vérifier les conditions de chaque fournisseur, dont
[HPO](https://hpo.jax.org/app/license), [NCBI](https://www.ncbi.nlm.nih.gov/home/about/policies/)
et [gnomAD](https://gnomad.broadinstitute.org/terms). Une activité de recherche
hospitalière ne vaut pas autorisation générale pour tout usage.

## Analyser hors ligne

Double-cliquer sur `Tandem.cmd`, puis choisir **Analyser un exome**.
Le navigateur communique avec le serveur Python sur 127.0.0.1. La page accepte
un VCF ou VCF.gz de 2 Gio au plus. Sélectionner le proposant si plusieurs
échantillons sont présents. Les autres paramètres sont facultatifs.
Le serveur conserve le dernier cas dans le dossier temporaire du système,
jusqu’à son remplacement ou à la fermeture normale du serveur. Fermer le
serveur après la revue. Protéger ce dossier et les exports comme le VCF.

Le menu propose les rangs 1 à 20, puis 21 à 50, la liste principale complète,
les gènes secondaires choisis explicitement, la recherche sans indication,
les cas à vérifier techniquement et les classes B/LB. Les rangs sont propres à
chaque liste. Si la liste principale est vide, la page affiche toutes les
listes. **Examiner** donne les hypothèses, les autres indications, les alertes
et les critères disponibles. L’export TSV suit le filtre sur toutes les pages.

### Automatiser les analyses

```powershell
.\Tandem.cmd exome D:\cas\proposant.vcf.gz -o D:\resultats\cas01
.\Tandem.cmd exome D:\cas\famille.vcf.gz --sample ENFANT --ped D:\cas\famille.ped --hpo HP:0001250,HP:0004322 --panel SCN1A,SCN2A -o D:\resultats\cas02
```

Le PED comporte les six colonnes habituelles. Seuls les identifiants du
proposant et des parents servent à retrouver les génotypes. On peut aussi
donner `--father` et `--mother`. Les deux parents doivent être génotypés pour
proposer une origine. L’âge, le sexe et les termes HPO négatifs ne sont pas
interprétés dans cette version. `--secondary` reçoit les symboles séparés par
des virgules. Le panel donne un léger bonus sans exclure les autres gènes.

Sur Linux, utiliser `./tandem`. Depuis les sources, utiliser
`python -m acmg_snv`. Le dossier de ressources par défaut est
`~/.tandem/ressources` sur Linux. La variable `TANDEM_EXOME_DATA` permet
de le changer pour l’application et les commandes. L’option `--directory`
le change pour une seule commande. Aucun téléchargement à l’analyse.

| Sortie | Contenu |
|---|---|
| `revue.tsv` | Premières hypothèses principales, 20 puis 30 par défaut, réglables par `--top` et `--extra` |
| `faux_sens.tsv` | Jusqu’à dix faux-sens hors de la revue principale, avec justification |
| `complet.tsv` | Toutes les listes, une ligne par allèle ou paire et par catégorie, meilleure indication affichée |
| `criteres.jsonl.gz` | Détail individuel par allèle, gène, maladie et transmission, y compris les autres indications |
| `paires_ar.tsv` | Combinaisons récessives admissibles et discordances de phase, même si une autre hypothèse occupe la ligne principale |
| `bilan.json` | Effectifs, génotypes ignorés, qualité, présence des index et empreintes ClinVar/HPO |

### Formats et limites

- Normaliser et aligner à gauche les allèles GRCh38 en amont. L’appariement
  se fait sur CHROM, POS, REF et ALT. Un en-tête GRCh37 déclaré est rejeté.
  Un REF incompatible avec une séquence disponible interrompt l’analyse.
- Le lecteur décompose les ALT et garde ceux portés par le proposant.
  Sans échantillon, tous les ALT sont examinés. Avec échantillon, les ALT
  absents du GT et les GT entièrement manquants sont comptés et ignorés.
  Il n’y a pas de recherche de mosaïcisme dans les lectures d’un GT 0/0.
- Le GT consolidé fait foi. Les champs suffixés par `_GT`, FILTER, DP, GQ
  et AD signalent les discordances, la qualité faible et les fractions basses.
  Seuils réglables par `--min-dp 10 --min-gq 20 --mosaic 0.20`. Une valeur
  absente reste inconnue. Une alerte n’élimine pas le variant.
- Les SNV nucléaires utilisent le moteur existant et les profils disponibles.
  Un VEP INFO/CSQ peut compléter l’annotation. Inclure ALLELE_NUM pour les
  multi-alléliques, SYMBOL, MANE_SELECT, Feature, Consequence et les HGVS.
  La couverture des règles GCEP/VCEP et ACGS reste partielle.
- MNV jusqu’à 50 bases et indels courts jusqu’à 50 bases hors ancre sont
  exploratoires. La projection native exige une séquence codante complète et
  une édition dans un exon. Les modifications de longueur aux bornes sont
  laissées à VEP. Aucun score ACMG clinique n’est calculé pour ces types.
  Les variants symboliques, structuraux ou non projetés restent à vérifier.
  Un intron profond peut être localisé sans contrôle du REF.

### Base interne facultative

Créer `D:\Tandem\ressources\interne.tsv` en UTF-8 avec des tabulations,
un allèle normalisé par ligne et une fréquence de 0 à 1. Les champs
`af` et `class` peuvent être vides. Les classes reconnues pour le tri incluent
P, LP, B et LB. Exemple fictif de format.

```text
allele	af	class
1-123-A-G	0.002	VUS
```

Cocher la case correspondante ou fournir `--internal D:\Tandem\ressources\interne.tsv`.
Le fichier reste inutilisé par défaut. Les observations consultées sont
présentes dans le détail exporté. Ne jamais déposer cette base sur GitHub.

## Lire les points

Le score ACMG, la classe provisoire et la classe retenue sont distincts.
Le tri part du score ACMG disponible (zéro pour le calcul du rang si absent)
et ajoute les poids expérimentaux affichés dans `weights`. Aucun poids de
tri ne valide un critère. La classe d’un allèle ne démontre pas à elle seule
qu’il explique le phénotype, notamment en transmission récessive.

| Indice de tri | Poids expérimental |
|---|---|
| Conséquence compatible avec perte de fonction, PVS1 non retenu | +3 si NMD prédit avec LOF et validité au moins modérée, +2 si effet indéterminé dans ce contexte, +1 pour les autres pistes admissibles, zéro si exclusion |
| Longueur, comparateur, signal régional, SpliceAI ≥ 0,2 ou AlphaMissense ≥ 0,792 | Jusqu’à +1 par signal admissible, sous les exclusions du moteur de tri |
| Parents sans ALT appelé avec DP et GQ suffisants dans le trio | +2, de novo à confirmer |
| HPO au niveau du gène | +0,5 exact ou +0,25 indirect, meilleur seul, sans PP4 automatique ni pénalité pour absence |
| Panel sélectionné, homozygote AR hors conséquence purement synonyme | +1 chacun |
| Paire AR candidate | +1 de base, +1 si trans compatible ou deux ALT du même GT |
| Assertions concordantes ClinVar ou internes pour un score nul ou absent | +2 si P/LP, −3 si B/LB, zéro si conflit |
| Fréquent sans signal positif de classe ou score | −4 si dbSNP commun, fréquence interne ≥ 1 % ou AC/AN ≥ 1 % avec PASS et AN ≥ 10 000 dans le groupe ou ≥ 50 000 au global |
| FAF95 si la pénalité de −4 ne s’applique pas | AD ou XLD ≥ 0,1 % donne −1, AR ou XLR ≥ 0,5 % donne −0,5 |
| Au moins une alerte qualité | −2 au total |

Une paire exige la même indication AR, le même chromosome et le même
transcrit renseigné, deux allèles hétérozygotes sans alerte et une priorité
individuelle positive ou nulle avant le seul ajustement FAF_AR de −0,5.
Un synonyme pur exige un signal SpliceAI
applicable ≥ 0,2 sans conflit de projection. À position identique, les deux
ALT doivent provenir du même GT sur la même ligne VCF. Le cis ne forme
aucune paire. Une contradiction entre le bloc PS et les origines parentales
est signalée sans bonus dans le détail et dans `paires_ar.tsv`.

Le bouton **Exporter toutes les paires AR** et `paires_ar.tsv` donnent une
liste complémentaire sur tout le dossier, indépendamment des filtres de la
page. Le champ `pair_rank` privilégie successivement le nombre d’allèles
avec indice individuel, la phase compatible, la plus faible puis la plus
élevée des deux priorités et la somme des départages. Les lignes discordantes
sont placées à la fin sans rang. Une même paire peut concerner plusieurs
maladies. Examiner d’abord dix lignes supplémentaires est une option de
recherche. Ce tri ne modifie ni le rang principal ni PM3.

Un indice individuel correspond à un score ACMG positif ou à un poids de tri
positif pour PVS1, PM4, PM1, PP3, PM5, PS1 ou une assertion concordante.
Les bonus HPO et panel ne constituent pas un tel indice. À priorité égale
entre paires de la même indication, le tri préfère une phase compatible
avec une configuration en trans, puis le plus grand nombre d’allèles
avec indice individuel. Ce départage ne modifie pas les points de tri. Le bonus de paire
s’ajoute une seule fois à la meilleure priorité. Il ne valide pas PM3.
Seule la meilleure combinaison par groupe contribue au rang, sous réserve
de dédoublonnage des allèles. Ouvrir « Paires récessives à vérifier » dans le
détail pour voir les autres combinaisons possibles d’un allèle. Les bonus
des alternatives restent indicatifs et ne s’additionnent pas.

À égalité, le tri considère la conséquence, la prédiction de faux-sens et
l’indice régional, puis les points ACMG et un ordre stable par allèle.
L’absence dans une ressource n’accorde aucun point de rareté. Une mention
Varaico seule n’établit ni cas indépendant, ni ségrégation, ni effet fonctionnel.

### Interpréter les nouveaux éléments du tri

La pénalité de fréquence la plus élevée prévaut. La variante de tri par
transmission exige un site PASS de gnomAD exomes v4.1 ou v4.1.1 avec une FAF95
maximale et un AN ≥ 10 000 **dans le groupe de cette FAF**. Le groupe de
l’AF brute maximale peut être différent. Lire `frequency_note` et `weights`.
Ces seuils expérimentaux n’attribuent ni BA1, ni BS1, ni PM2. Aucun poids
FAF spécifique ne s’applique à une transmission indéterminée.

Les deux pénalités sont désactivées en cas de score ACMG positif, de critère
pathogène appliqué, de BA1 ou BS1 déjà appliqué, d’exception BA1 ou de
surdité enregistrée, de pénétrance explicitement non élevée ou d’assertion
P/LP reconnue, même discordante. Vérifier les exceptions propres au gène.

Pour les faux-sens, l’outil vérifie le transcrit MANE et le résidu de
référence et écarte les conflits de projection. À priorité égale, un
départage de 0,125 est possible dans les situations suivantes.

- Segment gnomAD RMC unique avec rapport observé/attendu ≤ 0,4 et p ≤ 0,001.
- Site UniProt limité à un résidu (`ACT_SITE`, `BINDING`, `SITE`).
- Site ou région UniProt (y compris `DOMAIN`, `DNA_BIND`, `ZN_FING`) et
  mécanisme gain de fonction ou dominant négatif pour une association
  gène–maladie forte ou définitive.

Ce départage ne modifie ni la priorité ni PM1. Il ne se cumule pas avec
un départage régional existant, un PM1 non applicable ou un critère PM1,
PM5, PP2, BP1, BP4 ou PVS1 appliqué. Les exports indiquent `missense_tie`,
`missense_reason`, `rmc_oe`, `rmc_p` et `uniprot_regions`. Une observation
peut être visible sans modifier le rang.

### Revoir les faux-sens hors Top 50

Dans la vue Exome, choisir **Faux-sens hors Top 50 · 10 maximum** puis
ouvrir le détail d’une ligne ou exporter la sélection. En ligne de commande,
lire `faux_sens.tsv` après `revue.tsv`. Le seuil d’exclusion est la somme de
`--top` et `--extra` (50 par défaut). Les deux allèles d’une paire déjà
présente sont exclus. Chaque allèle supplémentaire apparaît une seule fois.
Les champs `review_reason`, `alphamissense`, `revel` et `cadd_phred`
facilitent la vérification. La liste ne modifie aucun rang principal,
critère ou point ACMG.

Seules les hypothèses principales de priorité positive ou nulle sont
candidates. Le filtre écarte les alertes qualité, les conflits de projection,
les pénalités de fréquence ou d’assertion et les hypothèses où BP4, BS3,
BA1, BS1, BP1 ou PVS1 est appliqué. Un PS3 appliqué est prioritaire.
Les seuils exploratoires suivants ordonnent ensuite les candidats selon
le premier niveau satisfait. Les scores ne s’additionnent pas.

| Niveau de tri | Condition |
|---|---|
| 3 | AlphaMissense ≥ 0,792 ou REVEL ≥ 0,773 |
| 2 | AlphaMissense ≥ 0,564 ou REVEL ≥ 0,644 |
| 1 | Indice régional décrit ci-dessus et (AlphaMissense > 0,34 ou REVEL > 0,29) |

Sans niveau atteint, seul PS3 permet l’inclusion. Un désaccord marqué
annule le niveau prédictif si AlphaMissense ≥ 0,564 et REVEL ≤ 0,29, ou
si REVEL ≥ 0,644 et AlphaMissense ≤ 0,169. À niveau égal, l’indice régional,
la priorité individuelle puis le score prédictif maximal départagent les
candidats. La valeur AlphaMissense fournie prime sur l’index, y compris
zéro. Un prédicteur explicitement inapplicable est ignoré pour ce tri.

[Résultats et comparaison à budget égal](../catalogue/exome/calibration-0.13.0.md).

### Examiner les propositions PP3 des panels ClinGen

Les seize profils partiels de la version 0.11 utilisent REVEL pour les
faux-sens. Fournir `REVEL` ou `REVEL_score` dans les annotations VEP, ou
`revel` dans l’annotation Tandem. Le moteur vérifie l’unicité du guide exact,
le gène, la maladie MONDO, la transmission, la version et l’empreinte CSpec.
Il conserve un PP3 déjà évalué, écarte les conflits de projection, un
`revel_applicable` faux et les situations avec PVS1 ou BP4 appliqué.
Il ne déduit aucun BP4 de ces plages. Vérifier le contexte et les exclusions
du panel avant validation. Les recommandations complètes de chaque panel
ne sont pas automatisées.

| Gène | PP3 d’appui | Modéré | Fort |
|---|---|---|---|
| OTC | ≥ 0,644 et < 0,773 | ≥ 0,773 et < 0,932 | ≥ 0,932 |
| CYP1B1 | 0,644–0,772 | 0,773–0,931 | ≥ 0,932 |
| PAX6 | 0,700–0,899 | ≥ 0,900 | — |
| RPE65, GUCY2D | 0,644–0,773 | ≥ 0,774 | — |
| ACVRL1, ENG | ≥ 0,644 | — | — |
| ABCD1 | > 0,85 | — | — |
| GALT, DYSF, SGCA, SGCB, SGCG, SGCD, ANO5, CAPN3 | ≥ 0,70 | — | — |

Aucun arrondi pour combler les intervalles entre bornes.
[Versions, périmètres et liens vers les sources ClinGen](../acmg_snv/data/missense-specifications.json).

### Vérifier les 21 profils supplémentaires de la version 0.13

Ces profils partiels concernent les substitutions annotées exactement
`missense_variant` dans le périmètre CSpec indiqué dans le fichier lié
ci-dessus. Les mêmes contrôles de périmètre s’appliquent. Un résultat
d’ARN confirmé, un conflit de projection ou un PVS1, PP3 ou BP4 appliqué
bloquent cette étape. Un seul critère prédictif est retenu. La proposition
reste à vérifier avec la spécification complète du panel.

Dans le tableau, R désigne REVEL, A AlphaMissense, C CADD PHRED et S le
maximum des deltas SpliceAI. Les intervalles indiqués incluent leurs bornes.
Une case vide de mesure ne remplit aucune condition.

| Gène | PP3 d’appui | PP3 modéré | PP3 fort |
|---|---|---|---|
| MYBPC3, TNNI3, TPM1, ACTC1, MYL2, MYL3, MRAS | R ≥ 0,70 | — | — |
| RUNX1 | R ≥ 0,88 ou S ≥ 0,38 | — | — |
| MYOC | R 0,644–0,772 | R 0,773–0,931 | R ≥ 0,932 |
| ACADVL, SLC6A8 | R > 0,75 | — | — |
| DICER1 | R ≥ 0,75 | — | — |
| GATM, IDUA | R 0,644–0,773 | R > 0,773 | — |
| ABCA4 | R 0,644–0,772 | R > 0,772 | — |
| HBB, HBA2 | R > 0,80 ou S > 0,30 | — | — |
| CTLA4, PIK3CD | R ≥ 0,644 et C ≥ 25,3 | — | — |
| PIK3R1 | R ≥ 0,644 et C ≥ 26 | — | — |
| BMPR2 | Au moins deux parmi R ≥ 0,644, A ≥ 0,792 et C ≥ 25,3 | — | — |

Trois profils proposent aussi BP4. Tandem exige par prudence une mesure
SpliceAI basse sans effet d’épissage prédit. Avec VEP, les quatre deltas
doivent être disponibles. L’absence de score laisse BP4 en attente.

| Gène | Condition d’épissage | BP4 d’appui | BP4 modéré | BP4 fort |
|---|---|---|---|---|
| RUNX1 | S ≤ 0,20 | R < 0,50 | — | — |
| MYOC | S ≤ 0,10 | R 0,184–0,290 | R 0,017–0,183 | R ≤ 0,016 |
| BMPR2 | S ≤ 0,10 | Deux parmi R ≤ 0,29, A ≤ 0,169 et C ≤ 22,7 | — | — |

Fournir le champ VEP `CADD_PHRED` (échelle PHRED de 0 à 99) ou
`cadd_phred` dans l’annotation Tandem. Le score brut CADD est ignoré.
Pour BMPR2, l’analyse d’exome peut compléter une mesure AlphaMissense
absente à partir de l’index local après vérification de la correspondance
protéique. Le kit ne distribue pas les données CADD.

### Examiner les profils de la version 0.14

Les [12 profils](../acmg_snv/data/mechanisms.json) couvrent 11 gènes.
Chaque ligne fixe le transcrit MANE, la maladie MONDO, la transmission,
la version, le jeu de règles, le lien et l’empreinte du guide ClinGen.
Le moteur exige un guide exact unique. En présence d’un mécanisme
discordant, il conserve la saisie et signale le conflit. Une règle de
panel ne vaut que pour son indication et ne valide pas les autres maladies
du gène. La classification reste soumise à revue.

Le champ `mechanism_note` des exports donne le mécanisme de l’hypothèse
affichée et sa provenance. `panel_review` résume les indications couvertes
pour cet allèle, y compris une éventuelle cotation suspendue. Dans le
navigateur, déplier **Autres indications** pour voir les autres hypothèses.
Pour une paire, examiner aussi le partenaire. Le fichier `criteres.jsonl.gz`
contient chaque hypothèse dans son contexte.

| Gènes | Mécanisme et périmètre |
|---|---|
| MYBPC3, BMPR2, CTLA4 | Perte de fonction, AD |
| PAH, IDUA, GUCY2D | Perte de fonction, AR |
| OTC | Perte de fonction, liée à l’X |
| KCNQ1 | Perte de fonction, profils AD et AR de GN112 |
| MRAS, PPP1CB, RRAS2 | Gain de fonction dans les RASopathies AD couvertes par les guides BP1 |

Ces profils documentent un mécanisme reconnu dans l’indication. Ils ne
démontrent pas l’effet d’un allèle donné. Pour les règles suivantes,
Tandem recalcule la conséquence du SNV depuis GRCh38 sur le transcrit
versionné. Une projection discordante, un effet d’épissage prédit ou
un élément de sauvetage incompatible empêchent la cotation automatique
des nouvelles branches PVS1 et PM1.

#### PVS1

| Gène | Force proposée sur le transcrit du profil |
|---|---|
| PAH | Arrêt avant c.1285 très fort, après c.1285 fort. La position c.1285 reste à revoir. Perte de l’initiateur forte. |
| OTC | Non-sens à partir de c.1033 fort. En amont, consulter l’arbre OTC. |
| IDUA | Arrêt avec NMD prédit jusqu’à c.1778 très fort, échappement prédit au-delà modéré. Une géométrie incertaine reste à vérifier. |
| CTLA4 | Arrêt aux codons 2–182 très fort, 183–201 fort, 202–223 modéré. Perte de l’initiateur modérée. |
| KCNQ1 | Arrêt aux codons 2–581 très fort, 582–620 modéré, 621–676 d’appui. |
| GUCY2D | Arrêt aux codons 2–1068 ou perte de l’initiateur très forts, 1069–1103 fort. |

Les décalages de cadre et sauts d’exon hypothétiques restent des pistes
de revue. Un PVS1 ainsi proposé est suspendu en cas de PS3, PP3 ou PM4
déjà retenu. Le contrôle des discordances concerne aussi les autres
nouvelles règles ci-dessous. Si les archives du même allèle, gène,
indication et mode déclarent le critère non rempli ou proposent une force
différente, Tandem garde `proposed_strength` et le lien, sans attribuer
les points. L’avis archivé n’est jamais repris comme preuve autonome.
Exemple avec `4-1002117-C-T` dans IDUA, pour lequel l’étude ARN
[PMID 8328452](https://pubmed.ncbi.nlm.nih.gov/8328452/) est à revoir.

#### PS1 et PM5

Les observations ClinVar P/LP du même résidu sont recherchées dans
l’atlas embarqué. Il faut une même maladie MONDO, le même transcrit et
des projections vérifiées. Tandem exclut l’allèle lui-même. Une substitution
protéique identique oriente vers PS1, une autre vers PM5. Ces pistes
ClinVar sont signalées sans point ni bonus. Les comparateurs ClinGen
déjà présents restent identifiés par leurs liens.

Pour **IDUA, BMPR2, OTC et GUCY2D**, une cotation nécessite aussi un
comparateur expert indépendant documenté dans `comparators` et l’exclusion
d’un effet d’épissage pour les deux allèles. Utiliser les champs du
[manuel](manuel-annotation-contexte.md) avec `inheritance` identique au
profil. OTC et GUCY2D exigent aussi `specification` égale à `GN156@1.0`
ou `GN167@1.0` respectivement. Pour PM5 dans GUCY2D, cette automatisation
se limite aux deux SpliceAI applicables inférieurs à 0,10. Le comparateur
P donne PS1 fort ou PM5 modéré. Un LP donne PS1 modéré ou PM5 d’appui.
PS1 est prioritaire et ces deux codes ne se cumulent pas.

#### PM1

Les [résidus et bornes](../acmg_snv/exome_specific.py) proviennent des
guides épinglés. PM1 est modéré pour les résidus ciblés dans IDUA, OTC,
PAH et GUCY2D. Dans GUCY2D, les autres résidus 873–951 donnent un appui.
Dans KCNQ1, les positions 300–320 nécessitent aussi PM2 retenu.
Dans PAH, il faut exclure PP3 fort, notamment avec REVEL inférieur à
0,932. Si REVEL manque et PP3 reste inconnu, la proposition attend la revue.
L’effet régional n’est pas cumulé automatiquement avec PM5, PP2 ou PVS1.

#### Comparaisons entre isoformes

`window_note` signale une correspondance exploratoire AlphaMissense
sur une séquence identique de 17 résidus, unique dans chacune des deux
protéines du même gène. Le changement d’acides aminés et l’allèle
génomique doivent correspondre. Cette information ne modifie ni PP3,
ni BP4, ni le classement. Les index AlphaMissense existants restent
utilisables. [Résultats et limites](../catalogue/exome/calibration-0.14.0.md).

### Comparaison sur SSD

Le kit Windows SSD contient les cinq séries publiques et les sorties
GeneBe figées. Il utilise le Python fourni. Fermer Tandem et extraire le
ZIP dans un dossier accessible en écriture. Conserver les VCF de sites
dans `D:\Gnomad.exomes.v4.1.1`. Les fichiers sources restent en lecture seule.

#### Si les 24 index sont déjà prêts

1. Vérifier les [conditions AlphaMissense](https://github.com/google-deepmind/alphamissense)
   pour la recherche non commerciale. Sur le poste connecté, lancer une fois
   `Installer-ressources.cmd`. Compter environ 866 Mo de sources, plus 1,4 Go
   d’index. Prévoir 4 Go disponibles pour la construction. Le kit n’embarque
   aucune de ces trois sources et ne transmet aucun variant.
2. Hors connexion, lancer `Comparer-indexes.cmd`. Il contrôle les 24 index
   gnomAD existants dans `D:\Tandem\ressources` sans relire les VCF.
3. Ouvrir `D:\Tandem\bench-020\bilan.html`. Le lanceur affiche le chemin
   utilisé si le dossier existait déjà. L’ancienne analyse est conservée.

`Installer-ressources.cmd` lance `setup-ssd`. Le cache se trouve dans
`D:\Tandem\sources` par défaut. Les téléchargements sont limités à 1 Go
par lancement. Un fichier déjà fourni est réutilisé. Pour une préparation
sans réseau ou si ce plafond est dépassé, fournir les trois fichiers
[ClinVar](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz),
[HPO](https://purl.obolibrary.org/obo/hp/hpoa/genes_to_phenotype.txt)
et [AlphaMissense](https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz)
sous leurs noms d’origine dans le cache, puis lancer la commande suivante.

```powershell
.\Tandem.cmd setup-ssd --offline --sources D:\Tandem\sources
```

La commande vérifie l’empreinte AlphaMissense. ClinVar et HPO évoluent.
Leur format est vérifié lors de l’import, leurs empreintes sont enregistrées.
Les index déjà présents sont ouverts et conservés. Pour les remplacer,
utiliser les commandes séparées `setup-exome` ou `index-alpha`. La similarité
par ancêtres HPO reste facultative et demande `index-hpo`.

#### Première indexation gnomAD

1. Lancer `Verifier-SSD.cmd`. Le contrôle vérifie le kit, les empreintes des
   cohortes et des réponses GeneBe, les noms et la taille des 24 VCF.
2. Lancer `Comparer-SSD.cmd`. Le premier passage vérifie les MD5 et construit
   les index dans `D:\Tandem\ressources`. Une interruption de l’import permet
   une reprise par chromosome. Garder le SSD branché et éviter la mise en
   veille pendant les calculs.
3. Ouvrir `D:\Tandem\bench-020\bilan.html`. Si le dossier existe déjà, le
   lanceur ajoute un suffixe et affiche le nouveau chemin en fin de calcul.

Les index locaux ClinVar/HPO, AlphaMissense et SpliceAI restent facultatifs.
Leur absence peut affecter le tri. Pour reproduire les essais publiés,
utiliser les mêmes versions de `research.sqlite` et `alpha.sqlite` sans
ajouter de SpliceAI. Le bilan JSON enregistre les empreintes ou les absences
et les nombres de correspondances PASS. Aucune base du laboratoire ni
aucun HPO de patient ne sont nécessaires. Aucun appel réseau n’est effectué.

Dans un kit standard, mettre les deux fichiers `references.json` et
`genebe.json` du lot figé dans chaque sous-dossier `pilot`, `external`,
`exome`, `clingen` et `clinvar` de `D:\bench`. Les sorties d’une nouvelle
collecte GeneBe ne sont pas interchangeables avec ces instantanés.
Exemples pour contrôler les sources, exécuter les cinq séries, puis rejouer
seulement deux séries avec les index complets existants.

```powershell
.\Tandem.cmd benchmark-ssd --bench D:\bench --check
.\Tandem.cmd benchmark-ssd --bench D:\bench -o D:\Tandem\essai-1
.\Tandem.cmd benchmark-ssd --bench D:\bench --indexed --series pilot external -o D:\Tandem\essai-2
```

L’option `--indexed` vérifie les métadonnées des 24 index sans relire les
VCF. Les extraits sont refusés. Pour créer le kit Windows SSD depuis le
dépôt et le lot figé, utiliser
`python packaging/build_kit.py windows-x64 --output dist --bench D:\bench`.

Chaque série contient au moins deux comparaisons. Dans `effet`, A et B désignent
Tandem sans puis avec l’index gnomAD du SSD, annotations VEP de cet index
comprises. Les mesures embarquées dans le kit restent disponibles des deux
côtés. Dans `genebe`, A désigne Tandem avec index et B l’instantané GeneBe.
Pour les SNV isolés, `criteres.tsv` compte les statuts par contexte clinique.
La ligne `proposed` est une information complémentaire qui peut recouper
un statut. Pour les exomes simulés, consulter `rangs.tsv` et les bornes
des ex æquo. Les [résultats de développement](../catalogue/benchmark/README.md)
sont distincts de cette mesure locale.

Quand ClinVar local est installé, le dossier `masque` des séries d’exomes
compare A sans ces assertions à B avec ces assertions, gnomAD actif dans
les deux cas. Cibles et fonds subissent le même masquage. L’appartenance
à ClinVar est relevée séparément après le calcul. Les références intégrées
et les autres sources peuvent se recouper. Ce témoin mesure uniquement
l’effet des assertions de l’index local. Dans `masque` et `genebe`,
`manques.tsv` recense les cibles P/LP hors Top 50 du bras A. Dans `clingen`,
`experts.tsv` compare l’attribution et la force à l’avis des panels.

Le filtre **Ex æquo au seuil du Top 50** affiche les hypothèses principales
à priorité, départage et score identiques qui chevauchent la limite.
Les emplacements de recherche réservés ne participent pas aux égalités.
Les colonnes `tie_first`, `tie_last` et `boundary_tie` se rapportent aux
hypothèses retenues après regroupement des paires. En ligne de commande,
la limite est la somme de `--top` et `--extra`. `tied_outside` compte les
ex æquo hors limite. Le groupe reste consultable dans `complet.tsv`.
Aucune place ni aucun point clinique n’est ajouté.

### Pistes de recherche dans la revue

Depuis la version 0.15, le Top 50 peut inclure trois allèles exclusivement
en recherche aux rangs 20, 35 et 50, ou en fin de liste si elle est courte.
Le filtre **Recherche dans la revue** et les champs TSV `exploratory` et
`review_reason` les identifient. Une entrée peut décaler une hypothèse
clinique au-delà de la limite. Consulter la liste complète pour la retrouver.

Le transcrit et la référence doivent être vérifiables. Une alerte qualité,
un conflit de projection, une fréquence élevée, une classe B/LB ou un
critère BA1, BS1, BS3 ou BP4 retenu bloquent cette remontée.
Pour les faux-sens, pertes de fonction potentielles et petits indels en
phase, Tandem recherche en priorité une assertion P/LP concordante.
Sinon, il faut un indice de tri PP3 ou PVS1 associé à deux copies ou à une
origine de novo possible. La sélection conserve la priorité existante
puis le départage entre candidats du même groupe. Aucune association
gène–maladie ni aucun point ACMG ne sont créés par ce déplacement.

Pour un SNV saisi dans le navigateur ou via `classify` et pour `vcf`, le
kit consulte aussi les index locaux de population et de prédiction.
Le paramètre `--directory` remplace le chemin par défaut. Un manifeste
de ressources explicite reste prioritaire. Le champ JSON `local_index`
signale la version, l’empreinte de la source, la couverture du chromosome
et la correspondance exacte. Un allèle introuvable ne démontre pas son
absence au sens de PM2. L’éligibilité du groupe et les seuils propres
à l’indication restent à documenter pour les règles qui les exigent.
