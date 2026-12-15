# Prioriser un exome GRCh38 avec Tandem 0.10.0

**Usage de recherche.** La liste initiale organise la revue. Un rang bas ou
une liste vide ne permettent pas d’écarter un diagnostic. Sur 91 paires de réplication,
15 restent hors des 50 premiers rangs avec HPO.
[Méthode et résultats](../catalogue/exome/calibration-0.10.0.md).

## Démarrer sous Windows

Extraire le [kit Windows x64](kit-portable.md) dans un dossier accessible en
écriture, par exemple `D:\Tandem\app`. Dans le dossier qui contient
`Tandem.cmd`, ouvrir PowerShell. Le Python du kit suffit.

```powershell
.\Tandem.cmd verifier
.\Tandem.cmd exome examples\exome.vcf -o D:\Tandem\essai
```

Le test synthétique doit afficher deux hypothèses principales. Choisir un
nouveau dossier de résultat à chaque essai. Pour préparer les ressources
complémentaires sur le poste connecté, exécuter une fois la commande suivante.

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
petits extraits historiques de gnomAD. Pour la couverture étendue, récupérer
les fichiers officiels de [gnomAD exomes v4.1 GRCh38](https://gnomad.broadinstitute.org/downloads).
Le [tableau des 24 fichiers](../acmg_snv/data/gnomad-v4.1.tsv) donne
les URL directes, les tailles en octets et les empreintes MD5 du fournisseur.
Le total est de **198,44 Go compressés**. Prévoir aussi l’espace des index et
des fichiers temporaires. Aucun téléchargement automatique de ces VCF.

Sous Windows, enregistrer les fichiers choisis dans `D:\sources\gnomAD`.
Conserver leurs noms et leur compression. Le SSD peut être alimenté un
chromosome à la fois. Fermer le serveur pendant les mises à jour.

```powershell
.\Tandem.cmd index-population D:\sources\gnomAD --resume
```

La commande vérifie la taille et l’empreinte officielle, lit les données en
flux et crée un fichier par chromosome dans `D:\Tandem\ressources`, par exemple
`gnomad-22.sqlite`. Les fichiers ainsi préparés sont détectés au lancement
d’une analyse d’exome, sans manifeste supplémentaire ni tabix. Avec
`--resume`, la commande vérifie aussi le SHA-256 de la source et la cohérence
SQLite avant de sauter un index déjà construit. Pour renouveler un chromosome,
fournir son fichier avec `--replace`. Le remplacement a lieu après validation
du nouvel index. Une erreur laisse les autres chromosomes en place.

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
clinique d’un groupe ni un seuil propre à la maladie. Aucune absence n’active
PM2. Les données cliniques déjà qualifiées restent prioritaires pour la
classification. L’ancien [index de mesures SNV et REVEL](precalcul-acmg.md)
reste disponible pour les manifestes personnalisés.

### Comparer le classement avec et sans l’index d’exomes

```powershell
.\Tandem.cmd exome D:\cas\essai.vcf.gz --compare-population -o D:\essais\comparaison
```

Cette option en ligne de commande traite deux fois le même VCF local.
Les deux passages utilisent les mêmes options, VEP, extraits du kit et
ressources complémentaires. Seule la consultation des index créés par
`index-population` est désactivée lors du passage de référence. Fermer les
outils de mise à jour pendant l’essai. Prévoir de la place pour une copie
temporaire du VCF décompressé et les bases de travail.

Les résultats habituels correspondent au passage avec l’index.
`comparaison.tsv` donne les deux rangs par allèle présent dans au moins une
liste principale. Une case vide signale une absence de cette liste.
`population_comparison` dans `bilan.json` mesure les entrées, sorties et
maintiens aux rangs 20, 50 et 100. Une paire compte pour deux allèles de même
rang. `complete` exige les 24 index sans extrait. En l’absence de tout index,
la comparaison s’arrête. Une sortie du Top 50 ne démontre pas un faux positif.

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
| Correspondance HPO exacte au niveau du gène | +0,5 maximum au total, sans PP4 automatique ni pénalité pour absence |
| Panel sélectionné, homozygote AR hors conséquence purement synonyme | +1 chacun |
| Paire AR candidate | +1 de base, +1 si trans compatible ou deux ALT du même GT |
| Assertions concordantes ClinVar ou internes pour un score nul ou absent | +2 si P/LP, −3 si B/LB, zéro si conflit |
| Fréquent sans signal positif de classe ou score | −4 si dbSNP commun, fréquence interne ≥ 1 % ou AC/AN ≥ 1 % avec PASS et AN ≥ 10 000 dans le groupe ou ≥ 50 000 au global |
| Au moins une alerte qualité | −2 au total |

Une paire exige la même indication AR, le même chromosome et le même
transcrit renseigné, deux allèles hétérozygotes sans alerte et une priorité
individuelle positive ou nulle. Un synonyme pur exige un signal SpliceAI
applicable ≥ 0,2 sans conflit de projection. À position identique, les deux
ALT doivent provenir du même GT sur la même ligne VCF. Le cis ne forme
aucune paire. Une contradiction entre le bloc PS et les origines parentales
est signalée sans bonus dans le détail et dans `paires_ar.tsv`.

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
