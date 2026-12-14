# Prioriser un exome GRCh38 avec Tandem 0.8.0

**Usage de recherche.** La liste initiale organise la revue. Un rang bas ou
une liste vide ne permettent pas d’écarter un diagnostic. Le premier essai
public manque 9 des 32 cibles dans les 50 premières hypothèses, même avec
AlphaMissense. [Méthode et résultats](../catalogue/exome/README.md).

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

### Ajouter les fréquences et les annotations

Le kit couvre les exons MANE et huit bases flanquantes, avec des extraits de
gnomAD limités à deux régions. Pour élargir les mesures, récupérer directement
les [VCF gnomAD exomes v4.1 GRCh38](https://gnomad.broadinstitute.org/downloads)
de chaque chromosome souhaité. Ces fichiers dépassent 1 Go. Pour maîtriser
l’espace du SSD, préparer des extraits codants disjoints et conserver leurs
en-têtes. L’indexeur accepte aussi les VCF complets.

```powershell
.\Tandem.cmd index-gnomad-exomes D:\Tandem\ressources\mesures.sqlite D:\sources\chr1.vcf.bgz D:\sources\chr2.vcf.bgz
```

Dans cet exemple limité aux deux premiers chromosomes, créer à côté du
lanceur `tandem-resources.json` avec le contenu suivant. Cette base remplace
l’extrait livré. Inclure tous les chromosomes à analyser lors de la construction.

```json
{
  "assembly": "GRCh38",
  "release": "gnomAD exomes v4.1 local",
  "tracks_db": "D:/Tandem/ressources/mesures.sqlite"
}
```

[Préparation, couverture et limites de gnomAD](precalcul-acmg.md) ·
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
| Conséquence compatible avec perte de fonction, PVS1 non retenu | +3 si mécanisme LOF renseigné, +1 sinon |
| Longueur, comparateur, signal régional ou AlphaMissense ≥ 0,792 | Jusqu’à +1 par signal admissible, sous les exclusions du moteur de tri |
| Parents sans ALT appelé avec DP et GQ suffisants dans le trio | +2, de novo à confirmer |
| Correspondance HPO exacte au niveau du gène | +0,5 maximum au total, sans PP4 automatique ni pénalité pour absence |
| Panel sélectionné, homozygote AR hors conséquence purement synonyme | +1 chacun |
| Paire AR candidate | +1 si phase inconnue, +2 si trans compatible ou deux ALT d’un même GT |
| Assertions concordantes ClinVar ou internes pour un score nul ou absent | +2 si P/LP, −3 si B/LB, zéro si conflit |
| Fréquent sans signal positif de classe ou score | −4 si dbSNP commun, fréquence interne ≥ 1 % ou AC/AN ≥ 1 % avec PASS et AN ≥ 10 000 |
| Au moins une alerte qualité | −2 au total |

Une paire exige la même indication AR et le même transcrit, deux allèles
hétérozygotes sans alerte, de priorité positive ou nulle et hors conséquence
purement synonyme. Le tri privilégie une paire par groupe. Il écarte le cis
repéré par bloc de phase PS ou origine parentale commune. Le bonus est ajouté
une fois à la meilleure priorité. Vérifier la phase et le second allèle.

À égalité, le tri considère la conséquence, la prédiction de faux-sens et
l’indice régional, puis les points ACMG et un ordre stable par allèle.
L’absence dans une ressource n’accorde aucun point de rareté. Une mention
Varaico seule n’établit ni cas indépendant, ni ségrégation, ni effet fonctionnel.
