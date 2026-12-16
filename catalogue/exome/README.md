# Évaluation technique de la revue d’exome

Les scripts n’exigent aucune donnée du laboratoire. Le dépôt ne contient
ni les dossiers publics individuels ni les génomes simulés. Utiliser un
répertoire de travail distinct du dépôt pour les sources et les résultats.

## Audit des cibles manquées et réplication

[Résultats et commandes 0.14](calibration-0.14.0.md) ·
[102 cibles de la série 0.13](audit-0.13.0.tsv) ·
[63 cibles de la série 0.14](audit-0.14.0.tsv)

## Revue des faux-sens à budget égal

[Tester le Top 50 et dix faux-sens contre le Top 60](calibration-0.13.0.md).
Le kit contient les cibles ClinVar et les commandes de reproduction.

## Réduction du bruit et revue secondaire

[Essais sur extraits gnomAD v4.1.1 et audit des cibles manquées](calibration-0.12.0.md).

## Faux-sens, fréquences et similarité HPO

[Résultats 0.11.0 et contrôle sur 487 gènes supplémentaires](calibration-0.11.0.md).

## Comparaison gnomAD et paires récessives

[Calibration sur 48 paires et réplication sur 91 paires](calibration-0.10.0.md).

## Évaluation multi-fonds

[Protocole, résultats et limites de la version 0.9.0](calibration-0.9.0.md).
Cette expérience masque les assertions cliniques sur quatre fonds GIAB.

## Résultats de développement sur 32 cibles

Chaque cellule des six premières colonnes de résultats indique un nombre de
cibles retrouvées parmi 32. Le rang est celui de l’allèle dans la liste
principale, y compris comme partenaire d’une paire.

| Ressources | Top 1 | Top 5 | Top 10 | Top 20 | Top 50 | Top 100 | Rang médian si classé | MRR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Kit et ClinVar | 2 | 4 | 15 | 15 | 17 | 20 | 31 | 0,1301 |
| Idem avec AlphaMissense | 2 | 4 | 7 | 18 | 23 | 23 | 13 | 0,1345 |

Le rang réciproque moyen (MRR) compte une cible hors liste comme zéro.
Une cible sur 32 reste hors liste principale dans les deux essais.
AlphaMissense améliore le rappel à 50 (53,1 % à 71,9 %) mais le dégrade à
10 (46,9 % à 21,9 %). Les termes HPO, la famille, un panel et la base
interne n’ont pas été utilisés. Sur la machine de développement, l’annotation
du fond seul a pris 33,9 s puis 68,7 s avec AlphaMissense, hors classement,
export et téléchargement. Mesurer à nouveau sur le SSD de destination.

**Limites.** Il s’agit du même fond et de cibles de développement utilisées
pour modifier le départage des ex æquo et le bonus d’homozygotie. Ces résultats
ne constituent pas une validation indépendante. Des variants concernent les
mêmes gènes et les mêmes maladies. Le test vérifie l’allèle retrouvé, sans
exiger la bonne indication. Il ne valide ni la classe ACMG ni sa force. Il ne
mesure pas la spécificité clinique. Il ne couvre ni indels causaux, ni trios,
ni versions de pipeline, ni diversité suffisante de populations. Des
informations indirectes peuvent persister dans les atlas et prédicteurs.

Avant tout seuil de revue, figer le code et les sources, réserver des cas
distincts par gène et publication et varier les fonds. Comparer les résultats
avec et sans HPO sur les mêmes cas. Suivre notamment le rappel à 20 et 50, la
charge de revue, les rangs par mécanisme et type de variant, les cas absents
et les erreurs de projection. ExomeBench, PhEval et CAGI6 n’ont pas été testés
ici. Vérifier les conditions d’accès et de réutilisation de chaque jeu.

## Reproduire

[Empreintes utilisées](sources.sha256). Les sources courantes changent.
Comparer les sommes avant d’interpréter un écart.

1. Télécharger le [VCF HG002 NIST GRCh38 v4.2.1, autosomes](https://ftp.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz)
   et le [Phenopacket Store 0.1.27](https://github.com/monarch-initiative/phenopacket-store/releases/download/0.1.27/all_phenopackets.zip).
2. Conserver le [VCF ClinVar GRCh38](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz)
   utilisé pour construire l’index. L’essai utilise le fichier du 8 décembre
   2026. La procédure contrôle son empreinte avant de mesurer les rangs.
3. Depuis la racine des sources, avec Python 3.12 ou ultérieur, adapter les
   chemins locaux. Préparer les index selon le [manuel](../../docs/exome.md).
   Pour le premier passage, ne placer que research.sqlite dans le dossier
   de ressources. Ajouter alpha.sqlite avant le second passage.

```powershell
python catalogue/exome/benchmark.py --giab D:/sources/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz --packets D:/sources/all_phenopackets.zip --clinvar D:/sources/clinvar.vcf.gz --out D:/simulation
python catalogue/exome/evaluate.py D:/simulation D:/essai1 --directory D:/Tandem/ressources
python catalogue/exome/evaluate.py D:/simulation D:/essai2 --directory D:/Tandem/ressources
```

Le fond garde les sites PASS dont la position de départ est dans une CDS
MANE, avec le seul champ GT. Les 20 093 ALT comprennent 19 723 SNV et 370
indels. Treize ALT restent sans projection. Les cibles sont des SNV
autosomiques uniques dans des dossiers résolus avec une seule interprétation
causale P ou LP et une zygotie connue. La sélection élimine les positions
du fond, puis les allèles présents dans ClinVar, les tables expert et study
de ClinGen embarquées, la table clinical de l’atlas PM1 et l’index Varaico.
Sur 2 696 candidats initiaux, 32 subsistent. La classification de référence
n’est pas transmise au moteur. L’annotation individuelle est mise en cache,
puis une transaction SQLite injecte une cible à la fois, recalcule les paires
et le classement et annule l’insertion avant le cas suivant.

## Reconstruire le sous-ensemble commun du kit

La source est [dbSNP 151 Common, UCSC hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/snp151Common.txt.gz).
L’extrait retient 175 132 substitutions bialléliques dans les segments du
kit après orientation sur le brin génomique. Ce signal historique ne fournit
ni fréquence précise ni garantie de couverture. Son absence n’active pas PM2.

```powershell
python catalogue/exome/build_common.py D:/sources/snp151Common.txt.gz acmg_snv/data/common-grch38.txt.gz
```
