# Priorisation 0.10.0 · Fréquences et paires récessives

**76 paires sur 91 dans le Top 50 avec HPO, soit 83,5 %.** Le rappel au
rang 50 sur la série de réplication reste identique à celui du tri 0.9.0.
Les deux allèles et le gène attendu doivent apparaître ensemble dans une
même hypothèse AR. Aucun seuil d’exclusion diagnostique ne se déduit de cet
essai. [Indicateurs agrégés](resultats-0.10.0.json)

## Fréquences sur les quatre fonds initiaux

Avant toute modification du tri 0.9.0, les 50 premières hypothèses par
fond, sans cible ajoutée ni HPO, contenaient 165 allèles distincts après
déduplication des fonds. Une hypothèse peut comporter deux allèles.
Les fenêtres tabix ciblées des VCF officiels gnomAD exomes v4.1 couvraient
ces 165 positions. L’appariement exact retrouve 151 lignes dont 138 PASS.
Parmi ces dernières, 115 atteignent 1 % avec AN ≥ 10 000 dans le groupe
maximal ou ≥ 50 000 au global.

| Fond | Allèles examinés | PASS | Fréquents |
|---|---:|---:|---:|
| HG001 | 69 | 58 | 48 |
| HG003 | 66 | 58 | 56 |
| HG005 | 59 | 51 | 44 |
| HG007 | 60 | 45 | 35 |

Un contrôle séparé réunit ces 165 allèles dans un VCF synthétique sans GT.
Le moteur exome avec les seuls extraits ciblés remplace 34 des 50 premiers
allèles par rapport à la même analyse sans ces index. Il s’agit d’un test de
la commande sur une sélection enrichie. Ce nombre ne mesure ni les faux
positifs évités ni la sensibilité sur un exome entier. Les 198,44 Go de VCF
complets restent à fournir pour mesurer cet effet à l’échelle de l’exome.

## Mesure des paires

Les indicateurs suivants sont identiques pour les classements 0.9 et 0.10
sur ces deux séries. L’amélioration porte sur la visibilité des combinaisons
concurrentes et le contrôle de phase. Le gain de rappel dans le Top 50
reste à démontrer.

| Série | HPO | Top 5 | Top 10 | Top 20 | Top 50 |
|---|---|---:|---:|---:|---:|
| Calibration, 48 | Non | 16 | 39 | 40 | 42 |
| Calibration, 48 | Oui | 31 | 40 | 42 | 46 |
| Réplication, 91 | Non | 21 | 65 | 66 | 67 |
| Réplication, 91 | Oui | 59 | 66 | 67 | 76 |

Deux réglages expérimentaux ont été écartés.

- Diminuer de 1 à 0,25 le bonus de base pour les paires sans signal
  individuel a fait tomber le rappel à 50 avec HPO de 46 à 42 sur 48.
- Ajouter un point aux paires dont les deux allèles ont un signal a
  fait passer le Top 5 de 21 à 43 sans HPO et de 59 à 49 avec HPO sur 91.
  Sur les 3 357 simulations à une cible, les succès au premier rang avec
  HPO sont passés de 166 à 73. Le gain sur certaines paires déplaçait des
  hypothèses à un seul allèle.

Le départage retenu reste interne à chaque groupe gène, maladie et transcrit.
Le bonus HPO est plafonné à 0,5. Les 91 dossiers sont disjoints de la série
de calibration mais leurs résultats ont été consultés avant le choix final.
Une nouvelle validation indépendante après gel de cette version est nécessaire.

En réplication, 84 paires sont admissibles au tableau secondaire, 79 sont
retenues comme hypothèses principales à un rang quelconque et 76 figurent
dans les 50 premiers rangs avec HPO. Les cinq paires admissibles masquées
par le choix de la meilleure combinaison ou le dédoublonnage restent
consultables. Pour trois autres paires, au moins un allèle manque à la
liste principale. Deux ne disposent pas de deux indications AR dans le
gène attendu et deux n’ont aucun groupe admissible commun.

## Protocole et reproductibilité

Les [sources et le masquage de 0.9.0](calibration-0.9.0.md) s’appliquent
aux deux séries. L’expérience mesure le tri exploratoire avec AlphaMissense
et les fiches gène–maladie. Les assertions cliniques par allèle, les points
ACMG, les index externes gnomAD et SpliceAI et la base interne sont absents.
Les seuils VCEP ne sont donc pas validés par cet essai.

- Phenopacket Store 0.1.27, diagnostic résolu, deux variants causaux
  P/LP autosomiques hétérozygotes du même gène à des positions distinctes
  dans les régions codantes MANE. Au moins une référence PMID est requise.
  La phase n’est pas présumée confirmée. L’injection utilise deux GT 0/1.
- Exclusion des allèles et PMID de la sélection mono-allélique, y compris
  des cibles de développement connues. Aucun allèle cible réutilisé entre
  paires. La première série exclut aussi tous les gènes mono-alléliques.
  Elle représente 33 gènes et 33 PMID. La seconde exclut les gènes des
  32 cibles de développement et les gènes, allèles et PMID de la première
  série de paires. Ses 47 gènes et 78 PMID incluent des gènes déjà étudiés
  en mono-allélique.
- Injection conjointe dans HG004 ou HG006, affectée par SHA-256 des deux
  clés après exclusion des positions occupées. Aucune collision bloquante.
  Les 48 rangs sans HPO concordent avec un recalcul complet des paires.
  Les séries partagent deux fonds, apparentés à certains fonds antérieurs.
  Les dossiers publiés, bases de connaissances et prédicteurs peuvent se
  recouper. La réplication ne constitue pas une validation clinique externe.

Utiliser les index et chemins du [protocole précédent](calibration-0.9.0.md).
Récupérer [HG004 et HG006](giab.tsv), vérifier les empreintes et renommer
les fichiers. Préparer deux dossiers neufs hors du dépôt.

```powershell
$R = "D:/Tandem/ressources-test"
$A = "D:/essai-paires"
$B = "D:/replication-paires"
$P = "D:/sources/all_phenopackets.zip"
$T = "D:/simulation/targets.tsv"
python catalogue/exome/pair_cases.py $A --directory $R --packets $P --dev $T
python catalogue/exome/pair_cases.py $B --directory $R --packets $P --dev $T --replication
foreach ($O in @($A, $B)) {
  python catalogue/exome/masked.py $O --directory $R --giab D:/sources/HG004.vcf.gz D:/sources/HG006.vcf.gz
  python catalogue/exome/pair_trial.py $O HG004 HG006 --directory $R
}
```

Pour la comparaison historique, utiliser les mêmes caches avec le module
`acmg_snv/exome_rank.py` du commit `086f38a01ccd` dans une copie de travail
séparée. Sur les quatre fonds initiaux sans index, lancer la commande suivante
avec les index de fréquences sur le SSD. Le module de classement détermine
la liste examinée. Les chiffres du premier tableau utilisent le tri 0.9.0.

```powershell
python catalogue/exome/population_trial.py D:/evaluation-09 HG001 HG003 HG005 HG007 --directory D:/Tandem/ressources
```

Pour examiner tous les changements de rang d’un VCF, utiliser
[`--compare-population`](../../docs/exome.md). Les caches, les listes
individuelles et les résultats de patients restent locaux.


## Mesurer le rappel avec les index complets

Répéter la préparation des [simulations à une cible](calibration-0.9.0.md)
avec le même code et les mêmes entrées, dans deux dossiers neufs.
Employer `--giab` pour conserver les VCF codants. Utiliser des ressources
de test identiques sauf pour les 24 index supplémentaires du second passage.
Conserver les fichiers générés sans les modifier. La comparaison vérifie
les empreintes des VCF préparés, les étiquettes et les métadonnées des
sources. Elle refuse les extraits et indique les cibles gagnées et perdues
à chaque seuil. Le calcul lit les caches hors ligne.

```powershell
python catalogue/exome/compare_recall.py D:/sans-index D:/avec-index HG001 HG003 HG005 HG007 --directory D:/Tandem/ressources-test
```

## Contrôle après gel du classement

Le nouveau passage sur les 3 357 injections mono-alléliques retrouve les
indicateurs globaux de 0.9.0, dont 166 premiers rangs et 2 759 succès à 50
avec HPO. La comparaison ci-dessous utilise de nouvelles cibles après
fixation du départage. Le classement n’a pas été modifié après cet essai.

| Cibles ClinVar masquées | Rang médian | Top 5 | Top 20 | Top 50 | Top 100 |
|---|---:|---:|---:|---:|---:|
| P ou LP | 44 | 18 | 36 | 220 (64,7 %) | 253 |
| B ou LB | 997 | 2 | 4 | 8 (2,4 %) | 11 |

Le test utilise les classifications exactes de panels d’experts de
l’[instantané ClinVar](sources.sha256), avec une origine germinale signalée,
un seul gène et une position codante autosomique. Les allèles et gènes des
sélections mono-alléliques et des deux séries de paires sont exclus.
Dans chaque gène, trier chaque classe par SHA-256 de la clé et apparier
jusqu’à cinq P/LP avec autant de B/LB. Dix des 350 appariements rencontrent
une collision sur les deux fonds. Les 340 restants représentent 81 gènes.

Chaque membre est injecté **séparément** sur le même fond HG004 ou HG006,
avec un génotype artificiel 0/1 et sans HPO. Le rang exige le bon gène et le
bon allèle. Le contrôle mesure la priorité d’un allèle, y compris pour des
gènes récessifs, sans présumer une maladie chez un porteur. Les prédicteurs,
fiches gène–maladie et fonds restent partagés. La proportion de contrôles
bénins dans le Top 50 ne mesure pas un taux de faux positifs par exome.
Le test ne valide aucune décision diagnostique. Un contrôle bénin arrive
même au premier rang. Les 120 P/LP hors Top 50 justifient une revue élargie.

Pour reproduire, utiliser les deux dossiers de paires précédents et les
mêmes ressources de test sans index externes de fréquences ou d’épissage.

```powershell
$C = "D:/controle-clinvar"
python catalogue/exome/masked.py $C --directory $R --giab D:/sources/HG004.vcf.gz D:/sources/HG006.vcf.gz
python catalogue/exome/expert_trial.py $C HG004 HG006 --directory $R --clinvar D:/sources/clinvar.vcf.gz --packets $P --pairs $A $B
```
