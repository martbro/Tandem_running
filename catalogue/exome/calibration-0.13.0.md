# Revue des faux-sens à budget égal · 0.13.0

## Résultats sans index local gnomAD exomes

Le tri ciblé retrouve **13 cibles P/LP supplémentaires** et fait remonter
**3 témoins B/LB supplémentaires** par rapport au Top 60 sur cette série.
Les deux stratégies limitent la lecture à 60 hypothèses par simulation.
Chaque hypothèse peut contenir deux allèles. La liste complémentaire est
facultative et n’ajoute aucun point ACMG.

| Population | N | Top 20 | Top 50 | Top 60 | Top 50 + 10 faux-sens |
|---|---:|---:|---:|---:|---:|
| Pathogènes ou probablement pathogènes | 276 | 17 | 129 | 161 (58,3 %) | 174 (63,0 %) |
| Bénins ou probablement bénins | 276 | 1 | 4 | 6 (2,2 %) | 9 (3,3 %) |

Sur cette série, aucune cible retrouvée au Top 60 n’est perdue par la
stratégie ciblée. Les 102 cibles P/LP manquées restent une limite majeure.
L’objectif de 95 % est loin d’être atteint. La proportion de témoins
retrouvés ne mesure ni les faux positifs par exome ni la spécificité
clinique. Ces simulations ne justifient aucune exclusion diagnostique.

[Résultats agrégés et empreintes](resultats-0.13.0.json) ·
[Règles de sélection](../../docs/exome.md#revoir-les-faux-sens-hors-top-50)

## Protocole

1. Figer [300 paires](missense-0.13.0.json) avant la mesure. Chaque ligne
   indique le gène, l’allèle P/LP et le témoin B/LB. Les deux SNV germinaux
   autosomiques portent la seule conséquence faux-sens sur le même transcrit
   MANE versionné, à des positions différentes. ClinVar indique un seul gène
   et plusieurs déposants concordants avec critères fournis.
2. Exclure les gènes retenus dans les séries précédentes de Phenopackets,
   de paires récessives, de panels d’experts et de la série de 500 gènes.
   Ordonner les gènes puis les allèles par SHA-256 avant la sélection.
3. Utiliser les positions codantes PASS des deux fonds publics GIAB HG004
   et HG006. Conserver les génotypes. Choisir pour chaque paire un même fond
   libre aux deux positions. Exclure 24 paires sans fond compatible.
4. Injecter séparément les deux allèles en 0/1. Recalculer les associations
   récessives touchées et dédupliquer les hypothèses. Compter une réussite
   si l’allèle et le gène attendus figurent ensemble dans une ligne retenue,
   y compris comme partenaire. Comparer les deux stratégies sur chaque cas.
5. Masquer les assertions alléliques, les critères cliniques et les indices
   cliniques PM1 sur le fond et les cibles. Ne fournir ni HPO, ni données
   internes, ni index SpliceAI. Conserver le contexte du gène, les allèles
   communs du kit, AlphaMissense et les annotations régionales.

Les deux fonds sont réutilisés et les prédicteurs peuvent avoir rencontré
des variants de ClinVar. Une injection hétérozygote ne modélise pas tous
les modes de transmission. Cette expérience mesure le tri des faux-sens
dans ces conditions et ne valide pas les nouveaux profils PP3 et BP4.
Leurs seuils et leurs exclusions font l’objet de tests logiciels séparés.

## Reproduire sur un poste Windows

L’analyse d’un exome ne nécessite pas les fonds de simulation. Pour ce test
uniquement, préparer [AlphaMissense et les 24 index gnomAD v4.1.1](../../docs/exome.md#compléter-les-scores-de-faux-sens)
dans `D:\Tandem\ressources`. Si les index existent déjà, les conserver.
Avec le kit 0.14 ou ultérieur, utiliser `--series 013` comme indiqué ci-dessous.
Avec le kit 0.13, omettre cette option. La commande suivante télécharge une seule fois
les deux VCF GIAB (environ 254 Mio) et contrôle leur SHA-256.

```powershell
.\Tandem.cmd setup-validation
```

On peut aussi copier les [deux sources HG004 et HG006](giab.tsv) sous les
noms `HG004.vcf.gz` et `HG006.vcf.gz` dans le sous-dossier `giab` des
ressources ou préciser leur dossier avec `--giab`.

Lancer ensuite le calcul hors ligne, avec un nom de sortie inédit.
Les fichiers temporaires sont créés à côté du rapport puis supprimés.

```powershell
.\Tandem.cmd validate-missense --series 013 -o D:\Tandem\validation-013.json
```

Le calcul compare les mêmes simulations sans (`without`) puis avec
(`with`) les fréquences locales. Les annotations REVEL compatibles de
l’index sont conservées dans les deux passages. Le premier passage peut
donc différer du témoin publié, réalisé sans ces index. Toute collection
incomplète ou limitée à des extraits est refusée. Le rapport contient
des comptages et des empreintes. `gnomad_hits` compte les concordances
avant injection, y compris les 600 allèles du fichier de cibles pour
`spikes`. La comparaison complète reste à effectuer sur le SSD équipé.

Pour reproduire uniquement le témoin publié, placer `alpha.sqlite` dans
un dossier séparé sans index gnomAD. Utiliser la commande suivante.

```powershell
.\Tandem.cmd validate-missense --series 013 --no-gnomad --directory D:\Tandem\temoin --giab D:\Tandem\ressources\giab -o D:\Tandem\temoin-013.json
```

## Reconstruire la sélection publique

Cette étape facultative requiert le dépôt, Python et les répertoires
des [séries précédentes](calibration-0.11.0.md). Le script vérifie
l’empreinte de l’instantané ClinVar GRCh38. Une version plus récente
peut servir à une nouvelle étude avec une nouvelle sélection figée.

```powershell
python catalogue/exome/select_missense.py --clinvar D:/sources/clinvar.vcf.gz --packets $P --expert "$C/controls.json" --previous "$H/controls.json" --pairs $A $B D:/essai/controls.json
```
