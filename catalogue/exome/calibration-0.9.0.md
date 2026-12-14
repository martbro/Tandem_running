# Évaluation masquée de la priorité de revue

**L’objectif de rappel à 95 % n’est pas atteint.** Les 50 premières
hypothèses contiennent la cible dans 2 759 simulations sur 3 357 avec les
termes HPO du dossier, contre 2 429 sans HPO. Les 598 cibles restantes se
répartissent entre 519 au-delà du rang 50 et 79 hors liste principale.

| Indicateur | Sans HPO | Avec HPO |
|---|---:|---:|
| Rang 1 | 166 | 166 |
| Rangs 1 à 5 | 586 | 688 |
| Rangs 1 à 10 | 880 | 884 |
| Rangs 1 à 20 | 888 (26,5 %) | 891 (26,5 %) |
| Rangs 1 à 50 | 2 429 (72,4 %) | 2 759 (82,2 %) |
| Rangs 1 à 100 | 2 755 | 2 861 |
| Rang médian si classé | 42 | 36 |
| Moyenne des inverses des rangs, zéro si absent | 0,1113 | 0,1324 |

| Sous-ensemble | Cibles | Top 50 sans HPO | Top 50 avec HPO |
|---|---:|---:|---:|
| SNV | 2 317 | 1 544 | 1 848 |
| Indels courts | 1 029 | 882 | 908 |
| MNV | 11 | 3 | 3 |
| HG001 | 847 | 689 | 704 |
| HG003 | 824 | 379 | 640 |
| HG005 | 872 | 700 | 732 |
| HG007 | 814 | 661 | 683 |

Les résultats varient sensiblement selon le fond. Le gain net à 50 provient
en grande partie de HG003. Le gain net à 20 est de trois cibles seulement.
Chaque fond reçoit un sous-ensemble distinct de variants, ce qui empêche
d’attribuer ces écarts à une cause unique. Les petits groupes, en particulier
les MNV, ne permettent pas d’estimer une performance stable.
[Résultats agrégés complets](resultats-0.9.0.json)

## Protocole et portée

1. Extraire les sites PASS dont la position initiale appartient à une CDS MANE
   sur les autosomes de quatre génomes GRCh38 v4.2.1 de Genome in a Bottle.
   Seul GT est conservé. HG005 et HG007 sont apparentés. HG003 est apparenté
   à HG002, le fond de la première expérience.
2. Sélectionner dans le Phenopacket Store 0.1.27 les dossiers résolus avec
   un seul variant causal P/LP autosomique, génotypé hétérozygote ou homozygote,
   un gène et au moins un PMID. Exclure les 32 variants de développement,
   leurs 19 symboles de gène et leurs 20 publications identifiées. Dédupliquer
   par allèle en conservant le premier dossier dans l’ordre des fichiers.
   Les 3 359 cibles restantes représentent 577 gènes et 1 173 publications.
3. Affecter chaque allèle à un seul fond par SHA-256 de sa clé, en excluant
   les fonds qui ont déjà un appel au même chromosome et à la même position.
   Deux cibles entrent en collision sur les quatre fonds. Les autres sont
   injectées une par une après l’annotation individuelle et avant les paires AR.
4. Le profil de simulation utilise les projections MANE, les fiches
   gène–maladie, le sous-ensemble commun dbSNP, AlphaMissense et les poids de
   recherche. Pour éviter la fuite des classifications par allèle, le profil
   remplace le calcul clinique par une projection exploratoire pour tous les
   allèles. Il ignore les assertions ClinVar, ClinGen par variant, Varaico et
   les scores ACMG, y compris les signaux régionaux issus du moteur clinique.
   Les index gnomAD complets, SpliceAI et la base interne étaient absents.
5. Le second passage attribue au plus +0,5 pour une correspondance exacte
   entre terme HPO positif et gène, sur le fond comme sur la cible. Aucune
   information sur le gène attendu n’entre dans les poids. Le succès mesure
   le rang de l’allèle dans la liste principale, seul ou dans une paire.
   Les succès à 50 ont aussi retrouvé le symbole du gène attendu. La maladie,
   la phase et la classe ne sont pas validées par cet indicateur.

Le masquage ne supprime pas les liens indirects entre publications, bases
gène–maladie, HPO et prédicteurs. Les cas sont publiés et sélectionnés,
certains gènes reviennent souvent. Il ne s’agit pas de 3 357 exomes séquencés
indépendamment. Ce test n’estime ni la spécificité clinique ni les performances
du moteur complet. Les 20 puis 30 lignes servent à organiser la revue.
Ne pas exclure les autres rangs ou catégories.

## Contrôles distincts

- La [série de développement de 32 SNV](README.md) rejouée avec le moteur
  habituel et AlphaMissense reste à 18/32 à 20 et 23/32 à 50. Elle n’est pas
  directement comparable à la série masquée.
- Sur 16 injections vérifiées sans HPO, les rangs accélérés concordaient
  avec un recalcul complet des paires et du classement.
- L’import gnomAD a été testé séparément sur les premières données de
  chacun des 24 VCF officiels, avec 26 647 allèles indexés. Les 9 297 allèles
  de cet échantillon recouvrant les segments du kit ont tous retrouvé leur
  ligne. Ce contrôle d’appariement ne mesure pas le rappel sur exome.

## Reproduire sur des données publiques

Depuis la racine des sources avec Python 3.12 ou ultérieur, utiliser un
dossier neuf hors du dépôt. Préparer les [index ClinVar/HPO et AlphaMissense](../../docs/exome.md)
dans un répertoire isolé, sans autres index ni manifeste du laboratoire.
Reproduire d’abord la [sélection des 32 cibles](README.md) afin de disposer
de `D:/simulation/targets.tsv`. Conserver cette liste de développement figée.
Contrôler les [empreintes des sources](sources.sha256). Télécharger les
[quatre VCF NIST et vérifier leurs empreintes](giab.tsv), puis les nommer
`HG001.vcf.gz`, `HG003.vcf.gz`, `HG005.vcf.gz` et `HG007.vcf.gz`.
Les scripts n’effectuent aucun téléchargement.

```powershell
$R = "D:/Tandem/ressources-test"
$O = "D:/evaluation-09"
python catalogue/exome/masked.py $O --directory $R --packets D:/sources/all_phenopackets.zip --dev D:/simulation/targets.tsv
python catalogue/exome/masked.py $O --directory $R --giab D:/sources/HG001.vcf.gz D:/sources/HG003.vcf.gz D:/sources/HG005.vcf.gz D:/sources/HG007.vcf.gz
python catalogue/exome/replay.py $O HG001 HG003 HG005 HG007 --directory $R
```

Les VCF dérivés, étiquettes, identifiants de publication, bases intermédiaires
et génotypes restent locaux. Seuls les résultats agrégés sont publiés.
Pour mesurer l’apport de gnomAD, préparer un deuxième répertoire de ressources
avec les mêmes versions et les 24 index validés, puis répéter les deux phases
dans un nouveau dossier. Comparer les mêmes cibles sur les mêmes fonds.
