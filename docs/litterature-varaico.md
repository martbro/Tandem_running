# Littérature Varaico et critères ACMG

Depuis la version 0.4.1, le navigateur, la commande `classify` et le rapport JSONL du traitement VCF indiquent si les coordonnées GRCh38 interrogées figurent dans l’export Varaico. La recherche est locale. Ouvrir un lien vers Varaico ou PubMed utilise la connexion du navigateur.

## Lire le résultat

Le panneau **Littérature · Varaico** donne le lien original de l’allèle et la version de l’export. La recherche exige une correspondance exacte du chromosome, de la position, de REF et d’ALT. Un résultat négatif décrit la couverture de cet export. Varaico extrait automatiquement des mentions et signale que le rattachement au gène ou aux coordonnées peut être imparfait. Vérifier l’allèle et le transcrit dans l’article original.

Dans les lignes des critères pertinents, **Variant signalé dans la littérature** donne accès à la fiche et précise quel type d’observation rechercher. Par exemple, un essai peut renseigner PS3 ou BS3, et des cas familiaux PS2, PM6, PM3, PP1 ou BS4. Le lien affiché pour un critère correspond au gène étudié. Le VCF officiel fournit un champ `INFO/URL` par enregistrement. Il ne contient ni PMID, ni nombres de cas, ni résultats d’essais. La cotation dépend des observations cliniques documentées. Deux liens, deux articles ou deux citations d’une même famille ne constituent pas deux observations indépendantes.

**Publication utilisée pour la cotation** identifie par PMID une observation relue qui contribue au critère pour la maladie, le transcrit et la transmission retenus. La ligne contient la justification, la force et les points. Une publication examinée peut aussi rester sans contribution, par exemple si une règle de combinaison écarte le critère. Le rapport JSON distingue `varaico` (signalement et version de la source) et `criteria[].reviewed_publications` (PMID, identifiant de l’observation et indicateur `used`).

### Exemple réel

```sh
python3 -m acmg_snv classify --variant 13-20189481-A-G
```

Pour `GJB2`, `NM_004004.6:c.101T>C`, p.Met34Thr, ouvrir l’indication de surdité non syndromique récessive `MONDO:0019497`. Le tableau 2 de Shen et al. rapporte 14 homozygotes parmi 7 962 cas européens et 69 parmi 382 842 individus de population. L’odds ratio publié est de 9,8 (IC 95 % 5,5–17). Cette observation justifie **PS4 fort, +4** sous la spécification `GN005@2.0`. Le tableau 3 étaye également PS4 pour `13-20189473-C-T`, p.Val37Ile, dans cette indication. Ces deux observations ont été vérifiées dans l’article primaire, indépendamment du lien livré dans le VCF Varaico. Elles sont fournies avec le logiciel. Elles décrivent l’enrichissement des homozygotes et gardent un identifiant par comparaison. La revue clinique de la spécification reste visible. [Étude originale, PMID 31160754](https://pubmed.ncbi.nlm.nih.gov/31160754/) · [Texte et tableaux](https://pmc.ncbi.nlm.nih.gov/articles/PMC7235630/) · [Spécification ClinGen](https://cspec.genome.network/cspec/ui/svi/doc/GN005?version=2.0)

Depuis la version 0.5.0, les mesures publiées pour PM3, PP1 et REVEL complètent PS4 dans l’indication récessive exacte. [Effectifs, forces et contrôle des recoupements](precalcul-acmg.md)

## Actualiser l’index hors ligne

**Kit portable.** Utiliser un index dans `ressources/` et le déclarer dans le manifeste pour préserver la vérification des fichiers livrés. [Instructions pour le kit](kit-portable.md#étendre-le-kit-pour-un-laboratoire)

1. Sur un poste connecté, télécharger **GRCh38 / hg38 → Variants (bgzipped VCF)**. Copier le fichier sur le poste Tandem. Le seul fichier nécessaire est `varaico_backlinks.hg38.vcf.gz`. [Téléchargements officiels](https://varaico.com/downloads)
2. Fermer le serveur Tandem, puis exécuter la commande ci-dessous depuis le dépôt. Elle remplace l’index livré avec le logiciel. Sous Windows, employer `launch_windows.cmd update-varaico varaico_backlinks.hg38.vcf.gz`.
3. Relancer Tandem. Le rapport conserve la version de l’index utilisé et son empreinte SHA-256. Sans libellé de version, la commande utilise le début de l’empreinte du fichier. Les anciens rapports restent lisibles.

```sh
python3 -m acmg_snv update-varaico varaico_backlinks.hg38.vcf.gz
```

La commande vérifie l’assemblage, l’origine Varaico et la cohérence de chaque lien des SNV importés. Elle construit un index complet avant de remplacer la version active. Une entrée supprimée disparaît au prochain lancement. Un échec de lecture ou un fichier hg19 laisse l’index précédent disponible. Le contenu d’un article relu et enregistré reste disponible si son lien disparaît d’un export ultérieur.

Pour conserver l’index en dehors du dépôt, spécifier par exemple `--output ressources/varaico.sqlite --release export-2026-12-02`, puis ajouter `"varaico_db": "ressources/varaico.sqlite"` au manifeste local. Utiliser le même `--output` lors des mises à jour. [Manifeste hors ligne](variant-seul-hors-ligne.md)

## Ajouter une observation relue

Dans une fiche locale `kind: "observation"`, ajouter `pmid` (numéro PubMed), une source, une version et un `evidence_id` stable désignant le cas, la famille, l’essai ou la comparaison. Utiliser le bloc approprié : `family` pour les données familiales, `functional_ps3` pour un essai validé, `lof` pour l’ARN ou `evaluation` pour une évaluation spécifique déjà revue. Documenter l’indépendance avant de combiner des cas. Plusieurs critères peuvent être discutés dans un même article. L’identifiant de chaque observation permet de contrôler leur réutilisation.

Les deux fiches GJB2 livrées avec le logiciel illustrent le format. La clé `pmid` est facultative pour les anciennes fiches. Pour une observation PS4 publiée, l’allèle, le gène, la maladie, le transcrit, la transmission et le référentiel identifient le périmètre ; une étude d’enrichissement peut être enregistrée même si elle ne détermine pas de mécanisme moléculaire. Utiliser `index-evidence` pour importer les observations du laboratoire, puis déclarer `evidence_db` dans le manifeste. La mise à jour Varaico et celle des observations primaires sont indépendantes. [Exemples distribués](../acmg_snv/data/literature-reviewed.jsonl) · [Import des observations](variant-seul-hors-ligne.md#fiches-pvs1-et-observations-cliniques-réutilisables)

## Source et attribution

Index dérivé de **Varaico — Literature-Extracted Genetic Variants**, exploité par Johannes Birgmeier. L’export GRCh38 récupéré le 2 décembre 2026 contient 2 917 174 lignes VCF. Tandem en a retenu 2 302 969 liens distincts d’allèles SNV nucléaires. L’empreinte SHA-256 du VCF compressé est `8a37a4412399d2a358a1daa0f888f69fd6e46b28b3027b8e2fb97cbe5ad9379c`. Les liens renvoient à Varaico et aux publications des auteurs originaux. Les données extraites sont distribuées selon les conditions de Varaico, qui permettent l’utilisation et la redistribution non commerciales avec attribution de l’auteur et de la source. [Téléchargements](https://varaico.com/downloads) · [Conditions Varaico](https://varaico.com/terms) · [Éditeur](https://varaico.com/imprint)
