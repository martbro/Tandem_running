# Recalcul facultatif des prédictions canoniques

Le kit inclut `acmg_snv/data/splice-mane.json.gz`. Le moteur standard
charge seulement cet extrait et contrôle le SHA-256 du JSON décompressé.
Python embarqué suffit. Aucune séquence de patient ne quitte le poste.

## Sources et périmètre

- Coordonnées MANE Select v1.5 de la base embarquée, GRCh38.
- Séquence génomique hg38 du transcrit entier via
  [UCSC](https://api.genome.ucsc.edu/). Chaque entrée conserve l’empreinte
  SHA-256 de la séquence majuscule sur le brin génomique.
- Chao et al., [OpenSpliceAI](https://doi.org/10.7554/eLife.107454.3),
  [sources et poids MANE](https://github.com/Kuanhao-Chao/OpenSpliceAI/tree/2d2e76d1e6b11d47dd31481cc25476dc700ebc29).
  Les cinq empreintes des modèles 400 nt, graines 10 à 14, figurent
  dans [le constructeur](build_splice.py). Le kit distribue les mesures
  dérivées. Le code tiers et les poids restent chez leur fournisseur.
  Consulter les licences des sources en cas de nouvelle distribution.

Pour chaque substitution, le modèle lit 501 bases, dont 200 bases de
contexte de part et d’autre des 101 positions évaluées. Les positions
au-delà du transcrit sont remplacées par N. Pour le brin négatif, le
constructeur inverse et complémente l’entrée puis rétablit l’ordre
génomique des sorties. Les mesures sont brutes, sans masquage de gains
ou pertes. Un modèle à contexte plus long peut donner d’autres résultats.

Les huit nombres par clé génomique sont les probabilités moyennes REF
et ALT du site attendu (dernière base de l’exon donneur ou première base
de l’exon accepteur), la plus petite perte à cette base parmi les modèles,
le plus grand gain accepteur ou donneur à ±50 nt parmi les modèles, puis
les extrema des différences moyennes AG, AL, DG, DL dans cette fenêtre.
Les valeurs sont arrondies à six décimales. La perte au site attendu
peut différer de la perte maximale de la fenêtre.

## Procédure pour la maintenance

Sur une machine de construction connectée, depuis la racine du dépôt,
utiliser un environnement Python isolé. Le calcul publié utilise Python
3.12, NumPy 2.3.5 et PyTorch 2.6.0 CPU. L’exemple Bash télécharge
uniquement le module de définition des réseaux de la révision indiquée.

```bash
python3 -m pip install numpy==2.3.5
python3 -m pip install torch==2.6.0 --index-url https://download.pytorch.org/whl/cpu
work=$(mktemp -d)
rev=2d2e76d1e6b11d47dd31481cc25476dc700ebc29
base=https://raw.githubusercontent.com/Kuanhao-Chao/OpenSpliceAI
module=openspliceai/train_base/openspliceai.py
mkdir -p "$work/openspliceai/train_base"
curl -fLsS "$base/$rev/$module" -o "$work/$module"
PYTHONPATH="$work" python3 catalogue/exome/build_splice.py "$work"
```

Utiliser un dossier vide pour renouveler les séquences et les poids.
L’exécution complète remplace l’atlas dans la copie de travail. Comparer
les empreintes des séquences, du JSON et les différences de scores avant
d’actualiser `SHA` dans `acmg_snv/panel_splice.py`. Les arrondis peuvent
varier selon l’environnement. Vérifier ensuite les 1 812 allèles et les
cas témoins avec la commande suivante.

```bash
python3 -m unittest discover -s tests -p test_exome_epissage.py
```

[Utilisation, hypothèses et limites](../../docs/exome.md#épissage-canonique-en-020)

## Vérification de la numérotation des exons internes

Les profils GCK et HNF4A citent des versions antérieures de RefSeq.
Les séquences codantes complètes ont été [comparées en 0.19](../benchmark/audit-0.19.md).
Les longueurs des exons internes 2 à 9 du modèle GRCh38, en nucléotides
dans le sens de transcription, sont les suivantes.

| Transcrit | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| HNF4A NM_175914.5 | 175 | 95 | 107 | 156 | 88 | 156 | 237 | 153 |
| GCK NM_000162.5 | 163 | 155 | 120 | 96 | 100 | 184 | 156 | 234 |

Les exons internes annotés dans les fiches GenBank de
[NM_175914.4](https://www.ncbi.nlm.nih.gov/nuccore/NM_175914.4)
et [NM_175914.5](https://www.ncbi.nlm.nih.gov/nuccore/NM_175914.5)
ont les mêmes bornes relatives au CDS. La fiche de
[NM_000162.3](https://www.ncbi.nlm.nih.gov/nuccore/NM_000162.3)
consultée ne détaille pas les exons. Pour GCK, les longueurs en phase
de [NM_000162.5](https://www.ncbi.nlm.nih.gov/nuccore/NM_000162.5)
donnent 40, 32, 52 et 78 acides aminés et les autres exons internes
décalent le cadre, conformément à GN086@3.1. Ces contrôles portent sur
la conséquence d’un saut complet. Les scores sont propres à la version
MANE utilisée et aucun résultat ARN historique n’est transposé.
