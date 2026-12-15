# Priorisation 0.12.0 · Fréquences, cibles manquées et paires récessives

[Résultats agrégés](resultats-0.12.0.json) · [Manuel](../../docs/exome.md)

## Contrôle des fréquences sur extraits gnomAD v4.1.1

Sur le pilote de 165 allèles, la liste des 50 premiers contient **34 allèles
fréquents avant et 1 après** activation des fréquences de l’index. Dans le
second passage, seulement 23 des 50 allèles ont une mesure PASS dans
l’index. Les 27 autres ont une fréquence inconnue dans cet essai. Leur
absence ne prouve aucune rareté.

| Sélection | Rang limite | Mesures PASS avant / après | Fréquents avant / après | Entrées |
|---|---:|---:|---:|---:|
| 160 allèles | 20 | 17 / 11 | 13 / 1 | 13 |
| 160 allèles | 50 | 42 / 29 | 32 / 4 | 28 |
| 160 allèles | 100 | 87 / 79 | 77 / 54 | 23 |
| 165 allèles | 20 | 17 / 9 | 13 / 1 | 13 |
| 165 allèles | 50 | 42 / 23 | 34 / 1 | 33 |
| 165 allèles | 100 | 82 / 73 | 74 / 50 | 24 |

Les deux sélections se recouvrent. Elles réunissent les allèles des 50
premières hypothèses de quatre fonds GIAB sans cible ajoutée et sans HPO,
après dédoublonnage. La première utilise des caches historiques, la seconde
les caches 0.11.0 de HG001, HG003, HG005 et HG007. La seconde retrouve les
effectifs du [pilote précédent](calibration-0.10.0.md) avec 138 allèles PASS
dont 115 fréquents. Les indicateurs de fréquence sont calculés sur l’union
des deux listes avec les mêmes extraits officiels GRCh38, appariés par
position et allèles. Le seuil AC/AN de 1 % exige AN ≥ 10 000 dans le groupe
maximal ou ≥ 50 000 au global.

Chaque sélection est réunie dans un VCF synthétique sans GT et sans labels.
Le kit est utilisé avec les seuls extraits supplémentaires de gnomAD. REVEL
et LOFTEE restent disponibles dans les deux passages. Seules les mesures
de fréquence des index du SSD sont masquées dans le passage de référence.
Le changement de rang porte sur un échantillon enrichi. Il ne permet
d’estimer ni le rappel sur exome entier, ni la charge réelle de travail,
ni le nombre de faux positifs évités. Les 24 VCF entiers restent à tester.

## Contrôle de la revue secondaire sans HPO

Calcul sur les caches masqués de la [version 0.11](calibration-0.11.0.md),
sans les index externes de fréquences. Le succès exige le gène attendu et
les deux allèles réunis. Les colonnes de droite sont cumulatives et excluent
les paires déjà présentes dans le Top 50 principal.

| Série | Top 50 principal | +5 lignes AR | +10 lignes AR | +20 lignes AR | +50 lignes AR |
|---|---:|---:|---:|---:|---:|
| Calibration, 48 | 42 | 0 | 0 | 0 | 0 |
| Réplication, 91 | 67 | 0 | 3 | 3 | 5 |

Dix lignes supplémentaires portent la couverture de 67 à 70 sur 91 en
réplication. Ces lignes peuvent répéter une hypothèse déjà examinée.
Le gain dépend donc du budget de revue et de la série. Ce calcul ne
modifie pas le classement principal. La compatibilité de phase n’établit
pas à elle seule une preuve clinique.

## Quelles cibles restent hors du Top 50 ?

Sur les 487 P/LP du contrôle ClinVar masqué, 95 restent hors du Top 50.
Dix-huit sont entre les rangs 51 et 100, 73 sont plus loin et quatre
sont absentes de la liste principale pour le gène attendu. Parmi les 91
classées, 67 ont une priorité individuelle nulle et 24 une priorité positive.

La conséquence retenue est un faux-sens pour 79 cibles et un faux-sens
associé à une région d’épissage pour une autre. Les 15 autres comptent six
indels en phase, cinq synonymes en région d’épissage, un stop prématuré et
trois effets inconnus. Le décompte décrit les échecs de cette série.
Il ne mesure pas un risque d’échec par type de variant. Les étiquettes ont
désormais été consultées. Pour vérifier un futur ajustement de seuil,
prévoir une nouvelle série indépendante.

## Reproduire sur des données publiques

Préparer les [caches de la version 0.11](calibration-0.11.0.md) avec
les mêmes sources. Pour la sélection de 165 allèles, utiliser les quatre
fonds sans index de population et générer un VCF groupé dans un dossier
de travail local. Le dossier de ressources du pilote contient uniquement
les index d’exomes testés. Les résultats peuvent varier si d’autres
ressources sont installées. La commande refuse d’écraser un VCF existant.

```powershell
python catalogue/exome/review_trial.py $H $A $B --directory $R
python catalogue/exome/population_trial.py D:/simulation HG001 HG003 HG005 HG007 --directory D:/pilote --pooled-vcf D:/pilote/test.vcf
.\Tandem.cmd exome D:/pilote/test.vcf --directory D:/pilote --compare-population -o D:/pilote/resultats
```

Pour la mesure sur les 24 index entiers, reprendre le
[protocole de comparaison du rappel](calibration-0.10.0.md#mesurer-le-rappel-avec-les-index-complets).
La commande `--compare-population` fournit aussi une mesure sur un VCF local
sans cible connue. Seul le fichier `charge_revue.json` est conçu pour isoler
les effectifs agrégés de cette comparaison.
