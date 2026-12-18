# Benchmark hors ligne du kit Windows 0.15.0

Cette branche de distribution contient les cinq séries publiques figées.
Le moteur correspond à la révision `d44965f06960`. Lancer les deux commandes
Windows décrites dans [le guide](../LIRE-AVANT-DE-COMMENCER.txt).

| Dossier | Référence | Allèles distincts dans la série, fonds compris |
|---|---|---:|
| pilot | 231 paires de faux-sens MANE | 462 |
| clingen | Archives des panels experts ClinGen | 5 000 |
| clinvar | ClinVar GRCh38, avis de panels | 5 000 |
| exome | Injections de faux-sens sur les fonds GIAB HG004 et HG006 | 28 271 |
| external | Phenopacket Store, 244 cibles sur ces mêmes fonds | 28 099 |

Certaines séries se recoupent. Elles représentent 38 438 allèles GRCh38
distincts. Les deux fichiers de chaque série permettent une comparaison
appariée hors ligne. Les empreintes de `references.json` et de
`genebe.json` sont contrôlées avant le calcul.

Les résultats normalisés de [GeneBe](https://genebe.net) portent uniquement
sur ces allèles publics. Les champs conservés par allèle sont le statut,
la classe, les critères et leurs forces, le score, le transcrit et le gène.
Les réponses API brutes, les identifiants de connexion et les données de
patients du laboratoire sont exclus. Le rang GeneBe est calculé dans
Tandem à partir du score ACMG. Les sources peuvent se recouper.

[Protocole, sources et limites](../catalogue/benchmark/README.md) ·
[Conditions de GeneBe](https://genebe.net/privacy-policy)

Recherche et enseignement non commerciaux. Respecter les droits propres
à chaque source. Ce kit ne concède aucun droit supplémentaire.

Stawiński P, Płoski R. Genebe.net: Implementation and validation of an
automatic ACMG variant pathogenicity criteria assignment. Clinical Genetics,
2024. [doi:10.1111/cge.14516](https://doi.org/10.1111/cge.14516).
