# Installer Tandem sur un poste déconnecté

Choisir l’archive **windows-x64.zip** ou **linux-x86_64.tar.gz** correspondant au poste cible (le nom du fichier contient également la révision Git). Chaque kit inclut l’interpréteur Python, l’interface locale, les commandes de classification et de traitement VCF, les données, les exemples et les manuels. Le poste cible peut être déconnecté dès la réception des fichiers. Prévoir 500 Mo libres pour extraire le kit et conserver son archive, davantage si vous ajoutez des données.

[Exécutions et téléchargements des kits](https://github.com/martbro/Tandem_running/actions?query=workflow%3A%22Kits+portables%22)

## Première installation

1. Sur un poste connecté, ouvrir une exécution réussie de **Kits portables** dans l’onglet Actions du dépôt. Dans **Artifacts**, télécharger `kit-windows-x64` ou `kit-linux-x86_64` avec un compte GitHub connecté. Ouvrir le ZIP de transport fourni par GitHub pour récupérer l’archive du logiciel et le fichier de même nom terminé par `.sha256`. Un laboratoire peut aussi distribuer directement ces deux fichiers. Les transférer ensemble sur le poste d’analyse, par exemple sur un support USB. Les archives « Source code » de GitHub contiennent le dépôt source. La fabrication des deux kits est décrite en bas de page.
2. Sur Windows 10/11 x64, comparer la valeur de `Get-FileHash .\nom-du-kit.zip -Algorithm SHA256` dans PowerShell au fichier d’empreinte, puis utiliser **Extraire tout** dans Documents. Sur Linux x86-64 avec glibc, exécuter `sha256sum -c nom-du-kit.tar.gz.sha256`, puis `tar -xzf nom-du-kit.tar.gz` dans le dossier personnel. Conserver les liens symboliques et choisir un volume qui autorise l’exécution.
3. Depuis le dossier extrait, exécuter `.\Tandem.cmd verifier` (PowerShell) ou `./tandem verifier` (Linux). Le contrôle relit les fichiers du kit, exécute les témoins GP1BB et GJB2 sur le socle standard et liste les ressources facultatives configurées. Un contrôle réussi renvoie le code de sortie 0.
4. Sous Windows, double-cliquer sur **Tandem.cmd**. Sous Linux, exécuter **`./tandem`**. Garder la console ouverte et saisir `22-19724087-C-T` dans le navigateur. Le serveur écoute sur `127.0.0.1` et utilise le port 8765 par défaut. Fermer avec Ctrl+C. Si le navigateur ne s’ouvre pas, ouvrir l’adresse indiquée dans la console. L’ouverture des articles externes requiert une connexion. Le signalement Varaico et les observations relues sont déjà consultables hors ligne.

Pour obtenir un rapport JSON sans navigateur, utiliser l’une de ces commandes.

```powershell
.\Tandem.cmd classify --variant 22-19724087-C-T > rapport.json
```

```sh
./tandem classify --variant 22-19724087-C-T > rapport.json
```

Toutes les sous-commandes du manuel sont accessibles en remplaçant `python3 -m acmg_snv` par le lanceur. Les chemins d’entrée et de sortie sur la ligne de commande sont relatifs au dossier courant. L’exécution utilise le Python privé du kit, sans installation de paquets, service système ni droits administrateur. Les plateformes ARM, macOS et Linux avec musl demandent une autre distribution de l’interpréteur.

Les deux kits incluent les variables et sources précompilées. Pour préparer une fois un index plus large et transférer uniquement le résultat sur le poste, suivre le [guide du précalcul ACMG](precalcul-acmg.md).

## Étendre le kit pour un laboratoire

Le socle couvre les SNV des exons MANE et leurs huit bases flanquantes sur GRCh38. Il comprend les fiches gène–maladie, ClinGen, Varaico et les observations relues distribuées. La disponibilité des preuves détermine quels critères sont évaluables. Les données individuelles de ségrégation, de phénotype ou d’essais restent à fournir quand elles sont nécessaires à une indication.

1. Sur le poste connecté, télécharger les ressources voulues. Le génome complet décompressé, le cache VEP et les VCF gnomAD peuvent dépasser 1 Go. Le guide indique les sources officielles, les versions compatibles, les index compagnons et les champs attendus. [Téléchargements et configuration par ressource](variant-seul-hors-ligne.md#ajouter-des-ressources-sur-le-poste-déconnecté)
2. Copier les données et index dans **ressources/**. Pour VEP ou tabix, fournir les exécutables et leurs dépendances compatibles avec le poste cible, dans l’espace utilisateur. Utiliser un chemin explicite tel que `ressources/bin/tabix` sous Linux. Pour un poste Windows sans VEP/Perl utilisable, préparer en amont une base d’annotations SQLite avec la commande `index`, puis la déclarer dans `annotation_db`. Ce parcours fonctionne avec le seul interpréteur livré. [Format d’annotation](manuel-annotation-contexte.md)
3. Créer **tandem-resources.json** à côté du lanceur. Utiliser des chemins relatifs à ce fichier pour pouvoir déplacer le dossier entier. Exemple pour un index ClinVar préparé avec `index-clinvar` :

   ```json
   {
     "assembly": "GRCh38",
     "release": "ClinVar local, instantané du laboratoire",
     "clinvar_db": "ressources/clinvar.sqlite"
   }
   ```

4. Relancer `verifier` sur le poste cible. Avec un manifeste, le contrôle ouvre la configuration effective. Il vérifie les paires VCF/index déclarées, affiche les chromosomes trouvés pour les chemins à motif `{chrom}` et contrôle le démarrage de VEP et la présence du cache demandé si VEP est configuré. Classer ensuite un variant témoin dans chaque ressource et chromosome d’intérêt pour contrôler la couverture et les valeurs attendues. Un autre manifeste peut être passé à `verifier`, `classify`, `web` ou `vcf` avec `--resources`.

**Actualiser les données.** Pour une nouvelle livraison Varaico, fermer Tandem, importer le VCF avec `update-varaico export.hg38.vcf.gz --output ressources/varaico.sqlite --release NOM_DE_VERSION`, puis déclarer `"varaico_db": "ressources/varaico.sqlite"` dans le manifeste. Réserver les fichiers du socle au jeu d’origine afin de conserver le contrôle d’intégrité. Pour mettre à jour le logiciel, extraire le nouveau kit dans un dossier voisin, transférer le manifeste et les ressources choisies puis exécuter le contrôle. [Mise à jour et provenance Varaico](litterature-varaico.md)

## Fabriquer les archives une fois pour plusieurs postes

Sur un poste de préparation Linux avec Git et Python 3.12 ou ultérieur, utiliser un clone du dépôt contenant cette fonctionnalité. Le préparateur exporte les fichiers de distribution de la révision Git courante. Il exclut les données de travail locales et inscrit la révision dans `kit.json`. Les archives et leurs empreintes sont déposées dans le dossier choisi.

```sh
python3 packaging/build_kit.py windows-x64 --output dist
python3 packaging/build_kit.py linux-x86_64 --output dist
```

Le runtime Windows est versionné dans le dépôt. Pour Linux, le préparateur télécharge une seule archive CPython 3.13.18, distribution Astral du 1er décembre 2026, puis vérifie son SHA-256. Pour fabriquer le kit sans réseau, fournir l’archive avec `--linux-runtime /chemin/python.tar.gz`. Les notices Linux sont copiées depuis cette même version amont. [Runtime Linux épinglé](https://github.com/astral-sh/python-build-standalone/releases/tag/20261201) · [Conditions Varaico](../acmg_snv/data/varaico-NOTICE.txt) · [Licence de Tandem](../License.txt)
