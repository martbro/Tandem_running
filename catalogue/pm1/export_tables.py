"""Export human-readable tables from a built PM1 atlas."""

import argparse
import csv
import gzip
import io
import sqlite3
from pathlib import Path
from contextlib import closing

GENES = """
WITH features AS (SELECT gene,count(*) AS n FROM feature GROUP BY gene),
 mapped AS (SELECT gene,count(DISTINCT tx) AS n FROM mapping GROUP BY gene),
 indications AS (SELECT gene,count(*) AS n FROM indication GROUP BY gene),
 transcripts AS (SELECT gene,count(*) AS n FROM mane GROUP BY gene),
 scopes AS (SELECT gene,count(*) AS n,sum(status='excluded') AS excluded,
            sum(status='no_gene_rule') AS no_rule FROM scope GROUP BY gene),
 rules AS (SELECT gene,count(DISTINCT spec) AS n FROM region GROUP BY gene)
SELECT g.hgnc,g.symbol,g.name,g.type,coalesce(i.n,0),coalesce(t.n,0),coalesce(f.n,0),coalesce(m.n,0),
coalesce(s.n,0),coalesce(s.excluded,0),coalesce(s.no_rule,0),coalesce(r.n,0)
FROM gene g LEFT JOIN features f ON g.symbol=f.gene LEFT JOIN mapped m ON g.symbol=m.gene
LEFT JOIN indications i ON g.symbol=i.gene LEFT JOIN transcripts t ON g.symbol=t.gene
LEFT JOIN scopes s ON g.symbol=s.gene LEFT JOIN rules r ON g.symbol=r.gene ORDER BY g.symbol
"""
ALLELES = """
WITH hits AS (
SELECT a.allele,r.gene,r.tx,m.protein,a.refaa,a.pos,a.altaa,s.disease,r.mode,r.spec,r.strength,s.url,
row_number() OVER (PARTITION BY a.allele,r.tx,r.spec,s.disease,r.mode
ORDER BY CASE r.strength WHEN 'strong' THEN 3 WHEN 'moderate' THEN 2 ELSE 1 END DESC) AS priority
FROM region r JOIN allele_map a ON r.tx=a.tx AND a.pos BETWEEN r.start AND r.end
JOIN mane m ON m.tx=r.tx JOIN scope s ON s.gene=r.gene AND s.spec=r.spec AND s.rule_set=r.rule_set
WHERE r.aa='' OR r.aa=a.refaa)
SELECT replace(substr(allele,4),':','-'),gene,tx,protein,refaa,pos,altaa,disease,mode,spec,strength,url
FROM hits WHERE priority=1 ORDER BY gene,tx,pos,allele,disease,mode,spec
"""
SCOPES = """
SELECT s.gene,s.disease,s.mode,s.spec,s.rule_set,s.status,EXISTS(
 SELECT 1 FROM region r WHERE r.gene=s.gene AND r.spec=s.spec AND r.rule_set=s.rule_set
) AS regle_proteique,s.url,s.details FROM scope s ORDER BY s.gene,s.disease,s.spec
"""


def export(database, dest):
    with closing(sqlite3.connect(database.as_uri() + "?mode=ro", uri=True)) as db:
        for name, headers, query in [
            (
                "genes",
                "hgnc gene nom type_locus indications transcrits_MANE annotations_UniProt transcrits_UniProt_identiques perimetres_VCEP perimetres_exclus perimetres_sans_region specifications_executees",
                GENES,
            ),
            (
                "alleles",
                "allele_GRCh38 gene transcrit proteine ref_aa position_aa alt_aa maladie transmission specification force_regionale source",
                ALLELES,
            ),
            (
                "specifications",
                "gene maladie transmission specification jeu_de_regles statut_source regle_proteique source texte_PM1_JSON",
                SCOPES,
            ),
        ]:
            with (
                (dest / (name + ".tsv.gz")).open("wb") as target,
                gzip.GzipFile(
                    filename="", fileobj=target, mode="wb", mtime=0
                ) as zipped,
                io.TextIOWrapper(zipped, encoding="utf-8", newline="") as output,
            ):
                writer = csv.writer(output, delimiter="\t", lineterminator="\n")
                writer.writerow(headers.split())
                writer.writerows(db.execute(query))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    export(args.database.resolve(), args.destination)
