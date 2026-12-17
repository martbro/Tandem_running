"""Paired offline reports. Always preserve abstentions and provenance."""

import csv
from collections import Counter
from html import escape

from .common import fingerprint, keys, save
from .criteria import audit, differences
from .exomes import variants
from .metrics import compare, evaluate
from .ranking import performance, ranks


def tsv(path, fields, rows):
    with path.open("x", encoding="utf-8-sig", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def validate(doc, inputs):
    if (
        doc["build"] != "GRCh38"
        or set(doc["calls"]) != set(inputs)
        or doc["inputs"] != fingerprint(sorted(inputs))
    ):
        raise ValueError("Instantanés incompatibles.")


def meta(doc):
    return dict(
        tool=doc["tool"],
        created=doc["created"],
        sha256=fingerprint(doc),
        inputs=doc["inputs"],
        resources=doc["meta"],
    )


def scoped(ref, row):
    """Compare explicit ClinGen scope only when it is actually returned."""
    if "met" not in ref or ("contexts" not in row and "mode" not in row):
        return row
    matches = [
        r
        for r in row.get("contexts", [row])
        if (r.get("disease") or "").lower() == ref["disease"]
        and r.get("gene") == ref["gene"]
        and r.get("mode") == ref["mode"]
    ]
    return matches[0] if len(matches) == 1 else dict(row, criteria=None)


def summary(refs, doc):
    raw = doc["calls"]
    calls = {r["key"]: scoped(r, raw[r["key"]]) for r in refs}
    results = evaluate(refs, raw)
    flat = [raw[k].get("contexts", [raw[k]]) for k in calls]
    results.update(
        status=Counter(raw[k]["status"] for k in calls),
        proposed=sum(
            any(r.get("provisional") for r in group) for group in flat
        ),
        with_assertion=sum(
            bool({"PP5", "BP6"} & set(c["criteria"] or {}))
            for c in calls.values()
        ),
        criteria=audit(refs, calls),
        strata={
            s: evaluate([r for r in refs if r.get("effect") == s], raw)
            for s in sorted({r["effect"] for r in refs if r.get("effect")})
        },
    )
    return results, calls


def variants_table(refs, a, b):
    for ref in refs:
        key = ref["key"]
        x, y = a[key], b.get(key, {})
        yield [
            key,
            ref["gene"],
            ref.get("effect"),
            ref["truth"],
            x["prediction"],
            x["status"],
            x.get("transcript"),
            y.get("prediction"),
            y.get("status"),
            y.get("transcript"),
            x.get("gene"),
            y.get("gene"),
            ref.get("id"),
        ]


def classes(out, refs, first, second):
    result, a = summary(refs, first)
    data = {"first": result}
    other = {}
    if second:
        other = second["calls"]
        data["second"], b = summary(refs, second)
        data["paired"] = compare(refs, first["calls"], other)
        data["tx_mismatch"] = sum(
            bool(x and y and x != y)
            for k in a
            for x, y in [(a[k].get("transcript"), b[k].get("transcript"))]
        )
        discordances(out, refs, a, b)
    tsv(
        out / "classes.tsv",
        "allele gene consequence reference A statut_A tx_A B statut_B tx_B "
        "gene_A gene_B id",
        variants_table(refs, first["calls"], other),
    )
    return data


def discordances(out, refs, a, b):
    rows = (
        row for r in refs for row in differences(r, a[r["key"]], b[r["key"]])
    )
    tsv(
        out / "discordances.tsv",
        "allele gene id code expert A B tx_A tx_B",
        rows,
    )


def ranked(out, study, first, second):
    bounds = ({}, {})
    a = ranks(study, first, bounds[0])
    b = ranks(study, second, bounds[1]) if second else {}
    info = first["meta"].get("logs", {}).get("spikes", {}).get("details", {})
    cases = study["cases"]
    rows = rank_table(cases, a, b, info, bounds)
    tsv(
        out / "rangs.tsv",
        "allele gene fond reference A B clinvar categories "
        "A_min A_max B_min B_max",
        rows,
    )
    result = dict(
        collisions=study["collisions"], ranks=performance(cases, a, b)
    )
    for label, known in (("absent", False), ("present", True)):
        group = [
            r for r in cases if info.get(r["key"], {}).get("clinvar") is known
        ]
        if group:
            result[label] = performance(group, a, b)
    return result


def rank_table(cases, a, b, info, bounds):
    for row in cases:
        key = row["key"]
        data = info.get(key, {})
        yield [
            key,
            row["gene"],
            row["base"],
            row["truth"],
            a[key],
            b.get(key),
            data.get("clinvar"),
            ",".join(data.get("categories", [])),
            *bounds[0].get(key, [None, None]),
            *bounds[1].get(key, [None, None]),
        ]


def report(out, refs, first, second=None, follow=None, partial=None):
    ranking = isinstance(refs, dict)
    inputs = variants(refs) if ranking else keys(refs)
    if not inputs or (not ranking and len(refs) != len(inputs)):
        raise ValueError("Cohorte vide ou dupliquée.")
    docs = [first, second] if second else [first]
    for doc in docs:
        validate(doc, inputs)
    out.mkdir(parents=True, exist_ok=False)
    if ranking:
        data = ranked(out, refs, first, second)
    else:
        data = classes(out, follow or refs, first, second)
    data.update(sources=list(map(meta, docs)), cohort=fingerprint(refs))
    if partial:
        data["partial"] = partial
    if follow:
        data.update(followup=fingerprint(follow), initial=len(refs))
        save(out / "reevaluations.json", follow)
    save(out / "resultats.json", data)
    page(out, data)
    return data


def cells(data):
    yield from main_cells(data)
    if "absent" in data:
        for name, group in main_cells({"ranks": data["absent"]}):
            yield "Hors index ClinVar · " + name, group


def main_cells(data):
    if "ranks" in data:
        for truth, section in data["ranks"].items():
            for n, r in section["first"]["recall"].items():
                yield (
                    f"{truth} · Top {n}",
                    [
                        section[k]["recall"][n]
                        for k in ("first", "second")
                        if k in section
                    ],
                )
        return
    for key, name in [
        ("coverage", "Couverture"),
        ("positive_recall", "Rappel P/LP"),
        ("benign_recall", "Rappel B/LB"),
        ("group_agreement", "Accord par groupe"),
        ("exact", "Accord à cinq classes"),
    ]:
        yield name, [data[k][key] for k in ("first", "second") if k in data]


def display(x):
    if not x["n"]:
        return "—"
    a, b = x["ci95"]
    return (
        f"{x['hits']} / {x['n']} · {x['rate']:.1%} "
        f"<small>[{a:.1%} – {b:.1%}]</small>"
    )


def label(source):
    return escape(source["resources"].get("label", source["tool"]))


def page(out, data):
    tools = "".join(f"<th>{label(s)}" for s in data["sources"])
    body = ""
    for name, group in cells(data):
        body += "<tr><th>" + escape(name)
        body += "".join("<td>" + display(x) for x in group)
    note = legend(data)
    details = notes(data)
    html = f"""<!doctype html><html lang="fr"><meta charset="utf-8">
<title>Tandem · Comparaison</title><style>
body{{font:16px system-ui;color:#183445;margin:5% auto;max-width:980px}}
table{{width:100%;border-collapse:collapse}}
td,th{{padding:14px;text-align:left}}
tr:nth-child(odd){{background:#eef6fa}}small{{display:block;color:#465b65}}
</style><h1>Tandem · Comparaison de recherche</h1>
<p>{note} · GRCh38 · Intervalles de Wilson à 95 % indicatifs.
Les observations peuvent être corrélées.
Les abstentions restent au dénominateur.</p>
<table><tr><th>Mesure{tools}{body}</table>
<p>{details}</p>
<a href="resultats.json">Détails et provenance</a></html>"""
    (out / "rapport.html").write_text(html, encoding="utf-8")


def legend(data):
    note = (
        "Comparaison appariée"
        if len(data["sources"]) == 2
        else "Un seul moteur évalué"
    )
    if data.get("partial"):
        note += " · Sous-ensemble partiel"
    return note


def notes(data):
    if "ranks" in data:
        gene = any(s["tool"] == "GeneBe" for s in data["sources"])
        prefix = "Rang GeneBe dérivé du score ACMG. " if gene else ""
        return prefix + (
            "Le rappel B/LB "
            "mesure la remontée de témoins. Hors index signifie absent "
            "du seul index ClinVar de Tandem. "
            '<a href="rangs.tsv">Rangs et bornes des ex æquo</a>'
        )
    text = [
        'Les sources peuvent se recouper. <a href="classes.tsv">Classes</a>'
    ]
    if "second" in data:
        text.append('<a href="discordances.tsv">Critères discordants</a>')
    for i, k in enumerate(("first", "second")):
        if k not in data:
            continue
        r = data[k]
        tool = label(data["sources"][i])
        text.append(
            f"{tool} · {r['vus']} VUS · {r['proposed']} propositions "
            f"à revoir · {r['with_assertion']} avec PP5 ou BP6"
        )
    return "<br>".join(text)
