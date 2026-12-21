"""Audit top-50 misses, ties and controls separately from ACMG calls."""

import csv
from collections import Counter

from .report import tsv


def outcome(row):
    if not row["A"]:
        if row["categories"] == "research":
            return "recherche"
        return "non_classe"
    if int(row["A"]) <= 50:
        return "retenu"
    if int(row["A_min"]) <= 50:
        return "ex_aequo"
    return "au_dela"


def limits(rows):
    totals = Counter(outcome(row) for row in rows)
    return dict(
        n=len(rows),
        hits=totals["retenu"],
        guaranteed=sum(bool(r["A"]) and int(r["A_max"]) <= 50 for r in rows),
        possible=totals["retenu"] + totals["ex_aequo"],
        missed={k: v for k, v in totals.items() if k != "retenu"},
    )


def missed_case(row, details):
    data = details.get(row["allele"], {})
    return dict(
        allele=row["allele"], gene=row["gene"], rank=row["A"] or None,
        reason=outcome(row), background=row["fond"],
        bounds=[row["A_min"], row["A_max"]] if row["A"] else None,
        clinvar=data.get("clinvar"), selected=data.get("selected"),
    )


def audit(folder, snapshot=None):
    logs = (snapshot or {}).get("meta", {}).get("logs", {})
    details = logs.get("spikes", {}).get("details", {})
    with (folder / "rangs.tsv").open(encoding="utf-8-sig", newline="") as src:
        rows = list(csv.DictReader(src, delimiter="\t"))
    cases = [r for r in rows if r["reference"] == "P/LP"]
    controls = [r for r in rows if r["reference"] == "B/LB"]
    fields = "allele gene fond A A_min A_max B categories clinvar"
    missed = (
        [*(r[k] for k in fields.split()), outcome(r)]
        for r in cases if outcome(r) != "retenu"
    )
    tsv(folder / "manques.tsv", fields + " motif", missed)
    result = {"P/LP": limits(cases)}
    result["missed_targets"] = [
        missed_case(r, details)
        for r in cases if outcome(r) != "retenu"
    ]
    if controls:
        result["B/LB"] = limits(controls)
    return result


def clinical(metrics):
    calls = Counter()
    for row in metrics["matrix"].values():
        calls.update(row)
    return dict(classes=dict(calls), vus=metrics["vus"], n=metrics["n"])


def scope_text(data):
    counts = data["scoped_with_provisional"]
    values = " · ".join(
        f"{code} {counts.get(code, 0)}"
        for code in ("P", "LP", "VUS", "LB", "B")
    )
    return (
        f"<p>Indication de référence, propositions provisoires incluses "
        f"· {values} · sans proposition {counts.get('NA', 0)}. "
        "Ces chiffres ne valent pas validation clinique.</p>"
    )


def table(stats):
    if "clingen" not in stats:
        return ""
    data = stats["clingen"]["all"]
    rows = [
        "<h3>Comparaison aux mentions ClinGen</h3>", scope_text(data),
        "<table cellpadding=5><tr><th>Code<th>Experts +<th>Retrouvés"
        "<th>Même force<th>Suspensions<th>Contre avis négatif avant revue"
    ]
    for code, item in data["retained"].items():
        raw = data["before_panel_guard"][code]
        n = raw.get("applied", 0) - item.get("applied", 0)
        rows.append(
            f"<tr><td>{code}<td>{item.get('expert', 0)}"
            f"<td>{item.get('recovered', 0)}"
            f"<td>{item.get('same_strength', 0)}<td>{n}"
            f"<td>{raw.get('against_negative', 0)}"
        )
    rows.append("</table><p>Le contrôle utilise les avis ClinGen archivés. "
                "Cette comparaison est descriptive et non indépendante.</p>")
    return "".join(rows) + loss_table(stats["clingen"].get("pvs1"))


def display(name, data):
    if "classes" in data["audit"]:
        count = data["audit"]["classes"]
        n = data["audit"]["n"]
        missing = count.get("NA", 0)
        return (
            f"<p>{n - missing}/{n} classes rendues dont "
            f"{count.get('VUS', 0)} VUS. {missing} sans classe.</p>"
            + table(data["audit"])
        )
    text = panel(name, "genebe", data["audit"], "Tandem avec index")
    if "masked" in data:
        text += panel(name, "masque", data["masked"], "ClinVar local masqué")
    return text


def panel(name, folder, data, label):
    link = f"{name}/{folder}"
    c = data["P/LP"]
    m = c["missed"]
    text = (
        f'<p><a href="{link}/rapport.html">{label}</a> · Top 50 '
        f"{c['hits']}/{c['n']} P/LP. Selon les ex æquo, de "
        f"{c['guaranteed']} à {c['possible']}. "
        f'<a href="{link}/manques.tsv">Cibles manquées</a> '
        f"({m.get('ex_aequo', 0)} à égalité au seuil, "
        f"{m.get('recherche', 0)} en recherche, "
        f"{m.get('non_classe', 0)} autres sans rang, "
        f"{m.get('au_dela', 0)} au-delà)."
    )
    if "B/LB" in data:
        b = data["B/LB"]
        text += f" Témoins B/LB dans le Top 50 · {b['hits']}/{b['n']}."
    return text + "</p>"


def experts(folder, result):
    counts = [result[k]["criteria"] for k in ("first", "second")]
    fields = ("recovered", "same_strength", "against_negative")
    rows = []
    for code, expert in counts[0].items():
        if not expert.get("expert") and not any(
            x[code].get("against_negative") for x in counts
        ):
            continue
        row = [code, expert.get("expert", 0), expert.get("unknown_output", 0)]
        row.extend(x[code].get(k, 0) for x in counts for k in fields)
        rows.append(row)
    if rows:
        tsv(
            folder / "experts.tsv",
            "critere expert_positif tandem_indisponible "
            "tandem_retrouve tandem_meme_force tandem_contre_negatif "
            "genebe_retrouve genebe_meme_force genebe_contre_negatif",
            rows,
        )


def loss_table(groups):
    if not groups:
        return ""
    labels = {
        "stop_gained": "Non-sens", "start_lost": "Perte d’initiateur",
        "canonical": "Épissage canonique", "other": "Autre ou combiné",
        "unresolved": "Indication non résolue",
    }
    rows = [
        "<h3>PVS1 par conséquence dans l’indication de référence</h3>",
        "<table cellpadding=5><tr><th>Conséquence<th>Experts +"
        "<th>Retrouvés<th>Même force<th>Suspensions<th>OpenSpliceAI",
    ]
    for key, label in labels.items():
        counts = groups.get(key)
        if counts:
            rows.append(
                f"<tr><td>{label}<td>{counts['expert']}"
                f"<td>{counts['recovered']}<td>{counts['same_strength']}"
                f"<td>{counts['suspended']}"
                f"<td>{counts.get('model_available', '—')}"
            )
    return "".join(rows) + "</table>"
