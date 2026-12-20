"""Offline case analysis with compact disk-backed, per-indication evidence."""

import json
import zlib
from collections import Counter
from contextlib import closing

from .panel_coverage import panel_input
from .exome_data import Research, default_folder
from .exome_effects import reports
from .exome_frequency import frequency_note
from .exome_input import alleles, parse_options
from .exome_indicators import describe
from .exome_mechanism import mechanism_note, panel_review
from .exome_windows import explain
from .exome_missense import observations, support
from .exome_predict import lookup, scores
from .exome_score import assessment, origin
from .exome_review import loss_note, rescue
from .exome_splice import lookup as splice_scores


def create(db):
    db.execute("""CREATE TABLE candidates(
        allele, gene, disease, mode, priority, tie, base, category,
        heterozygous, parent, payload,
        PRIMARY KEY(allele,gene,disease,mode)) WITHOUT ROWID""")


def category(result, options):
    if not result["gene"] or not result["effect"]:
        return "technical"
    if result["effect"] == "intron_variant":
        return "technical"
    if result["gene"] in options["secondary"]:
        return "secondary"
    if not result["disease"]:
        return "research"
    if (result["classification"] or result["provisional"]) in {"B", "LB"}:
        return "low"
    return "primary"


def packed_call(r):
    call = r["call"]
    het = (
        call.get("copies") == 1
        and len(call["gt"].replace("|", "/").split("/")) == 2
    )
    body = zlib.compress(json.dumps(r, ensure_ascii=False).encode(), 1)
    return het, body


def save(db, a, r, options):
    het, body = packed_call(r)
    db.execute(
        """
        INSERT INTO candidates VALUES (?,?,?,?,?,?,?,?,?,?,?)
        ON CONFLICT(allele,gene,disease,mode) DO UPDATE SET
        priority=excluded.priority,tie=excluded.tie,base=excluded.base,
        category=excluded.category,heterozygous=excluded.heterozygous,
        parent=excluded.parent,payload=excluded.payload
        WHERE excluded.priority>priority OR
              (excluded.priority=priority AND excluded.tie>tie)""",
        (
            a.key,
            r["gene"],
            r["disease"],
            r["mode"],
            r["priority"],
            r["tie"],
            r["score"],
            category(r, options),
            het,
            r["origin"],
            body,
        ),
    )


def alpha_provider(engine, resources, allele):
    def annotate(row):
        if row.get("alphamissense") is not None:
            return
        score = lookup(resources.alpha, allele, row, engine.pm1_atlas)
        if score is not None:
            row.update(
                alphamissense=score, alphamissense_source="AlphaMissense hg38"
            )
    return annotate


def prepare_item(engine, resources, item, options, stats):
    a, calls, warnings, line, csq = item
    state = "inconnu" if warnings else origin(calls, options)
    data = resources.lookup(a.key)
    site = resources.population.lookup(a)
    hide = getattr(resources, "hide_frequency", False)
    data["gnomad"] = None if hide else site
    if site:
        stats["gnomad_hits"] += 1
    if warnings:
        stats["quality_flags"] += 1
    splice = splice_scores(resources.splice, a, line)
    alpha = alpha_provider(engine, resources, a)
    panel = panel_input(resources.population, a, site, hide)
    results = list(reports(engine, a, line, csq, panel, splice, hide, alpha))
    if not results:
        stats["unprojected"] += 1
        results = [dict(
            context={}, criteria=[], status="out_of_scope",
            alerts=["Projection indisponible ou hors périmètre."],
        )]
    data["panel_review"] = panel_review(results)
    return state, data, results


def enrich(engine, resources, a, report, data):
    ann = report.get("annotation") or {}
    ctx = report["context"]
    am, window = scores(resources.alpha, a, ann, engine.pm1_atlas)
    obs = observations(engine.pm1_atlas.db, ann, ctx)
    rescue_data = rescue(engine.pm1_atlas.db, ann, ctx)
    weight = resources.hpo_weights.get(ctx.get("gene"), 0.5)
    return dict(
        data,
        alpha=am, alpha_window=window,
        window_note=explain(window), mechanism_note=mechanism_note(report),
        missense=obs,
        rescue=rescue_data,
        pvs1_review=loss_note(ann, rescue_data),
        missense_reason=support(obs, ctx),
        hpo_weight=weight if resources.hits.get(ctx.get("gene")) else 0,
    )


def evaluate(db, engine, resources, item, options, stats):
    a, calls, warnings, _, _ = item
    state, data, results = prepare_item(engine, resources, item, options, stats)
    for report in results:
        gene = report["context"].get("gene")
        hits = resources.hits.get(gene, [])
        values = enrich(engine, resources, a, report, data)
        describe(report, values["gnomad"], values["alpha"])
        r = assessment(report, calls, state, warnings, values, hits, options)
        r["frequency_note"] = frequency_note(
            r["mode"], r["weights"], values.get("gnomad")
        )
        r.update(
            allele=a.key,
            kind=a.kind,
            origin=state,
            call=calls[0],
            quality=warnings,
            observations=values,
            parents=calls[1:],
        )
        save(db, a, r, options)
    stats[a.kind] += 1


def analyze(db, engine, stream, settings, progress=None, provider=Research):
    options = parse_options(settings)
    stats = Counter(internal=bool(settings.get("internal")))
    create(db)
    folder = settings.get("directory") or default_folder()
    source = provider(folder, options["hpo"], settings.get("internal"))
    with closing(source) as resources:
        stats["public_index"] = bool(resources.db)
        stats["alpha_index"] = bool(resources.alpha)
        stats["gnomad"] = resources.population.status
        stats["ontology"] = resources.ontology
        if resources.splice:
            stats["spliceai"] = list(
                resources.splice.execute("SELECT * FROM source")
            )
        if resources.db:
            stats["sources"] = list(
                resources.db.execute("SELECT * FROM source")
            )
        for item in alleles(stream, options, stats):
            evaluate(db, engine, resources, item, options, stats)
            if progress and stats["alternatives"] % 500 == 0:
                progress(stats["alternatives"])
    db.commit()
    return dict(stats)
