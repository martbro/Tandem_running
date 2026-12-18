"""Shared classification workflow for the browser and the batch command."""

import re
import json
from pathlib import Path

from . import __version__
from .ann_mane import ManeStore
from .ann_vcf import merge_predictions
from .annotations import AnnotationStore, Reference, readonly_db
from .combination import (
    apply_caps, opposing_evidence, remove_duplicates, remove_incompatible,
    suppress_pm2, total_and_class,
)
from .criteria import (
    INACTIVE, apply_overrides, assign_points, fill_records, is_generic_strength,
    note, signed_rows,
)
from .exome_comparison import compare, public_candidates
from .exome_discordance import reconcile
from .exome_mechanism import mechanism
from .exome_specific import apply_specific
from .exome_splice import apply as apply_splice
from .exome_vep import apply as apply_site
from .family import assess_family
from .pm1_atlas import PM1Atlas
from .screening import counts_mode, load_replications, screening
from .precomputed_rules import evaluate_precomputed
from .precompute import residue_candidates
from .gene_catalog import VCEP, align_evidence_diseases, eligible, get_gene_catalog, safe_identity
from .expert_repo import add_expert_observations, expert_records
from .functional import functional_evidence, load_ps3
from .model import STRENGTHS
from .offline_evidence import Evidence, clinvar_records, enrich
from .offline_sources import add_predictions, annotate_vep, population, read_resources
from .panel_frequency import evaluate_panel
from .panel_reference import PanelReference
from .rules import assess
from .rule_prediction import splice_effect_predicted
from .selection import (
    annotation_context, brief_annotation, catalog_transcripts, choose_annotation, combine_annotations, prepare_context,
    select_consequence,
)
from .track_cache import apply_tracks
from .varaico import DEFAULT_DB, LiteratureIndex, annotate_report
from .vcep import Catalog, apply_profile, catalog_specification, vcep_level


class Classifier:
    """Resources are opened locally and reused across variants."""

    def __init__(
        self, annotation_db=None, reference=None, vcep_dir=None, ps3=None,
        mane_db=None, resources=None,
    ):
        self.resources = read_resources(resources)
        self.pm1_atlas = PM1Atlas()
        self.counts_mode = counts_mode(self.resources.get("screening_counts", "tie"))
        self.screening_regions = load_replications(self.resources.get("screening_regions"), self.pm1_atlas)
        data_dir = Path(__file__).with_name("data")
        self.criterion_inputs = json.loads((data_dir / "criterion-inputs.fr.json").read_text(encoding="utf-8"))
        self.missense_specs = json.loads((data_dir / "missense-specifications.json").read_text(encoding="utf-8"))
        self.evidence = Evidence(self.resources.get("evidence_db"))
        self.literature = LiteratureIndex(self.resources.get("varaico_db", DEFAULT_DB))
        self.reviewed_papers = Evidence.from_jsonl(Path(__file__).with_name("data") / "literature-reviewed.jsonl")
        clinvar = self.resources.get("clinvar_db")
        self.clinvar = readonly_db(clinvar) if clinvar else None
        self.experts = readonly_db(self.resources.get("experts_db") or Path(__file__).with_name("data") / "clingen-evidence.sqlite")
        tables = {r[0] for r in self.experts.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        self.precalc = None
        if "precalc_source" in tables:
            self.precalc = self.experts.execute("SELECT sha256 FROM precalc_source").fetchone()[0]
        tracks = self.resources.get("tracks_db") or Path(__file__).with_name("data") / "gnomad-exomes-sites.sqlite"
        self.tracks = readonly_db(tracks)
        self.track_release = self.tracks.execute("SELECT release FROM track_release").fetchone()[0]
        reference = reference or self.resources.get("reference")
        annotation_db = annotation_db or self.resources.get("annotation_db")
        mane_db = mane_db or self.resources.get("mane_db")
        vcep_dir = vcep_dir or self.resources.get("vcep_dir")
        ps3 = ps3 or self.resources.get("ps3")
        self.reference = Reference(reference) if reference else None
        self.store = AnnotationStore(annotation_db)
        if self.resources and self.reference and not mane_db:
            mane_db = Path(__file__).with_name("data") / "mane-v1.5.sqlite"
        self.mane = ManeStore(mane_db, self.reference)
        self.panel = self.panel_mane = None
        if not reference and not annotation_db and not mane_db:
            data = Path(__file__).with_name("data")
            self.panel = PanelReference(data / "mane-grch38-bases.sqlite")
            self.panel_mane = ManeStore(data / "mane-v1.5.sqlite", self.panel)
        self.catalog = Catalog(vcep_dir)
        self.ps3 = load_ps3(ps3)

    def close(self):
        self.pm1_atlas.close()
        self.literature.close()
        self.reviewed_papers.close()
        self.evidence.close()
        self.experts.close()
        self.tracks.close()
        if self.clinvar:
            self.clinvar.close()
        if self.panel:
            self.panel_mane.close()
            self.panel.close()
        self.mane.close()
        self.store.close()
        if self.reference:
            self.reference.close()

    def classify(
        self, variant, context, annotation=None, overrides=None, ps3=None,
        *, local_population=None, local_splice=None, local_site=None,
        local_alpha=None,
    ):
        context = prepare_context(context)
        if self.reference:
            self.reference.check(variant)
        vep = isinstance(annotation, list) and all(
            item.get("source") == "VEP INFO/CSQ" for item in annotation
        )
        bundled = bool(
            self.panel and (not annotation or vep)
            and self.panel.interval(variant.chrom, variant.pos)
        )
        if bundled:
            self.panel.check(variant)
            rows = self.panel_mane.lookup(variant)
            if annotation:
                rows = combine_annotations(rows, annotation)
        else:
            rows = self.annotations(variant, annotation)
        notes = add_predictions(variant, rows, self.resources.get("predictions", [])) if rows else []
        panel_site = None
        if local_population and "gnomad" not in self.resources:
            if not any(
                k.startswith(("population_", "popmax_"))
                for row in rows for k in row
            ):
                panel_site = local_site
            rows = [
                row if any(k.startswith(("population_", "popmax_"))
                           for k in row)
                else local_population | row for row in rows
            ]
        if rows and "gnomad" in self.resources:
            site, message = population(variant, self.resources["gnomad"])
            rows = [row if any(k.startswith(("population_", "popmax_")) for k in row)
                    else site | row for row in rows]
            notes.append(message)
        if rows:
            notes.extend(apply_tracks(self.tracks, self.track_release, variant, rows, self.resources))
        for row in rows:
            if local_splice:
                apply_splice(row, local_splice)
            if local_site:
                apply_site(row, local_site)
            if local_alpha and row.get("gene") == "BMPR2":
                local_alpha(row)
        # Keep patient observations and manual overrides within their original indication.
        pasted = [annotation] if isinstance(annotation, dict) else annotation or []
        vep_only = bool(pasted) and all(row.get("source") == "VEP INFO/CSQ" for row in pasted)
        automatic = not any(context.values()) and not overrides and not ps3 and (
            self.resources or not annotation or vep_only)
        hypotheses = clinical_scopes(rows, self.evidence) if automatic else []
        contexts = [context | scope for scope in hypotheses] or [context]
        literature = self.literature.lookup(variant)
        reports = []
        for clinical in contexts:
            report = base_report(variant, clinical)
            report["reference_checked"] = bool(self.reference or bundled)
            if hypotheses:
                report["hypothesis"] = dict(clinical)
            if bundled:
                report["resource_release"] = "GRCh38 UCSC hg38 / NCBI MANE 1.5"
            report["alerts"].extend(notes)
            if self.resources:
                report["resource_release"] = self.resources["release"]
            self._classify(
                variant, clinical, rows, report, overrides, ps3, panel_site
            )
            if not report["criteria"]:
                report["criteria"] = list(fill_records({}).values())
            if report["annotation"] and report["context"].get("disease"):
                aliases = report.get("gene_catalog", {}).get("disease_aliases", ())
                refs = expert_records(self.experts, report["annotation"], report["context"], aliases)
                add_expert_observations(report, refs)
                if self.precalc:
                    report["precalculation_sha256"] = self.precalc
                    ctx = report["context"]
                    if ctx.get("transcript") and ctx.get("inheritance"):
                        candidates = residue_candidates(self.experts, report["annotation"], ctx,
                                                        {ctx["disease"], *aliases})
                        candidates.extend(public_candidates(
                            self.pm1_atlas.db, self.panel_mane or self.mane,
                            report, candidates,
                        ))
                        for criterion in report["criteria"]:
                            related = [c for c in candidates if c["code"] == criterion["code"]]
                            if related:
                                criterion["comparator_candidates"] = related
            for criterion in report["criteria"]:
                if criterion["status"] == "not_evaluable":
                    criterion["review_inputs"] = self.criterion_inputs[criterion["code"]]
            if "pm1_atlas" not in report:
                report["pm1_atlas"] = self.pm1_atlas.observations(report.get("annotation") or {}, report["context"], variant.key)
            report["screening"] = screening(report, self.screening_regions, self.counts_mode)
            annotate_report(report, literature)
            reports.append(report)
        if len(reports) == 1:
            return reports[0]
        summary = base_report(variant, context)
        summary.update(varaico=literature, reference_checked=bool(self.reference or bundled), disease_reports=reports,
                       status="multiple_contexts", resource_release=reports[0].get("resource_release"))
        summary["alerts"].append("Plusieurs indications possibles. Chaque hypothèse a sa propre évaluation.")
        eligible_reports = [r for r in reports if r["screening"]["eligible"]]
        if eligible_reports:
            best = min(eligible_reports, key=lambda r: (
                -r["screening"]["rank_score"], -r["screening"]["tie_break"], -(r["score"] or 0),
                *(r["context"].get(k) or "" for k in ("gene", "disease", "inheritance", "transcript")),
            ))
            summary["screening_best"] = dict(best["screening"], context=best["context"])
        return summary

    def _classify(
        self, variant, context, rows, report, overrides, ps3, site=None
    ):
        catalogue = get_gene_catalog()
        if not rows:
            self.prefill(report, catalogue, [])
            if not context.get("gene") and not any(context.values()):
                return stop(report, "needs_context" if not self.resources else "not_evaluable",
                            "Aucune annotation locale pour cet allèle. Pour élargir la couverture MANE, fournir le FASTA GRCh38 et VEP ou un index d’annotations (guide hors ligne).")
            if not report["context"]["inheritance"]:
                return stop(report, "needs_context", "Renseignez la transmission.")
            return stop(report, "not_evaluable", "Annotation GRCh38 absente.")
        rows, transcripts = catalog_transcripts(rows, context, catalogue)
        report["candidates"] = [brief_annotation(row) for row in rows]
        # A reviewed disease-specific transcript may precede the general MANE ranking.
        # An explicit transcript still takes precedence.
        if self.evidence.db and context.get("disease") and context.get("inheritance") and not context.get("transcript"):
            curated = []
            for row in annotation_context(rows, context):
                if not row.get("transcript") or not select_consequence(row):
                    continue
                scope = context | {"gene": row.get("gene"), "transcript": row["transcript"]}
                prepared, card = catalogue.prefill(scope, scope["gene"])
                candidate = dict(row, key=variant.key, consequence=select_consequence(row))
                flags = {r["lof"]["transcript_relevant"] for r in self.evidence.records(
                    candidate, prepared, card.get("disease_aliases", ())) if r["kind"] == "card"
                    and "transcript_relevant" in r.get("lof", {})}
                if flags == {True}:
                    curated.append(row)
            if curated:
                rows = curated
        selected, message = choose_annotation(rows, context)
        if message:
            if transcripts:
                report["gene_catalog"] = {"transcripts": transcripts}
            return stop(report, "needs_context", message)
        selected.setdefault("key", variant.key)
        selected.setdefault("variant_id", variant.key)
        evaluable_annotation = apply_annotation(report, selected)
        self.prefill(report, catalogue, transcripts)
        if not evaluable_annotation:
            return report
        if not report["context"]["inheritance"]:
            return stop(report, "needs_context", "La transmission du variant reste à préciser.")
        aliases = report["gene_catalog"].get("disease_aliases", ())
        records = self.evidence.records(selected, report["context"], aliases)
        bundled = self.reviewed_papers.records(selected, report["context"], aliases)
        records.extend(record for record in bundled if record not in records)
        if records:
            report["local_evidence"] = records
        leads = clinvar_records(self.clinvar, selected)
        if leads:
            report["clinvar_observations"] = leads
        decisions = enrich(report, selected, records)
        return self.evaluate(
            report, selected, overrides, (ps3, self.ps3), decisions, site
        )

    @staticmethod
    def prefill(report, catalogue, transcripts):
        context = report["context"]
        values, details = catalogue.prefill(context, context.get("gene"))
        details["transcripts"] = transcripts
        report.update(context=values, gene_catalog=details)

    def annotations(self, variant, annotation):
        database = self.store.lookup(variant)
        mane = self.mane.lookup(variant)
        if "vep" in self.resources:
            vep = annotate_vep(variant, self.resources["vep"], str(self.reference.path))
            # VEP hgvs uses Feature (ENST), whereas the local MANE model uses NM.
            # Group the explicitly paired MANE records without relabeling their HGVS.
            native = {(r["gene"], r["transcript"]): r for r in mane}
            additional = []
            for row in vep:
                tags = row["vep"]
                accession = tags.get("MANE_SELECT") or tags.get("MANE_PLUS_CLINICAL")
                match = native.get((row.get("gene"), accession))
                if match is None:
                    additional.append(row)
                else:
                    match["vep"] = tags
                    merge_predictions(match, row)
            database = combine_annotations(additional, database)
        pasted = [annotation] if isinstance(annotation, dict) else annotation
        pasted = pasted or []
        return combine_annotations(combine_annotations(mane, database), pasted)

    def evaluate(
        self, report, annotation, overrides, laboratory_tables, decisions,
        site=None,
    ):
        context = report["context"]
        card = report["gene_catalog"]
        disease = card["canonical_disease"] or context.get("disease")
        resolution = self.catalog.resolve(context.get("gene"), disease, context["inheritance"])
        profile = catalog_specification(resolution, card["profiles"])
        if profile and not context.get("vcep_specification"):
            context["vcep_specification"] = profile
            card["applied"]["vcep_specification"] = profile
        report["vcep"] = resolution
        report["alerts"].extend(resolution["alerts"])
        if self.vcep_exclusion_needed(report, resolution):
            return report
        spec = mechanism(report, annotation)
        generic = not resolution["matches"]
        aliases = card.get("disease_aliases", ())
        clinical_annotation = align_evidence_diseases(annotation, context, aliases)
        rows = self.criteria(clinical_annotation, context, resolution)
        allowed = strength_check(resolution, context, annotation, rows)
        functional = functional_evidence(
            annotation, context, report["variant"]["key"], laboratory_tables, aliases,
        )
        if functional:
            add_functional(rows, functional, allowed)
        curated_decisions(report, rows, decisions, allowed)
        evaluate_precomputed(report, clinical_annotation, rows, allowed,
                             self.experts if self.precalc else None, self.missense_specs)
        evaluate_panel(
            report, clinical_annotation, rows, allowed, site, self.experts
        )
        store = self.panel_mane or self.mane
        compare(spec, store, report, clinical_annotation, rows, allowed)
        self.pm1_atlas.evaluate(report, clinical_annotation, rows, allowed)
        apply_overrides(rows, overrides, allowed)
        apply_specific(spec, store, report, clinical_annotation, rows, allowed)
        reconcile(self.experts, report, clinical_annotation, rows, spec)
        if (rows["PM1"].get("origin") == "pm1_atlas" and rows["PM1"]["status"] == "applied"
                and any(rows[c]["status"] == "applied" for c in ("PM5", "PP2", "PVS1"))):
            note(rows["PM1"], "Cotation automatique suspendue pour vérifier l’indépendance des critères.")
        hard_alerts = combination_alerts(rows, annotation, generic)
        report["alerts"].extend(hard_alerts)
        report["criteria"] = list(rows.values())
        return finish(report, rows, hard_alerts, generic)

    def vcep_exclusion_needed(self, report, resolution):
        context = report["context"]
        if resolution["matches"] or not self.catalog.for_gene(context["gene"]):
            return False
        gene = context["gene"]
        resolution["other_scopes"] = self.catalog.for_gene(gene)
        disease = report["gene_catalog"]["canonical_disease"] or context["disease"]
        if self.catalog.for_disease(gene, disease):
            stop(report, "needs_context",
                 "Transmission incompatible avec le VCEP de cette maladie.")
            return True
        if str(context.get("vcep_exclusion_reason") or "").strip():
            return False
        stop(report, "review_required",
             "Un VCEP existe pour un autre contexte. Vérifiez son périmètre "
             "ou documentez la raison de son exclusion.")
        return True

    def criteria(self, annotation, context, resolution):
        if not resolution["matches"]:
            return fill_records(assess(annotation, context) | assess_family(
                annotation, context,
            ))
        rows = fill_records({})
        for row in rows.values():
            if row["code"] not in INACTIVE:
                row["reason"] = "Évaluer selon la spécification VCEP affichée."
                row["source"] = "ClinGen CSpec"
        exact_keys = {m["key"] for m in resolution["matches"] if m["exact"]}
        selected_key = context.get("vcep_specification") or (next(iter(exact_keys)) if len(exact_keys) == 1 else None)
        if selected_key and any(m["exact"] and m["key"] == selected_key for m in resolution["matches"]):
            for code, row in rows.items():
                if code in INACTIVE:
                    continue
                levels = ("standalone",) if code == "BA1" else STRENGTHS
                policy = {level: vcep_level(resolution, code, level, selected_key) for level in levels}
                row["vcep_allowed_strengths"] = [level for level, ok in policy.items() if ok]
                row["source"] = f"ClinGen CSpec {selected_key}"
                if all(ok is False for ok in policy.values()):
                    row.update(status="not_applicable", reason="Ce VCEP exclut toutes les forces de ce critère.")
        # The published RS1 VCEP specifies these two coding intervals explicitly
        # for nonsense variants. Other consequences retain their own decision tree.
        if (selected_key == "GN126@1.0" and context.get("gene") == "RS1"
                and context.get("inheritance") == "XL"
                and context.get("transcript") == "NM_000330.4"
                and annotation.get("consequence") == "stop_gained"
                and any(m["exact"] and m["key"] == selected_key
                        and m["disease"] == "MONDO:0010725" for m in resolution["matches"])):
            match = re.fullmatch(r"NM_000330\.4:c\.(\d+)[ACGT]>[ACGT]", annotation.get("hgvsc") or "")
            if match and 1 <= int(match[1]) <= 677:
                level = "very_strong" if int(match[1]) <= 671 else "strong"
                if vcep_level(resolution, "PVS1", level, selected_key) is True:
                    rows["PVS1"].update(status="applied", strength=level,
                        reason=f"Variant non-sens {match[0]} dans l’intervalle publié par le VCEP RS1.",
                        source="https://cspec.genome.network/cspec/ui/svi/doc/GN126?version=1.0",
                        evidence_ids=[f"nonsense:{annotation['key']}:{context['transcript']}"])
        profile = resolution.get("profile")
        if profile:
            for code, assessment in apply_profile(
                profile, annotation, context, rows,
            ).items():
                rows[code].update(assessment)
        return rows


def clinical_scopes(rows, evidence, include_all=False):
    """Enumerate disease hypotheses independently, retaining uncertain contexts for review."""
    genes = sorted({
        r["gene"] for r in rows
        if r.get("gene") and (include_all or select_consequence(r))
    })
    scopes = []
    for gene in genes:
        cards = get_gene_catalog().lookup(gene)
        diseases = {}
        observations = [r for r in rows if r.get("gene") == gene]
        specified = {r["disease"] for r in observations if r.get("disease")}
        if specified and all(r.get("disease") for r in observations):
            selected_cards = [c for disease in specified for c in get_gene_catalog().disease_rows(cards, disease)]
            cards = selected_cards
            for disease in specified:
                if not get_gene_catalog().disease_rows(cards, disease):
                    diseases[disease] = {""}
        for card in cards:
            if eligible(card) or (safe_identity(card) and card["statut_association"] == VCEP):
                diseases.setdefault(card["disease_id"], set()).add(card["inheritance"])
        for annotation in rows:
            if annotation.get("gene") == gene:
                for disease, mode in evidence.card_scopes(annotation):
                    diseases.setdefault(disease, set()).add(mode)
        if not diseases:
            scopes.append({"gene": gene})
        for disease, modes in sorted(diseases.items()):
            for mode in sorted(modes - {""} or {""}):
                scopes.append({"gene": gene, "disease": disease, "inheritance": mode})
    return scopes


def curated_decisions(report, rows, records, allowed):
    scope = report["context"].get("vcep_specification") if report["vcep"]["matches"] else "ACGS 2026"
    if not scope:
        exact = {m["key"] for m in report["vcep"]["matches"] if m["exact"]}
        if len(exact) == 1:
            scope = next(iter(exact))
    by_code = {}
    if report["vcep"]["matches"] and not any(
            m["exact"] and m["key"] == scope for m in report["vcep"]["matches"]):
        return
    for record in records:
        decision = record["evaluation"]
        if scope and scope == decision["specification"]:
            by_code.setdefault(decision["code"], []).append(record)
    for code, matches in by_code.items():
        strengths = {r["evaluation"]["strength"] for r in matches}
        if len(strengths) != 1 or not all(allowed(code, r["evaluation"]["strength"], r["evaluation"])
                                          for r in matches):
            report["alerts"].append(f"{code} : forces documentées discordantes ou hors spécification.")
            continue
        row = rows[code]
        if row["status"] in {"applied", "not_applicable"}:
            continue
        row.update(status="applied", strength=strengths.pop(), origin="curated",
                   reason=" | ".join(r["evaluation"]["reason"] for r in matches),
                   evidence_ids=[r["evidence_id"] for r in matches],
                   source=" | ".join(f"{r['source']} ({r['version']})" for r in matches))


def base_report(variant, context):
    return {
        "schema_version": 1, "software_version": __version__,
        "framework": "ACGS 2026", "variant": variant.as_dict(),
        "context": context,
        "annotation": None, "status": "not_evaluable", "classification": None,
        "score": None, "alerts": [], "criteria": [], "reference_checked": False,
    }


def stop(report, status, message):
    report["status"] = status
    report["alerts"].append(message)
    return report


def reporting_transcript(selected, requested):
    """Use a documented version of the selected accession when available."""
    transcript = selected.get("transcript") or requested or ""
    hgvsc = selected.get("hgvsc")
    prefix = hgvsc.partition(":")[0] if isinstance(hgvsc, str) and ":" in hgvsc else ""
    for candidate in (requested, prefix):
        if candidate and candidate.partition(".")[0] == transcript and versioned_transcript(candidate):
            return candidate
    return transcript


def versioned_transcript(value):
    return isinstance(value, str) and bool(re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*\.[1-9][0-9]*", value))


def apply_annotation(report, selected):
    report["annotation"] = selected
    context = report["context"]
    context["disease"] = context.get("disease") or selected.get("disease", "")
    context["gene"] = context.get("gene") or selected.get("gene", "")
    transcript = reporting_transcript(selected, context.get("transcript"))
    context["transcript"] = transcript
    consequence = select_consequence(selected)
    if not selected.get("consequence"):
        stop(report, "not_evaluable", "Conséquence moléculaire non renseignée.")
    elif not consequence:
        stop(report, "out_of_scope", "Hors périmètre codant ou épissage.")
    elif not context["gene"] or not context["transcript"]:
        stop(report, "needs_context", "Gène et transcrit clinique requis.")
    else:
        selected["all_consequences"] = selected["consequence"]
        selected["consequence"] = consequence
        return True
    return False


def strength_check(resolution, context, annotation, rows):
    reviewed = context.get("vcep_specification")

    def allowed(code, strength, update=None):
        if strength == "standalone" and code != "BA1":
            return False
        level = vcep_level(resolution, code, strength, reviewed)
        if resolution["matches"]:
            return level is True
        if code == "PM1" and strength == "strong":
            # S4 restricts this upgrade to specific critical protein residues.
            lof = annotation.get("lof")
            return (
                annotation.get("consequence") == "missense_variant"
                and not splice_effect_predicted(annotation)
                and not (isinstance(lof, dict) and lof.get("rna_confirmed") is True)
                and update is not None and update.get("critical_residue") is True
            )
        if code == "PM4" and strength == "strong":
            return rows["PM4"]["strength"] == "strong"
        return is_generic_strength(code, strength)

    return allowed


def add_functional(rows, functional, allowed):
    row = rows["PS3"]
    row.update(functional)
    if row["status"] == "applied" and not allowed("PS3", row["strength"]):
        note(row, "Force du fichier hors référentiel applicable.")


def combination_alerts(rows, annotation, generic):
    alerts = remove_incompatible(rows, [], generic, annotation)
    alerts.extend(remove_duplicates(rows))
    assign_points(rows)
    alerts.extend(apply_caps(rows, annotation, generic))
    if generic:
        suppress_pm2(rows)
    return alerts


def vcep_confirmed(report):
    resolution = report["vcep"]
    if not resolution["requires_review"]:
        return True
    context = report["context"]
    if context.get("vcep_reviewed") is not True or not context.get("disease"):
        return False
    selected = context.get("vcep_specification")
    matches = resolution["matches"]
    exact = {f"{row['id']}@{row['version']}" for row in matches if row["exact"]}
    if selected:
        return selected in exact
    return len(exact) == 1


def finish(report, rows, hard_alerts, generic):
    context = report["context"]
    score, classification, reason = total_and_class(rows, context, generic)
    report.update(score=score, score_reason=reason)
    has_conflict = opposing_evidence(rows)
    if has_conflict:
        message = "Preuves pathogènes et bénignes : revue experte requise."
        report["alerts"].append(message)
    if not vcep_confirmed(report):
        if signed_rows(rows) and not has_conflict and not hard_alerts:
            report["provisional_classification"] = classification
        if not signed_rows(rows):
            report["score"] = None
        return stop(report, "review_required", "Spécification VCEP à revoir.")
    if not signed_rows(rows) and not hard_alerts:
        report["score"] = None
        return stop(report, "not_evaluable", "Aucun critère coté à ce stade.")
    return finish_review(
        report, rows, hard_alerts, classification, has_conflict,
    )


def approval_alerts(report):
    """Identify missing patient and reference information for the reviewed report."""
    context = report["context"]
    alerts = []
    if not context.get("disease"):
        alerts.append("Renseignez la maladie pour valider.")
    zygosity = context.get("zygosity")
    if zygosity not in ("heterozygous", "homozygous", "hemizygous", "mosaic"):
        alerts.append("Renseignez la zygosité du patient pour valider.")
    hgvsc = report["annotation"].get("hgvsc")
    if hgvsc:
        transcript = context.get("transcript")
        if not versioned_transcript(transcript):
            alerts.append("Indiquez la version du transcrit pour valider le HGVS d’ADNc.")
        elif not isinstance(hgvsc, str):
            alerts.append("Vérifiez la description HGVS d’ADNc pour valider.")
        elif ":" in hgvsc:
            accession = hgvsc.split(":", 1)[0]
            if accession not in (transcript, transcript.split(".")[0]):
                alerts.append("Le HGVS d’ADNc et le transcrit clinique doivent désigner le même transcrit et la même version.")
    return alerts


def finish_review(report, rows, hard_alerts, classification, has_conflict):
    context = report["context"]
    resolved = context.get("reviewed") is True and bool(
        str(context.get("conflict_resolution") or "").strip(),
    )
    if hard_alerts or has_conflict and (not resolved or classification == "B"
                                        and rows["BA1"]["status"] == "applied"):
        report["status"] = "review_required"
    else:
        report["classification"] = classification
        report["status"] = "provisional"
        if context.get("reviewed") is True:
            missing = approval_alerts(report)
            report["alerts"].extend(missing)
            if not missing:
                report["status"] = "approved"
    return report
