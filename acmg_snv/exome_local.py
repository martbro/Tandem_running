"""Use the same installed offline observations in single-SNV and VCF mode."""

from .engine import Classifier
from .exome import alpha_provider
from .exome_data import Research
from .exome_input import Allele
from .exome_indicators import describe
from .exome_predict import lookup as alpha_score
from .exome_population import annotation
from .exome_splice import lookup
from .panel_coverage import panel_input


def provenance(population, chrom, site):
    status = population.status
    shard = status["files"].get(chrom)
    if not shard:
        return
    return dict(
        release=status["release"],
        sha256=shard["sha256"],
        extract=shard["extract"],
        matched=bool(site),
    )


def explain(report, origin):
    if not origin:
        return
    report["local_index"] = origin
    scope = "extrait" if origin["extract"] else "chromosome complet"
    text = f"{origin['release']} ({scope})"
    if origin["matched"]:
        text += " · Allèle PASS retrouvé. Éligibilité clinique à vérifier."
    else:
        text += " · Aucun site PASS apparié. Vérifier la justification PM2."
    report["alerts"].append(text)
    for sub in report.get("disease_reports", []):
        explain(sub, origin)


class InstalledClassifier(Classifier):
    """Open optional local indexes once. Explicit manifests keep precedence."""

    def __init__(self, directory=None, *, without_population=False, **kwargs):
        super().__init__(**kwargs)
        self.installed = None
        self.without_population = without_population
        if directory and not self.resources:
            try:
                self.installed = Research(directory, set())
            except Exception:
                super().close()
                raise

    def close(self):
        if self.installed:
            self.installed.close()
        super().close()

    def classify(self, variant, *args, **kwargs):
        data = self.installed
        if not data or any(k.startswith("local_") for k in kwargs):
            return super().classify(variant, *args, **kwargs)
        a = Allele(variant.chrom, variant.pos, variant.ref, variant.alt)
        site = None if self.without_population else data.population.lookup(a)
        disabled = self.without_population
        evidence = panel_input(data.population, a, site, disabled)
        result = super().classify(
            variant, *args, **kwargs,
            local_population=annotation(evidence),
            local_site=evidence,
            local_splice=lookup(data.splice, a, ""),
            local_alpha=alpha_provider(self, data, a),
        )
        for sub in result.get("disease_reports", [result]):
            ann = sub.get("annotation") or {}
            alpha = None
            if data.alpha and ann.get("alphamissense") is None:
                alpha = alpha_score(data.alpha, a, ann, self.pm1_atlas)
            describe(sub, site, alpha)
        if not self.without_population:
            explain(result, provenance(data.population, a.chrom, site))
        return result
