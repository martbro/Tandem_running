"""Public aggregate counts, keeping suspended proposals visible."""

from collections import Counter

from acmg_snv.panel_frequency import policies

from .criteria import audit
from .metrics import evaluate
from .report import scoped

CODES = ("BA1", "BS1", "PM2", "PP3", "BP4", "PM1", "PVS1")


def restored(call):
    if call["criteria"] is None or not call.get("panel_suspended"):
        return call
    return dict(call, criteria=call["criteria"] | call["panel_suspended"])


def clinical(call):
    if call.get("criteria") is not None:
        return call.get("prediction") or call.get("provisional")


def subset(refs, calls):
    selected = {r["key"]: calls[r["key"]] for r in refs}
    proposed = {k: restored(c) for k, c in selected.items()}
    active = audit(refs, selected)
    raw = audit(refs, proposed)
    predictions = {
        key: dict(prediction=clinical(c)) for key, c in selected.items()
    }
    classes = Counter(c["prediction"] or "NA" for c in predictions.values())
    return dict(
        n=len(refs),
        scoped_with_provisional=classes,
        scoped_matrix=evaluate(refs, predictions)["matrix"] if refs else {},
        before_panel_guard={k: raw[k] for k in CODES},
        retained={k: active[k] for k in CODES},
    )


LEGACY = set("RUNX1 PAH GAA ACADVL IDUA HNF1A HNF4A GCK MYOC".split())


def compare(refs, after):
    calls = {r["key"]: scoped(r, after["calls"][r["key"]]) for r in refs}
    subset_refs = [r for r in refs if r["gene"] in policies()]
    legacy = [r for r in refs if r["gene"] in LEGACY]
    return dict(
        all=subset(refs, calls), panel_genes=subset(subset_refs, calls),
        panel_017=subset(legacy, calls), pvs1=loss_audit(refs, calls),
    )


def consequence(call):
    if call.get("criteria") is None:
        return "unresolved"
    effect = call.get("effect") or ""
    if effect in {"stop_gained", "start_lost"}:
        return effect
    if effect in {"splice_donor_variant", "splice_acceptor_variant"}:
        return "canonical"
    return "other"


def loss_audit(refs, calls):
    """Keep unknown outputs and non-expert proposals visible in each group."""
    groups = {}
    for ref in refs:
        call = calls[ref["key"]]
        counts = groups.setdefault(consequence(call), Counter())
        counts["n"] += 1
        if state := call.get("splice_state"):
            counts["model_available"] += 1
            counts["splice_" + state] += 1
        label = ref.get("met", {}).get("PVS1")
        strength = (call.get("criteria") or {}).get("PVS1")
        proposed = (call.get("panel_suspended") or {}).get("PVS1")
        counts["expert"] += bool(label)
        counts["applied"] += bool(strength)
        counts["recovered"] += bool(strength and label)
        counts["same_strength"] += bool(strength and strength == label)
        counts["suspended"] += bool(proposed)
        if "PVS1" in ref.get("negative", []):
            counts["against_negative_before"] += bool(proposed or strength)
            counts["against_negative"] += bool(strength)
    return groups
