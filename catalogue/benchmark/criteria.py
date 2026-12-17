"""Decode explicitly reported ACMG criteria with their native defaults."""

from acmg_snv.criteria import CODES
from acmg_snv.model import STRENGTHS

DEFAULT = dict(
    PVS="very_strong",
    PS="strong",
    PM="moderate",
    PP="supporting",
    BA="standalone",
    BS="strong",
    BP="supporting",
)


def decode(values):
    result = {}
    for value in values:
        code, _, level = value.strip().partition("_")
        if not code:
            continue
        if code not in CODES:
            result[code] = "unknown"
            continue
        level = level.lower().replace(" ", "_") or DEFAULT[code[:-1]]
        if level not in (*STRENGTHS, "standalone"):
            level = "unknown"
        if code in result and result[code] != level:
            level = "unknown"
        result[code] = level
    return result


def audit(refs, calls):
    from collections import Counter

    totals = {code: Counter() for code in CODES}
    for ref in refs:
        call = calls[ref["key"]]
        for code, count in totals.items():
            strength = (call["criteria"] or {}).get(code)
            expert = ref.get("met", {}).get(code)
            if strength:
                count["applied"] += 1
                if code in ref.get("negative", []):
                    count["against_negative"] += 1
            if expert:
                count["expert"] += 1
                if strength:
                    count["recovered"] += 1
                    if "unknown" not in (strength, expert):
                        count["comparable"] += 1
                        count["same_strength"] += strength == expert
                if call["criteria"] is None:
                    count["unknown_output"] += 1
    return totals


def differences(ref, a, b):
    for code in CODES:
        states = [r["criteria"] for r in (a, b)]
        left, right = [
            c.get(code, "-") if c is not None else "?" for c in states
        ]
        expert = ref.get("met", {}).get(code)
        if code in ref.get("negative", []):
            expert = "not_met"
        absent = left in ("-", "?") and right in ("-", "?")
        if expert in (None, "not_met") and absent:
            continue
        if left == right and (not expert or expert == left):
            continue
        yield [
            ref["key"],
            ref["gene"],
            ref.get("id"),
            code,
            expert,
            left,
            right,
            a.get("transcript"),
            b.get("transcript"),
        ]
