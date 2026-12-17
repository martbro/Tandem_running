"""Whitelist entire public cohorts before the optional HTTP step."""

from .common import fingerprint, keys
from .exomes import variants

PUBLIC = {
    "pilot": (
        "486440203bd8c1b4176dc59a07497687ae008482f94ffa49f9cfe4910e76c03d"
    ),
    "clingen": (
        "ec6cdb313588068b447735216d405450ad75c1b0c8ab47fda6a47a56008841d7"
    ),
    "clinvar": (
        "dd7459f2b82dfde2d7da8b12213acf8ae68994c84c0a9f0401ba8c918e7ff463"
    ),
    "prospective": (
        "077e7ad4e4f79fa30024687b24a0f37f4527f7c6805f8eb1f87c5d3912fb59d1"
    ),
    "exome": (
        "85039aa048bf9b9eeec3b29d211b8abdb5264044da8226c03640eaccc2365e02"
    ),
    "external": (
        "3376633b48620cfe101d2ef4d27d83258917aa3225db17bbd340555ab3808801"
    ),
}


def pinned(refs):
    value = fingerprint(refs)
    for series, sha in PUBLIC.items():
        if value == sha:
            return series
    raise ValueError("Série publique inconnue ou modifiée.")


def public_keys(refs):
    pinned(refs)
    return variants(refs) if isinstance(refs, dict) else keys(refs)
