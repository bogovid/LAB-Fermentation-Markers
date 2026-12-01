def evidence_level(*, family_supported, partial_or_conflicting, reaction_discriminated=False,
                   strict_independent_benchmark=False, exact_function_anchors=False,
                   differential_assays=False):
    """Assign evidence for a proposed target call, separate from provenance."""
    if partial_or_conflicting:
        return 'E4'
    if not family_supported:
        return 'E5'
    qualifies = reaction_discriminated and exact_function_anchors and differential_assays
    if qualifies and strict_independent_benchmark:
        return 'E1'
    if qualifies:
        return 'E2'
    return 'E3'
