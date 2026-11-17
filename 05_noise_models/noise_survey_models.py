"""The 19 noise models of the survey, as channel families g -> Kraus list (shared by Step 4 scripts)."""
import noise_models as nm


def all_models(K, depol):
    out = {"global depolarizing mixture (Step 3)": nm.global_mixture(K, depol)}
    for side in ("input", "output"):
        for kind, single in nm.QUBIT_NOISE.items():
            for where in ("key", "shield", "both"):
                out[f"{side} {kind}, {where}"] = nm.compose(K, nm.on_location(single, where), side)
    return out
