"""Predicted 1H shifts for candidate molecules (PLACEHOLDER).

Later in the project, a shift predictor will take a molecule (as a SMILES
string) and return where its 1H signals should appear. Those predictions
are what we look for in the crude spectrum. Candidates to compare here:
NMRNet++, CSP5, nmrshiftdb2-based predictors, or ChemDraw/MestReNova
predictions exported to a file.

For now ``predict_1h`` reads from a small hand-entered table so that the
rest of the pipeline (``mixture_fit``) can already be built and tested.
To add a real predictor, write a function with the same inputs and
outputs and register it in ``PREDICTORS``.
"""

from __future__ import annotations

# Each entry: list of (shift_ppm, n_protons). SMILES -> peaks.
# Approximate CDCl3 literature values; replace with predictor output later.
LOOKUP_TABLE = {
    "O=Cc1ccccc1": [(10.00, 1), (7.88, 2), (7.63, 1), (7.53, 2)],            # benzaldehyde
    "Nc1ccccc1": [(7.18, 2), (6.78, 1), (6.70, 2), (3.60, 2)],               # aniline
    "C(=Nc1ccccc1)c1ccccc1": [(8.45, 1), (7.90, 2), (7.47, 3), (7.39, 2), (7.22, 3)],  # imine
}


def lookup_predictor(smiles: str):
    if smiles not in LOOKUP_TABLE:
        raise KeyError(f"No shifts in the lookup table for {smiles!r}. "
                       "Add them to LOOKUP_TABLE or plug in a real predictor.")
    return LOOKUP_TABLE[smiles]


PREDICTORS = {"lookup": lookup_predictor}


def predict_1h(smiles: str, method: str = "lookup"):
    """Return a list of ``(shift_ppm, n_protons)`` for ``smiles``."""
    return PREDICTORS[method](smiles)


def compare_predictions(predicted, observed, max_distance=0.3):
    """Pair each predicted shift with the nearest observed peak and report
    the error in ppm. Used to benchmark predictors against your spectra.
    Returns a list of ``(predicted_ppm, observed_ppm_or_None, error_ppm)``."""
    out = []
    for p in predicted:
        dists = [abs(o - p) for o in observed]
        if dists and min(dists) <= max_distance:
            o = observed[dists.index(min(dists))]
            out.append((p, o, o - p))
        else:
            out.append((p, None, None))
    return out
