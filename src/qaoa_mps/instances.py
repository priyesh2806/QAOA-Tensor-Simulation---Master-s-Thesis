"""
QUBO instance generators.

Copied from the Project Thesis so that the Master's thesis uses the
same instances, not merely similar ones:

    build_banded_qubo, build_dense_qubo, make_banded_seed,
    make_dense_seed
        from experiments/banded_chi_star_calibration.py

    build_random_qubo, get_qubo_dict, qubo_to_indexed_interactions,
    bqm_to_qaoa_terms
        from src/qubo_builder.py

The function bodies are unchanged. The only edit is in
build_dense_qubo: it used to import build_random_qubo and
bqm_to_qaoa_terms from src.qubo_builder, and now calls the copies
in this file.

Every generator returns integer-indexed terms:
    linear_biases           [[i, h_i], ...]
    quadratic_interactions  [[i, j, J_ij], ...]
"""

import random
from typing import Any, Dict, List, Tuple

import dimod

from .config import BANDED_COEFFICIENT_SCALE, BASE_SEED


QuboDict = Dict[Tuple[Any, Any], float]


# ---------------------------------------------------------------------------
# Dense family: helpers copied from src/qubo_builder.py
# ---------------------------------------------------------------------------

def build_random_qubo(
    n_variables: int,
    density: float = 0.5,
    linear_range: Tuple[float, float] = (-1.0, 1.0),
    quadratic_range: Tuple[float, float] = (-2.0, 2.0),
    seed: int = 42,
) -> dimod.BinaryQuadraticModel:
    """Create a random QUBO with a given number of variables and interaction density."""

    rng = random.Random(seed)
    bqm = dimod.BinaryQuadraticModel(vartype=dimod.BINARY)

    for i in range(n_variables):
        bqm.add_variable(f"x{i}", rng.uniform(*linear_range))

    for i in range(n_variables):
        for j in range(i + 1, n_variables):
            if rng.random() < density:
                coeff = rng.uniform(*quadratic_range)
                if abs(coeff) > 1e-8:
                    bqm.add_interaction(f"x{i}", f"x{j}", coeff)

    return bqm


def get_qubo_dict(bqm: dimod.BinaryQuadraticModel) -> Tuple[QuboDict, float]:
    """Return the QUBO dictionary and offset from a dimod BQM."""

    return bqm.to_qubo()


def _sort_variable_name(name: Any):
    """Sort variables like x0, x1, ..., x10 in numerical order."""

    text = str(name)

    if text.startswith("x") and text[1:].isdigit():
        return int(text[1:])

    return text


def qubo_to_indexed_interactions(
    Q: QuboDict,
) -> Tuple[List[str], Dict[str, int], List[Tuple[int, int, float]], List[Tuple[int, float]]]:
    """Map QUBO variable names to integer qubit indices."""

    variables = sorted({u for pair in Q.keys() for u in pair}, key=_sort_variable_name)
    variable_to_index = {var: idx for idx, var in enumerate(variables)}

    quadratic_interactions = []
    linear_biases = []

    for (u, v), coeff in Q.items():
        i = variable_to_index[u]
        j = variable_to_index[v]

        if i == j:
            linear_biases.append((i, coeff))
        else:
            quadratic_interactions.append((i, j, coeff))

    return variables, variable_to_index, quadratic_interactions, linear_biases


def bqm_to_qaoa_terms(
    bqm: dimod.BinaryQuadraticModel,
) -> Tuple[int, List[str], List[Tuple[int, int, float]], List[Tuple[int, float]], float]:
    """Convert a dimod BQM into the indexed terms used by the QAOA experiments."""

    Q, offset = get_qubo_dict(bqm)
    variables, _, quadratic_interactions, linear_biases = qubo_to_indexed_interactions(Q)

    return len(variables), variables, quadratic_interactions, linear_biases, offset


# ---------------------------------------------------------------------------
# Instance generators copied from banded_chi_star_calibration.py
# ---------------------------------------------------------------------------

def build_banded_qubo(n_variables, local_range, edge_probability, seed):
    """
    Build a banded QUBO as integer-indexed terms.

    Matches the generator in large_qubit_local_mps_scaling.py, with
    local_range and edge_probability exposed so that entanglement can
    be varied while the interaction graph stays local.
    """

    rng = random.Random(seed)

    linear_biases = [
        [i, rng.uniform(-BANDED_COEFFICIENT_SCALE, BANDED_COEFFICIENT_SCALE)]
        for i in range(n_variables)
    ]

    quadratic_interactions = []

    for i in range(n_variables):
        for distance in range(1, local_range + 1):
            j = i + distance

            if j >= n_variables:
                continue

            if rng.random() <= edge_probability:
                quadratic_interactions.append([
                    i,
                    j,
                    rng.uniform(
                        -BANDED_COEFFICIENT_SCALE,
                        BANDED_COEFFICIENT_SCALE,
                    ),
                ])

    return linear_biases, quadratic_interactions


def build_dense_qubo(n_variables, density, seed):
    """
    Build a dense random QUBO using the project's existing generator.

    Using build_random_qubo keeps these instances identical in kind to
    those behind the published dense results.
    """

    bqm = build_random_qubo(
        n_variables=n_variables,
        density=density,
        seed=seed,
    )

    _, _, quadratic_interactions, linear_biases, offset = bqm_to_qaoa_terms(
        bqm
    )

    return (
        [[int(i), float(c)] for i, c in linear_biases],
        [[int(i), int(j), float(c)] for i, j, c in quadratic_interactions],
        float(offset),
    )


def make_banded_seed(n_variables, local_range, edge_probability,
                     p_qaoa, sample_idx):
    """Deterministic seed for a banded configuration."""

    return (
        BASE_SEED
        + 100000 * n_variables
        + 10000 * local_range
        + 1000 * p_qaoa
        + int(round(edge_probability * 100))
        + sample_idx
    )


def make_dense_seed(n_variables, density, p_qaoa, sample_idx):
    """
    Deterministic seed for a dense configuration.

    Density is scaled by 1000 before use so that values such as 0.2 and
    0.35 map to well-separated integers. Rounding density to a smaller
    factor caused distinct densities to share seed contributions.
    """

    density_code = int(round(density * 1000))

    return (
        BASE_SEED
        + 100000 * n_variables
        + 10000 * density_code
        + 1000 * p_qaoa
        + sample_idx
    )