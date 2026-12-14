"""
Fixed conventions carried over from the Project Thesis.

Every value here is copied from experiments/banded_chi_star_calibration.py
in the Project Thesis repository. Changing any of them breaks the
comparison with Project Thesis results, so they live in one place.
"""

# QAOA angles, shared by every layer.
GAMMA = 0.5
BETA = 0.3

# All instance seeds are offsets from this value.
BASE_SEED = 900

# Banded coefficients are drawn from uniform(-scale, scale).
BANDED_COEFFICIENT_SCALE = 1.0

# Gap-normalised energy error threshold that defines chi*.
ERROR_THRESHOLD = 1e-5

# Bond-dimension grid searched for chi*.
CHI_VALUES = [2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64]

# chi* status labels.
STATUS_RESOLVED = "resolved"
STATUS_CENSORED = "censored"