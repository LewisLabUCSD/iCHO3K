"""Test whether the internal stoichiometric columns admit strictly positive masses."""

import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix, eye, hstack


HERE = Path(__file__).resolve().parent
MODEL = HERE.parents[2] / "iCHO3K/Model/iCHO3K_cho_generic_unblocked.json"


def classify(matrix, reaction_indices):
    # Column j describes reaction j. Each retained column must conserve mass.
    submatrix = matrix[:, reaction_indices].tocsr()
    n = submatrix.shape[0]
    identity = eye(n, format="csr")
    # Homogeneity permits scaling any feasible positive mass up to at least one.
    # Summing nonnegative feasible vectors allows every individually positive
    # metabolite to be positive at once. Thus the optimal z entries are binary.
    result = linprog(
        np.r_[np.zeros(n), -np.ones(n)],
        A_eq=hstack([submatrix.T, coo_matrix(submatrix.T.shape)]),
        b_eq=np.zeros(submatrix.shape[1]),
        A_ub=hstack([-identity, identity]),
        b_ub=np.zeros(n),
        bounds=[(0, None)] * n + [(0, 1)] * n,
        method="highs",
    )
    if not result.success:
        raise RuntimeError(result.message)
    masses, z = np.split(result.x, 2)
    assert np.max(np.abs(submatrix.T @ masses)) < 1e-7
    assert np.allclose(z, np.rint(z), atol=1e-7, rtol=0)
    used = submatrix.getnnz(axis=1) > 0
    flags = np.where(used, np.where(z > 0.5, "can_be_positive", "forced_zero"), "outside_subset")
    print(submatrix.shape[1], "reactions,", used.sum(), "participating metabolites,",
          np.count_nonzero(flags == "forced_zero"), "forced zero")
    return flags


def main():
    model = json.loads(MODEL.read_text())
    with (HERE / "reaction_chemistry.tsv").open() as source:
        annotations = {r["reaction"]: r for r in csv.DictReader(source, delimiter="\t")}
    reactions = model["reactions"]
    metabolites = model["metabolites"]
    index = {m["id"]: i for i, m in enumerate(metabolites)}
    records = [(index[m], j, value) for j, r in enumerate(reactions)
               for m, value in r["metabolites"].items()]
    i, j, values = zip(*records)
    matrix = coo_matrix((values, (i, j)), shape=(len(index), len(reactions))).tocsr()
    scopes = {
        "all_internal": [j for j,r in enumerate(reactions)
                         if annotations[r["id"]]["category"] not in {"biomass", "boundary"}],
        "concrete_internal": [j for j,r in enumerate(reactions)
                              if annotations[r["id"]]["category"] == "concrete"],
        "balanced_concrete_control": [j for j,r in enumerate(reactions)
                                      if annotations[r["id"]]["category"] == "concrete"
                                      and annotations[r["id"]]["balance_as_encoded"] == "balanced_as_written"],
    }
    labels = {}
    for scope, indices in scopes.items():
        print(scope, end=": ")
        labels[scope] = classify(matrix, indices)
    assert "forced_zero" not in labels["balanced_concrete_control"]

    # A signed linear identity between chemical equations certifies zero proton
    # mass independently of the solver. A negative coefficient reverses the
    # written column algebraically; kinetic/flux bounds do not enter this test.
    signed_sum = {"MELATNOX": -1, "NOS2": 1, "NWHARGOR": -1, "RE2426C": 1}
    coefficients = np.array([signed_sum.get(r["id"], 0) for r in reactions])
    expected = np.zeros(len(index))
    expected[index["h_c"]] = 4
    assert np.array_equal(matrix @ coefficients, expected)
    with (HERE / "metabolite_mass_consistency.tsv").open("w", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(["metabolite", "name", *scopes.keys()])
        for i, m in enumerate(metabolites):
            writer.writerow([m["id"], m["name"], *(labels[k][i] for k in scopes)])


if __name__ == "__main__":
    main()
