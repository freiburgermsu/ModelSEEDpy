# -*- coding: utf-8 -*-
import cobra
import pytest
from modelseedpy.core.msmodelutl import MSModelUtil

# Glucose makes the same biomass with either by-product, but the route to acetate is one step long and the route to
# lactate three, so both excreta sets reach the maximal growth and only acetate has the least total flux.
NETWORK = [
    ("EX_cpd00027_e0", {"cpd00027_e0": -1}, (-10, 1000)),
    ("EX_cpd00029_e0", {"cpd00029_e0": -1}, (0, 1000)),
    ("EX_cpd00159_e0", {"cpd00159_e0": -1}, (0, 1000)),
    ("rxn01_c0", {"cpd00027_e0": -1, "cpd00027_c0": 1}, (0, 1000)),
    (
        "rxn02_c0",
        {"cpd00027_c0": -1, "cpd90000_c0": 1, "cpd00029_e0": 1},
        (0, 1000),
    ),
    ("rxn03_c0", {"cpd00027_c0": -1, "cpd90001_c0": 1}, (0, 1000)),
    ("rxn04_c0", {"cpd90001_c0": -1, "cpd90002_c0": 1}, (0, 1000)),
    (
        "rxn05_c0",
        {"cpd90002_c0": -1, "cpd90000_c0": 1, "cpd00159_e0": 1},
        (0, 1000),
    ),
    ("bio1", {"cpd90000_c0": -1}, (0, 1000)),
]


def _util(order, uptake=10):
    model = cobra.Model("byproducts")
    model.solver = "glpk"
    mets = {
        met: cobra.Metabolite(met, compartment=met.rsplit("_", 1)[1], formula="C")
        for _, stoichiometry, _ in NETWORK
        for met in stoichiometry
    }
    for rxn_id, stoichiometry, (low, high) in NETWORK[::order]:
        rxn = cobra.Reaction(rxn_id, lower_bound=low, upper_bound=high)
        rxn.add_metabolites({mets[met]: coef for met, coef in stoichiometry.items()})
        model.add_reactions([rxn])
    model.reactions.EX_cpd00027_e0.lower_bound = -uptake
    model.objective = "bio1"
    return MSModelUtil(model)


@pytest.mark.parametrize("order", [1, -1])
def test_pfba_excreta_come_from_the_least_flux_solution(order):
    util = _util(order)
    assert util.costless_excreta(pfba=True) == ["cpd00029"]
    # the call leaves the model as it was
    assert util.model.slim_optimize() == pytest.approx(10)
    assert "minBio" not in util.model.constraints


def test_a_model_that_cannot_grow_excretes_nothing():
    assert _util(1, uptake=0).costless_excreta(pfba=True) == []


def test_default_still_returns_a_growth_optimal_set():
    assert set(_util(1).costless_excreta()) <= {"cpd00029", "cpd00159"}
