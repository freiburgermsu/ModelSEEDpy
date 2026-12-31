# -*- coding: utf-8 -*-
import cobra
import pytest
from modelseedpy.core.msminimalmedia import MSMinimalMedia

# Two sugars give the same biomass per unit taken up. Glucose needs one internal step and the other sugar three, and
# glucose can also run through a futile cycle, so every split between them (with or without the cycle) is a minimal
# medium by uptake, and only glucose without the cycle has the least total flux.
NETWORK = [
    ("EX_cpd00027_e0", {"cpd00027_e0": -1}, (-100, 1000)),
    ("EX_cpd00108_e0", {"cpd00108_e0": -1}, (-100, 1000)),
    ("rxn01_c0", {"cpd00027_e0": -1, "cpd00027_c0": 1}, (0, 1000)),
    ("rxn02_c0", {"cpd00108_e0": -1, "cpd00108_c0": 1}, (0, 1000)),
    ("rxn03_c0", {"cpd00027_c0": -1, "cpd90000_c0": 1}, (0, 1000)),
    ("rxn04_c0", {"cpd00108_c0": -1, "cpd90001_c0": 1}, (0, 1000)),
    ("rxn05_c0", {"cpd90001_c0": -1, "cpd90002_c0": 1}, (0, 1000)),
    ("rxn06_c0", {"cpd90002_c0": -1, "cpd90000_c0": 1}, (0, 1000)),
    ("rxn07_c0", {"cpd00027_c0": -1, "cpd90003_c0": 1}, (0, 1000)),
    ("rxn08_c0", {"cpd90003_c0": -1, "cpd00027_c0": 1}, (0, 1000)),
    ("bio1", {"cpd90000_c0": -1}, (0, 10)),
]


def _model(order, solver):
    model = cobra.Model("ties")
    model.solver = solver
    mets = {
        met: cobra.Metabolite(met, compartment=met.rsplit("_", 1)[1], formula="C")
        for _, stoichiometry, _ in NETWORK
        for met in stoichiometry
    }
    for rxn_id, stoichiometry, (low, high) in NETWORK[::order]:
        rxn = cobra.Reaction(rxn_id, lower_bound=low, upper_bound=high)
        rxn.add_metabolites({mets[met]: coef for met, coef in stoichiometry.items()})
        model.add_reactions([rxn])
    model.objective = "bio1"
    return model


def _minimize(order, solver, **settings):
    model = _model(order, solver)
    return MSMinimalMedia.minimize_flux(
        model, min_growth=1, pfba=False, printing=False, **settings
    )


@pytest.mark.parametrize(
    "solver", [s for s in ("glpk", "gurobi") if s in cobra.util.solver.solvers]
)
@pytest.mark.parametrize("order", [1, -1])
@pytest.mark.parametrize("interacting", [True, False])
def test_ties_in_uptake_go_to_the_least_total_flux(order, solver, interacting):
    medium, solution = _minimize(order, solver, interacting=interacting)
    assert medium == pytest.approx({"EX_cpd00027_e0": 1}, abs=1e-4)
    assert solution.fluxes.abs().sum() == pytest.approx(
        4, abs=1e-3
    )  # uptake, transport, one step, growth
    assert solution.fluxes["bio1"] == pytest.approx(1, abs=1e-4)


def test_the_uptake_itself_stays_minimal():
    """The long route costs less uptake here, so the least total flux must not win over the least uptake."""
    model = _model(1, "glpk")
    model.reactions.rxn03_c0.add_metabolites(
        {"cpd90000_c0": -0.5}
    )  # glucose now yields half
    medium, _ = MSMinimalMedia.minimize_flux(
        model, min_growth=1, pfba=False, printing=False
    )
    assert medium == pytest.approx({"EX_cpd00108_e0": 1}, abs=1e-4)


def test_least_flux_can_be_turned_off():
    medium, _ = _minimize(1, "glpk", least_flux=False)
    assert sum(medium.values()) == pytest.approx(1, abs=1e-4)
