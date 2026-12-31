import cobra
import pytest
from modelseedpy.core.msminimalmedia import MSMinimalMedia


def _reaction(rxn_id, stoichiometry):
    rxn = cobra.Reaction(rxn_id, lower_bound=-1000, upper_bound=1000)
    rxn.add_metabolites(
        {
            cobra.Metabolite(met, compartment=met.rsplit("_", 1)[1]): coef
            for met, coef in stoichiometry.items()
        }
    )
    cobra.Model("toy").add_reactions([rxn])
    return rxn


@pytest.mark.parametrize(
    "stoichiometry, expected",
    [
        # exchange: uptake runs in reverse
        ({"cpd00027_e0": -1}, ["reverse"]),
        # uniporter, written inwards and outwards
        ({"cpd00027_e0": -1, "cpd00027_c0": 1}, ["forward"]),
        ({"cpd00027_c0": -1, "cpd00027_e0": 1}, ["reverse"]),
        # proton symporter: the direction follows the cargo
        (
            {
                "cpd00027_e0": -1,
                "cpd00067_e0": -1,
                "cpd00027_c0": 1,
                "cpd00067_c0": 1,
            },
            ["forward"],
        ),
        # proton antiporter exporting sodium: sodium import runs in reverse
        (
            {
                "cpd00971_c0": -1,
                "cpd00067_e0": -1,
                "cpd00971_e0": 1,
                "cpd00067_c0": 1,
            },
            ["reverse"],
        ),
        # antiporter of two compounds: each direction imports one of them
        (
            {
                "cpd00027_e0": -1,
                "cpd00036_c0": -1,
                "cpd00027_c0": 1,
                "cpd00036_e0": 1,
            },
            ["reverse", "forward"],
        ),
    ],
)
def test_import_variables_point_into_the_cell(stoichiometry, expected):
    rxn = _reaction("rxn_c0", stoichiometry)
    names = {
        rxn.forward_variable.name: "forward",
        rxn.reverse_variable.name: "reverse",
    }
    found = [names[var.name] for var in MSMinimalMedia._import_variables(rxn)]
    assert found == expected


def test_member_medium_minimizes_import_through_transporters():
    """One unit of glucose, with acetate excreted, makes the same biomass as ten
    units of acetoin with nothing excreted. The minimal medium is the glucose;
    penalizing export instead of import picks the acetoin."""
    model = cobra.Model("two_routes")
    mets = {
        met: cobra.Metabolite(met, compartment=met.rsplit("_", 1)[1], formula="C")
        for cpd in ("cpd00027", "cpd00029", "cpd00361")
        for met in (f"{cpd}_e0", f"{cpd}_c0")
    }
    core = cobra.Metabolite("cpd90000_c0", compartment="c0", formula="C")
    for rxn_id, stoichiometry, bounds in [
        ("EX_cpd00027_e0", {"cpd00027_e0": -1}, (-100, 1000)),
        ("EX_cpd00361_e0", {"cpd00361_e0": -1}, (-100, 1000)),
        ("EX_cpd00029_e0", {"cpd00029_e0": -1}, (0, 1000)),
        ("rxn1_c0", {"cpd00027_e0": -1, "cpd00027_c0": 1}, (0, 1000)),
        ("rxn2_c0", {"cpd00361_e0": -1, "cpd00361_c0": 1}, (0, 1000)),
        ("rxn3_c0", {"cpd00029_c0": -1, "cpd00029_e0": 1}, (0, 1000)),
        ("rxn4_c0", {"cpd00027_c0": -1, "cpd00029_c0": 1, core: 1}, (0, 1000)),
        ("rxn5_c0", {"cpd00361_c0": -10, core: 1}, (0, 1000)),
        ("bio1", {core: -1}, (0, 1)),
    ]:
        rxn = cobra.Reaction(rxn_id, lower_bound=bounds[0], upper_bound=bounds[1])
        rxn.add_metabolites({mets.get(m, m): c for m, c in stoichiometry.items()})
        model.add_reactions([rxn])
    model.objective = "bio1"

    medium, _ = MSMinimalMedia.minimize_flux(
        model, min_growth=1, interacting=False, pfba=False, printing=False
    )
    assert set(medium) == {"EX_cpd00027_e0"}
