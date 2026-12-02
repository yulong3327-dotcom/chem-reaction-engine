from chemengine import ReactionEngine
from chemengine.validate import result_errors, split_side


def test_soluble_manganates_split_with_their_own_charge():
    engine = ReactionEngine()
    for formula, cation in (("K2MnO4", "K+"), ("Na2MnO4", "Na+")):
        salt = engine.parser.parse(formula)
        assert {ion.formula: count for ion, count in salt.ions} == {cation: 2, "MnO4^2-": 1}
        assert engine.kb.solubility(cation, "MnO4^2-") == "soluble"
    assert engine.parser.parse("KMnO4").anion.formula == "MnO4-"


def test_nb_0707_net_ionic_equation_cancels_spectators():
    engine = ReactionEngine()
    result = engine.predict_many(["KI", "KMnO4", "NaOH"])
    assert result.can_react and not result_errors(result, engine.kb)
    lhs, rhs = result.branches[0].steps[0].ionic_text.split("=")
    assert dict((formula, coefficient) for coefficient, formula in split_side(lhs)) == {
        "I-": 1, "MnO4-": 6, "OH-": 6,
    }
    assert dict((formula, coefficient) for coefficient, formula in split_side(rhs)) == {
        "MnO4^2-": 6, "IO3-": 1, "H2O": 3,
    }
