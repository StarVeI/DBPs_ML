from copy import deepcopy
from math import isfinite
from pathlib import Path

import pytest

from src.allocation_optimize import optimize
from src.formation_predict import FormationBank
from src.treatment_decision import evaluate, level1, level2, read_demo_scenarios


ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope='module')
def scenario():
    return next(iter(read_demo_scenarios(root=ROOT)))


def test_four_archetypes_and_seven_families():
    for a in ('I', 'II', 'III', 'IV'):
        results = level1(a, ['PAC'], root=ROOT)
        assert len(results) == 7
        assert {r['family'] for r in results if r['available']} == {'PAC'}
    assert {int(r['step'][0]) for r in level2(root=ROOT)} == set(range(1, 6))


def test_filters_and_target_leave_physical_results_unchanged(scenario):
    all_actions = evaluate(scenario, ['PAC', 'O3', 'AOP'], 'mean', .5, root=ROOT)
    restricted = evaluate(scenario, ['PAC'], 'worst', .5, root=ROOT)
    assert len(all_actions) > len(restricted)
    by_action = {x['action_id']: x for x in all_actions}
    assert all(x['physical_hash'] == by_action[x['action_id']]['physical_hash'] for x in restricted)
    assert all(x['mean'] <= x['worst'] + 1e-12 for x in all_actions)
    assert all(x['target_pass'] == (x['worst'] <= .5 + 1e-12) for x in restricted)


def test_changed_member_loading_does_not_replay_saved_predictions(scenario):
    water = deepcopy(read_demo_scenarios(root=ROOT)[scenario])
    water['members'][0]['cin_ug_L'] *= 2
    with pytest.raises(ValueError):
        evaluate(scenario, ['PAC'], root=ROOT, water=water)


@pytest.mark.parametrize(('smiles', 'expected'), [
    ('Oc1ccccc1', 'Tweedie'),
    ('CCCCCCCCCCCCCCCCCCC(=O)O', 'Extra Trees'),
])
def test_frozen_real_inference(smiles, expected):
    model = FormationBank()
    result = model.predict_smiles(smiles, 'chlorine', {'precursor_mg_l': 5.0, 'ph': 7.0, 'time_h': 24.0}, endpoints=['TCM'])
    prediction = result['predictions'][0]
    assert prediction['branch'] == expected
    assert isfinite(prediction['raw_mol_per_mol']) and prediction['yield_mol_per_mol'] >= 0
    assert model.models, 'The smoke test must load a serialized estimator'
    assert len(model.metadata['endpoints']) == 20


def test_allocation_keeps_budget_and_product_guard():
    problem = {
        'removal_fractions': [0, .2, 1],
        'endpoints': [{'endpoint': 'TCM', 'atoms': {'C': 1}, 'cho_lc50_mol_L': .01}],
        'members': [{'id': 'test', 'initial_umol_L': 1, 'atoms': {'C': 1}, 'molar_yields': [[.5], [.5], [0.]]}],
        'shared_inorganic_bromide_umol_L': 0,
    }
    result = optimize(problem, protection='product', objective='amount')
    assert result['removed_carbon_mg_L'] / result['total_characterized_carbon_mg_L'] == pytest.approx(.2)
