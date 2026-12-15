"""Effect-direction tests for the operating-characteristics simulation.

Efficacy is tested against the upper (positive) Z-boundary, so a ratio
below 1 (treatment vs control, harmful event) must give a positive drift.
Before the fix, the DAPA-HF example (HR 0.74, 800 events, OBF, 2 looks)
returned power 0.0000 and HR 1/0.74 returned power 0.989.

Expected values come from direct numerical integration of the two-look
design (efficacy z = 2.9626, 1.9686; non-binding beta-spending futility
z = 0.8024 at look 1, followed in the simulation;
theta = -log(HR) * sqrt(800 / 4)): power 0.9790 at HR 0.74 and 0.0219 at
HR 1.00 (rpact getPowerSurvival gives the same). Without the futility stop
the values are 0.9891 and 0.0250.
"""
import os
import time

import pytest

ROOT = os.path.join(os.path.dirname(__file__), '..')


@pytest.fixture(autouse=True)
def load_app(driver, app_url):
    # This file must run on its own, not only after test_adaptsim.py loaded the page.
    if driver.current_url != app_url:
        driver.get(app_url)
        time.sleep(1)


def run_oc(driver, example_id, scenarios, endpoint_js=''):
    """Load an example, run 10,000 simulations per scenario, return results."""
    driver.execute_script(
        "document.getElementById(arguments[0]).click();" + endpoint_js +
        "document.getElementById('scenarioEffects').value = arguments[1];"
        "document.getElementById('numSims').value = '10000';"
        "document.getElementById('simSeed').value = '42';"
        "STATE.ocResults = null;"
        "document.getElementById('runSimBtn').click();",
        example_id, scenarios)
    deadline = time.time() + 60
    while time.time() < deadline:
        res = driver.execute_script(
            "return STATE.ocResults && STATE.ocResults.map("
            "function(r){return {x: r.scenarioLabel, power: r.power};});")
        if res:
            return {r['x']: r['power'] for r in res}
        time.sleep(0.2)
    pytest.fail('simulation did not finish')


def test_dapa_hf_hr_below_one_is_benefit(driver):
    power = run_oc(driver, 'exDapaHF', '1.0, 0.74, 1.351')
    assert power[0.74] == pytest.approx(0.9790, abs=0.006), power
    assert 0.016 <= power[1.0] <= 0.028, power
    assert power[1.351] < 0.001, power


def test_emperor_power_rises_as_hr_falls(driver):
    power = run_oc(driver, 'exEmperor', '1.0, 0.90, 0.80, 0.75, 0.65')
    curve = [power[x] for x in (1.0, 0.90, 0.80, 0.75, 0.65)]
    assert curve == sorted(curve), curve
    assert curve[-1] > 0.99, curve


def test_binary_one_sided_or_below_one_is_benefit(driver):
    # SPRINT example made one-sided: OR < 1 must be the benefit direction.
    power = run_oc(driver, 'exSprint', '1.0, 0.75, 1.333',
                   "document.getElementById('sidedness').value = 'one';"
                   "document.getElementById('alphaInput').value = '0.025';"
                   "document.getElementById('computeBtn').click();")
    assert power[0.75] > 0.5, power
    assert power[1.333] < 0.001, power


def test_two_sided_sprint_power_rises_with_benefit(driver):
    # SPRINT (two-sided, binding futility on the signed Z): OR < 1 is benefit, so
    # power must rise as OR falls. With the old +log(OR) drift, OR 0.75 drifted
    # towards the futility bound and power fell (0.30 at OR 0.75 vs 0.72 now).
    power = run_oc(driver, 'exSprint', '1.0, 0.90, 0.80, 0.75')
    curve = [power[x] for x in (1.0, 0.90, 0.80, 0.75)]
    assert curve == sorted(curve), curve
    assert power[0.75] > 0.6, power


def test_landing_page_app_is_the_fixed_simulator():
    # index.html links to e156-submission/assets/adaptsim.html; it must be the same
    # simulator as adaptsim.html, or landing-page users get the old reversed drift.
    with open(os.path.join(ROOT, 'adaptsim.html'), encoding='utf-8') as f:
        main = f.read()
    with open(os.path.join(ROOT, 'e156-submission', 'assets', 'adaptsim.html'), encoding='utf-8') as f:
        bundled = f.read()
    assert bundled == main
