"""Internal consistency of the rebuilt engine (no R needed).

- Monte Carlo simulation agrees with the exact recursive integration.
- Sample size re-estimation: the weighted (Cui-Hung-Wang) statistic keeps the
  type I error of the fixed design, re-estimation adds power, and with no
  increase allowed it reproduces the fixed design.
- Two-sided design with binding futility (SPRINT example) is an inner wedge.
- Exported R code names the futility spending and sidedness actually used.
"""
import time

import pytest


@pytest.fixture(autouse=True)
def load_app(driver, app_url):
    driver.get(app_url)
    time.sleep(0.5)


def load_example(driver, example_id):
    driver.execute_script("document.getElementById(arguments[0]).click();", example_id)
    time.sleep(0.4)


SIM = """
var b = STATE.boundaries, t = b.map(function(x){return x.infoFrac;});
var eff = b.map(function(x){return x.z_eff;});
var fut = b.map(function(x){return x.z_fut == null ? -100 : x.z_fut;});
var two = !!b.design.twoSided;
var drifts = [0, 1.5, 2.8, 3.5];
var cfg = {nSim: 200000, infoFracs: t, zEff: eff, zFut: fut, scenarios: drifts,
           twoSided: two, seed: 11, maxN: 1};
var extra = arguments[0] || {};
for (var k in extra) cfg[k] = extra[k];
var sim = simulateScenarios(cfg);
var futArg = b.map(function(x){return x.z_fut;});
var exact = drifts.map(function(d){return gsOperatingCharacteristics(t, eff, futArg, two, d);});
return {sim: sim, exact: exact};
"""


@pytest.mark.parametrize('example', ['exDapaHF', 'exEmperor', 'exSprint'])
def test_simulation_agrees_with_exact_integration(driver, example):
    load_example(driver, example)
    out = driver.execute_script(SIM, {})
    for s, e in zip(out['sim'], out['exact']):
        # 200,000 trials: standard error at most 0.0011
        assert s['power'] == pytest.approx(e['power'], abs=0.005)
        assert s['asn'] == pytest.approx(e['expectedInfoFraction'], abs=0.005)


def test_reestimation_weighted_statistic_keeps_type_one_error_and_adds_power(driver):
    load_example(driver, 'exDapaHF')
    ssr = {'isSSR': True, 'ssrLook': 0, 'ssrMethod': 'cp', 'ssrCPLow': 0.36,
           'ssrCPHigh': 0.8, 'ssrMaxFold': 2, 'ssrTargetCP': 0.8}
    out = driver.execute_script(SIM, ssr)
    null, mid = out['sim'][0], out['sim'][2]
    # same simulated trials up to the interim, so the null rates are equal in
    # expectation; exact one-dimensional integration gives 0.0219 for both
    assert null['ssrPower'] == pytest.approx(0.0219, abs=0.0015)
    assert null['ssrPower'] == pytest.approx(null['power'], abs=0.0015)
    assert mid['ssrPower'] > mid['power'] + 0.02
    assert mid['ssrASN'] > mid['asn']


def test_reestimation_with_no_increase_allowed_equals_fixed_design(driver):
    load_example(driver, 'exDapaHF')
    for method in ('cp', 'promising'):
        ssr = {'isSSR': True, 'ssrLook': 0, 'ssrMethod': method, 'ssrCPLow': 0.36,
               'ssrCPHigh': 0.8, 'ssrMaxFold': 1, 'ssrTargetCP': 0.8}
        out = driver.execute_script(SIM, ssr)
        for s, e in zip(out['sim'], out['exact']):
            assert s['ssrPower'] == pytest.approx(e['power'], abs=0.005)
            assert s['ssrASN'] == pytest.approx(e['expectedInfoFraction'], abs=0.005)


def test_two_sided_binding_futility_is_an_inner_wedge(driver):
    load_example(driver, 'exSprint')
    d = driver.execute_script(
        "var b = STATE.boundaries; return {z: b.map(function(x){return [x.z_eff, x.z_fut];}),"
        " h0: b.design.h0, h1: b.design.h1, a: b.design.typeIError, p: b.design.power};")
    z = d['z']
    assert z[0][1] is None                      # no beta spent that can be placed at look 1
    assert 0 < z[1][1] < z[1][0] and 0 < z[2][1] < z[2][0]
    assert z[3][1] == pytest.approx(z[3][0], abs=1e-9)
    assert d['a'] == pytest.approx(0.05, abs=1e-7)   # binding: alpha is exact with the wedge
    assert d['p'] == pytest.approx(0.90, abs=1e-6)
    # symmetric under H0: lower rejections are half of all rejections
    for lo, tot in zip(d['h0']['rejectLowerPerStage'], d['h0']['rejectPerStage']):
        assert lo == pytest.approx(tot / 2, abs=1e-9)
    # beta 0.1 spent linearly, none placeable at look 1: a third at each later look
    assert d['h1']['futilityPerStage'][1] == pytest.approx(0.1 / 3, abs=1e-7)


def test_exported_r_code_matches_the_design(driver):
    load_example(driver, 'exDapaHF')
    code = driver.execute_script("return document.getElementById('rCodeContent').textContent;")
    assert 'typeBetaSpending = "bsKD"' in code and 'bindingFutility = FALSE' in code
    assert 'futilityBounds = "none"' not in code
    assert 'getPowerSurvival(design, hazardRatio = 0.74' in code
    assert 'directionUpper = FALSE' in code
    gs = driver.execute_script("return document.getElementById('gsDesignCodeContent').textContent;")
    assert 'test.type = 4' in gs and 'alpha = 0.025' in gs

    load_example(driver, 'exSprint')
    code = driver.execute_script("return document.getElementById('rCodeContent').textContent;")
    assert 'sided = 2' in code and 'bindingFutility = TRUE' in code
    assert 'getPowerRates(design' in code
