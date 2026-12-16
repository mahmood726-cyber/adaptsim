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
        " h0: b.design.h0, h1: b.design.h1, beta: b.map(function(x){return x.cumBeta;}), a: b.design.typeIError, p: b.design.power};")
    z = d['z']
    assert z[0][1] is None                      # no beta spent that can be placed at look 1
    assert 0 < z[1][1] < z[1][0] and 0 < z[2][1] < z[2][0]
    assert z[3][1] == pytest.approx(z[3][0], abs=1e-9)
    assert d['a'] == pytest.approx(0.05, abs=1e-7)   # binding: alpha is exact with the wedge
    # the design drift gives 90% power counting rejections in the direction of
    # the alternative only (rpact twoSidedPower = FALSE); the 2e-6 on top are
    # rejections on the other side
    lower = sum(d['h1']['rejectLowerPerStage'])
    assert d['p'] - lower == pytest.approx(0.90, abs=1e-7)
    assert 0 < lower < 1e-5
    # symmetric under H0: lower rejections are half of all rejections
    for lo, tot in zip(d['h0']['rejectLowerPerStage'], d['h0']['rejectPerStage']):
        assert lo == pytest.approx(tot / 2, abs=1e-9)
    # beta 0.1 spent linearly, none placeable at look 1: a third at each later look
    assert d['beta'][1] == pytest.approx(0.1 / 3, abs=1e-7)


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


def set_effect(driver, value):
    driver.execute_script(
        "document.getElementById('effectSize').value = arguments[0];"
        "document.getElementById('computeBtn').click();", str(value))
    time.sleep(0.4)


def test_harmful_effect_gets_no_target_power_sample_size(driver):
    # Codex review of PR 15: with HR 1.351 (= 1 / 0.74) the Report said 383.2
    # events give 80% power while the app's own power is about 0, and the rpact
    # export tested the other direction (directionUpper = TRUE) and gave 97.9%.
    load_example(driver, 'exDapaHF')
    set_effect(driver, 1.351)
    s = driver.execute_script("return STATE.summary;")
    assert s['power'] < 0.001
    assert s['required'] is None and s['againstTest'] is True
    text = driver.execute_script("return document.getElementById('methodsText').textContent;")
    assert '383.2' not in text and 'power requires' not in text
    assert 'direction of harm' in text
    code = driver.execute_script("return document.getElementById('rCodeContent').textContent;")
    assert 'directionUpper = FALSE' in code and 'directionUpper = TRUE' not in code
    assert 'getSampleSizeSurvival' not in code
    gs = driver.execute_script("return document.getElementById('gsDesignCodeContent').textContent;")
    assert 'nEvents(' not in gs


def test_two_sided_gsdesign_export_keeps_its_commas(driver):
    # An inline comment after "alpha = 0.025" used to swallow the comma.
    load_example(driver, 'exSprint')
    driver.execute_script(
        "document.getElementById('futilityType').value = 'none';"
        "document.getElementById('computeBtn').click();")
    time.sleep(0.4)
    gs = driver.execute_script("return document.getElementById('gsDesignCodeContent').textContent;")
    assert 'test.type = 2' in gs
    call = gs[gs.index('gsDesign('):gs.index('print(design)')]
    args = [ln for ln in call.splitlines()[1:] if ln.strip() and not ln.strip().startswith('#')]
    assert args[-1].strip() == ')'
    for ln in args[:-2]:
        assert '#' not in ln and ln.rstrip().endswith(','), ln
    assert '#' not in args[-2] and not args[-2].rstrip().endswith(',')
    assert any(ln.strip() == 'alpha = 0.025,' for ln in args)


def test_exact_stopping_probabilities_are_shown(driver):
    load_example(driver, 'exDapaHF')
    driver.execute_script("document.getElementById('runSimBtn').click();")
    for _ in range(120):
        time.sleep(0.5)
        if driver.execute_script("return !!(STATE.ocResults && STATE.ocResults.length);"):
            break
    head = driver.execute_script("return document.getElementById('ocTableHead').textContent;")
    assert 'P(stop Look 1) exact' in head and 'Early Stop % (exact)' in head
    rows = driver.execute_script(
        "return Array.prototype.map.call(document.querySelectorAll('#ocTableBody tr'), function(tr){"
        "return Array.prototype.map.call(tr.children, function(td){return td.textContent;});});")
    res = driver.execute_script("return STATE.ocResults;")
    assert len(rows) == len(res)
    for row, r in zip(rows, res):
        assert len(row) == 7 + 2 * 2
        ex = r['exactStopProbs'][0]
        assert row[8] == '%.1f%%' % ((ex['probEff'] + ex['probFut']) * 100)
        sim = r['stopProbs'][0]
        assert sim['probEff'] + sim['probFut'] == pytest.approx(ex['probEff'] + ex['probFut'], abs=0.02)


def test_binary_required_size_reaches_the_target_power(driver):
    # Codex review round 2: OR 0.1, control rate 0.05, allocation 3:1, 4 equal
    # looks, Pocock-type alpha and beta spending, non-binding futility. Fixed
    # size times inflation factor gave 648, at which power is 76.7%; rpact's
    # getPowerRates reaches 80% at about 716.9.
    out = driver.execute_script("""
      var o = {alpha: 0.025, twoSided: false, infoFracs: [0.25, 0.5, 0.75, 1], spendType: 'pocock',
               spendParam: null, futType: 'nonbinding', futSpendType: 'pocock', futParam: null, beta: 0.2};
      var b = gsDesignBounds(o);
      var cfg = {endpoint: 'binary', allocRatio: 3, controlRate: 0.05, alpha: 0.025, twoSided: false};
      var req = requiredSampleSize(0.1, cfg, b.design);
      cfg.maxN = req.nMax;
      var oc = gsOperatingCharacteristics(o.infoFracs, b.design.eff, b.design.fut, false, effectToDrift(0.1, cfg));
      cfg.maxN = req.nMaxApprox;
      var oa = gsOperatingCharacteristics(o.infoFracs, b.design.eff, b.design.fut, false, effectToDrift(0.1, cfg));
      return {req: req, power: oc.power, powerApprox: oa.power};""")
    assert out['req']['nMaxApprox'] == pytest.approx(648, abs=1)
    assert out['powerApprox'] == pytest.approx(0.767, abs=0.002)
    assert out['req']['nMax'] == pytest.approx(716.9, abs=0.5)
    assert out['power'] == pytest.approx(0.80, abs=1e-7)


def test_looks_closer_than_the_grid_resolves_are_refused(driver):
    # Looks at 0.5 and 0.5001 gave "100.7% power"; the engine now refuses them.
    msg = driver.execute_script("""
      try {
        gsDesignBounds({alpha: 0.025, twoSided: false, infoFracs: [0.5, 0.5001, 1], spendType: 'obf',
                        spendParam: null, futType: 'none', beta: 0.2});
        return 'no error';
      } catch (e) { return String(e.message); }""")
    assert 'at least 0.01' in msg
    # at the smallest spacing allowed the design is sound
    d = driver.execute_script("""
      var b = gsDesignBounds({alpha: 0.025, twoSided: false, infoFracs: [0.5, 0.51, 1], spendType: 'obf',
                              spendParam: null, futType: 'none', beta: 0.2});
      return {a: b.design.typeIError, p: b.design.power,
              big: gsOperatingCharacteristics([0.5, 0.51, 1], b.design.eff, null, false, 4.2583).power};""")
    assert d['a'] == pytest.approx(0.025, abs=1e-6)
    assert d['p'] == pytest.approx(0.80, abs=1e-6)
    assert 0.98 < d['big'] < 1


def test_final_look_column_counts_every_trial_that_reaches_it(driver):
    # DAPA-HF at HR 1: 79.0% stop at look 1, so 20.96% end at look 2 (2.0%
    # rejecting). The table showed 2.0%.
    load_example(driver, 'exDapaHF')
    driver.execute_script("document.getElementById('runSimBtn').click();")
    for _ in range(120):
        time.sleep(0.5)
        if driver.execute_script("return !!(STATE.ocResults && STATE.ocResults.length);"):
            break
    res = driver.execute_script("return STATE.ocResults;")
    null = [r for r in res if abs(r['scenarioLabel'] - 1.0) < 1e-9]
    assert null, [r['scenarioLabel'] for r in res]
    ex = null[0]['exactStopProbs']
    assert ex[1]['probEff'] + ex[1]['probFut'] == pytest.approx(0.2096, abs=2e-4)
    for r in res:
        for key in ('exactStopProbs', 'stopProbs'):
            assert sum(sp['probEff'] + sp['probFut'] for sp in r[key]) == pytest.approx(1, abs=1e-7)


SETUP = """
var v = arguments[0];
function set(id, val) {
  var el = document.getElementById(id);
  if (el.type === 'checkbox') el.checked = val; else el.value = String(val);
  el.dispatchEvent(new Event('input', {bubbles: true}));
  el.dispatchEvent(new Event('change', {bubbles: true}));
}
['endpointType', 'sidedness', 'numLooks', 'efficacySpending', 'efficacyParam', 'futilityType',
 'futilitySpending', 'futilityParam', 'allocRatio', 'controlRate', 'maxEvents', 'effectSize',
 'alphaInput', 'targetPower'].forEach(function(id) { if (v[id] !== undefined) set(id, v[id]); });
if (v.fracs) {
  set('customInfoFrac', true);
  var inputs = document.querySelectorAll('.info-frac-input');
  for (var i = 0; i < inputs.length; i++) inputs[i].value = String(v.fracs[i]);
}
document.getElementById('computeBtn').click();
"""


def design(driver, **values):
    driver.execute_script(SETUP, values)
    time.sleep(0.5)


def test_binary_harm_is_classified_by_the_effect_not_the_drift_sign(driver):
    # Codex round 3: OR 2, control rate 0.01, 3:1, 50 patients. The pooled-variance
    # term makes the drift positive at this size, so the Report promised 80%
    # power at 7,408 patients for an effect the one-sided test cannot detect.
    load_example(driver, 'exDapaHF')
    design(driver, endpointType='binary', effectSize=2, controlRate=0.01, allocRatio=3, maxEvents=50)
    s = driver.execute_script("return STATE.summary;")
    assert s['againstTest'] is True and s['required'] is None
    text = driver.execute_script("return document.getElementById('methodsText').textContent;")
    assert 'power requires' not in text and 'direction of harm' in text
    code = driver.execute_script("return document.getElementById('rCodeContent').textContent;")
    assert 'getSampleSizeRates' not in code


def test_binary_effect_scale_boundary_uses_the_pooled_test(driver):
    # One look, one-sided 0.025, 1,000 patients, 3:1, control rate 0.05: the odds
    # ratio at which the pooled statistic equals 1.96 is 0.4887 (the unpooled
    # inversion gave 0.4094, where the pooled statistic is 2.386).
    out = driver.execute_script("""
      var cfg = {endpoint: 'binary', maxN: 1000, allocRatio: 3, controlRate: 0.05};
      var or = boundaryEffect(1.959963984540054, 1, cfg);
      var p0 = 0.05, p1 = p0 * or / (1 - p0 + p0 * or), n1 = 750, n0 = 250;
      var pbar = (n1 * p1 + n0 * p0) / 1000;
      return {or: or, z: (p0 - p1) / Math.sqrt(pbar * (1 - pbar) * (1 / n1 + 1 / n0))};""")
    assert out['or'] == pytest.approx(0.4887, abs=2e-4)
    assert out['z'] == pytest.approx(1.959964, abs=1e-6)


def test_rpact_export_says_when_rpact_refuses_the_design(driver):
    # Looks at 0.99 and 1, Kim-DeMets rho 0.5 efficacy, non-binding O'Brien-Fleming
    # beta spending: rpact 5.0.0 stops with "futilityBounds (1.953) too extreme".
    load_example(driver, 'exDapaHF')
    design(driver, efficacySpending='landemets', efficacyParam=0.5, futilityType='nonbinding',
           futilitySpending='obf', fracs=[0.99, 1])
    b = driver.execute_script("return STATE.boundaries.map(function(x){return [x.infoFrac, x.z_eff, x.z_fut];});")
    assert b[0][0] == pytest.approx(0.99)
    assert b[0][2] == pytest.approx(1.953, abs=2e-3) and b[0][2] > b[0][1] - 0.01
    code = driver.execute_script("return document.getElementById('rCodeContent').textContent;")
    assert 'futilityBounds too extreme' in code
    warn = driver.execute_script("return STATE.boundaries.design.warnings.join(' ');")
    assert 'rpact refuses' in warn
    # an ordinary design carries no such note
    load_example(driver, 'exDapaHF')
    code = driver.execute_script("return document.getElementById('rCodeContent').textContent;")
    assert 'too extreme' not in code


def test_gsdesign_export_does_not_size_rates_by_inflation_factor(driver):
    # Codex round 4: the export said to multiply nBinomial() by the inflation
    # factor, which gives 647.9 (76.7% power) where the design needs 716.9.
    load_example(driver, 'exDapaHF')
    design(driver, endpointType='binary', effectSize=0.1, controlRate=0.05, allocRatio=3, maxEvents=700,
           numLooks=4, efficacySpending='pocock', futilityType='nonbinding', futilitySpending='pocock')
    gs = driver.execute_script("return document.getElementById('gsDesignCodeContent').textContent;")
    assert 'multiply by the inflation factor' not in gs
    assert 'Do NOT size' in gs and '647.9' in gs and '76.7%' in gs and '716.9' in gs
    assert 'nBinomial(' in gs


def test_unattainable_effect_scale_bound_is_not_given_a_number(driver):
    # Binary, 50 patients, control rate 0.01, 3:1, one look: even no events at
    # all on treatment gives Z below 1.96; the chart showed an odds ratio of 9.9e-8.
    out = driver.execute_script("""
      var cfg = {endpoint: 'binary', maxN: 50, allocRatio: 3, controlRate: 0.01};
      return {none: boundaryEffect(1.959963984540054, 1, cfg), some: boundaryEffect(0.3, 1, cfg)};""")
    assert out['none'] is None
    assert 0 < out['some'] < 1
    load_example(driver, 'exDapaHF')
    design(driver, endpointType='binary', effectSize=0.5, controlRate=0.01, allocRatio=3, maxEvents=50,
           numLooks=1, futilityType='none')
    driver.execute_script("document.querySelector('#scaleToggle button[data-scale=effect]').click();")
    time.sleep(0.3)
    note = driver.execute_script("return document.getElementById('boundaryChart').getAttribute('data-unattainable');")
    text = driver.execute_script("return document.getElementById('boundaryChart').textContent;")
    assert note == 'efficacy, look 1'
    assert 'Unattainable at this sample size' in text
    # an attainable design draws its bound and carries no note
    load_example(driver, 'exSprint')
    driver.execute_script("document.querySelector('#scaleToggle button[data-scale=effect]').click();")
    time.sleep(0.3)
    assert driver.execute_script("return document.getElementById('boundaryChart').getAttribute('data-unattainable');") == ''


def test_sprint_example_is_sized_near_its_target_power(driver):
    # The example loaded 2,000 patients, where power for OR 0.75 is 64.7%
    # against a 90% target. It now loads 4,000.
    load_example(driver, 'exSprint')
    s = driver.execute_script("return STATE.summary;")
    assert driver.execute_script("return STATE.config.maxEvents;") == 4000
    assert s['power'] == pytest.approx(0.910, abs=0.001)
    assert s['expectedN'] == pytest.approx(2558.1, abs=0.5)
