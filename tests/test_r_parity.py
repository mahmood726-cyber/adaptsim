"""AdaptSim against rpact and gsDesign.

tests/r_reference/reference.json.gz is written by
tests/r_reference/make_reference.R (rpact and gsDesign, versions recorded in
the file). Every design in it is recomputed by the app's own engine in the
browser and compared here: efficacy and futility boundaries, the design
drift (maximum information for the target power), and for eight drifts the
power, the per-look probabilities of stopping for efficacy and for futility,
and the expected information (ASN). Endpoint-level checks compare the app's
power and required sample size for hazard ratios, odds ratios and mean
differences with rpact getPower* / getSampleSize* and gsDesign nEvents,
nNormal and nBinomial.
"""
import gzip
import json
import math
import os
import time

import pytest

REF_PATH = os.path.join(os.path.dirname(__file__), 'r_reference', 'reference.json.gz')

# Agreement required. rpact and gsDesign integrate numerically themselves
# (rpact to about 1e-8 on boundaries, gsDesign to about 1e-6 with r = 18).
TOL_BOUND_RPACT = 2e-5
TOL_BOUND_GSDESIGN = 2e-4
TOL_PROB_RPACT = 2e-6
TOL_PROB_GSDESIGN = 2e-5
TOL_REL_SIZE = 2e-5

SPEND = {
    'obf': ('obf', None), 'pocock': ('pocock', None),
    'kd1': ('landemets', 1), 'kd2': ('landemets', 2), 'kd3': ('landemets', 3),
    'hsd-4': ('hsd', -4), 'hsd1': ('hsd', 1), 'hsd-2': ('hsd', -2),
}

JS_DESIGNS = """
var specs = JSON.parse(arguments[0]), drifts = JSON.parse(arguments[1]), out = [];
for (var i = 0; i < specs.length; i++) {
  var s = specs[i];
  var b = gsDesignBounds(s);
  var eff = b.map(function(x) { return x.z_eff; });
  var fut = b.map(function(x) { return x.z_fut > -10 ? x.z_fut : null; });
  var oc = drifts.map(function(d) {
    var o = gsOperatingCharacteristics(s.infoFracs, eff, fut, s.twoSided, d);
    return {rej: o.rejectPerStage, rejLower: o.rejectLowerPerStage, fut: o.futilityPerStage,
            power: o.power, earlyStop: o.earlyStop, asn: o.expectedInfoFraction};
  });
  out.push({eff: eff, fut: fut, drift: b.design.drift, inflation: b.design.inflationFactor,
            cumAlpha: b.map(function(x) { return x.cumAlpha; }),
            cumBeta: b.map(function(x) { return x.cumBeta; }),
            h1: b.design.h1, oc: oc});
}
return JSON.stringify(out);
"""


@pytest.fixture(scope='module')
def ref():
    if os.path.exists(REF_PATH):
        with gzip.open(REF_PATH, 'rt', encoding='utf-8') as fh:
            return json.load(fh)
    plain = REF_PATH[:-3]            # an ungzipped copy is read too
    if os.path.exists(plain):
        with open(plain, encoding='utf-8') as fh:
            return json.load(fh)
    pytest.skip('R reference file not present')


@pytest.fixture(scope='module')
def page(driver, app_url):
    driver.get(app_url)
    time.sleep(0.5)
    return driver


def opts(d):
    st, sp = SPEND[d['alphaSpending']]
    o = {'alpha': d['alpha'], 'twoSided': d['sided'] == 2, 'infoFracs': as_list(d['timing']),
         'spendType': st, 'spendParam': sp, 'futType': d['futility'], 'beta': d['beta']}
    if d['futility'] != 'none':
        o['futSpendType'], o['futParam'] = SPEND[d['betaSpending']]
    return o


def as_list(x):
    return x if isinstance(x, list) else [x]


def col(matrix, j):
    """Column j of an R matrix serialised by jsonlite as a list of rows."""
    return [row[j] for row in matrix]


@pytest.fixture(scope='module')
def computed(page, ref):
    designs = ref['designs']
    out = []
    for i in range(0, len(designs), 200):
        chunk = designs[i:i + 200]
        res = page.execute_script(JS_DESIGNS, json.dumps([opts(d) for d in chunk]), json.dumps(ref['drifts']))
        out.extend(json.loads(res))
    assert len(out) == len(designs)
    return out


def usable(d, pkg):
    r = d.get(pkg)
    return bool(r) and not r.get('error')


def test_reference_is_large_enough(ref):
    ok = [d for d in ref['designs'] if usable(d, 'rpact')]
    assert len(ok) >= 1500, len(ok)
    assert sum(1 for d in ref['designs'] if usable(d, 'gsDesign')) >= 700


def test_normal_distribution_matches_r(page, ref):
    n = ref['normal']
    got = json.loads(page.execute_script(
        "var z = JSON.parse(arguments[0]), p = JSON.parse(arguments[1]);"
        "return JSON.stringify({p: z.map(normalCDF), q: p.map(normalQuantile)});",
        json.dumps(n['z']), json.dumps(n['p'])))
    for z, mine, theirs in zip(n['z'], got['p'], n['pnorm']):
        assert mine == pytest.approx(theirs, rel=1e-12, abs=1e-300), z
    for p, mine, theirs in zip(n['p'], got['q'], n['qnorm']):
        assert mine == pytest.approx(theirs, rel=1e-11, abs=1e-11), p


def test_efficacy_boundaries_match_rpact(ref, computed):
    worst = (0, None)
    for d, c in zip(ref['designs'], computed):
        if not usable(d, 'rpact'):
            continue
        for mine, theirs in zip(c['eff'], as_list(d['rpact']['criticalValues'])):
            diff = abs(mine - theirs)
            if diff > worst[0]:
                worst = (diff, d['id'])
    assert worst[0] < TOL_BOUND_RPACT, worst


def rpact_futility(d):
    f = d['rpact'].get('futilityBounds')
    if f is None:
        # rpact returns no futilityBounds at all when no futility bound can be
        # placed at any interim look (two-sided, two looks, small first look):
        # the same as "no bound at each interim look".
        return [None] * (len(as_list(d['timing'])) - 1)
    return [None if (v is None or v <= -6) else v for v in as_list(f)]


def test_futility_boundaries_match_rpact(ref, computed):
    worst = (0, None)
    n = 0
    for d, c in zip(ref['designs'], computed):
        if not usable(d, 'rpact') or d['futility'] == 'none':
            continue
        theirs = rpact_futility(d)
        mine = c['fut'][:-1]
        assert len(theirs) == len(mine), d['id']
        for m, t in zip(mine, theirs):
            assert (m is None) == (t is None), (d['id'], mine, theirs)
            if m is not None:
                n += 1
                diff = abs(m - t)
                if diff > worst[0]:
                    worst = (diff, d['id'])
    assert n > 2000, n
    assert worst[0] < TOL_BOUND_RPACT, worst


def test_design_drift_and_inflation_match_rpact(ref, computed):
    worst = (0, None)
    for d, c in zip(ref['designs'], computed):
        if not usable(d, 'rpact') or 'characteristics' not in d['rpact']:
            continue
        ch = d['rpact']['characteristics']
        if ch.get('shift') is None:
            continue
        rel = abs(c['drift'] ** 2 - ch['shift']) / ch['shift']
        if rel > worst[0]:
            worst = (rel, d['id'])
        if ch.get('inflationFactor') is not None:
            assert c['inflation'] == pytest.approx(ch['inflationFactor'], rel=TOL_REL_SIZE), d['id']
    assert worst[0] < TOL_REL_SIZE, worst


def test_beta_spent_matches_rpact(ref, computed):
    for d, c in zip(ref['designs'], computed):
        if not usable(d, 'rpact') or d['futility'] == 'none':
            continue
        theirs = d['rpact'].get('betaSpent')
        if not theirs:
            continue
        for m, t in zip(c['cumBeta'], as_list(theirs)):
            assert m == pytest.approx(t, abs=TOL_PROB_RPACT), d['id']


def test_power_asn_and_stopping_probabilities_match_rpact(ref, computed):
    worst = {'power': (0, None), 'rej': (0, None), 'fut': (0, None), 'asn': (0, None), 'early': (0, None)}

    def upd(key, diff, ident):
        if diff > worst[key][0]:
            worst[key] = (diff, ident)

    n = 0
    for d, c in zip(ref['designs'], computed):
        if not usable(d, 'rpact') or 'oc' not in d['rpact']:
            continue
        oc = d['rpact']['oc']
        K = len(as_list(d['timing']))
        for j, drift in enumerate(as_list(oc['drift'])):
            mine = c['oc'][j]
            ident = (d['id'], drift)
            n += 1
            upd('power', abs(mine['power'] - as_list(oc['overallReject'])[j]), ident)
            for k, t in enumerate(col(oc['rejectPerStage'], j)):
                upd('rej', abs(mine['rej'][k] - t), ident)
            if oc.get('futilityPerStage') and d['futility'] != 'none':
                for k, t in enumerate(col(oc['futilityPerStage'], j)):
                    if t is not None:
                        upd('fut', abs(mine['fut'][k] - t), ident)
            upd('asn', abs(mine['asn'] - as_list(oc['asnFraction'])[j]), ident)
            if oc.get('earlyStop') is not None:
                upd('early', abs(mine['earlyStop'] - as_list(oc['earlyStop'])[j]), ident)
    assert n > 10000, n
    for key, (diff, ident) in worst.items():
        assert diff < TOL_PROB_RPACT, (key, diff, ident)


def test_boundaries_match_gsdesign(ref, computed):
    worst = {'upper': (0, None), 'lower': (0, None), 'size': (0, None)}
    n = 0
    for d, c in zip(ref['designs'], computed):
        if not usable(d, 'gsDesign'):
            continue
        g = d['gsDesign']
        n += 1
        for m, t in zip(c['eff'], as_list(g['upper'])):
            if abs(m - t) > worst['upper'][0]:
                worst['upper'] = (abs(m - t), d['id'])
        if g['testType'] in (3, 4):
            for m, t in zip(c['fut'], as_list(g['lower'])):
                if abs(m - t) > worst['lower'][0]:
                    worst['lower'] = (abs(m - t), d['id'])
        rel = abs(c['drift'] ** 2 - g['shift']) / g['shift']
        if rel > worst['size'][0]:
            worst['size'] = (rel, d['id'])
    assert n >= 700, n
    assert worst['upper'][0] < TOL_BOUND_GSDESIGN, worst
    assert worst['lower'][0] < TOL_BOUND_GSDESIGN, worst
    assert worst['size'][0] < 2e-4, worst


def test_stopping_probabilities_match_gsdesign(ref, computed):
    """Evaluated at gsDesign's own boundaries would only test the integrator;
    here each package uses its own boundaries, so the tolerance covers the
    boundary differences too."""
    worst = (0, None)
    for d, c in zip(ref['designs'], computed):
        if not usable(d, 'gsDesign'):
            continue
        g = d['gsDesign']
        oc = g['oc']
        tt = g['testType']
        for j, drift in enumerate(as_list(oc['drift'])):
            mine = c['oc'][j]
            up = col(oc['upperProb'], j)
            lo = col(oc['lowerProb'], j)
            for k in range(len(up)):
                if tt == 2:
                    diff = max(abs(mine['rej'][k] - mine['rejLower'][k] - up[k]), abs(mine['rejLower'][k] - lo[k]))
                elif tt == 1:
                    diff = abs(mine['rej'][k] - up[k])
                else:
                    diff = max(abs(mine['rej'][k] - up[k]), abs(mine['fut'][k] - lo[k]))
                if diff > worst[0]:
                    worst = (diff, (d['id'], drift, k))
            diff = abs(mine['asn'] - as_list(oc['asnFraction'])[j])
            if diff > worst[0]:
                worst = (diff, (d['id'], drift, 'asn'))
    assert worst[0] < TOL_PROB_GSDESIGN, worst


# ---- endpoint level ---------------------------------------------------------

EXAMPLES = {
    'dapa': dict(alpha=0.025, twoSided=False, infoFracs=[0.5, 1], spendType='obf', spendParam=None,
                 futType='nonbinding', futSpendType='landemets', futParam=1, beta=0.2),
    'emperor': dict(alpha=0.025, twoSided=False, infoFracs=[0.5, 1], spendType='landemets', spendParam=3,
                    futType='none', beta=0.1),
    'sprint': dict(alpha=0.05, twoSided=True, infoFracs=[0.25, 0.5, 0.75, 1], spendType='landemets',
                   spendParam=2, futType='binding', futSpendType='landemets', futParam=1, beta=0.1),
    'hsd3': dict(alpha=0.025, twoSided=False, infoFracs=[1 / 3, 2 / 3, 1], spendType='hsd', spendParam=-4,
                 futType='nonbinding', futSpendType='hsd', futParam=-2, beta=0.1),
    'poc3two': dict(alpha=0.05, twoSided=True, infoFracs=[1 / 3, 2 / 3, 1], spendType='pocock',
                    spendParam=None, futType='none', beta=0.2),
    'fixed': dict(alpha=0.025, twoSided=False, infoFracs=[1], spendType='obf', spendParam=None,
                  futType='none', beta=0.2),
}

JS_ENDPOINT = """
var ex = JSON.parse(arguments[0]), items = JSON.parse(arguments[1]), designs = {}, out = [];
for (var name in ex) designs[name] = gsDesignBounds(ex[name]);
for (var i = 0; i < items.length; i++) {
  var it = items[i], b = designs[it.example], o = ex[it.example];
  var cfg = {endpoint: it.type, maxN: it.maxN, allocRatio: it.ratio, controlRate: it.controlRate,
             sd: it.sd, alpha: o.alpha, twoSided: o.twoSided};
  if (it.maxN != null) {
    var drift = effectToDrift(it.effect, cfg);
    var oc = gsOperatingCharacteristics(o.infoFracs, b.map(function(x) { return x.z_eff; }),
      b.map(function(x) { return x.z_fut > -10 ? x.z_fut : null; }), o.twoSided, drift);
    out.push({power: oc.power, rej: oc.rejectPerStage, fut: oc.futilityPerStage,
              earlyStop: oc.earlyStop, expected: oc.expectedInfoFraction * it.maxN});
  } else {
    var req = requiredSampleSize(it.effect, cfg, b.design);
    var swapped = {endpoint: it.type, allocRatio: 1 / it.ratio, controlRate: it.controlRate,
                   sd: it.sd, alpha: o.alpha, twoSided: o.twoSided};
    req.nFixedSwapped = requiredSampleSize(it.effect, swapped, b.design).nFixed;
    out.push(req);
  }
}
return JSON.stringify(out);
"""


@pytest.fixture(scope='module')
def endpoint(page, ref):
    items = ref['endpoint']
    res = json.loads(page.execute_script(JS_ENDPOINT, json.dumps(EXAMPLES), json.dumps(items)))
    assert len(res) == len(items)
    return res


def test_power_for_effect_sizes_matches_rpact(ref, endpoint):
    """getPowerSurvival, getPowerMeans (normal approximation), getPowerRates."""
    counts = {}
    for it, mine in zip(ref['endpoint'], endpoint):
        if it.get('maxN') is None or it['rpact'].get('error'):
            continue
        r = it['rpact']
        ident = (it['example'], it['type'], it['effect'], it.get('maxN'), it['ratio'], it.get('sd'), it.get('controlRate'))
        assert mine['power'] == pytest.approx(r['overallReject'], abs=TOL_PROB_RPACT), ident
        if r.get('expected') is not None:
            assert mine['expected'] == pytest.approx(r['expected'], rel=TOL_REL_SIZE), ident
        if r.get('rejectPerStage') is not None:
            for m, t in zip(mine['rej'], as_list(r['rejectPerStage'])):
                assert m == pytest.approx(t, abs=TOL_PROB_RPACT), ident
        if r.get('futilityPerStage') is not None:
            for m, t in zip(mine['fut'], as_list(r['futilityPerStage'])):
                if t is not None:
                    assert m == pytest.approx(t, abs=TOL_PROB_RPACT), ident
        counts[it['type']] = counts.get(it['type'], 0) + 1
    assert counts.get('tte', 0) >= 100 and counts.get('continuous', 0) >= 150 and counts.get('binary', 0) >= 150, counts


def test_required_sample_size_matches_rpact_and_gsdesign(ref, endpoint):
    """getSampleSizeSurvival / Means / Rates; nEvents, nNormal, nBinomial."""
    n_rpact = n_gs = 0
    for it, mine in zip(ref['endpoint'], endpoint):
        if it.get('maxN') is not None:
            continue
        ident = (it['example'], it['type'], it['effect'], it['ratio'], it.get('sd'), it.get('controlRate'))
        r = it['rpact']
        if not r.get('error'):
            theirs = r.get('maxNumberOfEvents') if it['type'] == 'tte' else r.get('maxNumberOfSubjects')
            if theirs is not None:
                # rpact: fixed-design size times inflation factor. For rates the
                # app reports that as nMaxApprox and solves nMax from its own
                # power (see test_engine_consistency); for the other endpoints
                # the two are the same number.
                assert mine['nMaxApprox'] == pytest.approx(theirs, rel=TOL_REL_SIZE), ident
                if it['type'] != 'binary':
                    assert mine['nMax'] == mine['nMaxApprox'], ident
                n_rpact += 1
        g = it.get('gsDesign') or {}
        if not g.get('error') and g.get('nFixed') is not None:
            # gsDesign::nBinomial takes ratio = n2 / n1 with p1 the rate of
            # group 1. The reference call passed the treatment rate as p1 and
            # the app's treatment : control ratio, so its value is the fixed
            # sample size for allocation 1 / ratio (nEvents and nNormal take
            # experimental : control and need no swap).
            key = 'nFixedSwapped' if it['type'] == 'binary' else 'nFixed'
            assert mine[key] == pytest.approx(g['nFixed'], rel=1e-9), ident
            n_gs += 1
    assert n_rpact >= 200 and n_gs >= 200, (n_rpact, n_gs)
