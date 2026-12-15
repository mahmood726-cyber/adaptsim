"""Fail-first tests for the two faults flagged on PR 14.

1. Futility must be true beta-spending: the futility bound at look k makes
   the cumulative probability of stopping for futility under the design
   alternative equal to the beta spent at t_k (rpact typeBetaSpending,
   gsDesign test.type 3 / 4). The app used the no-effect quantile
   qnorm(beta increment) instead, giving -1.2816 on DAPA-HF.
2. The Report tab must state the power the design actually has for the
   entered effect and maximum events, not the target power.

Reference values: rpact
  d <- getDesignGroupSequential(sided = 1, alpha = 0.025, beta = 0.2,
         informationRates = c(0.5, 1), typeOfDesign = "asOF",
         typeBetaSpending = "bsKD", gammaB = 1, bindingFutility = FALSE)
  d$futilityBounds                                   # 0.8024
  getPowerSurvival(d, hazardRatio = 0.74, maxNumberOfEvents = 800,
         maxNumberOfSubjects = 8000, directionUpper = FALSE)$overallReject
                                                     # 0.9790 (futility followed)
  getSampleSizeSurvival(d, hazardRatio = 0.74)$maxNumberOfEvents   # 383.2
"""
import re
import time

import pytest


@pytest.fixture(autouse=True)
def load_app(driver, app_url):
    driver.get(app_url)
    time.sleep(0.5)


def load_example(driver, example_id):
    driver.execute_script("document.getElementById(arguments[0]).click();", example_id)
    time.sleep(0.3)


def test_dapa_hf_futility_bound_is_beta_spending(driver):
    load_example(driver, 'exDapaHF')
    z = driver.execute_script("return STATE.boundaries.map(function(b){return [b.z_eff, b.z_fut];});")
    assert z[0][0] == pytest.approx(2.9626, abs=1e-4)
    assert z[1][0] == pytest.approx(1.9686, abs=1e-4)
    assert z[0][1] == pytest.approx(0.8024, abs=1e-4), z


def test_dapa_hf_binding_futility_lowers_final_efficacy_bound(driver):
    load_example(driver, 'exDapaHF')
    driver.execute_script(
        "document.getElementById('futilityType').value = 'binding';"
        "document.getElementById('computeBtn').click();")
    time.sleep(0.3)
    z = driver.execute_script("return STATE.boundaries.map(function(b){return [b.z_eff, b.z_fut];});")
    # rpact, same call with bindingFutility = TRUE
    assert z[0][1] == pytest.approx(0.7619, abs=1e-4), z
    assert z[1][0] == pytest.approx(1.9107, abs=1e-4), z


def test_report_states_actual_power_not_target(driver):
    load_example(driver, 'exDapaHF')
    text = driver.execute_script("return document.getElementById('methodsText').textContent;")
    assert not re.search(r"has 80% power to detect a hazard ratio \(HR\) of 0\.74 with a maximum of 800 events", text), text
    assert '97.9% power' in text, text
    # events needed for the 80% target
    assert re.search(r"80% power requires[^.]*383\.2", text), text


def test_report_power_follows_the_entered_maximum(driver):
    load_example(driver, 'exDapaHF')
    driver.execute_script(
        "document.getElementById('maxEvents').value = '384';"
        "document.getElementById('computeBtn').click();")
    time.sleep(0.3)
    text = driver.execute_script("return document.getElementById('methodsText').textContent;")
    assert '80.1% power' in text, text
