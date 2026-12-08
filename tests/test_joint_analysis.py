import json
from pathlib import Path

import numpy as np
import pytest
from cobaya.model import get_model

from dark_energy.config import configuration
from dark_energy.theory import equation_of_state

REFERENCES = json.loads(Path(__file__).with_name("chain_reference.json").read_text())


@pytest.mark.parametrize("record", REFERENCES, ids=[r["sample"] for r in REFERENCES])
def test_research_likelihoods(record):
    settings = configuration(sample=record["sample"])
    settings.pop("sampler")
    with get_model(settings) as model:
        result = model.logposterior(record["params"])
        np.testing.assert_allclose(-2 * result.loglikes, record["paper_prior_chi2"],
                                   rtol=0, atol=0.005)


def test_fixed_density_and_tail():
    a, w = equation_of_state(np.ones(5))
    assert np.all(np.diff(a) > 0)
    np.testing.assert_array_equal(w, -np.ones_like(a))
    a, w = equation_of_state([1.05, 1.1, 1.04, .95, .8])
    np.testing.assert_allclose(w[a <= 1 / 3.33], -1, atol=1e-12)
    assert equation_of_state([-1, 1, 1, 1, 1]) is None


def test_lcdm_limit():
    results = []
    for name in ("density", "lcdm", "cpl"):
        settings = configuration(model=name, evaluate=True)
        settings.pop("sampler")
        if name == "cpl":
            settings["params"].update(w=-1., wa=0.)
        with get_model(settings) as model:
            results.append(model.logposterior({}).loglikes)
    np.testing.assert_allclose(results[0], results[1], atol=0.01)
    np.testing.assert_allclose(results[1], results[2], atol=0.01)


def test_published_cmb_prior():
    from dark_energy.likelihoods import CMBDistancePrior

    prior = CMBDistancePrior({})
    np.testing.assert_allclose(prior.mean, [1.750022, 301.8407, .0224251], rtol=2e-6)
    published = np.array([[9193.4, -7243.1, -112.86], [-7243.1, 4580492, 1712.4],
                          [-112.86, 1712.4, 8.9879]]) * 1e-9
    np.testing.assert_allclose(prior.cholesky @ prior.cholesky.T, published, rtol=5e-5)
