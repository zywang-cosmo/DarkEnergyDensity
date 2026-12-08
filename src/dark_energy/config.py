"""Generate ordinary Cobaya YAML for the CMB + BAO + supernova fits."""
import argparse

from cobaya.yaml import yaml_dump

from .theory import PARAMETERS


def sampled(low, high, center, step):
    return {"prior": {"min": low, "max": high}, "ref": {"dist": "norm", "loc": center, "scale": step / 2},
            "proposal": step}


def configuration(model="density", sample="pantheonplus_recalibrated", evaluate=False):
    if model not in ("density", "lcdm", "cpl"):
        raise ValueError(f"Unknown dark-energy model: {model}")
    theory = "dark_energy.DensityCAMB" if model == "density" else "camb"
    params = {
        "ombh2": sampled(.005, .1, .02237, .00015),
        "omch2": sampled(.001, .99, .12, .0012),
        "H0": sampled(40., 150., 67.5, .5),
        "mnu": .06, "tau": .055, "As": 2.1e-9, "ns": .965, "omegam": None,
    }
    if model == "density":
        for name, step in zip(PARAMETERS, [.05, .08, .12, .16, .27], strict=True):
            params[name] = sampled(1e-10, 5., 1., step)
    elif model == "cpl":
        params["w"] = sampled(-3., 1., -.9, .06)
        params["wa"] = sampled(-5., 3., -.3, .2)
    if evaluate:
        params = {k: v["ref"]["loc"] if isinstance(v, dict) else v for k, v in params.items()}
    return {
        "theory": {theory: {"path": "global", "extra_args": {"num_massive_neutrinos": 1,
                   "nnu": 3.044, "dark_energy_model": "ppf"}}},
        "likelihood": {"dark_energy.CMBDistancePrior": None, "bao.desi_dr2": None,
                       "dark_energy.SupernovaDistances": {"dataset": sample}},
        "params": params,
        "sampler": {"evaluate": {}} if evaluate else {"mcmc": {"Rminus1_stop": .005,
                     "Rminus1_cl_stop": .2, "learn_proposal": True}},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=("density", "lcdm", "cpl"), default="density")
    parser.add_argument("--supernova", choices=("pantheonplus_recalibrated", "union3_1",
                        "des_dovekie"), default="pantheonplus_recalibrated")
    parser.add_argument("--evaluate", action="store_true", help="Evaluate a fixed reference cosmology")
    args = parser.parse_args()
    print(yaml_dump(configuration(args.model, args.supernova, args.evaluate)), end="")
