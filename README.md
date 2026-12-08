# DarkEnergyDensity

Measure the normalized dark energy density **X(z) = ρ_DE(z)/ρ_DE(0)** using the CMB-SPA distance prior, DESI DR2 baryon acoustic oscillations, and one of three Type Ia supernova compilations. The package generates standard Cobaya configurations for spatially flat five-knot X(z), ΛCDM, and CPL (w₀, wₐ) models. It implements the joint **distance analysis** in [Wang & Wang, arXiv:2604.11883](https://arxiv.org/abs/2604.11883). The paper also presents separate full CMB power-spectrum, lensing and flux-averaging analyses.

![Dark energy density at five redshifts from the CMB-SPA distance prior and DESI DR2 BAO, with separate constraints after adding each supernova sample.](docs/figures/dark-energy-density.png)

**Figure 3.** Gray points show CMB-SPA + DESI DR2 BAO alone. Colored points add recalibrated Pantheon+, Union3.1, or DES-Dovekie separately. Error bars show the 68% intervals at the five density knots. Shaded bands show the corresponding 68% intervals for the CPL model. The dotted line marks the cosmological constant, X(z) = 1. [Wang & Wang](https://arxiv.org/abs/2604.11883)

## How the analysis fits together

| Component | What is computed or measured | Implementation |
|---|---|---|
| Expansion history | CAMB computes distances, H(z), and the sound horizons with radiation and a massive neutrino. For the five-knot model it receives a tabulated equation of state through its PPF interface. | [Theory](src/dark_energy/theory.py) |
| CMB-SPA | A correlated Gaussian in the shift parameter R, acoustic angular scale ℓ_A and physical baryon density ω_b summarizes SPT-3G, Planck and ACT. | [Full-precision prior](src/dark_energy/data/cmb_spa.toml) |
| DESI DR2 BAO | 13 correlated measurements of D_V/r_d, D_M/r_d and D_H/r_d. The ruler is CAMB's sound horizon at the drag epoch. | Cobaya's [DESI DR2 likelihood and data](https://github.com/CobayaSampler/bao_data/tree/v2.6/desi_bao_dr2) |
| Supernovae | 11 measurements of ln rₚ with their full covariance, marginalized over the magnitude zero point. | [Likelihood](src/dark_energy/likelihoods.py) and [compression package v0.1.0](https://github.com/zywang-cosmo/CompressedSNeLogrp/releases/tag/v0.1.0) |
| Inference | Sum the three log likelihoods and sample the cosmological parameters with Cobaya. | [Configuration generator](src/dark_energy/config.py) |

**Choose one SN compilation per fit.** The default is **Pantheon+ recalibrated**. It uses revised low-redshift distances with the original Pantheon+ covariance. The original-calibration Pantheon+ product belongs to the compression paper. Union3.1 here uses UNITY1.7. The DES-Dovekie measurements are shared with the compression paper. All three use the non-flux-averaged products. [Revised Pantheon+](https://github.com/tjhoyt/panplus_CorrectedLowZ) · [Union3.1](https://github.com/rubind/union3_release) · [DES-Dovekie](https://github.com/des-science/DES-SN5YR)

## Install and evaluate one cosmology

Use Python 3.11 or later. The standard CAMB wheel supports the tabulated equation of state used here. The DESI data are installed separately by Cobaya.

```sh
git clone --branch v0.1.0 https://github.com/zywang-cosmo/DarkEnergyDensity.git
cd DarkEnergyDensity
python -m venv .venv
source .venv/bin/activate
python -m pip install .
export COBAYA_PACKAGES_PATH="$PWD/packages"
cobaya-install bao.desi_dr2 --no-set-global -p "$COBAYA_PACKAGES_PATH"
cobaya-run examples/evaluate.yaml -o chains/reference
```

At the supplied cosmology (H₀ = 67.5, ω_b = 0.02237, ω_c = 0.12 and all five X = 1), the expected χ² contributions are approximately **10.258 for CMB, 26.279 for BAO and 19.209 for recalibrated Pantheon+**. Their sum is 55.746. This single evaluation checks installation and conventions.

## Reconstruct X(z)

The prepared configuration samples H₀, ω_b, ω_c and five density knots. It assumes spatial flatness, Σmν = 0.06 eV in one massive species and N_eff = 3.044. Ωₘ is derived.

```sh
cobaya-run examples/reconstruct.yaml -o chains/density
python examples/summarize.py chains/density --discard 0.3
```

For a production fit, use four independent chains and inspect convergence before interpreting intervals. With MPI and mpi4py installed, run `mpirun -n 4 cobaya-run examples/reconstruct.yaml -o chains/density`. The configured convergence target is R−1 < 0.005. The summary script reports weighted medians and central 68% intervals. The paper tables report posterior means, so the central estimates can differ for asymmetric posteriors.

### Change the sample or model

The generator writes an editable YAML file. Its default is the five-knot joint analysis with recalibrated Pantheon+.

```sh
dark-energy-config --model density --supernova union3_1 > union31.yaml
cobaya-run union31.yaml -o chains/union31

dark-energy-config --model cpl --supernova des_dovekie > cpl.yaml
cobaya-run cpl.yaml -o chains/cpl

dark-energy-config --model lcdm --evaluate > lcdm-point.yaml
cobaya-run lcdm-point.yaml -o chains/lcdm-point
```

The model names are `density`, `cpl` and `lcdm`. Sample names are `pantheonplus_recalibrated`, `union3_1` and `des_dovekie`. Omit `--evaluate` for MCMC. Use exactly one CMB treatment for a given dataset: summing the SPA distance prior and the power spectra used to construct it would double-count observations. Removing supernovae from the YAML changes the analysis; the paper's CMB+BAO-only result uses flat priors on the **physical** dark energy density knots.

## Numerical and statistical conventions

- **Density knots.** X(0) = 1 is fixed. The free knots lie at z = 1/3, 2/3, 1, 4/3 and 2.33. A cubic spline uses a not-a-knot condition at the left endpoint and X′(2.33) = 0 at the right. Above 2.33 the density is constant. The spline for these dark energy knots differs from the natural cubic spline used to compress SN distances.
- **Conversion to CAMB.** On 500 points through z = 2.33, w(z) = −1 + (1+z)X′(z)/(3X(z)). The high-redshift tail has w = −1. As in the baseline runs, the implementation rejects grid points with nonpositive X or |w| > 10. These cuts restrict the effective prior.
- **Priors.** For the three-probe fit, the published flat priors are H₀ ∈ [40,150], ω_b ∈ [0.005,0.1], ω_c ∈ [0.001,0.99] and each X ∈ (0,5]. The numerical lower bound for X is 10⁻¹⁰. CPL uses the paper's w₀ ∈ [−3,1], wₐ ∈ [−5,3]. CAMB applies its own physical viability requirements.
- **CMB distance prior.** At fixed z★ = 1090, R = √Ωₘ H₀ D_M(z★)/c and ℓ_A = π D_M(z★)/r_s(z★). The sound horizon at this fixed redshift differs from the BAO drag-epoch ruler. The prior was compressed from a flat ΛCDM CMB-SPA chain including lensing reconstruction. The paper tests the approximation against the full spectra for DESI DR2 + Pantheon+. [CMB-SPA](https://arxiv.org/abs/2506.20707) · [DESI DR2](https://arxiv.org/abs/2503.14738)

## Verification and citation

```sh
python -m pip install '.[test]'
python -m pytest -q
```

The regression tests use one nontrivial cosmology per SN compilation drawn from the archived research runs. They check each probe's χ² against an independent evaluation using the original analysis code and the prior printed in the paper, and check the five-knot and CPL limits against ΛCDM. The reference file also records the original chain entries. Some archived runs used a slightly different CMB mean and covariance. This release uses the full-precision values that round to the **published** prior, so the archived and published-prior CMB χ² columns can differ. These fixed-point tests and short sampling checks exercise the implementation; reproducing posterior tables requires converged multi-chain runs.

Please cite [Wang & Wang, dark energy analysis](https://arxiv.org/abs/2604.11883), [Wang & Wang, supernova compression](https://arxiv.org/abs/2605.19188), and the surveys used. Code is [MIT licensed](LICENSE); the authors' derived distance products are [CC BY 4.0](DATA-LICENSE.md).
