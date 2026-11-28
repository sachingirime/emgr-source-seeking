<div align="center">

# Which information metric is the best, CRLB, FIM or EMGR for optimal mobile sensing of a diffusing source?

**[Sachin Giri](https://github.com/sachingirime)<sup>\*</sup>, Derek Hollenbeck<sup>\*</sup>, YangQuan Chen**

University of California, Merced

**2025 American Control Conference (ACC), Denver, CO** · pp. 5166–5171

[![DOI](https://img.shields.io/badge/DOI-10.23919%2FACC63710.2025.11107839-blue)](https://doi.org/10.23919/ACC63710.2025.11107839)
[![Paper](https://img.shields.io/badge/IEEE%20Xplore-Paper-00629B)](https://doi.org/10.23919/ACC63710.2025.11107839)
[![MATLAB](https://img.shields.io/badge/MATLAB-R2023%2B-orange)](#running-the-code)

</div>

<details>
<summary><b>Abstract</b></summary>
<br/>

This study first explores the mathematical relationships between three information metrics: the Cramer-Rao Lower Bound (CRLB), the Fisher Information Matrix (FIM) and the empirical observability gramians (EMGR). Then we applied these three metrics respectively in localizing an emission or a diffusing source task by using a mobile sensor. We focus on maximizing the efficiency of the Maximum Likelihood Estimator (MLE) under the constraints imposed by information metrics, aiming to achieve minimal variance in our estimates. The sensor motion is planned to optimize the localization of emission source using two proposed methods: FIM and EMGR, and compared with CRLB. The MLE is dependent on the sensor measurement model, which further depends on the concentration, bias and sensor noise. Furthermore, the concentration of diffusing source at any point in space is obtained from the solution of the diffusion model. To accurately locate the emission source, the mobile sensor's path is determined by both proposed methods, which leverage estimates from Maximum Likelihood Estimation (MLE). These methods ultimately aim to minimize the time required to reduce the location error to a specified threshold level. We visualize and compare the results between these three methods.

</details>

<p align="center">
  <img src="assets/anim_crlb.gif" width="32%" alt="CRLB trajectory"/>
  <img src="assets/anim_fim.gif"  width="32%" alt="FIM trajectory"/>
  <img src="assets/anim_emgr.gif" width="32%" alt="EMGR trajectory"/>
  <br/>
  <em>One mobile sensor looking for a diffusing source at (−50, −50), guided by <b>CRLB</b> (left), <b>FIM</b> (middle) and <b>EMGR</b> (right).</em>
</p>

---

## TL;DR

We link three information metrics for estimation: the **Cramér–Rao Lower Bound (CRLB)**, the **Fisher Information Matrix (FIM)** and the **empirical observability Gramian (EMGR)**. We then use each one to plan the path of a **single mobile sensor** that localizes an emission source with Maximum Likelihood Estimation (MLE).

**The EMGR-guided sensor reached the source in 100% of trials. FIM reached it in 42% and CRLB in 0%. EMGR also had the shortest paths of the three.**

$$
\mathrm{CRLB}^{-1}(\hat\theta) \;=\; J(\hat\theta) \;\preceq\; \bar\sigma(R^{-1})\, W_o^{\varepsilon}(t, x_0)
\qquad\text{and, for } R = R_0 I:\qquad
\mathrm{CRLB}^{-1}(\hat\theta) = J(\hat\theta) = \frac{W_o}{R_0}
$$

This is the first time the EMGR has been applied to the source-seeking problem. It only needs the ability to **simulate** the measurement model, so it does not need closed-form gradients.

---

## Problem setup

<img align="right" src="assets/problem_setup.png" width="42%" alt="Problem setup"/>

1. The sensor first moves around a 250 m circle and collects concentration measurements of a diffusing point source.
2. The source location θ is estimated by MLE on the classical diffusion model, with sensor bias and Gaussian noise:

$$
y = A(\theta)\,x + e,\qquad
A_k(\theta)=\left[\frac{1}{4\pi\kappa\,|\vec r_k-\theta|}\,\mathrm{erfc}\!\left(\frac{|\vec r_k-\theta|}{2\sqrt{\kappa(t_k-t_0)}}\right),\;1\right]
$$

3. Candidate next positions are sampled on a circle around the current location, and the radius adapts to the measured concentration. Each method scores the candidates in its own way:

| Method | Rule for choosing the next point |
|---|---|
| **CRLB** (baseline, Porat & Nehorai) | minimum gradient of the CRLB |
| **FIM** (proposed) | maximum trace of the FIM, $\mathrm{FIM}(\theta)=\frac{\mu^2}{\sigma_e^2}D^T P_A^\perp D$ |
| **EMGR** (proposed) | minimum unobservability index $\varsigma_{\min}^{-1}$ of the accumulated local Gramian, weighted by the concentration change; falls back to D-optimality $-\ln\det W$ |

<br clear="right"/>

### Code snippet: one EMGR step

For each candidate point, the sensor model is perturbed by ±ε along x and y. These perturbations give the local observability Gramian, which is added to the Gramian accumulated along the path (from [`code/emgr_source_seeking.m`](code/emgr_source_seeking.m)):

```matlab
for r = 1:length(all_next_points)
    next_point = all_next_points(r,:);

    % sensor readings at x±ε, y±ε around the candidate point
    [s_px, s_mx, s_py, s_my] = get_perturbed_readings(next_point(1), next_point(2), ...
                                   epsilon, time_algo, mu, b, sigma_e, theta_hat, k, t0);
    phi_epsilon  = [s_px - s_mx; s_py - s_my];                  % Φ^ε
    gramian_temp = calculate_single_step_gramian(phi_epsilon, epsilon) + last_gramian;

    det_gramian(r)     = det(gramian_temp);                     % for -log det(W) fallback
    min_svd_gramian(r) = 1 / min(svd(gramian_temp));            % unobservability index
end

% Pick the most observable point that also moves "uphill" in concentration
valid = find(min_svd_gramian < 1/tol);
if ~isempty(valid)
    [~, i] = min(min_svd_gramian(valid) .* (-dy(valid)));
    next_chosen_point = all_next_points(valid(i), :);
else
    [~, i] = max(-log(real(det_gramian)) .* dy);                % D-optimality fallback
    next_chosen_point = all_next_points(i, :);
end
```

---

## Results

### Single run (source at (−50, −50), seed 42)

<p align="center">
  <img src="assets/traj_crlb.png" width="32%" alt="CRLB"/>
  <img src="assets/traj_fim.png"  width="32%" alt="FIM"/>
  <img src="assets/traj_emgr.png" width="32%" alt="EMGR"/>
  <br/><em>Final trajectories: (a) CRLB, (b) FIM, (c) EMGR. The red × marks the true source.</em>
</p>

| Method | Total time (s) ↓ | Distance travelled (m) ↓ | Distance to source (m) ↓ | Source estimation error ↓ |
|---|---:|---:|---:|---:|
| CRLB | 1778.0 | 900.0 | 121.67 | 1.7991 |
| FIM  | 120.25 | 656.53 | 3.16 | **0.0092** |
| **EMGR** | **100.17** | **379.01** | **2.00** | 0.0543 |

<p align="center"><img src="assets/radar_chart.png" width="70%" alt="Radar chart"/></p>

### Monte-Carlo runs (random sources and seeds)

A run counts as converged when the sensor ends within **5 m** of the source. *d/d\** is the distance travelled divided by the straight-line distance, and *t\** is the compute time.

| | **EMGR** | FIM | CRLB |
|---|---:|---:|---:|
| Mean convergence ↑ | **1.000** | 0.417 | 0.000 |
| Std convergence | 0.000 | 0.243 | 0.000 |
| Mean d/d\* ↓ | **1.505** | 2.353 | 3.436 |
| Std d/d\* | 0.197 | 1.049 | 3.950 |
| Mean t\* (s) ↓ | 108.12 | **102.19** | 1359.3 |
| Std t\* (s) | **31.40** | 36.70 | 1866.6 |

<p align="center">
  <img src="assets/dist_vs_time.png" width="55%" alt="d/d* vs log time"/>
  <br/><em>Normalized distance d/d* against log(t): <span>🔴 EMGR</span> · <span>⚫ FIM</span> · <span>🔵 CRLB</span></em>
</p>

---

## Repository structure

```
.
├── code/
│   ├── crlb_source_seeking.m   # Baseline: CRLB-gradient path planning
│   ├── fim_source_seeking.m    # Proposed: FIM-trace path planning
│   ├── emgr_source_seeking.m   # Proposed: empirical observability Gramian path planning
│   ├── getresults.m            # Aggregates Monte-Carlo runs -> results.csv, dist_vs_time.png
│   └── prototypes/             # Earlier development versions (script + live script)
└── assets/                     # Figures and animations used in this README
```

## Running the code

**Requirements:** MATLAB with the [**Optimization Toolbox**](https://www.mathworks.com/products/optimization.html), which provides `fmincon` for the MLE step.

```matlab
cd code
emgr_source_seeking   % or fim_source_seeking / crlb_source_seeking
```

- Each script loops over the source positions and random seeds listed at the top of the file. Edit `sources` and `random_seeds` there to choose which runs to do.
- At the end of each run, the script plots the trajectory and appends one row of metrics to `simulation_results.csv` in the working directory.
- After the runs finish, run `getresults` in the same folder. It reads `simulation_results.csv` and writes the mean/std summary (`results.csv`) and the d/d\* vs log(t) plot.

**Simulation parameters:** emission rate μ = 1 kg/s, diffusivity κ = 25 m²/s, emission started 100 s before detection, sensor bias b = 10⁻⁴ kg/m³, noise σ = 10⁻⁶, initial circle radius 250 m, speed 5 m/s, ΔT = 10 s, detection at 400 s.

## Citation

If you find this work useful, please cite:

```bibtex
@inproceedings{giri2025information,
  title     = {Which information metric is the best, {CRLB}, {FIM} or {EMGR} for optimal mobile sensing of a diffusing source?},
  author    = {Giri, Sachin and Hollenbeck, Derek and Chen, YangQuan},
  booktitle = {2025 American Control Conference (ACC)},
  pages     = {5166--5171},
  year      = {2025},
  publisher = {IEEE},
  doi       = {10.23919/ACC63710.2025.11107839}
}
```

## Acknowledgements

S. Giri and D. Hollenbeck were supported by the **Center for Methane Emission Research and Innovation (CMERI)** through the Climate Action Seed Funds grant at the University of California, Merced.
