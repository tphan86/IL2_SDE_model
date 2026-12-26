# Two routes to stochastic persistence in an IL-2 immune–tumor model — MATLAB code

The code simulates the nondimensionalized stochastic IL-2 model, estimates the
stationary boundary moments that enter the invasion rates, and reproduces
Figures 3–5 of the main text and Figures S1–S2 of the Supplementary Material.

## The model

The code works with the nondimensionalized Itô system (system (4) of the paper)

$$
\begin{aligned}
dI &= (\beta C_1-\mu_0 I+s)\ dt,\\
dC_1 &= (k_1C_1T-\mu_1C_1)\ dt+\tau_1C_1T\ dW_1,\\
dC_2 &= \Big(k_2C_2T+\frac{\sigma C_2 I}{g+I}-\mu_2C_2\Big)dt+\frac{\tau_2C_2 I}{g+I}\ dW_2,\\
dT &= \big[T(1-T)-aC_2T\big]\ dt,
\end{aligned}
$$

where $I$ is IL-2, $C_1$ and $C_2$ are CD4⁺ and CD8⁺ T cells, $T$ is the tumor,
and $W_1,W_2$ are independent Brownian motions. The noise perturbs the
tumor-driven stimulation of CD4⁺ cells ($k_1\mapsto k_1+\tau_1\dot W_1$) and the
IL-2-mediated stimulation of CD8⁺ cells ($\sigma\mapsto\sigma+\tau_2\dot W_2$).

## Requirements

- MATLAB **R2022a or later** (the code uses `tiledlayout`, `exportgraphics`,
  and `clim`).
- No additional toolboxes are required.

## Repository structure

```
.
├── figure_3_interpretation21_transition.m      % main-text Figure 3
├── figure_4_theorem23_two_routes.m             % main-text Figure 4
├── figure_5_noise_persistence_regimes.m        % main-text Figure 5
├── figure_S1_theorem22_extinction.m            % Supplementary Figure S1
├── figure_S2_theorem22_partial_persistence.m   % Supplementary Figure S2
├── run_all_five_figures.m                      % runs all five drivers
├── .gitignore                                  % excludes autosaves and outputs
└── +il2five/                                   % package of shared functions
    ├── cases.m                    % parameter sets and initial states
    ├── thresholds.m               % exact boundary invasion rates and P_A/P_B tests
    ├── simulateFullLog.m          % full 4-D SDE, positivity-preserving splitting
    ├── simulateBoundaryLog.m      % reduced CD8+–tumor boundary SDE
    ├── estimateBoundaryMoments.m  % stationary moments E[T^2] under nu* and nu^inf
    ├── stagedSequence.m           % staged invasion experiments (Figure 4B,E)
    ├── initialEnsemble.m          % three interior initial states (Figure 4C,F)
    ├── occupationDiagnostics.m    % bounded-moment distances (Figure 4C)
    ├── compactCoordinates.m, compactTails.m   % time outside K_R (Figure 4F)
    ├── persistenceMasks.m         % P_A / P_B classification maps (Figure 5)
    ├── criticalTreatment.m        % threshold input s* with zeta_2(s*)=0
    ├── windowMean.m, runningMean.m, meanCI.m, pathQuantiles.m,
    │   empiricalQuantile.m, referenceObservables.m, stateMatrix.m  % statistics
    └── parseOptions.m, saveResults.m, plotBand.m, styleFigure.m,
        figureTitle.m, occupationHistogramDistance.m               % utilities
```

### Scripts and figures

| Script | Figure in paper | What it shows | Default seed |
|---|---|---|---|
| `figure_S1_theorem22_extinction.m` | Fig. S1 | Immune extinction at $s=2$: exact rates $\zeta_1,\zeta_2$ (Theorem 2.3(i)) | 26001 |
| `figure_S2_theorem22_partial_persistence.m` | Fig. S2 | Partial immune persistence at $s=10$: CD4⁺ rate $\Lambda_{1\mid2}$ and occupation means of $\nu^*$ (Theorem 2.3(ii)) | 26002 |
| `figure_3_interpretation21_transition.m` | Fig. 3 | Transition from immune extinction to partial persistence as the IL-2 input $s$ crosses $s_*$ | 26003 |
| `figure_4_theorem23_two_routes.m` | Fig. 4 | The two persistence routes $\mathsf P_A$ and $\mathsf P_B$: rate conditions, staged invasions, and long-term diagnostics (Theorem 2.4) | 26004 |
| `figure_5_noise_persistence_regimes.m` | Fig. 5 | Noise-dependent regions where $\mathsf P_A$ or $\mathsf P_B$ holds in the $(s,\tau_1)$ and $(s,\tau_2)$ planes | 26005 |

## Usage

Run MATLAB from the repository folder (the folder that contains `+il2five`).
Each driver is a function that can be called on its own:

```matlab
% quick preview (small ensembles, short horizons; much faster)
results = figure_3_interpretation21_transition('Quick', true);

% full publication settings (as in the paper; long run time)
results = figure_3_interpretation21_transition();
```

All drivers accept the same name–value options:

| Option | Default | Meaning |
|---|---|---|
| `'Quick'` | `false` | Use small preview settings. Preview figures are labeled `[QUICK PREVIEW]`. |
| `'MakeFigures'` | `true` | Draw the figure. |
| `'SaveResults'` | `true` | Save the results structure and the figure files. |
| `'RunConvergence'` | `true` | Run the additional numerical checks (halved time step; in Figure 5 also a doubled horizon). |
| `'OutputDir'` | `results/` (`quick_results/` when `Quick=true`) | Output folder. |
| `'Seed'` | see table above | Seed for `rng(seed,'twister')`. |

Each driver returns a `results` structure with the parameters, the exact
thresholds, the simulated summaries, the simulation settings, and the seed.

To generate all five figures in one call:

```matlab
outputs = run_all_five_figures('Quick', true);   % preview of all figures
outputs = run_all_five_figures();                % full publication settings
```

`run_all_five_figures` accepts `'Quick'`, `'MakeFigures'`, `'SaveResults'`,
`'RunConvergence'`, and `'OutputDir'` as above, and `'BaseSeed'` (default
`26000`); the drivers then use seeds `BaseSeed+1`, …, `BaseSeed+5`, which equal
their default seeds. The output structure has fields `figureS1`, `figureS2`,
`figure3`, `figure4`, and `figure5`.

### Output files

With `SaveResults=true`, each driver writes to the output folder:

- `<name>.mat` — the `results` structure (MAT-file version 7.3);
- `<name>.pdf` — vector figure;
- `<name>.png` — 300-dpi figure.

where `<name>` is the name of the driver script (for example,
`figure_S1_theorem22_extinction`).

## Numerical method

- **Positivity-preserving Strang splitting.** Each time step splits the system
  into a deterministic part, which evolves $(I,T)$ with $(C_1,C_2)$ frozen, and a
  stochastic part, which evolves $(C_1,C_2)$ with $(I,T)$ frozen. Both parts are
  solved exactly: IL-2 by a linear flow, the tumor by a logistic flow, and the
  immune populations by geometric Brownian motions that keep the Itô corrections
  $-\tfrac12\tau_1^2T^2$ and $-\tfrac12\tau_2^2h(I)^2$. The composed step preserves
  the state space for every time step.
- **Logarithmic immune coordinates.** $\log C_1$ and $\log C_2$ are evolved
  directly, so exponential extinction rates are retained even when a population
  falls below floating-point range. A population that starts at zero is stored
  as $-\infty$ and stays zero.
- **Boundary moments.** The second tumor moments $E_{\nu^*}[T^2]$ and
  $E_{\nu^\infty}[T^2]$, which enter $\Lambda_{1\mid2}$ and $\Lambda_{1,\infty}$,
  are estimated from separate simulations of the reduced CD8⁺–tumor system with
  the IL-2 response fixed at $h(I_0)$ and at $1$, respectively.
- **Statistics.** Independent paths are the replicates. Bands show 10th–90th
  percentiles across paths; error bars show approximate 95% Monte Carlo
  confidence intervals of path averages.

Full details are in Section S7 of the Supplementary Material.

## Parameters

All parameters are dimensionless and are defined in `+il2five/cases.m`.
The common drift parameters are $\beta=1.6$, $\mu_0=35$, $k_1=0.30$,
$k_2=0.10$, $\sigma=0.80$, $g=0.015$, and $a=5$.

| Experiment | $\mu_1$ | $\mu_2$ | $(\tau_1,\tau_2)$ | IL-2 input $s$ |
|---|---|---|---|---|
| Fig. S1 (extinction) | 0.35 | 0.83 | (0.20, 0.10) | 2 |
| Fig. S2 (partial persistence) | 0.35 | 0.83 | (0.20, 0.10) | 10 |
| Fig. 3 (transition) | 0.35 | 0.83 | (0.20, 0.10) | 25 values in [0.8, 18] |
| Fig. 4 (two routes) | 0.16 | 0.85 | (0.30, 0.10) | 2 ($\mathsf P_A$), 15 ($\mathsf P_B$) |
| Fig. 5 (noise maps) | 0.16 | 0.85 | grids of $\tau_1$, $\tau_2$ | 63 values in [0.03, 150] |

The numbers of paths, horizons, time steps, and initial states of every
experiment are listed in Table S1 of the Supplementary Material and in the
`sim` structures at the top of each driver.

## Reproducibility

Every random stream is seeded with `rng(seed,'twister')`; each driver uses its
default seed plus fixed offsets for its separate ensembles. Running a driver
with its default options reproduces the corresponding figure of the paper.
The full settings use large ensembles and long horizons and can take
considerable time; Figure 5 is the most expensive. Use `'Quick', true` to check
the code first.

## Citation

If you use this code, please cite the paper:

```bibtex
@article{PhanDixonDallonTian_IL2_SDE,
  author  = {Phan, Tuan Anh and Dixon, Megan and Dallon, J. C. and Tian, Jianjun Paul},
  title   = {Two routes to stochastic persistence in an {IL-2} immune--tumor model},
  journal = {submitted},
  year    = {2026}
}
```
