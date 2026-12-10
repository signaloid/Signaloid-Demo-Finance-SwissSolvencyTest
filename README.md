[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-dark-latest.png#gh-dark-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Finance-SwissSolvencyTest#gh-dark-mode-only)
[<img src="https://assets.signaloid.io/add-to-signaloid-cloud-logo-light-latest.png#gh-light-mode-only" alt="[Add to signaloid.io]" height="30">](https://signaloid.io/repositories?connect=https://github.com/signaloid/Signaloid-Demo-Finance-SwissSolvencyTest#gh-light-mode-only)

# Swiss Solvency Test (SST) Risk Measures

Risk calculations of the Swiss Solvency Test, the regulatory capital framework for Swiss insurance companies supervised by FINMA, computed as full distributions.

## Overview

The Swiss Solvency Test sets an insurer's target capital from the 99 % Expected Shortfall of its one-year loss. Insurers usually estimate this tail measure by Monte Carlo simulation over tens of thousands of scenarios, and the estimate is only as good as the handful of samples that land in the 1 % tail.

This application implements five SST building blocks, namely a delta-gamma market risk model, the 99 % Expected Shortfall, a Gaussian copula aggregation of market and insurance risk, a capital allocation across lines of business, and a least-squares Monte Carlo (LSMC) prediction. When running on the Signaloid UxHw acceleration platform, every input risk factor is a distribution, so a single execution gives the full distribution of each output, and the Expected Shortfall follows analytically from the tail of that distribution. The same source code also runs natively as a Monte Carlo simulation, using the UxHw® compatibility layer with the GNU Scientific Library (GSL).

### Features

This application can calculate:
- **Market risk P&L**: Distribution of the portfolio profit and loss under the delta-gamma approximation, over five correlated risk factors.
- **Market risk Expected Shortfall**: The 99 % Expected Shortfall of the market risk loss.
- **Aggregated loss**: Distribution of the total loss when market and insurance risk are combined through a Gaussian copula.
- **Aggregated Expected Shortfall**: The 99 % Expected Shortfall of the aggregated loss.
- **Capital allocation**: Distribution of the total loss across four lines of business. The Monte Carlo mode also allocates the total Expected Shortfall to the lines of business by the Euler principle.
- **LSMC prediction**: Distribution of a polynomial response with noise. The Monte Carlo mode also fits the least-squares Monte Carlo regression.

## Getting started

### Cloning the repository

The correct way to clone this repository to get the submodules is:
```sh
git clone --recursive git@github.com:signaloid/Signaloid-Demo-Finance-SwissSolvencyTest.git
```

If you forgot to clone with `--recursive` and end up with empty submodule directories, you can remedy this with:
```sh
git submodule update --init
```

## Running on Signaloid Cloud Developer Platform

To run this application on the [Signaloid Cloud Developer Platform](https://signaloid.io), you need a Signaloid account. You can sign up using [this link](https://get.signaloid.io).

Once you have an account, click the "add to signaloid.io" button at the top of this README to connect this repository to the platform and run the application. Run it without `-M`: a single execution gives the output distributions.

## Running locally

You can compile and run this application locally as a native Monte Carlo implementation using GSL to generate samples.

### Prerequisites

The native build needs GNU Make, a C compiler, and GSL.

On Linux (Debian/Ubuntu):
```bash
sudo apt-get install -y build-essential libgsl-dev
```

On macOS, install the Xcode Command Line Tools and then install GSL with [Homebrew](https://brew.sh):
```bash
xcode-select --install
brew install gsl
```

### Compilation

From the repository root:
```bash
make local-build
```

This builds the native Monte Carlo executable `demo-native-mc` at the repository root, against the UxHw compatibility shim in `submodules/compat`. Run `make clean` to remove the build artifacts.

### Execution

Run in Monte Carlo mode with 10,000 samples of each output:
```bash
./demo-native-mc -S 0 -M 10000       # Market risk P&L
./demo-native-mc -S 1 -M 10000       # Market risk Expected Shortfall
./demo-native-mc -S 2 -M 10000       # Aggregated loss
./demo-native-mc -S 3 -M 10000       # Aggregated Expected Shortfall
./demo-native-mc -S 4 -M 10000       # Capital allocation
./demo-native-mc -S 5 -M 10000       # LSMC prediction
```

The results are in `data.out`.
The first line has the execution time in microseconds.
The next lines have the output samples, or the single value of an Expected Shortfall output.
Monte Carlo mode needs a single output, selected with `-S`.

The Expected Shortfall, capital allocation and LSMC outputs also print the results of the Monte Carlo post-processing. These are the Expected Shortfall estimate, the Euler allocation per line of business, and the LSMC regression coefficients, R-squared and root-mean-square error. In JSON mode (`-j`) these go to standard error, so that standard output holds only the JSON document.

> **Note:** Without `-M`, the native build evaluates the model once, with a *single sample* from the compatibility layer. The distributional result comes from running on the Signaloid platform. Use Monte Carlo mode (`-M N`) for a representative native result.

## Command-line options

| Short | Long | Type | Default | Description |
|-------|------|------|---------|-------------|
| `-S` | `--select-output` | int | all outputs | Select an output from 0 to 5 (see [Outputs](#outputs)), or 6 for all outputs |
| `-o` | `--output` | string | - | Write the outputs to a CSV file. Not supported with `-M` |
| `-M` | `--multiple-executions` | int | 1 | Number of Monte Carlo samples (only needed for local execution) |
| `-T` | `--time` | flag | false | Print the execution time of the kernel |
| `-j` | `--json` | flag | false | Print the outputs in JSON format |
| `-h` | `--help` | flag | false | Display the help message |

**Note**: When running on Signaloid's platform, you do not need to set `-M`. The platform's distribution arithmetic gives the output distributions in a single execution.

## Outputs

Use `-S` to select an output:

| `-S` | Output | Type | Description |
|------|--------|------|-------------|
| 0 | `marketRiskPnl` | Distribution | Market risk profit and loss (CHF), delta-gamma approximation |
| 1 | `marketRiskEs` | Scalar | 99 % Expected Shortfall of the market risk loss, the negated P&L (CHF) |
| 2 | `aggregatedLoss` | Distribution | Market plus insurance loss, Gaussian copula with correlation 0.15 (CHF) |
| 3 | `aggregatedEs` | Scalar | 99 % Expected Shortfall of the aggregated loss (CHF) |
| 4 | `capitalAllocation` | Distribution | Total loss across four lines of business, each floored at zero (CHF) |
| 5 | `lsmcPrediction` | Distribution | LSMC response $y = 100 + 20x + 5x^2 + \varepsilon$ |
| 6 | All outputs (default) | | |

## Model

### Market risk

The portfolio has five risk factors, namely the CHF interest rate, the Swiss equity index (SMI), Swiss real estate, corporate credit spreads, and the EUR/CHF exchange rate. Each factor $i$ moves by $\Delta X_i = \sigma_i Z_i$, where $Z$ is a standard normal vector with the correlation matrix

```math
C = \begin{pmatrix}
 1.00 &  0.10 & -0.10 & 0.30 & -0.05 \\
 0.10 &  1.00 &  0.40 & 0.20 &  0.15 \\
-0.10 &  0.40 &  1.00 & 0.10 &  0.05 \\
 0.30 &  0.20 &  0.10 & 1.00 &  0.10 \\
-0.05 &  0.15 &  0.05 & 0.10 &  1.00
\end{pmatrix}.
```

<!-- vale Vale.Spelling = NO -->
The application draws $`Z = L\,W`$, where $W$ is a vector of independent standard normals and $L$ is the lower-triangular factor of $C$ from its Cholesky decomposition [25]. The delta-gamma approximation of the portfolio profit and loss is [2, 3, 5]
<!-- vale Vale.Spelling = YES -->

```math
\text{P\&L} = \sum_{i} \delta_i\,\Delta X_i + \frac{1}{2}\sum_{i} \gamma_i\,(\Delta X_i)^2.
```

| Risk factor | $\delta_i$ (CHF) | $\gamma_i$ (CHF) | $\sigma_i$ |
|-------------|------------------|------------------|------------|
| Interest rate CHF | -50,000,000 | 2,000,000 | 0.01 |
| Swiss equity SMI | 30,000,000 | -500,000 | 0.20 |
| Real estate Swiss | 25,000,000 | 0 | 0.08 |
| Credit spread | -20,000,000 | 1,000,000 | 0.005 |
| EUR/CHF | 15,000,000 | 0 | 0.05 |

### Expected shortfall

The SST measures risk with the Expected Shortfall at $`\alpha = 99\,\%`$ [1, 6, 9],

```math
\text{ES}_\alpha(L) = \mathbb{E}\left[L \mid L > \text{VaR}_\alpha(L)\right],
```

where $\text{VaR}_\alpha$ is the $\alpha$-quantile of the loss $L$. For market risk, the loss is the negated P&L.

### Risk aggregation

The aggregated loss combines a market loss and an insurance loss through a Gaussian copula with correlation $\rho = 0.15$ [10, 11]. With independent standard normals $z_1$ and $z_2$,

```math
L = 20\,\text{M} \cdot z_1 + \max\left(0,\ 5\,\text{M} + 15\,\text{M} \cdot \left(\rho z_1 + \sqrt{1 - \rho^2}\,z_2\right)\right).
```

The insurance loss is floored at zero, which moves about 37 % of its probability mass onto zero.

### Capital allocation

Four lines of business have normally distributed losses with means of 5, 8, 3 and 10 million CHF and standard deviations of 10, 15, 12 and 8 million CHF, each floored at zero. The output is their total. In Monte Carlo mode the application also allocates the total Expected Shortfall to the lines of business by the Euler principle [10, 15],

```math
\text{ESC}_i = \mathbb{E}\left[L_i \mid L > \text{VaR}_\alpha(L)\right],
```

estimated by averaging each line's loss over the samples where the total loss exceeds its Value-at-Risk.

### Least-squares Monte Carlo

The LSMC output is the response $y = 100 + 20x + 5x^2 + \varepsilon$, with $x \sim \mathcal{N}(0, 1)$ and $\varepsilon \sim \mathcal{N}(0, 10^2)$. In Monte Carlo mode, the application fits the conditional expectation $`\mathbb{E}[y \mid x]`$ by least squares on the first five Hermite polynomials $`\mathrm{He}_0, \dots, \mathrm{He}_4`$, as in nested-simulation LSMC [20, 21, 22]. The fitted coefficients recover the true polynomial, and R-squared is about 0.82.

## Implementation details

### One model, two backends

The model functions in `kernel.c` are written once against the UxHw API and run in two ways:

- **Monte Carlo** (native build, GSL compatibility layer): every UxHw call returns one random sample, so the Monte Carlo kernel evaluates the model once per sample and estimates the Expected Shortfall from the sorted samples.
- **Distributional** (Signaloid platform): the same calls operate on full distributions, so the UxHw kernel evaluates the model once. It computes the Expected Shortfall from the loss distribution: `UxHwDoubleQuantile` gives the Value-at-Risk, `UxHwDoubleLimitDistributionSupport` keeps the tail above it, and the first moment of that tail is the Expected Shortfall.

### Floors and correlation

The floors at zero use `fmax`, which acts on each value of a distribution, so the probability mass below zero folds onto zero rather than the whole distribution being kept or zeroed. In the aggregated loss, $z_1$ enters both the market term and the insurance term, so the result keeps the 0.15 correlation between them. This needs a Signaloid core with dependency tracking, such as the minimum core in `signaloid.yaml`.

## Expected results

Monte Carlo runs with 100,000 samples give approximately:

| Output | Mean | Standard deviation | Expected Shortfall (99 %) |
|--------|------|--------------------|---------------------------|
| Market risk P&L | -0.01 M | 7.2 M | 19.1 M |
| Aggregated loss | 8.8 M | 23.8 M | 76.1 M |
| Capital allocation | 34.8 M | 17.5 M | 88.7 M |
| LSMC prediction | 105 | 23.5 | - |

## Repository structure

```
.
├── README.md                    # This file
├── Makefile                     # Native Monte Carlo build (make local-build)
├── signaloid.yaml               # Signaloid platform configuration
├── src/
│   ├── main.c                   # Entry point and output handling
│   ├── kernel.c                 # Model parameters, shared model functions, kernel entry points
│   ├── kernel-uxhw.c            # UxHw kernel (one distributional execution)
│   ├── kernel-monte-carlo.c     # Monte Carlo kernel and post-processing
│   ├── utilities.c              # Command-line parsing
│   └── config.mk                # Source list for the Signaloid build
└── submodules/
    ├── common/                  # Command-line parsing and output routines
    └── compat/                  # UxHw compatibility layer for native builds
```

## References
<!-- vale Vale.Spelling = NO -->
<!-- vale Signaloid.Ampersand = NO -->

### Regulatory framework
1. FINMA (2007). *Technical Document on the Swiss Solvency Test*. Swiss Financial Market Supervisory Authority. The SST has been in force since January 1, 2011, and requires all Swiss insurers to submit annual SST reports by April 30.

### Market risk and value-at-risk
2. Glasserman, P. (2004). *Monte Carlo Methods in Financial Engineering*. Springer. Chapters 2 and 9 cover multivariate normal generation and Value-at-Risk computation.
3. Britten-Jones, M. & Schaefer, S.M. (1999). Non-Linear Value-at-Risk. *European Finance Review*, 2(2), 161--187.
4. Cardenas, J. et al. (1999). Monte Carlo within a day. *Risk Magazine*, 12(2), 55--59.
5. Ortiz-Gracia, L. & Oosterlee, C.W. (2014). Efficient VaR and Expected Shortfall computations for nonlinear portfolios within the delta-gamma approach.

### Expected shortfall
6. Acerbi, C. & Tasche, D. (2002). On the coherence of expected shortfall. *Journal of Banking & Finance*, 26(7), 1487--1503.
7. Artzner, P. et al. (1999). Coherent Measures of Risk. *Mathematical Finance*, 9(3), 203--228.
8. Rockafellar, R.T. & Uryasev, S. (2002). Conditional Value-at-Risk for General Loss Distributions.
9. Tasche, D. (2002). Expected shortfall and beyond. *Journal of Banking & Finance*, 26(7), 1519--1533.

### Copula methods
10. McNeil, A.J., Frey, R. & Embrechts, P. (2015). *Quantitative Risk Management: Concepts, Techniques and Tools*. Princeton University Press (Revised Edition). Chapter 5 covers copulas.
11. Nelsen, R.B. (2006). *An Introduction to Copulas*. Springer, 2nd edition.
12. Li, D.X. (2000). On Default Correlation: A Copula Function Approach. *Journal of Fixed Income*, 9(4).
13. Yan, J. (2007). Enjoy the Joy of Copulas. *Journal of Statistical Software*, 21(4).
14. Embrechts, P., McNeil, A.J. & Straumann, D. (2002). Correlation and Dependence in Risk Management: Properties and Pitfalls.

### Capital allocation and sequential Monte Carlo
15. Peters, G.W., Targino, R.S. & Wuethrich, M.V. (2017). Bayesian Modeling, Monte Carlo Sampling and Capital Allocation of Insurance Risks. *Risks*, 5(4), 53.
16. Del Moral, P., Doucet, A. & Jasra, A. (2006). Sequential Monte Carlo samplers. *Journal of the Royal Statistical Society: Series B*, 68(3), 411--436.
17. Chopin, N. (2002). A sequential particle filter method for static models. *Biometrika*, 89(3), 539--552.
18. Liu, J.S. & Chen, R. (1998). Sequential Monte Carlo methods for dynamic systems. *Journal of the American Statistical Association*, 93(443), 1032--1044.
19. Douc, R., Cappe, O. & Moulines, E. (2005). Comparison of resampling schemes for particle filtering.

### Least-squares Monte Carlo
20. Longstaff, F.A. & Schwartz, E.S. (2001). Valuing American Options by Simulation: A Simple Least-Squares Approach. *Review of Financial Studies*, 14(1), 113--147.
21. Bauer, D., Bergmann, D. & Reuss, A. (2010). Solvency II and Nested Simulations -- A Least-Squares Monte Carlo Approach.
22. Glasserman, P. & Yu, B. (2004). Number of paths versus number of basis functions in American option pricing.
23. Stentoft, L. (2004). Assessing the Least Squares Monte-Carlo Approach to American Option Valuation. *Review of Derivatives Research*, 7(2).
24. Tsitsiklis, J.N. & Van Roy, B. (2001). Regression methods for pricing complex American-style options. *IEEE Transactions on Neural Networks*, 12(4).

### Numerical methods
25. Golub, G.H. & Van Loan, C.F. (2013). *Matrix Computations*. 4th edition. Johns Hopkins University Press. Used for Cholesky decomposition.
<!-- vale Signaloid.Ampersand = YES -->
<!-- vale Vale.Spelling = YES -->

### Signaloid
26. [Signaloid Developer Documentation](https://docs.signaloid.io)
27. [UxHw API Reference](https://docs.signaloid.io/docs/uxhw-api/)

## License

See [LICENSE](LICENSE).
