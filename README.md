# autoPGLMM

**Fast Multi-Trait Phylogenetic and Quantitative-Genetic Animal-Model GLMMs via Spectral REML and Compiled Laplace-EM**

`autoPGLMM` is a lean, multithreaded **R/C++17 OpenMP** package (zero external C++ dependencies beyond `Rcpp`) for frequentist single- and multi-trait **Phylogenetic Generalised Linear Mixed Models (PGLMMs)** and **quantitative-genetic "animal models"** across **Gaussian**, **Binomial**, **Poisson**, **Negative Binomial NB2**, and **Gamma** traits with native `NA` support. It replaces multi-day `MCMCglmm` and `brms` runs with $O(N)$ spectral eigen-rotated exact REML, compiled C++17 OpenMP Laplace/Newton + spectral-EM REML for non-Gaussian traits, exact $O(N S^3)$ spectral multi-trait $\mathbf{G}$-matrix REML-EM with automatic Gavish--Donoho low-rank $\mathbf{G}$-matrix denoising, calibrated 95% CIs, and clade/family-disjoint Universal Inference.

* **Documentation & Vignettes:** https://tomwenseleers.github.io/autoPGLMM/
* **GitHub Repository:** https://github.com/tomwenseleers/autoPGLMM
* **Preliminary manuscript draft (potential target journal: *Methods in Ecology and Evolution*, 18 pp.):** [autoPGLMM.pdf](autoPGLMM-paper/autoPGLMM.pdf)

---

## Installation & Quick Example

```r
remotes::install_github("tomwenseleers/autoPGLMM", subdir = "autoPGLMM")
```

```r
library(autoPGLMM)

# 2,000-individual x 20-trait quantitative-genetic pedigree animal model
sim <- sim_pglmm(N = 2000, S = 20, mode = "pedigree", h2 = 0.55, g_rank = 3, Q = 3)
fit <- animal_model(sim$Y, sim$pedigree, X = sim$X,
                    multitrait = TRUE, g_rank = "auto", ncores = 8)
print(fit)
heritability(fit)

# Formula interface + native emmeans / marginaleffects / effects / DHARMa interoperability
# fit_fm <- pglmm(y ~ trt + x1, data = df, K = K, family = "gaussian")
# emmeans::emmeans(fit_fm, ~ trt); plot(effects::allEffects(fit_fm)); marginaleffects::avg_slopes(fit_fm, variables = "x1")
```

---

## Five-Package Head-to-Head Competitor Benchmarks

| Regime | `autoPGLMM` v0.2.0 | `nlme::gls` / `sommer` | `phylolm` / `phyloglm` | `MCMCglmm` |
|---|---:|---:|---:|---:|
| **Gaussian Phylo ($N=200$)** | **<0.01 s** (`0.8161`, SE `0.0477`, $h^2=0.6261$) | 0.04--0.09 s (`0.8161`, SE `0.0477`, $h^2=0.6261$) | 0.02 s (`0.8166`, $h^2=0.6084$) | 15.88 s (**>1,500x slower**) |
| **Poisson PGLMM ($N=150$, true `0.65`)** | **0.03 s** (`0.6882`, SE `0.0875`, $h^2=0.447$) | Gaussian only | 0.06 s (`1.1594`, biased, NA SE) | 16.97 s (**566x slower**, `0.7522`) |
| **5-Trait Animal Model ($N=160$)** | **0.02 s** (**$r_G$ cor = `0.923`**) | Failed (`mmer`) | Univariate only | 115.62 s (**5,781x slower**, $r_G = 0.911$) |

![Five-package head-to-head phylogenetic and animal-model benchmarks](autoPGLMM/man/figures/fig3_competitor_benchmarks.png)

## Additional Verified Benchmark Highlights

| Benchmark Dimension | `autoPGLMM` v0.2.0 | Baseline / Reference |
|---|---:|---:|
| **Exact concordance vs. `nlme::gls(corPagel)`** (`ape::carnivora`, LogBrain ~ LogBodyMass) | **slope = `0.88505`, SE = `0.04391`, $\hat{\rho} = 0.3218$** (`<0.01 s`) | `0.88505`, `0.04391`, `0.3218` |
| **Real Dune Meadow Plant Phylogeny** (`vegan::dune`, 30 species, NB2 PGLMM) | **<0.01 s**, phylogenetic signal $\hat{h}^2 = 0.345$ | Native NB2 + phylo covariance |
| **Gaussian 5-Trait Animal Model** (20 reps, `0.022 s`): Fixed 95% cov / $\hat{h}^2$ (CI cov) / $r_G$ cor | **94.5% (obs), 94.0% (sand) / 0.591 (95.0%) / `r = 0.963`** | Naive OLS: 92.5% |
| **Poisson Phylogenetic GLMM** (15 reps, conf. `0.65`, `0.19 s`): Fixed 95% coverage | **93.3%** | Naive GLM: **23.3%** |
| **100-Rep Family-Disjoint Null Signal Validation**: `val_refit` UI / `train_refit` FWER | **0/100 (0.0%) / 3/100 (3.0%)** | Nominal <= 5% |
| **2,000-Ind x 20-Trait Animal Model (420 cov. params)** | **REML + $\mathbf{G}$-matrix in 0.44 s (8t) / 1.68 s (1t)** (+ 6.19 s eigen) | Days in `MCMCglmm`/`brms` |
| **2,000 x 20 Accuracy**: 190-pair $r_G$ cor / low-rank $r_G$ / auto $\mathbf{G}$ rank | **`0.9973` / `0.9981` / exact `3/3`** | True rank $= 3$ |

![Adversarial phylogenetic & animal-model simulation benchmarks](autoPGLMM/man/figures/fig1_pglmm_simulation.png)
![Mammalian Carnivora evolution and 2,000-individual 20-trait animal model](autoPGLMM/man/figures/fig2_carnivora_and_animal2000.png)

---

## Citation

To cite **autoPGLMM** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("autoPGLMM")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/autoPGLMM/authors.html#citation) page):

**Author(s):** Tom Wenseleers (KU Leuven)

**R package:**

> Wenseleers T (2027). *autoPGLMM: Fast Multi-Trait Phylogenetic and Quantitative-Genetic Animal-Model GLMMs*. R package version 0.2.0, <https://tomwenseleers.github.io/autoPGLMM/>.

```bibtex
@Manual{autopglmm_pkg,
  title  = {autoPGLMM: Fast Multi-Trait Phylogenetic and Quantitative-Genetic Animal-Model GLMMs},
  author = {Tom Wenseleers},
  year   = {2027},
  note   = {R package version 0.2.0},
  url    = {https://tomwenseleers.github.io/autoPGLMM/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T (2027). *autoPGLMM: Fast Multi-Trait Phylogenetic and Quantitative-Genetic Animal-Model GLMMs*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/autoPGLMM/blob/main/autoPGLMM-paper/autoPGLMM.pdf>.

```bibtex
@Misc{autopglmm_paper,
  title        = {autoPGLMM: Fast Multi-Trait Phylogenetic and Quantitative-Genetic Animal-Model GLMMs},
  author       = {Tom Wenseleers},
  year         = {2027},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/autoPGLMM/blob/main/autoPGLMM-paper/autoPGLMM.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used to optimise and refactor code and help draft the documentation. The key ideas and methodological decisions are the author's own, and the author takes full responsibility for the work presented here.