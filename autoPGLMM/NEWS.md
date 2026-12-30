# autoPGLMM 0.2.0

* Initial public release built directly to battle-tested v0.2.0 standards:
  * Fast single- and multi-trait Phylogenetic GLMMs (`pglmm()`) and quantitative-genetic
    animal models (`animal_model()`, `pedigree_to_A()`) across Gaussian, Binomial,
    Poisson, Negative Binomial NB2, and Gamma traits.
  * O(N) spectral eigen-rotated exact REML for Gaussian traits with exact observed
    REML Fisher SEs for heritability / Pagel's phylogenetic signal.
  * Compiled C++17 OpenMP Laplace/Newton + spectral-EM REML engine for non-Gaussian
    traits with exact Schur-complement Fisher and projected sandwich 95% CIs.
  * Exact O(N S^3) spectral multi-trait REML-EM for additive-genetic/phylogenetic
    G-matrices and genetic correlations, with Gavish–Donoho low-rank G-matrix
    factorisation (`g_rank = "auto"`).
  * Clade/family-disjoint out-of-sample validation (`split_pglmm_data()`, `validate_pglmm()`).
