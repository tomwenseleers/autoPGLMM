# Construct exact additive genetic relationship matrix A for a 3-generation
# wildlife/livestock pedigree including full-sibs, half-sibs, and an inbred cross
ped <- data.frame(
  id   = c("F1", "F2", "F3", "F4", "G1", "G2", "G3", "G4", "H1", "H2"),
  sire = c(NA,   NA,   NA,   NA,   "F1", "F1", "F1", "F3", "G1", "G1"),
  dam  = c(NA,   NA,   NA,   NA,   "F2", "F2", "F4", "F4", "G3", "G4"),
  stringsAsFactors = FALSE
)

A <- pedigree_to_A(ped)
round(A, 3)

# Inbreeding coefficients F_i = A_ii - 1 (H1 is offspring of half-sibs G1 & G3 -> F = 0.125)
inbreeding <- diag(A) - 1
round(inbreeding, 3)

# Pairwise coancestry coefficients (kinship = 0.5 * A)
cat("Full-sib relationship A(G1, G2):", A["G1", "G2"], "\n")
cat("Half-sib relationship A(G1, G3):", A["G1", "G3"], "\n")

# Scale up to a 5-generation simulated pedigree and pass A directly to pglmm()
sim <- sim_pglmm(N = 120L, S = 1L, mode = "pedigree", h2 = 0.6, seed = 12L)
A_big <- pedigree_to_A(sim$pedigree)
fit <- pglmm(sim$Y, K = A_big, X = sim$X, ncores = 1L)
heritability(fit)
