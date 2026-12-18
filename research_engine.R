# Optional R research engine. Run from R with required packages installed.
# This is a command-line reference implementation, not invoked by the static Cloudflare site.
suppressPackageStartupMessages({
  if (!requireNamespace("sommer", quietly=TRUE)) stop("Install sommer")
  if (!requireNamespace("SpATS", quietly=TRUE)) stop("Install SpATS")
  if (!requireNamespace("rrBLUP", quietly=TRUE)) stop("Install rrBLUP")
})

fit_spatial_spats <- function(data, genotype="genotype", phenotype="trait", row="row", col="col") {
  stopifnot(all(c(genotype, phenotype, row, col) %in% names(data)))
  f <- stats::as.formula(paste(phenotype, "~", genotype))
  fit <- SpATS::SpATS(response=phenotype, genotype=genotype, genotype.as.random=TRUE,
                      spatial=~ SpATS::PSANOVA(row, col, nseg=c(10,10), degree=3, pord=2),
                      data=data, control=list(tolerance=1e-3, monitoring=0))
  list(model=fit, summary=summary(fit), genetic_values=SpATS::getG_hat(fit))
}

fit_rrblup <- function(pheno, geno, pheno_id="genotype", trait="trait") {
  stopifnot(all(c(pheno_id, trait) %in% names(pheno)))
  # geno: individuals x markers; rownames must be genotype IDs; dosage 0/1/2.
  G <- as.matrix(geno)
  if (is.null(rownames(G))) stop("geno rownames must be genotype IDs")
  y <- pheno[[trait]]; names(y) <- pheno[[pheno_id]]
  common <- intersect(names(y), rownames(G))
  if (length(common) < 5) stop("At least five common genotypes required")
  fit <- rrBLUP::mixed.solve(y=y[common], Z=G[common,,drop=FALSE])
  list(ebv=fit$u, variance_components=c(genetic=fit$Vu, residual=fit$Ve), h2=fit$Vu/(fit$Vu+fit$Ve))
}

fit_gblup <- function(pheno, geno, pheno_id="genotype", trait="trait") {
  G <- as.matrix(geno)
  if (is.null(rownames(G))) stop("geno rownames must be genotype IDs")
  common <- intersect(pheno[[pheno_id]], rownames(G))
  if (length(common) < 5) stop("At least five common genotypes required")
  dat <- pheno[match(common, pheno[[pheno_id]]),,drop=FALSE]
  M <- G[common,,drop=FALSE]
  K <- rrBLUP::A.mat(M, min.MAF=0.01, max.missing=0.5, impute.method="mean")
  fit <- sommer::mmer(stats::as.formula(paste(trait,"~ 1")), random=~ sommer::vsr(genotype, Gu=K),
                      rcov=~units, data=transform(dat, genotype=factor(dat[[pheno_id]])))
  list(model=fit, summary=summary(fit))
}
