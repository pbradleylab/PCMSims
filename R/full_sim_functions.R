# Functions for "full" simulations (from simulated microbiome data)

#' Mean center and divide by standard deviation, converting to z-scores
#' @export
zsc <- function(x, na.rm=TRUE) (x - mean(x, na.rm=na.rm)) / sd(x)

#' @export
list_wrap <- function(...) {
  list(...)
}

#' Make a set of simulated genes using phylolm::rbinTrait.
#' @export
make_genes <- function(
  test_tree,
  n_genes=5000,
  beta_lim = c(-2, 2),
  alpha_lim = c(0.1, 30)
) {
  test_genes <- bind_rows(purrr::map(
    1:n_genes, # nb we only use 1000
    ~ phylolm::rbinTrait(
      1,
      test_tree,
      beta = runif(1, min = beta_lim[1], max = beta_lim[2]),
      alpha = runif(1, min = alpha_lim[1], max = alpha_lim[2])
    )
  )) |> as.matrix()
  rownames(test_genes) <- purrr::map_chr(
    1:n_genes, \(x) sprintf("gene_%04d", x)
  )
  test_genes
}

#' Collapse identical genes to phylotypes.
#' @export
make_phylotypes_from_genes <- function(mtx, cutoff=5) {
  at_least <- (rowSums(mtx) >= cutoff)
  at_most <- (rowSums(1-mtx) >= cutoff)
  trimmed_mtx <- mtx[at_least & at_most, ]
  combined_tbl <- as_tibble(mtx, rownames="gene") |>
    tidyr::nest(data=gene) |>
    dplyr::mutate(gene = purrr::map_chr(data, \(x) paste0(x$gene, collapse='/'))) |>
    dplyr::select(!data) |>
    dplyr::relocate(gene)
  combined_mtx <- as.matrix(dplyr::select(combined_tbl, !gene))
  rownames(combined_mtx) <- combined_tbl$gene
  combined_mtx
}

#' Simulate a phenotype and genotypes evolving across a tree
#' nGenes: number of correlated genes
#' smp_pheno: A real phenotype; used to quantile-normalize a generated Brownian motion trait
#' fx: effect size (how much to add)
#' @export
sim_gp <- function(pt, tr, nGenes=10, baseVar=1, baseAnc=0, fx=0.25, extraVarLogMean=-2, extraVarLogSD=1, generalVar = 0.25, base_abd=NULL, smp_pheno=NULL) {
  species <- tr$tip.label
  nspecies <- length(species)
  # pt is phylotype mtx (use pts_which_test)
  # tr is tree
  genes <- pt[sample(x = 1:nrow(pt), size = nGenes), ]
  if (is.null(base_abd)) {
  # baseline abundance comes from a heavy-tailed distribution
    base_abd <- sn::rsn(nspecies, alpha=2.88, omega=3.77, xi=2.13) |>
      setNames(species) |>
      (\(.) .[colnames(pt)])()
  } else {
    base_abd <- sample(base_abd, nspecies, replace=TRUE) |>
      setNames(species)
  }
  # model change in abundance that is phylogenetically correlated
  change_in_abd <- rTrait(
    1,
    tr,
    parameters=list(
      ancestral.state=baseAnc,
      sigma2=baseVar))
  # rescale if given something to rescale with
  if (!is.null(smp_pheno)) {
    nbp <- names(change_in_abd)
    change_in_abd <- sort(sample(smp_pheno, length(change_in_abd), replace = TRUE))[rank(change_in_abd, ties.method="random")]
    names(change_in_abd) <- nbp
  }
  real_abd <- base_abd[colnames(pt)] + change_in_abd[colnames(pt)]
  bonus_abd <- rep(0, ncol(pt)) |> setNames(colnames(pt))
  # add changes due to gene presence
  for (x in 1:nrow(genes)) {
    bonus_abd[names(which(genes[x, ]>0))] <-
      bonus_abd[names(which(genes[x, ]>0))] + fx
  }
  # subtract out mean so that the average levels stay the same
  bonus_abd <- bonus_abd - mean(bonus_abd)
  # add bonus changes to real abundance
  real_abd <- real_abd + bonus_abd
  # finally, add extra non-phylogenetic, non-genotype-related variation
  # note: this variation is on the real scale
  extra_var <- rlnorm(length(real_abd), extraVarLogMean, extraVarLogSD) + generalVar
  return(list(g=genes, p=real_abd, b=base_abd, ch=change_in_abd, fx=fx, extra_var=extra_var))
}

#' Convert counts to relative abundances
#' @export
to_rel_abs <- function(counts) {
  counts / sum(counts)
}

# Simulate a dataset based on a sim_gp object, adding extra per-taxon variation
#' @export
sim_dset <- function(gp, readLogMean = 16.5, readLogSD = 0.5, nPerGroup=50) {
  base_pheno_RA <- to_rel_abs(exp(gp$b))
  real_pheno_RA <- to_rel_abs(exp(gp$p))
  nReads <- rlnorm(nPerGroup * 2, readLogMean, readLogSD)
  baseCols <- dir_with_extra_draw(gp$b, gp$extra_var, nReads[1:nPerGroup])
  colnames(baseCols) <- paste0("B", 1:nPerGroup)
  realCols <- dir_with_extra_draw(gp$p, gp$extra_var, nReads[(nPerGroup+1):(2*nPerGroup)])
  colnames(realCols) <- paste0("R", 1:nPerGroup)
  r <- cbind(baseCols, realCols)
  rownames(r) <- names(gp$p)
  r
}

#' Dirichlet-multinomial resample, allowing for extra variation
#' @export
dir_with_extra_draw <- function(ph, extra, reads) {
  dir_params <- exp(ph + rnorm(length(ph), mean=0, sd=extra))
  Reduce(
    cbind,
    purrr::map(reads, \(nr) {
      diri <- dirmult::rdirichlet(n=1, dir_params)[1, ]
      multi <- round(rmultinom(size=nr, prob=diri, n=1)[, 1])
    })
  )
}

#' Wrapper to make an ANCOM-BC2, Maaslin2, or ALDEx3 phenotype.
#' @export
make_phenotype <- function(tse, method="ancombc2", min_prev=0.25, column="env", which_fx="g2case", ...) {
  force(method)
  force(min_prev)
  force(column)
  force(which_fx)
  fn <- match.fun(paste0("make_pheno_", method))
  fn(tse, min_prev=min_prev, column=column, which_fx=which_fx, ...)
}

#' Wrapper to make an ANCOM-BC2 phenotype.
#' @export
make_pheno_ancombc2 <- function(tse, min_prev=0.25, column="env", which_fx="g2case") {
#  sink("ancom.log")
#  on.exit(sink())
  sample_prev <- rowMeans(assay(tse, "counts") > 0)
  if (sum(sample_prev>=min_prev) < 3) {
    stop("fewer than 3 taxa had high-enough prevalence")
  }
  if (!("counts" %in% names(assays(tse)))) stop("no 'counts' assay found")
  lfc_name = paste0("lfc_", column, which_fx)
  se_name = paste0("se_", column, which_fx)
  tse <- tse[sample_prev >= min_prev, ]
  ancom_results <- ANCOMBC::ancombc2(tse,
    assay_name="counts",
    fix_formula=column)
  ancom_results_tbl <- ancom_results$res |>
    tibble::tibble() |>
    filter(!is.na(!!(sym(lfc_name))), !is.na(!!(sym(se_name))))
  if (nrow(ancom_results_tbl) < 3) { stop("fewer than 3 taxa had quantifiable changes")}
  PhenotypeData(
    val=pull(ancom_results_tbl, lfc_name, "taxon"),
    se=pull(ancom_results_tbl, se_name, "taxon"),
    which_method="ancombc2",
    post_ash=FALSE
  )
}

#' Wrapper to make a Maaslin2 phenotype.
#' @export
make_pheno_maaslin2 <- function(tse, min_prev=0.25, column="env", which_fx="g2case") {
  maaslin_out <- tempfile()
  dir.create(maaslin_out)
  sink("maaslin.log")
  on.exit(sink())
  maaslin_res <- Maaslin2::Maaslin2(input_data=assay(tse, "counts"),
    input_metadata=as.data.frame(colData(tse)),
    fixed_effects=column,
    output=maaslin_out,
    plot_heatmap = FALSE,
    plot_scatter = FALSE,
    min_prevalence=min_prev)
  maaslin_results_tbl <- maaslin_res$results |>
    tibble::tibble() |>
    mutate(feature=gsub("^X","",feature))
  if (nrow(maaslin_results_tbl) < 3) {
    stop("fewer than 3 taxa had quantifiable changes")
  }
  PhenotypeData(
    val=pull(maaslin_results_tbl, "coef", "feature"),
    se=pull(maaslin_results_tbl, "stderr", "feature"),
    which_method="maaslin2",
    post_ash=FALSE
  )
}

#' Wrapper to make an ALDEx3 phenotype.
#' @export
make_pheno_aldex3 <- function(tse, min_prev=0.25, column="env", which_fx="g2case", nsample=2000, gamma=1) {
  sample_prev <- rowMeans(assay(tse, "counts") > 0)
  if (sum(sample_prev>=min_prev) < 3) {
    stop("fewer than 3 taxa had high-enough prevalence")
  }
  if (!("counts" %in% names(assays(tse)))) stop("no 'counts' assay found")
  
  tse_counts <- assay(tse, "counts")
  counts_revised <- rbind(tse_counts[sample_prev >= min_prev, , drop=FALSE],
    other=colSums(tse_counts[sample_prev < min_prev, , drop=FALSE]))
  md <- colData(tse)
  col_levels <- unique(md[, column])
  other_levels <- setdiff(col_levels, which_fx)
  md[, column] <- factor(md[, column], levels = c(other_levels, which_fx))
  aldex_raw <- ALDEx3::aldex(
    counts_revised,
    formula(paste0("~", column)),
    md,
    scale=ALDEx3::clr.sm,
    nsample=nsample,
    gamma=gamma
  )
  aldex_summary <- summary(aldex_raw)
  aldex_tbl <- tibble::as_tibble(aldex_summary) |>
      dplyr::filter(entity != "other", parameter == paste0(column, which_fx))
  if (nrow(aldex_tbl) < 3) {
    stop("fewer than 3 taxa had quantifiable changes")
  }
  PhenotypeData(
    val=pull(aldex_tbl, "estimate", "entity"),
    se=pull(aldex_tbl, "std.error", "entity"),
    which_method="aldex3",
    post_ash=FALSE
  )
}

#' Add outliers to a given PhenotypeData phenotype.
#' @export
add_outliers_to_phenotype <- function(pheno, n_outliers=0) {
  sample_pheno <- val(pheno)
  if (n_outliers > 0) {
    z_pheno <- zsc(sample_pheno)
    atleast_1sd <- which(abs(z_pheno) > 1)
    if (length(atleast_1sd) < n_outliers) {
      warning(paste0(
        "could only add ", atleast_1sd, " outliers as too few ",
        "were at least 1 SD from the mean"))
      n_outliers <- length(atleast_1sd)
    }
    z_pos <- which(z_pheno > 0)
    which_outliers <- sample(atleast_1sd, n_outliers)
    pos_outliers <- intersect(z_pos, which_outliers)
    neg_outliers <- setdiff(which_outliers, z_pos)
    z_pheno[pos_outliers] <- z_pheno[pos_outliers] + 2
    z_pheno[neg_outliers] <- z_pheno[neg_outliers] - 2
    sample_pheno <- (z_pheno * sd(sample_pheno)) + mean(sample_pheno)
  }
  PhenotypeData(
    val=sample_pheno,
    se=se(pheno),
    which_method=which_method(pheno),
    post_ash=post_ash(pheno)
  )
}

#' Apply adaptive shrinkage (ash) to a PhenotypeData phenotype.
#' @export
ash_phenotype <- function(pheno, ashr_df=Inf) {
  ashr_results <- ashr::ash(
    val(pheno),
    se(pheno),
    df=ashr_df,
    prior="nullbiased",
    mixcompdist="halfuniform")
  ashr_tbl <- tibble::as_tibble(ashr_results$result, rownames="species")
  PhenotypeData(
    val=dplyr::pull(ashr_tbl, "PosteriorMean", "species"),
    se=dplyr::pull(ashr_tbl, "PosteriorSD", "species"),
    which_method=which_method(pheno), 
    post_ash=TRUE
  )
}

#' @export
methods_to_run <- list(
  phylolm="PCMPhyloLM",
  permulate_lm="PCMPermulateLM",
  permulate_rlm="PCMPermulateRLM",
  permulate_lm_refit="PCMPermulateLMRefit",
  permulate_rlm_refit="PCMPermulateRLMRefit",
  permutrate_lm="PCMPermutrateLM",
  permutrate_rlm="PCMPermutrateRLM",
  permulate_lm_nosd="PCMPermulateLMNoSD",
  permulate_rlm_nosd="PCMPermulateRLMNoSD",
  permutrate_lm_nosd="PCMPermutrateLMNoSD",
  permutrate_rlm_nosd="PCMPermutrateRLMNoSD",
  robrt_mm="PCMRobrtMM",
  poms="PCMPOMS",
  treewas="PCMTreeWAS",
  treewas_rank="PCMTreeWASRank",
  linear="PCMLinear"
)




#' Calculate true positives, true negatives, AUC, etc. from a table of results.
#' @export
calc_true_false <- function(tbl, metric, cutoff=0.05) {
  pTP <- tbl |> dplyr::filter(!!(sym(metric)) <= cutoff, labels) |> nrow()
  pFN <- tbl |> dplyr::filter(!!(sym(metric)) > cutoff, labels) |> nrow()
  pFP <- tbl |> dplyr::filter(!!(sym(metric)) <= cutoff, !labels) |> nrow()
  pTN <- tbl |> dplyr::filter(!!(sym(metric)) > cutoff, !labels) |> nrow()
  pNAY <- tbl |> dplyr::filter(is.na(!!(sym(metric))), labels) |> nrow()
  pNAN <- tbl |> dplyr::filter(is.na(!!(sym(metric))), !labels) |> nrow()
  tibble::enframe(c(TP=pTP, FN=pFN, FP=pFP, TN=pTN, NAY=pNAY, NAN=pNAN),
    name="category") |>
    dplyr::mutate(metric=metric) |>
    dplyr::mutate(cutoff=cutoff)
}


#' Process results from a table, obtatined with results(PCMResults).
#' @export
classify_categories <- function(tbl, title="title", cutoffs=c(0.05, 0.1, 0.25)) {
  # Calculate TP, FP, etc.
  combinations <- tidyr::expand_grid(
    metric=c("pvalue","qvalue"),
    cutoff=cutoffs
  )
  classifications <- purrr::pmap(combinations, 
    \(metric, cutoff) calc_true_false(tbl, metric, cutoff))
  class_tbl <- Reduce(bind_rows, classifications) |>
    mutate(method = title)

  # add AUC across all cutoffs. Do the ranking on pvalues since more qvalues may be tied
  neg_gene_pv <- dplyr::filter(tbl, !labels)$pvalue
  pos_gene_pv <- dplyr::filter(tbl, labels)$pvalue

  # neg_genes p-values should be higher, so they go first
  if (
    is.numeric(neg_gene_pv) &&
    is.numeric(pos_gene_pv) &&
    (length(na.omit(pos_gene_pv)) > 0) &&
    (length(na.omit(neg_gene_pv)) > 0)
  ) {
    auc <- (wilcox.test(neg_gene_pv, pos_gene_pv)$statistic /
      (length(pos_gene_pv) * length(neg_gene_pv)))
    auc_tbl <- tibble::tribble(
      ~category, ~value, ~metric, ~method,
      "AUC", auc, "pvalue", title
    )
    bind_rows(class_tbl, auc_tbl)
  } else {
    bind_rows(class_tbl,
      tibble::tribble(
        ~category, ~value, ~metric, ~method,
        "AUC", NA, "pvalue", title
      )
    )
  }
}

########
# In progress...
#' Alternative way to generate a null distribution using SparseDOSSA2 -- not used
make_sparse_dossa2_null <- function(tree, nSamples=100,
                                    species_weights=NULL,
                                    fx_size=0.25,
                                    start_with=SparseDOSSA2:::Stool,
                                    resample=TRUE,
                                    max_pi0 = 0.5,
                                    sample_pheno = NULL,
                                    baseVar=0.615, baseAnc=-0.14) {
  tree_cov <- ape::vcv(tree) # unit standard deviation, so we can use as correlation
  stool_modified <- start_with
  if (resample) {
    base_prev <- rTrait(1,
                         tree,
                         parameters=list(ancestral.state=baseAnc,
                                         sigma2=baseVar))
    sample_prev_distro <- sample(stool_modified$EM_fit$fit$pi0[stool_modified$EM_fit$fit$pi0 <= max_pi0], nrow(tree_cov), replace=TRUE)
    sample_prevs <- sort(sample_prev_distro)[order(base_prev)]
    names(sample_prevs) <- rownames(tree_cov)
    base_pheno <- rTrait(1,
                         tree,
                         parameters=list(ancestral.state=baseAnc,
                                         sigma2=baseVar))
    if (is.null(sample_pheno)) {
      sample_pheno <- stool_modified$EM_fit$fit$mu
    }
    sample_mean_distro <- sort(sample(sample_pheno, nrow(tree_cov), replace=TRUE))
    sample_means <- sample_mean_distro[order(base_pheno)]
    names(sample_means) <- rownames(tree_cov)
    sample_sds <- sample(stool_modified$EM_fit$fit$sigma, nrow(tree_cov), replace=TRUE)
    names(sample_sds) <- rownames(tree_cov)
  } else {
    sample_prevs <- stool_modified$EM_fit$fit$pi0
    sample_means <- stool_modified$EM_fit$fit$mu
    sample_sds <- stool_modified$EM_fit$fit$sigma
  }
  if (!is.null(species_weights)) {
    sample_means[names(species_weights)] <- sample_means[names(species_weights)] + (fx_size * species_weights)
  }
  stool_modified$EM_fit$fit$Sigma <- tree_cov
  stool_modified$EM_fit$fit$Omega <- solve(tree_cov)
  stool_modified$EM_fit$fit$pi0 <- sample_prevs
  stool_modified$EM_fit$fit$mu <- sample_means
  stool_modified$EM_fit$fit$sigma <- sample_sds
  return(
    list(dset = SparseDOSSA2(stool_modified,
                             new_features=FALSE,
                             n_sample=nSamples)$simulated_data,
         modded = stool_modified))
}

