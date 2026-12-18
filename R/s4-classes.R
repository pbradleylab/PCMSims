### S4 classes and functions


### Functions

# Generics

#' @export
setGeneric("genes", \(x) standardGeneric("genes"))
#' @export
setGeneric("tree", \(x) standardGeneric("tree"))
#' @export
setGeneric("pheno", \(x) standardGeneric("pheno"))
#' @export
setGeneric("data", \(x) standardGeneric("data"))
#' @export
setGeneric("mtx", \(x) standardGeneric("mtx"))
#' @export
setGeneric("metadata", \(x) standardGeneric("metadata"))
#' @export
setGeneric("extra_args", \(x) standardGeneric("extra_args"))
#' @export
setGeneric("padj_method", \(x) standardGeneric("padj_method"))
#' @export
setGeneric("genes<-", \(x, value) standardGeneric("genes<-"))
#' @export
setGeneric("tree<-", \(x, value) standardGeneric("tree<-"))
#' @export
setGeneric("pheno<-", \(x, value) standardGeneric("pheno<-"))
#' @export
setGeneric("data<-", \(x, value) standardGeneric("data<-"))
#' @export
setGeneric("extra_args<-", \(x, value) standardGeneric("extra_args<-"))
#' @export
setGeneric("padj_method<-", \(x, value) standardGeneric("padj_method<-"))
#' @export
setGeneric("mtx<-", \(x, value) standardGeneric("mtx<-"))
#' @export
setGeneric("metadata<-", \(x, value) standardGeneric("metadata<-"))

# Wrapper functions for performing PCMs and returning results as a standardized tibble

#' Wrapper function for fitting phylogenetic linear models for many genes/phylotypes against a given phenotype.
#' @param ptm Phylotype matrix. Should have phylotypes (genes with identical inheritance patterns) in rows and taxa in columns.
#' @param subt Subtree. Tip labels should match the columns in `ptm` and the names in `pheno`.
#' @param pheno Phenotype. Should be a named numeric vector with names matching the other two arguments.
#' @export
perform_phylogenize <- function(ptm, subt, pheno) {
  st <- keep.tip(subt, names(pheno))
  res <- pbapply(ptm[, names(pheno)], 1, function(g) {
    tryCatch({
      p <- phylolm(phy=st,
              measurement_error=TRUE,
              pheno ~ g + 1)
      pc <- coefficients(summary(p))
      return(c(Estimate=pc[2,1], pvalue=pc[2,4]))
    }, error=function(e) return(c(Estimate=NA, pvalue=NA)))
  }, cl = "future", future.seed=TRUE)
  t_res <- t(res)
  as_tibble(rownames="gene", data.frame(t_res))
}

#' Wrapper function for fitting permulation/permutration for many genes/phylotypes against a given phenotype.
#' @param ptm Phylotype matrix. Should have phylotypes (genes with identical inheritance patterns) in rows and taxa in columns.
#' @param subt Subtree. Tip labels should match the columns in `ptm` and the names in `pheno`.
#' @param pheno Phenotype. Should be a named numeric vector with names matching the other two arguments.
#' @param pheno_sd Optional: standard deviation of the mean (standard error) of phenotype. If provided, should also be a named numeric vector with names matching the other arguments.
#' @param r_method String: regression method. Should be "lm" (linear model) or "rlm" (robust linear model, default).
#' @param p_method String: null generation method. Should be "permulate" or "permutrate" (default).
#' @param use_futures Logical: use the `futures` parallel backend. FALSE by default for greater compatibility.
#' @param ... Additional arguments passed to `repermulize::repermulize_wrapper()`.
#' @export
perform_repermulize <- function(ptm, subt, pheno, pheno_sd=NULL, r_method="rlm", p_method="permulate", use_futures=FALSE, ...) {
  st <- keep.tip(subt, names(pheno))
  rpr <- repermulize::repermulize_wrapper(real_pheno = pheno,
    real_tree = subt,
    real_genes = ptm,
    regression_method=r_method,
    perm_method = p_method,
    real_pheno_sd=pheno_sd,
    use_futures=use_futures,
    ...)
  t_rpr <- t(rpr)
  as_tibble(data.frame(t_rpr), rownames="gene") |>
    dplyr::rename(pvalue = p.value)
}

#' Wrapper function for fitting *non*-phylogenetic linear models for many genes/phylotypes against a given phenotype.
#' @param ptm Phylotype matrix. Should have phylotypes (genes with identical inheritance patterns) in rows and taxa in columns.
#' @param pheno Phenotype. Should be a named numeric vector with names matching the other two arguments.
#' @export
perform_linear <- function(ptm, pheno) {
  lin <- function(g) {
    tryCatch({
      l <- lm(pheno ~ g + 1)
      lsc <- coefficients(summary(l))
      c(Estimate=lsc[2, 1], pvalue=lsc[2, 4])
    }, error=function(e) {
      return(c(Estimate=NA, pvalue=NA))
    })
  }
  res <- pbapply(ptm[, names(pheno)], 1, lin, cl = "future", future.seed=TRUE)
  as_tibble(data.frame(t(res)), rownames="gene")
}

#' Wrapper function for fitting robust phylogenetic models using the 'MM' estimator for many genes/phylotypes against a given phenotype.
#' This function uses ROBRT::Conduct.PhylogeneticRegression_PIC_MM.
#' @param ptm Phylotype matrix. Should have phylotypes (genes with identical inheritance patterns) in rows and taxa in columns.
#' @param pheno Phenotype. Should be a named numeric vector with names matching the other two arguments.
#' @export
perform_robust_phylogenize <- function(ptm, subt, pheno) {
  R <- pbapply(ptm, 1, function(g) {
    tryCatch({
      Conduct.PhylogeneticRegression_PIC_MM(subt,
                                            pheno,
                                            cbind(g)) %>%
        summary %>%
        coefficients %>%
        (\(.) c(Estimate=.[1,1], pvalue=.[1,4]))()
    }, error=function(e) {warning(e$message); c(Estimate=NA, pvalue=NA)})
  }, cl = "future", future.seed=TRUE)
  as_tibble(data.frame(t(R)), rownames="gene")
}

# Note, there isn't one for POMS or TreeWAS because these are built into the appropriate PCMTester subclasses (see below).

#' Make a TSE from metagenomic data.
#' @param mtx A data matrix (taxa in rows, samples in columns).
#' @param md A data frame or tibble of metadata. Row names should match sample names (columns) in `mtx`. If a tibble is provided, row names will be constructed from the first column. 
#' @param tree A tree (object of class "phylo") with tip labels matching the taxa in `mtx`.
#' @export
MetagenomicTSE <- function(mtx, md, tree) {
  if ("tbl" %in% class(md)) {
    md_names <- md[[1]]
    md <- S4Vectors::DataFrame(md[, -1])
    rownames(md) <- md_names
  }
  TreeSummarizedExperiment::TreeSummarizedExperiment(
    assays=S4Vectors::SimpleList(
      counts=mtx
    ),
    colData=md,
    rowTree=tree
  )
}

### Classes

# PhenotypeData: holds a data frame with phenotypes, standard errors, and row names, as well as metadata about how the phenotype was generated.
#
# Note that in S4 classes, slots are different from how you access them. In PhenotypeData, the slots are not modifiable (just make a new object using the constructor PhenotypeData()).

# Definition
#' @export
setClass("PhenotypeData",
  slots=c(
    data = "DataFrame",
    which_method = "character",
    post_ash = "logical"
  ),
  prototype=c(
    data = S4Vectors::DataFrame(val = NA_real_, se = NA_real_),
    which_method = NA_character_,
    post_ash = NA # default NA is logical apparently
  )
)
#' @export
setGeneric("val", \(x) standardGeneric("val"))
#' @export
setGeneric("se", \(x) standardGeneric("se"))
#' @export
setGeneric("which_method", \(x) standardGeneric("which_method"))
#' @export
setGeneric("post_ash", \(x) standardGeneric("post_ash"))
#' @export
setMethod("val", "PhenotypeData", \(x) { x@data[,"val"] |> setNames(rownames(x@data)) })
#' @export
setMethod("se", "PhenotypeData", \(x) { x@data[,"se"] |> setNames(rownames(x@data)) })
#' @export
setMethod("which_method", "PhenotypeData", \(x) { x@which_method })
#' @export
setMethod("post_ash", "PhenotypeData", \(x) { x@post_ash })
#' @export
setMethod("metadata", "PhenotypeData", \(x) { c(which_method=x@which_method, post_ash=x@post_ash) })
#' @export
setMethod("rownames", "PhenotypeData", \(x) { rownames(x@data) })
#' @export
setMethod("names", "PhenotypeData", \(x) { rownames(x@data) })
#' @export
setMethod("[", "PhenotypeData", \(x, i, ..., drop=TRUE) { x@data <- x@data[i, ]; x })

# Constructor

#' Construct a PhenotypeData object.
#' @param val A named numeric vector of phenotype values.
#' @param se Optional: a named numeric vector of standard errors. Names should match `val`.
#' @param which_method Optional: a string describing what method was used to get the phenotype.
#' @param post_ash Logical: a flag stating whether ash was run (default: FALSE).
#' @export
PhenotypeData <- function(val, se=NULL, which_method=NA_character_, post_ash=FALSE) {
  if (is.null(names(val))) stop("Phenotype vector must have names")
  df <- S4Vectors::DataFrame(val = val, se = NA_real_, row.names=names(val))
  if (!is.null(se)) {
    if (is.null(names(se))) stop("Standard errors must be named if provided")
    if (any(!(names(se) %in% names(val)))) warning("Some names in standard errors not found in values; dropping")
    if (any(!(names(val) %in% names(se)))) warning("Some names in values not found in standard errors; these will become NA") 
    df[, "se"] <- se[names(val)]
  }
  new("PhenotypeData",
    data = df,
    which_method = which_method,
    post_ash = post_ash
  )
}

# GeneData: extension of SummarizedExperiment with one assay table (gene_obs) that hold the gene presence-absence or fraction-observed matrix. Inherits other slots from SummarizedExperiment.

# Definitions

#' @importClassesFrom SummarizedExperiment SummarizedExperiment
#' @export
setClass("GeneData",
  contains="SummarizedExperiment"
)

#' @export
setMethod("mtx", "GeneData", \(x) {
  if ("gene_obs" %in% names(assays(x))) {
    assay(x, "gene_obs")
  } else {
    NA
  }
})
setGeneric("labels", \(x) standardGeneric("labels"))
setMethod("labels", "GeneData", \(x) {
  rowData(x)[, "labels"]
})

# Validity checker
#' @export
setValidity("GeneData", function(object) {
    if (!("gene_obs" %in% names(assays(object)))) return("gene_obs assay not found")
    if (!("labels" %in% colnames(rowData(object)))) return("labels not found in row data")
    TRUE
  }
)

# Constructor

#' Construct a GeneData object.
#' @param mtx A numeric matrix of gene presence/absence/prevalence, with genes/phylotypes in rows and taxa in columns.
#' @param labels Optional: A named logical vector of genes/phylotypes with names matching rows of `mtx`. TRUE values mark ground-truth positives, FALSEs mark negatives, and NA mark unknowns.
#' @param default Optional: Logical. Default value for `labels` if `except` is provided.
#' @param except Optional: Character vector. With `default`, another way of providing labels: all genes will have the default value except those in `except`.
#' @export
GeneData <- function(mtx, labels = NULL, default = NULL, except = NULL) {
  # For convenience, you can also provide a default label and which genes
  # should have the opposite label ("except")
  if (!is.null(default)) {
    if (is.null(labels)) {
      if (!is.logical(default)) stop("default must be TRUE/FALSE")
      if (!(all(except %in% rownames(mtx)))) stop("entries in 'except' must be in mtx")
      labels <- rep(default, nrow(mtx))
      names(labels) <- rownames(mtx)
      if (!is.null(except)) {
        labels[except] <- !labels[except]
      }
    }
  }
  if (is.null(labels)) {
    labels <- rep(NA, nrow(mtx))
    names(labels) <- rownames(mtx)
  }
  if (is.null(names(labels))) stop("Labels must be named")
  if (length(setdiff(names(labels), rownames(mtx))) > 0) {
    stop("Some label names not found in matrix")
  }
  labels <- labels[rownames(mtx)]
  row_d <- S4Vectors::DataFrame(labels=labels, row.names=names(labels))
  col_d <- S4Vectors::DataFrame(row.names=colnames(mtx), x=seq_len(ncol(mtx)))
  row_names <- rownames(mtx)
  col_names <- colnames(mtx)
  new("GeneData",
    assays = Assays(SimpleList(gene_obs = mtx), as.null.if.no.assay=TRUE),
    elementMetadata = row_d,
    colData = col_d,
    NAMES = row_names
  ) 
}

#' @export
setMethod("mtx", "TreeSummarizedExperiment", \(x) {
  if ("counts" %in% names(assays(x))) {
    assay(x, "counts")
  } else {
    NA
  }
})

#' @export
setMethod("metadata", "TreeSummarizedExperiment", \(x) {
  colData(x)
})


# PCMResults: A class to hold the results of applying a PCM. Contains a tibble of results, some metadata about how they were generated, and the runtime.

# Definition
#' @export
setClass("PCMResults",
  slots = c(
    results = "tbl",
    pcm_method = "character",
    pheno_method = "character",
    time = "numeric"
  ),
  prototype=list(
    results=tibble::tibble(),
    pcm_method=NA_character_,
    pheno_method=NA_character_,
    time=0
  )
)
# Only getters, as we shouldn't be setting these directly
#' @export
setGeneric("results", \(x) standardGeneric("results"))
#' @export
setMethod("results", "PCMResults", \(x) { x@results })
#' @export
setGeneric("pcm_method", \(x) standardGeneric("pcm_method"))
#' @export
setMethod("pcm_method", "PCMResults", \(x) { x@pcm_method })
#' @export
setGeneric("pheno_method", \(x) standardGeneric("pheno_method"))
#' @export
setMethod("pheno_method", "PCMResults", \(x) { x@pheno_method })

# PCMTester: this is a class for performing a certain PCM on a dataset. Contains genes, a phenotype, a TreeSummarizedExperiment (definitely containing a tree in rowTree, and possibly also containing the raw count information under "assays"), an optional list of extra arguments for the PCM function being called, and a choice of p-value adjustment methods ("BH" by default).

# Definition
#' @export
setClass("PCMTester",
  slots = c(
    which_pcm = "character",
    genes = "GeneData",
    pheno = "PhenotypeData",
    data = "TreeSummarizedExperiment",
    extra_args = "list",
    padj_method = "character"
  ),
  prototype=list(
    which_pcm="",
    genes=new("GeneData"),
    pheno=new("PhenotypeData"),
    data=TreeSummarizedExperiment::TreeSummarizedExperiment(),
    extra_args = list(),
    padj_method = "BH"
  )
)
#' @export
setGeneric("run", \(x) standardGeneric("run"))
# Setters and getters. Note that the tree, mtx, and metadata methods actually peek at the TreeSummarizedExperiment.
#' @export
setMethod("genes", "PCMTester", \(x) { x@genes })
#' @export
setMethod("tree", "PCMTester", \(x) { x@data@rowTree[[1]] })
#' @export
setMethod("pheno", "PCMTester", \(x) { x@pheno })
#' @export
setMethod("data", "PCMTester", \(x) { x@data })
#' @export
setMethod("extra_args", "PCMTester", \(x) { x@extra_args })
#' @export
setMethod("padj_method", "PCMTester", \(x) { x@padj_method })
#' @export
setMethod("mtx", "PCMTester", \(x) {
  if ("counts" %in% names(assays(x@data))) {
    assay(x@data, "counts")
  } else {
    NA
  }
})
#' @export
setMethod("metadata", "PCMTester", \(x) {
  if (ncol(colData(x@data) == 0)) {
    NA
  } else {
    colData(x@data)
  }
})
#' @export
setMethod("genes<-", "PCMTester", \(x, value) { x@genes <- value; x })
#' @export
setMethod("tree<-", "PCMTester", \(x, value) { x@data@rowTree <- value; x })
#' @export
setMethod("pheno<-", "PCMTester", \(x, value) { x@pheno <- value; x })
#' @export
setMethod("data<-", "PCMTester", \(x, value) { x@data <- value; x })
#' @export
setMethod("extra_args<-", "PCMTester", \(x, value) { x@inputextra_args <- value; x })
#' @export
setMethod("padj_method<-", "PCMTester", \(x, value) { x@inputpadj_method <- value; x })
#' @export
setMethod("run", "PCMTester", function(x) {
  # for the base class, just return a result object
  new("PCMResults")
})

# Constructor

#' Construct a PCMTester object. Results can be obtained with `run(object)`.
#' @param pcm_class Character. Name of a more specific subclass to instantiate, e.g., "PCMPhyloLM". (default: "PCMTester").
#' @param genes GeneData object giving the genes/phylotypes to test for associations.
#' @param tree Tree; object of type "phylo" giving the phylogenetic relationship between taxa being considered.
#' @param pheno PhenotypeData object holding phenotype values (and potentially standard errors) for taxa being considered.
#' @param padj_method String. How to adjust the p-values from the test (see `?p.adjust` for options). Default: "BH"
#' @param data Optional: TreeSummarizedExperiment containing the input counts matrix as an assay titled "counts" as well as a tree and column metadata.
#' @param extra_args Optional: Extra arguments to pass to "run". 
#' @export
PCMTester <- function(
  pcm_class="PCMTester",
  genes,
  tree,
  pheno,
  padj_method="BH",
  data=NULL,
  extra_args=list(),
  ...
) {
  valid_taxa <- names(pheno)
  valid_taxa <- intersect(valid_taxa, tree$tip.label)
  if (is.null(data)) {
    # Make a fake dummy assay so it won't complain and so we can still access the tree
    data <- TreeSummarizedExperiment(
      rowTree=tree,
      assays=list(dummy=matrix(nr=length(tree$tip.label), nc=1, NA,
        dimnames=list(tree$tip.label, NULL)))
    )
  } else {
    # we really have data here
    if (class(data) == "SummarizedExperiment") {
      data <- TreeSummarizedExperiment(data, rowTree=tree)
    }
    if (class(data) != "TreeSummarizedExperiment") {
      stop("data not a SummarizedExperiment or TreeSummarizedExperiment")
    }
  }
  valid_taxa <- intersect(valid_taxa, rownames(data))
  pheno <- pheno[valid_taxa] # this works bc we defined subsetting above
  data <- data[valid_taxa, ]
  rowTree(data) <- ape::keep.tip(rowTree(data), valid_taxa)
  i <- new(
    pcm_class,
    genes=genes,
    data=data,
    pheno=pheno,
    padj_method=padj_method,
    extra_args=extra_args
  )
  i
}

# The other PCMs we apply are subclasses of PCMTester that redefine the "run" generic function for that particular PCM, and may also add other optional slots.

# PCMPhyloLM: standard phylogenetic linear modeling with phylolm
#' @export
setClass("PCMPhyloLM", contains="PCMTester", prototype=list(which_pcm="phylolm"))
#' @export
setMethod("run", "PCMPhyloLM",
  function(x) {
    output_time <- system.time(
      res <- perform_phylogenize(
        mtx(genes(x)),
        treeio::as.phylo(tree(x)),
        val(pheno(x))
      )
    )[["elapsed"]]
    output_results <- res |>
      dplyr::mutate(qvalue = p.adjust(pvalue, padj_method(x))) |>
      dplyr::left_join(tibble::enframe(labels(genes(x)), name="gene", value="labels"), by="gene")
    new(
      "PCMResults",
      pcm_method=x@which_pcm,
      pheno_method=metadata(pheno(x)),
      results=output_results,
      time=output_time
    )
  })

# Repermulize methods
# The next subclasses extend PCMTester to add sdFlag, regressionMethod, and nullMethod slots
#' @export
setClass("PCMRepermulize", contains="PCMTester", slots=c(regressionMethod="character", nullMethod="character", sdFlag="logical"), prototype=list(which_pcm="repermulize", regressionMethod=character(0), nullMethod=character(0), sdFlag=TRUE))
#' @export
setClass("PCMPermulateLM", contains="PCMRepermulize", prototype=list(which_pcm="permulate-lm", regressionMethod="lm", nullMethod="permulate"))
#' @export
setClass("PCMPermulateRLM", contains="PCMRepermulize", prototype=list(which_pcm="permulate-rlm", regressionMethod="rlm", nullMethod="permulate"))
#' @export
setClass("PCMPermulateLMRefit", contains="PCMPermulateLM", prototype=list(which_pcm="permulate-lm-refit", extra_args=list(permulate_use_sd=TRUE)))
#' @export
setClass("PCMPermulateRLMRefit", contains="PCMPermulateRLM", prototype=list(which_pcm="permulate-rlm-refit", extra_args=list(permulate_use_sd=TRUE)))
#' @export
setClass("PCMPermutrateLM", contains="PCMRepermulize", prototype=list(which_pcm="permutrate-lm", regressionMethod="lm", nullMethod="permutrate"))
#' @export
setClass("PCMPermutrateRLM", contains="PCMRepermulize", prototype=list(which_pcm="permutrate-rlm", regressionMethod="rlm", nullMethod="permutrate"))
#' @export
setClass("PCMPermulateLMNoSD", contains="PCMPermulateLM", prototype=list(which_pcm="permulate-lm-no-sd",  sdFlag=FALSE))
#' @export
setClass("PCMPermulateRLMNoSD", contains="PCMPermulateRLM", prototype=list(which_pcm="permulate-rlm-no-sd", sdFlag=FALSE))
#' @export
setClass("PCMPermutrateLMNoSD", contains="PCMPermutrateLM", prototype=list(which_pcm="permutrate-lm-no-sd", sdFlag=FALSE))
#' @export
setClass("PCMPermutrateRLMNoSD", contains="PCMPermutrateRLM", prototype=list(which_pcm="permutrate-rlm-no-sd", sdFlag=FALSE))
#' @export
setClass("PCMPermutrateRLMNoES", contains="PCMPermutrateRLM", prototype=list(which_pcm="permutrate-rlm", extra_args=list(early_a=1000))) #NT
#' @export
setClass("PCMPermutrateLMNoES", contains="PCMPermutrateLM", prototype=list(which_pcm="permutrate-lm", extra_args=list(early_a=1000))) #NT
#' @export
setMethod("run", "PCMRepermulize", function(x) {
  if (x@sdFlag) { this_sd <- se(pheno(x)) } else { this_sd <- NULL }
  if (all(is.na(this_sd))) this_sd <- NULL
  output_time <- system.time({
    # call function flexibly using extra named arguments
    reperm_args <- list(
        ptm=mtx(genes(x)),
        subt=treeio::as.phylo(tree(x)),
        pheno=val(pheno(x)),
        pheno_sd=this_sd,
        r_method=x@regressionMethod,
        p_method=x@nullMethod
      )
    reperm_args[names(x@extra_args)] <- x@extra_args
    res <- do.call("perform_repermulize", reperm_args)
  })[["elapsed"]]
  output_results <- res |>
    dplyr::mutate(qvalue = p.adjust(pvalue, padj_method(x))) |>
    dplyr::left_join(tibble::enframe(labels(genes(x)), name="gene", value="labels"), by="gene")
  new(
    "PCMResults",
    pcm_method=x@which_pcm,
    pheno_method=metadata(pheno(x)),
    results=output_results,
    time=output_time
  )
})

# PCMRobrtMM: Robust phylogenetic regression with the MM method
#' @export
setClass("PCMRobrtMM", contains="PCMTester", prototype=list(which_pcm="robrt-mm"))
#' @export
setMethod("run", "PCMRobrtMM", function(x) {
  output_time <- system.time(
    res <- perform_robust_phylogenize(
      mtx(genes(x)),
      tree(x),
      val(pheno(x))
    )
  )[["elapsed"]]
  output_results <- res |>
    dplyr::mutate(qvalue = p.adjust(pvalue, padj_method(x))) |>
    dplyr::left_join(tibble::enframe(labels(genes(x)), name="gene", value="labels"), by="gene")
  new(
    "PCMResults",
    pcm_method=x@which_pcm,
    pheno_method=metadata(pheno(x)),
    results=output_results,
    time=output_time
  )
})

# PCMPOMS: Apply the POMS method. Note that here we actually do need a "counts" assay in x@data to be populated, since POMS doesn't use a phenotype, just the original dataset.
#' @export
setClass("PCMPOMS", contains="PCMTester", slots=list(group1="character", group2="character", env_column="character"), prototype=list(which_pcm="poms", group1="g1ctrl", group2="g2case", env_column="env"))
#' @export
setMethod("run", "PCMPOMS", function(x) {
  nc <- getOption("ncores")
  if (is.null(nc)) { nc <- 1 }
  tree_nodes <- ape::makeNodeLabel(tree(x))
  md <- metadata(data(x))
  if ((x@group1=="") || (x@group2=="")) {
    x@group1 <- levels(md[, x@env_column])[1]
    x@group2 <- levels(md[, x@env_column])[2]
  }
  g1s <- rownames(md)[md[, x@env_column] == x@group1]
  g2s <- rownames(md)[md[, x@env_column] == x@group2]
  output_time <- system.time(
    res <- POMS::POMS_pipeline(
      #abun=data.frame(mtx(data(x))),
      abun=data.frame(mtx(x)),
      func=data.frame(t(mtx(genes(x)))),
      tree=tree_nodes,
      group1_samples=g1s,
      group2_samples=g2s,
      ncores=nc,
      min_num_tips=2,
      min_func_instances=2,
      pseudocount = 0.5)
    )[["elapsed"]]
  output_results <- tibble::as_tibble(res$results, rownames="gene") |>
    dplyr::rename(pvalue = multinomial_p, qvalue=multinomial_corr) |>
    dplyr::left_join(tibble::enframe(labels(genes(x)), name="gene", value="labels"), by="gene")
  new(
    "PCMResults",
    pcm_method=x@which_pcm,
    pheno_method=metadata(pheno(x)),
    results=output_results,
    time=output_time
  )
})


# PCMTreeWAS: Apply the TreeWAS method(s). A slightly unusual thing here is that TreeWAS is actually a family of methods, so it will return a big tibble of results with an extra column "group" stating which variant of the method was used.
#' @export
setClass("PCMTreeWAS", contains="PCMTester", slots=c(rank="logical", binarize_snps_at="numeric"), prototype=list(which_pcm="treeWAS", rank=FALSE, binarize_snps_at=0.5))
#' @export
setClass("PCMTreeWASRank", contains="PCMTreeWAS", prototype=list(which_pcm="treeWASRank", rank=TRUE))
#' @export
setMethod("run", "PCMTreeWAS", function(x) {
  if (x@rank) {
    this_pheno <- rank(val(pheno(x))[tree(x)$tip.label], ties.method = "average")
  } else {
    this_pheno <- val(pheno(x))[tree(x)$tip.label]
  }
  these_snps <- t(mtx(genes(x))[, tree(x)$tip.label])
  bin_snps <- these_snps
  bin_snps[these_snps < x@binarize_snps_at] <- 0
  bin_snps[these_snps >= x@binarize_snps_at] <- 1
  output_time <- system.time(
    res <- treeWAS::treeWAS(
      snps = bin_snps,
      phen = this_pheno,
      tree = tree(x),
      plot.tree=FALSE,
      plot.manhattan=FALSE,
      plot.null.dist=FALSE)
    )[["elapsed"]]
  output_results <- purrr::imap(
    res[c("simultaneous", "terminal", "subsequent")], \(y, i) {
      tibble::enframe(y$p.vals, value="pvalue", name="gene") |>
        dplyr::mutate(qvalue = p.adjust(pvalue, x@padj_method)) |>
        dplyr::mutate(group = i)
    }) |> dplyr::bind_rows() |>
    dplyr::left_join(tibble::enframe(labels(genes(x)), name="gene", value="labels"), by="gene")
  new(
    "PCMResults",
    pcm_method=x@which_pcm,
    pheno_method=metadata(pheno(x)),
    results=output_results,
    time=output_time
  )
})

# PCMLinear: Apply an uncorrected linear model (mostly useful as a control)
#' @export
setClass("PCMLinear", contains="PCMTester", prototype=list(which_pcm="linear"))
#' @export
setMethod("run", "PCMLinear", function(x) {
  output_time <- system.time(
    res <- perform_linear(
      ptm=mtx(genes(x)),
      pheno=val(pheno(x))
    )
  )[["elapsed"]]
  output_results <- res |>
    dplyr::left_join(tibble::enframe(labels(genes(x)), name="gene", value="labels"), by="gene") |>
    dplyr::mutate(qvalue = p.adjust(pvalue, padj_method(x)))
  new(
    "PCMResults",
    pcm_method=x@which_pcm,
    pheno_method=metadata(pheno(x)),
    results=output_results,
    time=output_time
  )
})


#setMethod("get_summary", "PCMTreeWAS", \(x, pos_genes) { 
#  x@outputResults |>
#    dplyr::group_by(group) |>
#    tidyr::nest() |>
#    dplyr::mutate(data = purrr::map2(data, group, \(d, g) {
#      classify_categories(d, pos_genes, title=paste0(x@which_pcm, "_", g))
#    })) |>
#    tidyr::unnest(cols=c(data)) |>
#    dplyr::ungroup() |>
#    dplyr::select(!group)
#})
#
#setGeneric("get_summary_safely", function(x, pos_genes) standardGeneric("get_summary_safely"))
#setMethod("get_summary_safely", "PCMTester", \(x, pos_genes) { 
#  fallback <- tibble::tibble(
#    category=NA_character_, value=NA_integer_, metric=NA_character_, method=x@which_pcm
#  )
#  if ((is.na(x@outputTime)) || (all(is.na(x@outputResults[["pvalue"]])))) {
#    warning(paste0("run failed for ", x@which_pcm))
#    return(fallback)
#  } 
#  tryCatch(get_summary(x, pos_genes), error = \(e) {
#    warning(e$message)
#    # return empty classification
#    return(fallback)
#  })
#})
