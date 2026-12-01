#' MUREN: a Robust and Multi-reference Approach of RNA-seq
#' Transcript Normalization
#'
#'
#' MUltiple REference Normalizer (MUREN) of RNA-seq counts.
#'
#'
#' @param reads data.frame or matrix. A tabular counts of gene/transcript X sample

#' @param refs reference samples by name characters or integers of sample orders.
#'   Or, 'saturated' selects all samples as references.
#'
#' @param pairwise_method string. \code{lts} (Least Trimmed Squares regression)
#'   or \code{mode}. The double parameter form requires \code{lts}.
#' @param single_param logical. single parameter form (scaling) or double paramter
#' form (non-linear)
#' @param res_return type of values returned. \code{counts} (normalized counts),
#'   \code{log_counts} (log2 (normalized counts + 1)), or \code{scaling_coeff} (scaling
#'   coefficients (counterpart of library size), valid when \code{single_param = TRUE})
#' @param filter_gene logical. whether filter genes with rare raw counts, the filter
#'   strategy simply filters genes with the maximum count less than \code{trim}
#' @param trim numeric. filter genes with counts less than \code{trim} in
#'   all samples
#' @param maxiter integer. the maximum number of iterations
#'   in the median polish.
#' @param workers integer. the number of nodes in the parallel cluster (\code{snow}).
#'   With \code{workers = 1}, computation runs in the calling R process.
#' @param ... additional parameters passing on to \code{pairwise_method}
#'
#' @details
#' The \code{reads} should be a tabular type that contains each sample
#' in the columns. Columns of non-numeric annotations are kept in the
#' returned values. Notice than all the numeric columns all treated as samples.
#'
#' You can specify reference samples with their names (column names of \code{reads}),
#' or the order indices, e.g., \code{1:3} means the first 3 samples. Or, take all
#' samples as references (\code{refs = 'saturated'}).
#'
#' Single parameter form (\code{single_param = TRUE}) (default and recommended)
#' is a scaling normalization, in this case, \code{lts} (Least Trimmed Squares regression)
#' or \code{mode} are applicable. Double parameter form
#' (\code{single_param = FALSE}) (slower) is a non-linear (power function)
#' normalization.
#' With filtering enabled, the double parameter form returns only genes passing
#' the filter, including their annotations. The single parameter form estimates
#' coefficients on filtered genes and returns all genes. At least two genes
#' (three for the double parameter form) must remain for estimation.
#'
#' The returned scaling coeff (\code{res_return = 'scaling_coeff'}), which is
#' counterpart of library size, should divide
#' the raw read counts to get normalized counts. Never re-adjust it by total sample
#' counts or other numbers
#'
#' Parallel computation is implemented with \code{doSNOW} and its dependencies.
#'
#' @return For \code{counts} or \code{log_counts}, a matrix or data.frame matching
#'   the input type, with samples in columns and genes in rows. Sample names,
#'   row names, and non-numeric annotation columns are preserved. The single
#'   parameter form returns all input rows; the double parameter form returns
#'   only rows passing the filter when \code{filter_gene = TRUE}.
#'   Counts are normalized on the original scale; log counts are
#'   \code{log2(counts + 1)}. For \code{scaling_coeff}, a numeric vector with one
#'   divisor per sample, named by sample column names when present, is returned.
#'   Dividing each raw sample column by its coefficient gives normalized counts.
#'
#' @examples
#' # A rat toxicogenomics RNA-seq data
#' # from Munro et al (2014)
#'
#' data(rat_tox_thi)
#'
#' # normalized counts (raw scale)
#' thi_norm = muren_norm(rat_tox_thi)
#'
#' # scaling coefficient is a counterpart of library size
#' (thi_coeff = muren_norm(rat_tox_thi, res_return = 'scaling_coeff'))
#'
#' # normalize manually
#' thi_norm2 = cbind(rat_tox_thi[1],
#'               as.matrix(rat_tox_thi[-1]) %*% diag(1/thi_coeff)
#'             )
#'
#' @references
#' Munro SA, Lund SP, Pine PS, et al. Assessing technical
#' performance in differential gene expression experiments with
#' external spike-in RNA control ratio mixtures. Nat Commun.
#' 2014;5:5125. doi:10.1038/ncomms6125
#'
#' @include utils.R
#' @import doSNOW
#' @import foreach
#' @import parallel
#' @importFrom MASS ltsreg
#' @importFrom matrixStats rowMaxs
#' @import magrittr
#' @importFrom assertthat assert_that
#' @importFrom iterators iter
#'
#' @rdname muren_norm
#' @name muren_norm



#' @export
muren_norm <- function(reads,
                       refs = 'saturated',
                       pairwise_method = "lts",
                       single_param = TRUE,
                       res_return = 'counts',
                       filter_gene = TRUE,
                       trim = 10,
                       maxiter = 70,
                       workers = 2,
                       ...
                       ) {




  ##  check params
  # Iteration variables are bound by foreach during evaluation.
  task = block = NULL

  assert_that(is.logical(single_param), length(single_param) == 1L,
              !is.na(single_param))
  assert_that(is.logical(filter_gene), length(filter_gene) == 1L,
              !is.na(filter_gene))

  assert_that(is.character(pairwise_method))
  assert_that(length(pairwise_method) == 1L,
              pairwise_method %in% c('lts', 'mode'))
  assert_that(is.character(res_return), length(res_return) == 1L,
              res_return %in% c('counts', 'log_counts', 'scaling_coeff'))
  if (!single_param && res_return == 'scaling_coeff')
    stop("scaling_coeff requires single_param = TRUE")
  if (!single_param && pairwise_method != 'lts')
    stop("single_param = FALSE requires pairwise_method = 'lts'")

  assert_that(maxiter > 0 & is.wholenumber(maxiter))
  assert_that(workers > 0 & is.wholenumber(workers))

  # if(!is.null(design)) assert_that(is.data.frame(design))
  assert_that(is.data.frame(reads) | is.matrix(reads))
  assert_that(trim >= 0 )


  # too few samples
  assert_that(nrow(reads) > 1, msg = "Bad input data !")

  # filter the un-numeric cols
  raw_reads = reads

  # numeric cols
  i_sample = rep(TRUE, ncol(raw_reads))
  if(is.data.frame(raw_reads)){
    i_sample = sapply(raw_reads, is.numeric)
  }


  reads = as.matrix(raw_reads[, i_sample, drop = FALSE])
  assert_that(ncol(reads) > 0L, is.numeric(reads),
              all(is.finite(reads)), all(reads >= 0),
              msg = "reads must contain finite, non-negative numeric sample counts")

  # filter the low reads counts genes in param estimation
  i_gene = if (filter_gene) filter_gene_l(reads, trim) else rep(TRUE, nrow(reads))

  if(filter_gene){
    reads = reads[i_gene, , drop = FALSE]
  }
  min_genes = if (single_param) 2L else 3L
  if (nrow(reads) < min_genes)
    stop(sprintf("At least %d genes must remain for parameter estimation", min_genes))

  log_raw_reads_mx = reads %>% lg

  # log_raw_reads_df = as.data.frame(log_raw_reads_mx)

  # #samples
  n_exp = ncol(reads)


  REFSERR = "Bad specification of references !"
  if (length(refs) == 0L || anyNA(refs)) stop(REFSERR)

  # specify reference strategy

  if (is.character(refs)) {
    if (length(refs) == 1) {

      if (refs == "saturated") {
        get_refs <- function(k) {
          1:n_exp
          # reads %>%
          #   ncol %>%
          #   seq.int %>%
          #   is_in(k) %>%
          #   not %>%
          #   which %>%
          #   # setdiff(k) %>%
          #   return
          }
      }

      # single ref specified by sample name
      else if (refs %in% colnames(reads)) {
        i = which(colnames(reads) %in% refs)
        get_refs <- function(k) {
          return(i)
        }
      }

      else {
        stop(REFSERR)
      }
    }

    # length(refs) != 1
    else{
      # refs is a string vector
      if (all(refs %in% colnames(reads))){
        i = which(colnames(reads) %in% refs)
        get_refs <- function(k) {
          # return(setdiff(i, k))
          return(i)
        }
      }
      else{
        stop(REFSERR)
      }
    }

  }

  # is.character(refs) == FALSE

  else if (is.numeric(refs) && all(is.finite(refs)) &&
           all(is.wholenumber(refs)) && all(refs >= 1)) {
    refs = unique(as.integer(refs))

    # integer refs
    if (max(refs) <= n_exp){

      # multiple integers
      if (length(refs) > 1){
        get_refs <- function(k) {
          # return(setdiff(refs, k))
          return(refs)
        }
      }
      else {

        # one integer
        get_refs <- function(k) {
          return(refs)
        }
      }

    }

    else {
      stop(REFSERR)
    }
  }

  # is.integer(refs) == FALSE
  else{
    stop(REFSERR)
  }



  # specify the regression method
  if (single_param){
    if(pairwise_method == 'mode')
      reg_wapper = 'mode_sp'
    else
      reg_wapper = 'reg_sp'
  }
  else
    reg_wapper = 'reg_dp'


  # number of genes
  n_gene = nrow(reads)
  N_gene = nrow(raw_reads)

  # refs for each sample
  refs = lapply(1:n_exp, get_refs)

  # the used (as refs) samples
  used_refs = sort(unique(unlist(refs)))
  unused_refs = (1:n_exp)[!(1:n_exp %in% used_refs)]


  ## Step 1: regressions with each ref

  # task quene for robust regression (ltsreg)
  task_quene = unlist(lapply(1:n_exp, function(k)
    return(
      get_tasks(k, reg_wapper, refs[[k]])
    )))

  # A single worker runs locally, avoiding socket startup and data copies.
  run_tasks = foreach::`%do%`
  if (workers > 1L) {
    cl <- parallel::makeCluster(min(workers, length(task_quene)), type = "SOCK")
    on.exit({
      parallel::stopCluster(cl)
      foreach::registerDoSEQ()
    }, add = TRUE)
    doSNOW::registerDoSNOW(cl)
    run_tasks = foreach::`%dopar%`
  }

  res_pairwise <- run_tasks(foreach(
    task = iter(task_quene),
    .combine = cbind,
    .export = c("log_raw_reads_mx", "reg_sp", "reg_dp", "mode_sp")
  ), eval(task))
  res_pairwise = matrix(res_pairwise,
                        nrow = if (single_param) 1L else 2L)



  ## Step 2: Median polish for each gene

  # For each gene, the fitted reads of different refs and samples
  # lie in the same row of matrix fitted_reads.
  # A matrix of two factors 'ref X sample' (rs_mx) is needed for median polish.
  # The levels of refs are set to 1,2,...,n_exp for brief, and
  # then remove the unused refs.


  # A one-row reference matrix also works with median polish.

  # locations in rs_mx
  locations = rep(0, length(task_quene))
  k = 1
  for (i in 1:n_exp) {
    # i-sample
    for (j in refs[[i]]) {
      # j-ref
      locations[k] = j + (i - 1) * n_exp
      k = k + 1
    }
  }


  # coeffs = as.matrix(coeffs)

  # gene-wise polish in dp and general (spline/smooth) cases

  if (!single_param) {
    # alpha_dp = matrix(coeffs[1,], byrow = T, nrow = length(used_refs))
    # beta_dp = matrix(coeffs[2,], byrow = T, nrow = length(used_refs))

    # Bound predictions to roughly 8 MiB per worker (at most 256 genes),
    # rather than materializing genes x samples x references for every worker.
    block_size = max(1L, min(256L, floor(1048576 / ncol(res_pairwise))))
    gene_blocks = split(seq_len(n_gene), ceiling(seq_len(n_gene) / block_size))
    blocks = lapply(gene_blocks, function(i) log_raw_reads_mx[i, , drop = FALSE])
    sample_indices = rep(seq_len(n_exp), lengths(refs))
    polished_mx = run_tasks(foreach(
      block = blocks,
      .combine = rbind,
      .noexport = c("log_raw_reads_mx", "blocks"),
      .export = c("polish_one_gene", "polish_block")
    ), polish_block(
        block,
        res_pairwise,
        sample_indices,
        n_exp,
        locations,
        unused_refs,
        maxiter))

    # 0 -> 0 when dp
    polished_mx[log_raw_reads_mx < TOL | polished_mx < 0] = 0

    # return value
    if(res_return == 'counts'){
      polished_mx = ep(polished_mx)
    }


  }


  if(single_param){
    coef_sp = polish_coeff(res_pairwise, # scaling coeffs
                           n_exp,
                           locations,
                           unused_refs,
                           maxiter)

    # return library size that be divided by raw counts
    coef_sp = 2^(as.vector(coef_sp))
    names(coef_sp) = colnames(reads)

    if(res_return == 'scaling_coeff'){

      return(1/coef_sp)
    }

    polished_mx = sweep(as.matrix(raw_reads[, i_sample, drop = FALSE]),
                        2, coef_sp, "*")

    if(res_return == 'log_counts'){
      polished_mx = lg(polished_mx)
    }

  }



  rownames(polished_mx) = NULL
  if(!is.null(rownames(raw_reads))){
    if(single_param) rownames(polished_mx) = rownames(raw_reads)
    else rownames(polished_mx) = rownames(raw_reads)[i_gene]
  }
  colnames(polished_mx) = colnames(reads)

  #

  ## add anno if raw_reads is data.frame

  if(is.data.frame(raw_reads)){
    i_count = sapply(raw_reads, is.numeric)
    if(!all(i_count)){
      res = if (single_param) raw_reads else raw_reads[i_gene, , drop = FALSE]
      res[, i_count] = as.data.frame(polished_mx)


      return(res)
    }

    return(as.data.frame(polished_mx))
  }

  return(polished_mx)


}
