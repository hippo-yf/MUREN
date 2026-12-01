

#' @importFrom magrittr %>%
#' @importFrom magrittr not
#'
#'


# constants
TOL = .Machine$double.eps ^ 0.5


is.wholenumber <-
  function(x, tol = TOL)
    abs(x - round(x)) < tol

lg <- function(x) log2(1 + x)
ep <- function(x) 2**x - 1

filter_gene_l <- function(reads, trim){

  rowMaxs(reads) >= trim
}


# single parameter regression

reg_sp <- function(
  # raw_s_k,      # un-filtered sample k
  s_k,          # objective sample
  s_r,          # ref
  # pairwise_method,   # robust regression
  # t,            # lg(trim)
  ...
) {


  MASS::ltsreg(s_r - s_k ~ 1, ...)$coefficients[1]
}


# mode
mode_sp <- function(s_k, s_r, ...){
  d = stats::density(s_r - s_k, ...)
  d$x[which.max(d$y)]
}

# double parameter regression

reg_dp <- function(s_k, s_r, ...) {

  # Store two coefficients instead of one fitted value per gene.
  MASS::ltsreg(s_r ~ s_k, ...)$coefficients

}

# Reconstruct and integrate fitted values in bounded gene blocks. The largest
# temporary prediction matrix is block_size x number_of_pairwise_fits.
polish_block <- function(block, coefficients, sample_indices, n_exp,
                         locations, unused_refs, maxiter) {
  fitted = block[, sample_indices, drop = FALSE]
  for (j in seq_len(ncol(fitted)))
    fitted[, j] = coefficients[1L, j] + coefficients[2L, j] * fitted[, j]
  matrix(vapply(seq_len(nrow(block)), function(i)
    polish_one_gene(fitted[i, ], n_exp, locations, unused_refs, maxiter),
    numeric(n_exp)), ncol = n_exp, byrow = TRUE)
}

# tasks for sample k
get_tasks <- function(k, reg_wapper, refs) {
  # refs = get_refs(design, k)
  parse(
    text = paste(
      reg_wapper,
      "(log_raw_reads_mx[, ",
      k ,
      "],log_raw_reads_mx[, ",
      refs,
      '], ...)',
      collapse = '\n',
      sep = ''
    )
  )
}


polish_coeff <-
  function(
           fitted_n,       # scaling coeff
           n_exp,          # number of experiments
           locations,      # line to matrix
           unused_refs,    # samples don't act as refs
           maxiter         # max iteration
  ) {
    # for nth-gene

    # rearrangement
    rs_mx = matrix(NA, nrow = n_exp, ncol = n_exp)
    rs_mx[locations] = fitted_n

    # pad the diagonals
    # rs_mx[seq.int(1, n_exp ^ 2, n_exp + 1)] = raw_n


    # remove unused refs (rows)
    if (length(unused_refs) > 0)
      rs_mx = rs_mx[-unused_refs, , drop = FALSE]

    # medpolish
    m = stats::medpolish(rs_mx,
                  na.rm = TRUE,
                  trace.iter = FALSE,
                  maxiter = maxiter)

    # return polished sample (column) effects
    m$overall + m$col

  }

polish_one_gene <-
  # function(n) { # n-gene
  function(
    # raw_n,         # raw (log) expr of nth-gene
    fitted_n,       # fitted expr in the regression
    n_exp,          # number of experiments
    locations,      # line to matrix
    unused_refs,    # samples don't act as refs
    maxiter         # max iteration
  ) {

  # rearrangement
  rs_mx = matrix(NA, nrow = n_exp, ncol = n_exp)
  rs_mx[locations] = fitted_n

  # pad the diagonals
  # rs_mx[seq.int(1, n_exp ^ 2, n_exp + 1)] = log_reads_mx[n,]

  # remove unused refs (rows)
  if (length(unused_refs) > 0)
    rs_mx = rs_mx[-unused_refs, , drop = FALSE]

  # medpolish
  m = stats::medpolish(rs_mx, na.rm = TRUE, trace.iter = FALSE, maxiter = maxiter)

  # return polished sample (column) effects
  m$overall + m$col

}
