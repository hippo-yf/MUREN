library(MUREN)

equal <- function(x, y) stopifnot(isTRUE(all.equal(x, y, tolerance = 1e-7)))
fails <- function(expr, pattern) {
  err <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(err, 'error'), grepl(pattern, conditionMessage(err)))
}
norm <- function(...) muren_norm(..., workers = 1)
x <- outer(seq(20, 400, length.out = 40), 1:3)
x <- rbind(c(1, 2, 3), x)
dimnames(x) <- list(paste0('g', seq_len(nrow(x))), c('A', 'B', 'C'))
d <- data.frame(gene = rownames(x), x)

# Single-reference results obey the same count/coefficient/log contracts.
for (ref in list(1L, 'A', 'saturated')) {
  counts <- norm(x, refs = ref)
  coeff <- norm(x, refs = ref, res_return = 'scaling_coeff')
  logs <- norm(x, refs = ref, res_return = 'log_counts')
  equal(counts, sweep(x, 2, coeff, '/'))
  equal(logs, log2(counts + 1))
}
equal(norm(x, refs = 1), norm(x, refs = 'A'))
equal(norm(x[, 1, drop = FALSE]), x[, 1, drop = FALSE])
equal(norm(d[c('gene', 'A')])$A, d$A)

# Annotation presence cannot change which genes or values are returned.
for (filter in c(TRUE, FALSE)) {
  for (ref in list(1L, 'saturated')) {
    args <- list(single_param = FALSE, filter_gene = filter, refs = ref)
    counts <- do.call(norm, c(list(reads = x), args))
    logs <- do.call(norm, c(list(reads = x, res_return = 'log_counts'), args))
    annotated <- do.call(norm, c(list(reads = d, res_return = 'log_counts'), args))
    equal(logs, log2(counts + 1))
    equal(as.matrix(annotated[-1]), logs)
    stopifnot(identical(annotated$gene, rownames(logs)),
              nrow(logs) == if (filter) 40L else 41L)
  }
}
equal(norm(x[, 1, drop = FALSE], single_param = FALSE),
      x[-1, 1, drop = FALSE])

# Reject invalid requests and insufficient estimation data explicitly.
fails(norm(x, res_return = 'typo'), 'res_return')
fails(norm(x, single_param = FALSE, res_return = 'scaling_coeff'), 'requires')
fails(norm(x, single_param = FALSE, pairwise_method = 'mode'), 'requires')
fails(norm(rbind(c(0, 0), c(20, 30))), 'genes must remain')
fails(norm(x * 0), 'genes must remain')
for (refs in list(0, -1, integer(), NA, 4, 1.5))
  fails(norm(x, refs = refs), 'references')
bad <- x; bad[1, 1] <- NA_real_
fails(norm(bad), 'finite')

# Worker errors close sockets and leave a usable sequential backend.
before <- nrow(showConnections(all = TRUE))
fails(muren_norm(x, workers = 2, pairwise_method = 'mode', bw = -1), 'bandwidth|bw')
stopifnot(nrow(showConnections(all = TRUE)) == before,
          foreach::getDoParWorkers() == 1L)
equal(norm(x, refs = 1), norm(x, refs = 'A'))

# Namespace-qualified stats calls work without stats on the search path.
detach('package:stats')
stopifnot(all(is.finite(norm(x))),
          all(is.finite(norm(x, pairwise_method = 'mode'))))

# Blocks cross the 256-gene boundary, including a final one-row block.
large <- outer(seq(20, 400, length.out = 257), 1:3)
for (sp in c(TRUE, FALSE)) {
  local <- muren_norm(large, workers = 1, single_param = sp, nsamp = 'exact')
  clustered <- muren_norm(large, workers = 2, single_param = sp, nsamp = 'exact')
  equal(local, clustered)
}
# A single reference must match the original fitted-value formulation.
expected <- vapply(seq_len(ncol(x)), function(j) {
  fit <- MASS::ltsreg(log2(x[-1, 1] + 1) ~ log2(x[-1, j] + 1), nsamp = 'exact')
  2^pmax(0, fit$fitted.values) - 1
}, numeric(nrow(x) - 1L))
equal(unname(norm(x, single_param = FALSE, refs = 1, nsamp = 'exact')),
      unname(expected))
