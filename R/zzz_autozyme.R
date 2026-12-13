# AutoZyme replacements for SoupX internals.
#
# Every function below replaces the SoupX function of the same name. This file
# is collated last, so its definitions win; the upstream files are kept as
# they are, apart from the package name.
#
# The code is the kept AutoZyme implementation (task test_soupx, round 31),
# unchanged apart from packaging: calls go to this package's functions
# directly, and inputs the implementation was not built for go to the
# upstream function. C++ kernels are in src/SoupX.cpp.

# Upstream versions still needed as fallbacks.
.upstream_adjustCounts               <- adjustCounts
.upstream_expandClusters             <- expandClusters
.upstream_estimateNonExpressingCells <- estimateNonExpressingCells

# ---------------------------------------------------------------------------
# adjustCounts
# ---------------------------------------------------------------------------
# Replace per-cluster cbind(lapply(rowSums)) cluster aggregation with one
# sparse-indicator matmul `sc$toc %*% Z`, compute the cluster-level
# subtraction directly with alloc(), expand with expandClusters() below, and
# subtract on the shared @x slot.

adjustCounts <- function(sc, clusters = NULL,
                         method = c("subtraction", "soupOnly", "multinomial"),
                         roundToInt = FALSE, verbose = 1,
                         tol = 1e-3, pCut = 0.01, ...) {
  method <- match.arg(method)
  if (!is(sc, "SoupChannel"))
    stop("sc must be an object of type SoupChannel")
  if (!"rho" %in% colnames(sc$metaData))
    stop("Contamination fractions must have already been calculated/set.")
  if (is.null(clusters)) {
    if ("clusters" %in% colnames(sc$metaData)) {
      clusters <- setNames(as.character(sc$metaData$clusters),
                           rownames(sc$metaData))
    } else {
      warning("Clustering data not found.  Adjusting counts at cell level.  You will almost certainly get better results if you cluster data first.")
      clusters <- FALSE
    }
  }

  if (clusters[1] == FALSE) {
    return(.upstream_adjustCounts(sc, clusters = clusters, method = method,
                                  roundToInt = roundToInt, verbose = verbose,
                                  tol = tol, pCut = pCut))
  }

  # Inputs this implementation was not built for: a table of counts that is
  # not a dgCMatrix, and clusters that are not a character vector named in
  # the column order of the table of counts (with metaData rows in the same
  # order). Upstream reads clusters by position in expandClusters and by name
  # elsewhere; use it as is.
  cn <- colnames(sc$toc)
  if (!is(sc$toc, "dgCMatrix") ||
      !is.character(clusters) || anyNA(clusters) ||
      !identical(names(clusters), cn) ||
      !identical(rownames(sc$metaData), cn)) {
    return(.upstream_adjustCounts(sc, clusters = clusters, method = method,
                                  roundToInt = roundToInt, verbose = verbose,
                                  tol = tol, pCut = pCut, ...))
  }

  if (!all(cn %in% names(clusters)))
    stop("Invalid cluster specification.  clusters must be a named vector with all column names in the table of counts appearing.")

  cl <- clusters[cn]
  # split.default uses sort(unique(as.factor(cl))) — preserve that order
  # so column ordering of tmp$toc and rownames of tmp$metaData match upstream.
  lev <- sort(unique(cl))
  cl_int <- match(cl, lev)
  nC <- length(lev)
  nCells <- length(cl_int)

  # Sparse 0/1 indicator (n_cells x n_clusters); right-multiply aggregates
  # sc$toc's columns by cluster in one shot.
  Z <- sparseMatrix(i = seq_len(nCells), j = cl_int, x = 1,
                    dims = c(nCells, nC),
                    dimnames = list(cn, lev))

  tmp <- sc
  tmp$toc <- sc$toc %*% Z
  if (!is(tmp$toc, "CsparseMatrix"))
    tmp$toc <- as(tmp$toc, "CsparseMatrix")

  nUMIs_cell <- sc$metaData$nUMIs
  rho_cell   <- sc$metaData$rho
  # tapply over integer IDs returns values in sorted-id order = lev order.
  nUMIs_clust <- as.numeric(tapply(nUMIs_cell, cl_int, sum))
  rho_w_sum   <- as.numeric(tapply(rho_cell * nUMIs_cell, cl_int, sum))
  rho_clust   <- rho_w_sum / nUMIs_clust

  tmp$metaData <- data.frame(nUMIs = nUMIs_clust, rho = rho_clust,
                             row.names = lev)

  # Inline the inner adjustCounts(tmp, clusters=FALSE) + `out <- tmp$toc - out`:
  # compute the per-cluster alloc() directly on a dense view of tmp$toc.
  if (method == "subtraction") {
    expSoupCnts <- tmp$metaData$nUMIs * tmp$metaData$rho
    soupFrac    <- tmp$soupProfile$est
    tmp_toc_dense <- as.matrix(tmp$toc)
    alloc_results <- matrix(0, nrow = nrow(tmp_toc_dense),
                            ncol = ncol(tmp_toc_dense))
    for (k in seq_len(ncol(tmp_toc_dense))) {
      alloc_results[, k] <- alloc(expSoupCnts[k],
                                  tmp_toc_dense[, k], soupFrac)
    }
    out <- Matrix(alloc_results, sparse = TRUE)
    dimnames(out) <- dimnames(tmp$toc)
    rm(tmp_toc_dense, alloc_results)
  } else {
    # Non-default methods (multinomial / soupOnly) still go via upstream.
    out <- .upstream_adjustCounts(tmp, clusters = FALSE, method = method,
                                  roundToInt = FALSE, verbose = verbose,
                                  tol = tol, pCut = pCut)
    out <- tmp$toc - out
  }
  out <- expandClusters(out, sc$toc, clusters,
                        sc$metaData$nUMIs * sc$metaData$rho,
                        verbose = verbose, ...)
  # expandClusters returns a dgCMatrix that shares sc$toc's @i / @p, so
  # `sc$toc - out` is a direct @x subtraction. Fall back to operator
  # arithmetic if the structure differs.
  if (is(out, "CsparseMatrix") && length(out@i) == length(sc$toc@i) &&
      length(out@p) == length(sc$toc@p)) {
    res <- methods::new("dgCMatrix")
    res@i <- sc$toc@i
    res@p <- sc$toc@p
    res@x <- sc$toc@x - out@x
    res@Dim <- sc$toc@Dim
    res@Dimnames <- sc$toc@Dimnames
    out <- res
  } else {
    out <- sc$toc - out
  }

  if (roundToInt) {
    if (verbose > 1) message("Rounding to integers.")
    out@x <- floor(out@x) + rbinom(length(out@x), 1, out@x - floor(out@x))
  }
  out
}

# ---------------------------------------------------------------------------
# expandClusters
# ---------------------------------------------------------------------------
# Coordinate (i, j, x) form: per-(gene, cluster) classification in one C++
# pass; alloc() only for (gene, cluster) groups where the proportional
# split would exceed a cell's count.

expandClusters <- function(clustSoupCnts, cellObsCnts, clusters,
                           cellWeights, verbose = 1) {
  if (verbose > 0)
    message(sprintf("Expanding counts from %d clusters to %d cells.",
                    ncol(clustSoupCnts), ncol(cellObsCnts)))

  ccNames   <- colnames(clustSoupCnts)
  cellNames <- colnames(cellObsCnts)
  nC        <- length(ccNames)
  nG        <- nrow(cellObsCnts)
  nCells    <- length(cellNames)

  # Inputs this implementation was not built for: cellObsCnts that is not a
  # dgCMatrix, and clusters not named in the column order of cellObsCnts
  # (upstream assigns cells to clusters by position, this code by name).
  if (!is(cellObsCnts, "dgCMatrix") ||
      is.null(cellNames) || !identical(names(clusters), cellNames))
    return(.upstream_expandClusters(clustSoupCnts, cellObsCnts, clusters,
                                    cellWeights, verbose = 0))

  clust_per_cell <- match(clusters[cellNames], ccNames)
  if (anyNA(clust_per_cell))
    stop("Some cells map to clusters absent from clustSoupCnts.")

  # Per-cell normalized weight: ws[c] / sum(ws over cells in c's cluster).
  ws_sum_by_cluster <- as.numeric(tapply(cellWeights, clust_per_cell, sum))
  ws_norm <- cellWeights / ws_sum_by_cluster[clust_per_cell]

  # Input this implementation was not built for: weights that do not
  # normalise (a cluster whose weights sum to 0, or non-finite weights).
  # Upstream stops with an error there; use it as is.
  if (!all(is.finite(ws_norm)))
    return(.upstream_expandClusters(clustSoupCnts, cellObsCnts, clusters,
                                    cellWeights, verbose = 0))

  nSoup_mat <- if (is.matrix(clustSoupCnts)) clustSoupCnts
               else as.matrix(clustSoupCnts)

  {
    # One Rcpp call does: rs + ws_per_gk accumulation, classification,
    # violator marking, alloc_idx collection.
    core <- fast_expand_core(cellObsCnts@i, cellObsCnts@p, cellObsCnts@x,
                             nG, clust_per_cell, nC, ws_norm, nSoup_mat)
    out_x <- core$out_x
    alloc_idx <- core$alloc_idx
    s_gi <- core$alloc_gi
    s_gj_full <- core$alloc_gj
    rm(core)
    if (length(alloc_idx) > 0L) {
      s_gk  <- clust_per_cell[s_gj_full]
      s_gx  <- cellObsCnts@x[alloc_idx]
      s_ww  <- ws_norm[s_gj_full]
      lin_s <- s_gi + nG * (s_gk - 1L)
      s_ns  <- nSoup_mat[lin_s]
      rm(lin_s)
      grp_key <- (s_gi - 1L) * nC + s_gk
      ord     <- order(grp_key)
      grp_s   <- grp_key[ord]
      s_gx_o  <- s_gx[ord]
      s_ww_o  <- s_ww[ord]
      s_ns_o  <- s_ns[ord]
      n_s     <- length(grp_s)
      breaks  <- if (n_s == 1L) integer(0) else which(grp_s[-1L] != grp_s[-n_s])
      starts  <- c(1L, breaks + 1L)
      ends    <- c(breaks, n_s)
      out_local <- numeric(n_s)
      for (g in seq_along(starts)) {
        rng <- starts[g]:ends[g]
        out_local[rng] <- alloc(s_ns_o[starts[g]],
                                s_gx_o[rng], s_ww_o[rng])
      }
      out_x[alloc_idx[ord]] <- out_local
    }
  }

  # Reuse cellObsCnts's CSC @i / @p directly; out_x is aligned with
  # cellObsCnts@x position-by-position.
  res <- methods::new("dgCMatrix")
  res@i <- cellObsCnts@i
  res@p <- cellObsCnts@p
  res@x <- out_x
  res@Dim <- cellObsCnts@Dim
  res@Dimnames <- cellObsCnts@Dimnames
  res
}

# ---------------------------------------------------------------------------
# quickMarkers
# ---------------------------------------------------------------------------
# (1) per-cluster nObs by one dense C++ aggregation instead of
# split(factor(rownames)) -> sapply(table); (2) sndBest / sndBestName by a
# single top-1/top-2 pass via max.col(., "first") instead of per-cluster
# apply(tf[,-e], 1, max/which.max).

quickMarkers <- function(toc, clusters, N = 10, FDR = 0.01, expressCut = 0.9) {
  toc <- as(as(as(toc, "dMatrix"), "generalMatrix"), "TsparseMatrix")
  nCells <- ncol(toc)
  nGenes <- nrow(toc)

  w  <- which(toc@x > expressCut)
  gi <- toc@i[w] + 1L
  gj <- toc@j[w] + 1L

  # In autoEstCont's call site `clusters` is positional (length nCells),
  # NOT named-keyed by colnames(toc) like adjustCounts' clusters arg.
  cl_per_cell <- if (length(names(clusters)) == ncol(toc) &&
                     all(colnames(toc) %in% names(clusters)))
                   clusters[colnames(toc)]
                 else clusters
  cl_lev <- sort(unique(cl_per_cell))   # match split.default factor-level order
  cl_int <- match(cl_per_cell, cl_lev)
  nC     <- length(cl_lev)

  # nObs[g, k] = #cells in cluster k where toc[g, .] > expressCut.
  tab_j <- tabulate(gj, nCells)
  bin_p <- c(0L, as.integer(cumsum(tab_j)))
  rm(tab_j)
  nObs <- cell_cluster_agg_dense(as.integer(gi - 1L), bin_p,
                                 rep(1.0, length(gi)),
                                 nGenes, cl_int, nC)
  rownames(nObs) <- rownames(toc)
  colnames(nObs) <- cl_lev

  clCnts     <- table(clusters)
  clCnts_vec <- as.integer(clCnts[colnames(nObs)])

  nTot <- rowSums(nObs)
  tf   <- t(t(nObs) / clCnts_vec)
  ntf  <- t(t(nTot - nObs) / (nCells - clCnts_vec))
  idf  <- log(nCells / nTot)
  score <- tf * idf

  qvals <- lapply(seq_len(ncol(nObs)), function(e) {
    p.adjust(phyper(nObs[, e] - 1, nTot, nCells - nTot,
                    clCnts_vec[e], lower.tail = FALSE),
             method = "BH")
  })
  qvals <- do.call(cbind, qvals)
  colnames(qvals) <- colnames(nObs)

  # Vectorized sndBest / sndBestName via top-1 / top-2 of each row of tf.
  rows     <- seq_len(nrow(tf))
  top1_idx <- max.col(tf, ties.method = "first")
  top1_val <- tf[cbind(rows, top1_idx)]
  tf_mask  <- tf
  tf_mask[cbind(rows, top1_idx)] <- -Inf
  top2_idx <- max.col(tf_mask, ties.method = "first")
  top2_val <- tf_mask[cbind(rows, top2_idx)]
  rm(tf_mask)

  sndBest <- matrix(top1_val, nrow = nrow(tf), ncol = ncol(tf))
  sndBest[cbind(rows, top1_idx)] <- top2_val

  cn_tf <- colnames(tf)
  sndBestName <- matrix(cn_tf[top1_idx], nrow = nrow(tf), ncol = ncol(tf))
  sndBestName[cbind(rows, top1_idx)] <- cn_tf[top2_idx]
  rownames(sndBestName) <- rownames(tf)
  colnames(sndBestName) <- cn_tf

  w_list <- lapply(seq_len(ncol(nObs)), function(e) {
    o <- order(score[, e], decreasing = TRUE)
    if (sum(qvals[, e] < FDR) >= N) o[seq(N)]
    else o[qvals[o, e] < FDR]
  })
  ww <- cbind(unlist(w_list, use.names = FALSE),
              rep(seq_len(ncol(nObs)), lengths(w_list)))

  data.frame(
    gene = rownames(nObs)[ww[, 1]],
    cluster = colnames(nObs)[ww[, 2]],
    geneFrequency = tf[ww],
    geneFrequencyOutsideCluster = ntf[ww],
    geneFrequencySecondBest = sndBest[ww],
    geneFrequencyGlobal = nTot[ww[, 1]] / nCells,
    secondBestClusterName = sndBestName[ww],
    tfidf = score[ww],
    idf = idf[ww[, 1]],
    qval = qvals[ww],
    stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------------------
# estimateNonExpressingCells
# ---------------------------------------------------------------------------
# Single-gene-set path (autoEstCont's call site is always single-gene):
# skips the per-set colSums collapse and replaces the per-cluster
# apply(mat[,e], 1, min) with a matmul count test. Multi-gene sets use the
# upstream function.

estimateNonExpressingCells <- function(sc, nonExpressedGeneList,
                                       clusters = NULL,
                                       maximumContamination = 1.0,
                                       FDR = 0.05) {
  if (!is(sc, "SoupChannel"))
    stop("sc is not a valid SoupChannel object")
  if (is.null(clusters)) {
    if ("clusters" %in% colnames(sc$metaData))
      clusters <- setNames(as.character(sc$metaData$clusters),
                           rownames(sc$metaData))
  }
  if (is.null(clusters) || (length(clusters) == 1 && clusters == FALSE)) {
    message("No clusters found or supplied, using every cell as its own cluster.")
    clusters <- setNames(rownames(sc$metaData), rownames(sc$metaData))
  }
  if (!all(colnames(sc$toc) %in% names(clusters)))
    stop("Invalid cluster specification.  clusters must be a named vector with all column names in the table of counts appearing.")
  if (!is.list(nonExpressedGeneList))
    stop("nonExpressedGeneList must be a list of sets of genes.  e.g. list(HB = c('HBB','HBA2'))")

  set_sizes <- lengths(nonExpressedGeneList)
  if (!all(set_sizes == 1L))
    return(.upstream_estimateNonExpressingCells(sc, nonExpressedGeneList,
                                                clusters = clusters,
                                                maximumContamination = maximumContamination,
                                                FDR = FDR))

  tgtGns      <- unique(unlist(nonExpressedGeneList))
  set_names   <- names(nonExpressedGeneList)
  if (is.null(set_names)) set_names <- vapply(nonExpressedGeneList,
                                              function(e) e[1], character(1))
  gene_per_set <- vapply(nonExpressedGeneList, function(e) e[1], character(1))

  dat <- sc$toc[tgtGns, , drop = FALSE]
  cnts <- as.matrix(dat[gene_per_set, , drop = FALSE])
  rownames(cnts) <- set_names

  exp <- outer(sc$soupProfile[tgtGns, "est"],
               sc$metaData$nUMIs * maximumContamination)
  rownames(exp) <- tgtGns
  colnames(exp) <- rownames(sc$metaData)
  exp <- exp[gene_per_set, , drop = FALSE]
  rownames(exp) <- set_names

  clustExp <- ppois(cnts - 1, exp, lower.tail = FALSE)
  clustExp <- fast_p_adjust_BH_matrix(clustExp)
  rownames(clustExp) <- set_names
  colnames(clustExp) <- colnames(cnts)

  cl_per_cell_in_toc <- clusters[colnames(sc$toc)]
  cl_lev   <- sort(unique(cl_per_cell_in_toc))
  cl_int   <- match(cl_per_cell_in_toc, cl_lev)
  nC       <- length(cl_lev)
  nCells_toc <- length(cl_int)
  Z <- sparseMatrix(i = seq_len(nCells_toc), j = cl_int, x = 1,
                    dims = c(nCells_toc, nC),
                    dimnames = list(colnames(sc$toc), cl_lev))

  binarized <- 1 * (clustExp >= FDR)
  count_per_gk  <- as.matrix(binarized %*% Z)
  cluster_sizes <- as.numeric(tabulate(cl_int, nC))
  flag <- count_per_gk == matrix(cluster_sizes,
                                 nrow = nrow(count_per_gk),
                                 ncol = nC, byrow = TRUE)
  rownames(flag) <- set_names
  colnames(flag) <- cl_lev

  match_idx <- match(clusters, cl_lev)
  out <- t(flag)[match_idx, , drop = FALSE]
  rownames(out) <- names(clusters)

  if (sum(out) == 0)
    warning("No non-expressing cells identified.  Consider setting clusters=FALSE, increasing maximumContamination and/or FDR")
  if (sum(out) > 0 && sum(out) < 100)
    warning("Fewer than 100 non-expressing cells identified.  The estimation of the contamination fraction may be inaccurate.  Consider setting clusters=FALSE, increasing maximumContamination and/or FDR")

  out
}

# ---------------------------------------------------------------------------
# autoEstCont
# ---------------------------------------------------------------------------
# Full-body replacement with three vectorizations: (A) cluster aggregation
# by one C++ pass; (B) confidence intervals by one vectorized qgamma();
# (C) the 1001-point posterior as one dgamma matrix + colMeans. Everything
# else as upstream.

autoEstCont <- function(sc, topMarkers = NULL, tfidfMin = 1.0,
                        soupQuantile = 0.90, maxMarkers = 100,
                        contaminationRange = c(0.01, 0.8),
                        rhoMaxFDR = 0.2, priorRho = 0.05,
                        priorRhoStdDev = 0.10, doPlot = TRUE,
                        forceAccept = FALSE, verbose = TRUE) {
  if (!"clusters" %in% colnames(sc$metaData))
    stop("Clustering information must be supplied, run setClusters first.")

  # --- (A): cluster aggregation; kept dense as upstream -------------------
  cn  <- colnames(sc$toc)
  cl  <- as.character(sc$metaData[cn, "clusters"])
  lev <- sort(unique(cl))
  cl_int <- match(cl, lev)
  nC <- length(lev)
  nG_toc <- nrow(sc$toc)
  if (is(sc$toc, "CsparseMatrix")) {
    tmp_dense <- cell_cluster_agg_dense(sc$toc@i, sc$toc@p, sc$toc@x,
                                        nG_toc, cl_int, nC)
    rownames(tmp_dense) <- rownames(sc$toc)
    colnames(tmp_dense) <- lev
  } else {
    Z <- sparseMatrix(i = seq_along(cl_int), j = cl_int, x = 1,
                      dims = c(length(cl_int), nC),
                      dimnames = list(cn, lev))
    tmp_dense <- as.matrix(sc$toc %*% Z)
  }
  ssc <- sc
  ssc$toc <- tmp_dense
  ssc$metaData <- data.frame(nUMIs = colSums(tmp_dense),
                             row.names = colnames(tmp_dense))

  # Get best markers
  soupProf <- ssc$soupProfile[order(ssc$soupProfile$est, decreasing = TRUE), ]
  soupMin  <- quantile(soupProf$est, soupQuantile)
  if (is.null(topMarkers)) {
    mrks <- quickMarkers(sc$toc, sc$metaData$clusters, N = Inf)
    mrks <- mrks[order(mrks$gene, -mrks$tfidf), ]
    mrks <- mrks[!duplicated(mrks$gene), ]
    mrks <- mrks[order(-mrks$tfidf), ]
    mrks <- mrks[mrks$tfidf > tfidfMin, ]
  } else {
    mrks <- topMarkers
  }
  tgts     <- rownames(soupProf)[soupProf$est > soupMin]
  filtPass <- mrks[mrks$gene %in% tgts, ]
  tgts     <- head(filtPass$gene, n = maxMarkers)
  if (verbose)
    message(sprintf("%d genes passed tf-idf cut-off and %d soup quantile filter.  Taking the top %d.",
                    nrow(mrks), nrow(filtPass), length(tgts)))
  if (length(tgts) == 0)
    stop("No plausible marker genes found.  Is the channel low complexity (see help)?  If not, reduce tfidfMin or soupQuantile")
  if (length(tgts) < 10)
    warning("Fewer than 10 marker genes found.  Is this channel low complexity (see help)?  If not, consider reducing tfidfMin or soupQuantile")

  tmpl <- as.list(tgts); names(tmpl) <- tgts
  ute <- estimateNonExpressingCells(sc, tmpl,
                                    maximumContamination = max(contaminationRange),
                                    FDR = rhoMaxFDR)
  m <- rownames(sc$metaData)[match(rownames(ssc$metaData), sc$metaData$clusters)]
  ute <- t(ute[m, , drop = FALSE])
  colnames(ute) <- rownames(ssc$metaData)

  expCnts <- outer(ssc$soupProfile$est, ssc$metaData$nUMIs)
  rownames(expCnts) <- rownames(ssc$soupProfile)
  colnames(expCnts) <- rownames(ssc$metaData)
  expCnts <- expCnts[tgts, , drop = FALSE]
  obsCnts <- ssc$toc[tgts, , drop = FALSE]

  pp <- ppois(obsCnts, expCnts * max(contaminationRange), lower.tail = TRUE)
  qq <- p.adjust(pp, method = "BH")
  qq <- matrix(qq, nrow = nrow(pp), ncol = ncol(pp), dimnames = dimnames(pp))
  rhos <- obsCnts / expCnts
  rhoIdx <- t(apply(rhos, 1, function(e) order(order(e))))

  dd <- data.frame(
    gene = rep(rownames(ute), ncol(ute)),
    passNonExp = as.vector(ute),
    rhoEst = as.vector(rhos),
    rhoIdx = as.vector(rhoIdx),
    obsCnt = as.vector(obsCnts),
    expCnt = as.vector(expCnts),
    isExpressedFDR = as.vector(qq)
  )
  dd$geneIdx <- match(dd$gene, mrks$gene)
  dd$tfidf   <- mrks$tfidf[dd$geneIdx]
  dd$soupIdx <- match(dd$gene, rownames(soupProf))
  dd$soupExp <- soupProf$est[dd$soupIdx]
  dd$useEst  <- dd$passNonExp
  if (sum(dd$useEst) < 10)
    warning("Fewer than 10 independent estimates, rho estimation is likely to be unstable.  Consider reducing tfidfMin or increasing SoupMin.")
  if (verbose)
    message(sprintf("Using %d independent estimates of rho.", sum(dd$useEst)))

  alpha <- (1 - 0.95) / 2
  # --- (B): vectorized qgamma confidence intervals -----------------------
  dd$rhoHigh <- qgamma(1 - alpha, dd$obsCnt + 1) / dd$expCnt
  rhoLow_raw <- ifelse(dd$obsCnt == 0, 0, qgamma(alpha, dd$obsCnt))
  dd$rhoLow  <- rhoLow_raw / dd$expCnt

  rhoProbes <- seq(0, 1, 0.001)
  v2 <- (priorRhoStdDev / priorRho) ** 2
  k <- 1 + v2 ** -2 / 2 * (1 + sqrt(1 + 4 * v2))
  theta <- priorRho / (k - 1)

  # --- (C): vectorized 1001-point dgamma posterior -----------------------
  use_idx  <- which(dd$useEst)
  n_used   <- length(use_idx)
  if (n_used > 0L) {
    shape_v <- k + dd$obsCnt[use_idx]
    scale_v <- theta / (1 + theta * dd$expCnt[use_idx])
    x_mat   <- matrix(rhoProbes, nrow = n_used, ncol = length(rhoProbes),
                      byrow = TRUE)
    dens    <- dgamma(x_mat, shape_v, scale = scale_v)
    tmp     <- colMeans(dens)
  } else {
    tmp <- rep(NaN, length(rhoProbes))
  }

  xx <- dgamma(rhoProbes, k, scale = theta)
  w <- which(rhoProbes >= contaminationRange[1] & rhoProbes <= contaminationRange[2])
  rhoEst  <- (rhoProbes[w])[which.max(tmp[w])]
  rhoFWHM <- range((rhoProbes[w])[which(tmp[w] >= (max(tmp[w]) / 2))])
  contEst <- rhoEst
  if (verbose)
    message(sprintf("Estimated global rho of %.2f", rhoEst))

  if (doPlot) {
    plot(rhoProbes, tmp, "l",
         xlim = c(0, 1), ylim = c(0, max(c(xx, tmp))),
         frame.plot = FALSE,
         xlab = "Contamination Fraction", ylab = "Probability Density")
    lines(rhoProbes, xx, lty = 2)
    abline(v = rhoProbes[which.max(tmp)], col = "red")
    legend(x = "topright",
           legend = c(sprintf("prior rho %g(+/-%g)", priorRho, priorRhoStdDev),
                      sprintf("post rho %g(%g,%g)", rhoEst, rhoFWHM[1], rhoFWHM[2]),
                      "rho max"),
           lty = c(2, 1, 1), col = c("black", "black", "red"), bty = "n")
  }

  sc$fit <- list(dd = dd, priorRho = priorRho, priorRhoStdDev = priorRhoStdDev,
                 posterior = tmp, rhoEst = rhoEst, rhoFWHM = rhoFWHM,
                 markersUsed = mrks)
  sc <- setContaminationFraction(sc, contEst, forceAccept = forceAccept)
  sc
}

#' @useDynLib SoupX, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL
