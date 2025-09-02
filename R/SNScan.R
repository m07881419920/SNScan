
#' Pre-standardize each column with local scale
#'
#' Rolling SD or MAD standardisation with mirror padding.
#'
#' @param Data data.frame; first column is time (Date/character/posix), others are numeric series.
#' @param w integer. Half-window size; window length is \code{2w+1}.
#' @param method "sd" or "mad".
#' @param eps numeric. Floor to avoid division by zero.
#' @return A data.frame with the same columns as \code{Data}, pre-standardised (first column unchanged).
#' @importFrom stats sd median
#' @export

#core aggregation algorithm----
pre_standardise <- function(Data, w = 15, method = c("sd", "mad"), eps = 1e-8) {
  stopifnot(is.data.frame(Data), ncol(Data) >= 2, w >= 0)
  method <- match.arg(method)

  # 时间列与数据矩阵
  time_col_name <- colnames(Data)[1]
  time_idx <- Data[[1]]
  X <- as.matrix(Data[, -1, drop = FALSE])
  n <- nrow(X)
  d <- ncol(X)

  # 反射索引（mirror padding），period = 2n-2（经典“reflect”）
  reflect_idx <- function(idx, n) {
    if (n <= 1) return(rep(1L, length(idx)))
    p <- 2L * n - 2L
    r <- ((idx - 1L) %% p) + 1L
    out <- ifelse(r <= n, r, 2L * n - r)
    as.integer(out)
  }

  # 单点滚动尺度（窗口固定长度 2w+1，经镜像反射）
  point_scale <- function(vec, i) {
    id <- i + (-w:w)
    seg <- vec[reflect_idx(id, n)]
    if (method == "sd") {
      s <- stats::sd(seg)
    } else { # method == "mad"
      m <- stats::median(seg)
      s <- stats::median(abs(seg - m)) / 0.6745
    }
    if (!is.finite(s) || is.na(s) || s < eps) s <- eps
    s
  }

  # 为每一列生成 n 长度的滚动尺度
  scale_mat <- matrix(NA_real_, n, d)
  for (j in seq_len(d)) {
    v <- X[, j]
    for (i in seq_len(n)) {
      scale_mat[i, j] <- point_scale(v, i)
    }
  }

  # 预标准化
  X_std <- X / scale_mat

  # 输出：保留原时间列名与变量名
  out <- data.frame(X_std, check.names = FALSE)
  out <- cbind(stats::setNames(data.frame(time_idx), time_col_name), out)
  colnames(out)[-1] <- colnames(Data)[-1]
  out
}


#' All (self-normalised) scan scores for a univariate series
#'
#' @param x numeric vector.
#' @param SN logical. TRUE = self-normalised; FALSE = length-normalised.
#' @param min_len,max_len integers. Window-length bounds.
#' @return T x T upper-triangular matrix of scan statistics.
#' @export
all_SN_scans <- function(x, SN=TRUE, min_len = 10, max_len = length(x)) {
  x <- as.numeric(x)
  T <- length(x)
  x_cumsum <- c(0, cumsum(x))
  x2_cumsum <- c(0, cumsum(x^2))
  SN_scans <- matrix(0, T, T)

  if(SN==TRUE){
    for (i in 1:T) {
      for (j in i:T) {
        len <- j - i + 1
        if (len > max_len) break  #max windowsize; baseline version will be too large without this limit
        if (len < min_len) next

        sum_x <- x_cumsum[j + 1] - x_cumsum[i]
        sum_x2 <- x2_cumsum[j + 1] - x2_cumsum[i]
        denom <- sqrt(sum_x2)
        SN_scans[i, j] <- ifelse(denom == 0, 0, sum_x / denom)
      }
    }
  }
  else{
    for (i in 1:T) {
      for (j in i:T) {
        len <- j - i + 1
        if (len > max_len) break
        if (len < min_len) next
        sum_x <- x_cumsum[j + 1] - x_cumsum[i]
        SN_scans[i, j] <- sum_x/sqrt(len)
      }
    }
  }

  return(SN_scans)
}

#' Detect top epidemic mean-change intervals via aggregated SN scans
#'
#' Aggregates per-series scan matrices (L1/L2/L∞) and greedily extracts the top
#' non-overlapping intervals for each aggregation.
#'
#' For each series (column) in \code{Data}, \code{\link{all_SN_scans}} is computed
#' (self-normalised if \code{SN = TRUE}, otherwise length-normalised). Entries with
#' absolute value \code{<= sparse_thresh} are set to 0, then matrices are aggregated
#' across series using L1 (sum of abs), L2 (sum of squares) and L∞ (elementwise max of abs).
#' For each aggregated matrix we repeatedly: pick the global maximum (s, e), record it,
#' and zero out all windows that overlap (s, e), up to \code{Layers} times.
#'
#' @param Data A data.frame with the first column as the time index
#'   (Date/POSIXct/character/numeric) and remaining columns numeric series (T × d).
#' @param SN Logical; use self-normalised scans if \code{TRUE}.
#' @param Layers Integer; number of non-overlapping intervals to extract per aggregation.
#' @param sparse_thresh Numeric; per-series scans with \code{|value| <=} this threshold
#'   are zeroed before aggregation.
#' @param min_len,max_len Integers; window-length bounds passed to \code{all_SN_scans()}.
#'
#' @return A named list with three data frames:
#' \itemize{
#'   \item \code{max_agg_L1}
#'   \item \code{max_agg_L2}
#'   \item \code{max_agg_infty}
#' }
#' Each data frame has columns \code{statistic}, \code{start}, \code{end};
#' \code{start}/\code{end} keep the same class as the first column of \code{Data}.
#'
#' @seealso \code{\link{all_SN_scans}}, \code{\link{pre_standardise}}
#'
#' @examples
#' set.seed(1)
#' T <- 120; d <- 5
#' X <- matrix(rnorm(T*d), T, d)
#' dat <- data.frame(Time = seq_len(T), X)
#' res <- SNS_detection(dat, SN = TRUE, Layers = 3,
#'                      sparse_thresh = 0, min_len = 5, max_len = 40)
#' head(res$max_agg_L2)
#'
#' @export

SNS_detection <- function(Data, SN=TRUE, Layers=6, sparse_thresh=2, min_len=10, max_len=1000){

  results <- list()

  dates<-Data[,1]
  Data_mat<-Data[,-1]
  tickers<-colnames(Data_mat)
  Data_mat<-as.matrix(Data_mat)

  T <- nrow(Data_mat)
  d<-ncol(Data_mat)

  all_agg_L1 <- matrix(0,T,T)
  all_agg_L2 <- matrix(0,T,T)
  all_agg_infty <- matrix(0,T,T)

  for (p in 1:d) {
    SN_scans <- all_SN_scans(Data_mat[, p], SN=SN, min_len=min_len, max_len=max_len)
    SN_scans[abs(SN_scans) <= sparse_thresh] <- 0
    all_agg_L1 <- all_agg_L1 + abs(SN_scans)
    all_agg_L2 <- all_agg_L2 + SN_scans^2
    all_agg_infty <- pmax(abs(all_agg_infty),abs(SN_scans))
    putils::printPercentage(p,d)
  }

  agg_matrices <- list(
    max_agg_L1 = all_agg_L1,
    max_agg_L2 = all_agg_L2,
    max_agg_infty = all_agg_infty
  )

  #why are those threshold too high? maybe

  for(name in names(agg_matrices)){
    df <- data.frame(
      statistic = numeric(0),
      start = dates[0],
      end   = dates[0]
    )
    mat <- agg_matrices[[name]]
    max_scan <- max(abs(mat), na.rm = TRUE)
    print(max_scan)
    N <- 0
    for (k in 1:Layers){
      N=N+1
      print(N)
      max_index <- arrayInd(which.max(abs(mat)), dim(mat))

      df <- rbind(df, data.frame(
        statistic = max_scan,
        start = dates[max_index[1]],
        end = dates[max_index[2]]
      ))

      new_idx <- which((row(mat) < max_index[1] & col(mat) < max_index[1]) | (row(mat) > max_index[2] & col(mat) > max_index[2]), arr.ind = TRUE)
      temp_mat <- matrix(0, nrow(mat), ncol(mat))
      temp_mat[new_idx] <- mat[new_idx]
      mat <- temp_mat
      max_scan <- max(abs(mat), na.rm = TRUE)
    }
    results[[name]] <- df
  }

  return(results)
}
