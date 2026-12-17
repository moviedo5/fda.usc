#' @title Bootstrap samples of a functional statistic
#'
#' @description Provides bootstrap samples for functional data.
#'
#' @param fdataobj \code{fdata} class object.
#' @param statistic Sample statistic. It must be a function that returns an
#' object of class \code{fdata}. By default, it uses sample mean
#' \code{\link{func.mean}}.  See \code{\link{Descriptive}} for other
#' statistics.
#' @param alpha Significance value.
#' @param nb Number of bootstrap resamples.
#' @param smo The smoothing parameter for the bootstrap samples as a proportion
#' of the sample variance matrix.
#' @param draw If \code{TRUE}, plot the bootstrap samples and the statistic.
#' @param draw.control List specifying the \code{col}, \code{lty} and
#' \code{lwd} for objects: \code{fdataobj}, \code{statistic} and the bootstrap
#' curves inside the confidence ball (\code{IN}).
#' @param \dots Further arguments passed to \code{statistic} (not to the metric,
#' see \code{par.metric}).
#' @param par.metric List of arguments for the metric used to compute the
#' distances between the bootstrap replicates and the statistic. The
#' component \code{metric} sets the metric function (by default
#' \code{\link{metric.lp}}) and the remaining components are passed to it,
#' e.g. \code{par.metric = list(lp = 1)} or
#' \code{par.metric = list(metric = semimetric.deriv, nderiv = 1)}.
#'
#' @details The \code{\link{fdata.bootstrap}} computes a confidence ball using bootstrap in
#' the following way:
#' \itemize{
#' \item Let \eqn{X_1(t),\ldots,X_n(t)}{X_1(t),...,X_n(t)} be the original data and
#' \eqn{T=T(X_1(t),\ldots,X_n(t))}{T=T(X_1(t),...,X_n(t))} be the sample statistic.
#'
#' \item Calculate the \code{nb} bootstrap resamples
#' \eqn{\left\{X_{1}^{*}(t),\cdots,X_n^*(t)\right\}}{(X*_1(t),...,X*_n(t))},
#' using the following scheme: \eqn{X_i^*(t)=X_{I_i}(t)+Z_i(t)}{X*_i(t)=X_{I_i}(t)+Z_i(t)},
#' where the indices are sampled uniformly with replacement and each
#' \eqn{Z_i(t)} is independent and normally distributed with mean 0 and covariance matrix
#' \eqn{\gamma\Sigma_x}{\gamma\Sigma_x}, where \eqn{\Sigma_x}{\Sigma_x} is the
#' covariance matrix of \eqn{\left\{X_1(t),\ldots,X_n(t)\right\}}{(X_1(t),...,X_n(t))}
#' and \eqn{\gamma}{\gamma} is the smoothing parameter.
#'
#' \item Let \eqn{T^{*j}=T(X^{*j}_1(t),...,X^{*j}_n(t))}{T^{*j}=T(X^{*j}_1(t),...,X^{*j}_n(t))}
#' be the estimate using the \eqn{j} resample.
#'
#' \item Compute \eqn{d(T,T^{*j})}, \eqn{j=1,\ldots,nb}. Define the bootstrap
#' confidence ball of level \eqn{1-\alpha}{1-\alpha} as \eqn{CB(\alpha)=X\in E}{CB(\alpha)=X \in E}
#' such that \eqn{d(T,X)\leq d_{\alpha}}{d(T,X) \leq d_{\alpha}} being
#' \eqn{d_{\alpha}}{d_{\alpha}} the quantile \eqn{(1-\alpha)}{(1-\alpha)} of the
#' distances between the bootstrap resamples and the sample estimate.
#' }
#'
#' The \code{fdata.bootstrap} function allows us to define a statistic
#' calculated on the \code{nb} resamples, control the degree of smoothing by
#' \code{smo} argument and represent the confidence ball with level
#' \eqn{1-\alpha}{1-\alpha} as those resamples that fulfill the condition of
#' belonging to \eqn{CB(\alpha)}{CB(\alpha)}.  The \code{statistic} used by
#' default is the mean (\code{\link{func.mean}}) but also other depth-based
#' functions can be used (see \code{help(Descriptive)}).
#'
#' The resamples are computed with \code{foreach}, in parallel if a backend is
#' registered (see \code{\link{ops.fda.usc}}). The resample indices and the
#' smoothing noise are drawn in the main process, in the same order as in previous
#' versions, so \code{set.seed()} gives the same resamples as before, also in
#' parallel. If \code{statistic} uses random numbers (e.g. random projection
#' depths), the parallel results depend on the backend.
#'
#' @return
#' \itemize{
#' \item \code{statistic}: \code{fdata} class object with the statistic computed on the original sample.
#' \item \code{dband}: Radius of the confidence ball, given by the ordered distance
#' at position \code{max(1, floor((1 - alpha) * nb))}.
#' \item \code{rep.dist}: Distance from every replicate.
#' \item \code{resample}: \code{fdata} class object with the bootstrap resamples.
#' \item \code{fdataobj}: \code{fdata} class object.
#' }
#' @author Manuel Febrero-Bande, Manuel Oviedo de la Fuente
#' \email{manuel.oviedo@@udc.es}
#' @seealso See Also as \code{\link{Descriptive}}
#'
#' @references Cuevas A., Febrero-Bande, M. and Fraiman, R. (2007).
#' \emph{Robust estimation and classification for functional data via
#' projection-based depth notions.} Computational Statistics 22, 3: 481-496.
#'
#' Cuevas A., Febrero-Bande, M., Fraiman R. 2006.  \emph{On the use of
#' bootstrap for estimating functions with functional data.} Computational
#' Statistics and Data Analysis 51: 1063-1074.
#'
#' Febrero-Bande, M., Oviedo de la Fuente, M. (2012).  \emph{Statistical
#' Computing in Functional Data Analysis: The R Package fda.usc.} Journal of
#' Statistical Software, 51(4), 1-28. \url{https://www.jstatsoft.org/v51/i04/}
#' @keywords datagen
#' @examples
#' \donttest{
#' data(tecator)
#' absorp <- tecator$absorp.fdata
#' # Bootstrap for Trimmed Mean with Fraiman-Muniz depth
#' out.boot <- fdata.bootstrap(absorp, statistic = func.trim.FM, nb = 50,
#'                             draw = TRUE)
#' names(out.boot)
#' # Bootstrap for Median with modal depth
#' control <- list("col" = c("grey", "blue", "cyan"), "lty" = c(2, 1, 1),
#'                 "lwd" = c(1, 3, 1))
#' out.boot <- fdata.bootstrap(absorp, statistic = func.med.mode, nb = 50,
#'                             draw = TRUE, draw.control = control)
#' # Bootstrap for Trimmed Mean with distances based on the second derivative
#' out.boot <- fdata.bootstrap(absorp, statistic = func.trim.FM, nb = 50,
#'                             draw = TRUE,
#'                             par.metric = list(metric = semimetric.deriv,
#'                                               nderiv = 2))
#' }
#' @aliases fdata.bootstrap
#'
#' @export
fdata.bootstrap <- function(fdataobj, statistic = func.mean, alpha = 0.05,
                            nb = 200, smo = 0, draw = FALSE, draw.control = NULL,
                            ...,  par.metric = list()) {
  if (!is.fdata(fdataobj)) fdataobj <- fdata(fdataobj)
  data <- fdataobj[["data"]]
  if (smo > 0) {
    varX <- var(data) * smo
    # (2.2.1) eigen de varX una sola vez; mvrnorm la repetia en cada replica
    eS <- eigen(varX, symmetric = TRUE)
    A <- eS$vectors %*% diag(sqrt(pmax(eS$values, 0)), ncol(data))
  }
  estmues <- statistic(fdataobj, ...)
  nr <- nrow(fdataobj)
  nc <- ncol(fdataobj)
  tt <- fdataobj[["argvals"]]
  rtt <- fdataobj[["rangeval"]]
  names <- fdataobj[["names"]]
  inumgr <- icount(nb)
  # (2.2.1) indices y ruido se generan aqui, en el orden de 2.2.0: con set.seed()
  # salen las mismas replicas que antes, tambien en paralelo
  bdraws <- iterators::iter(function() {
    ind <- sample(1:nr, size = nr, replace = TRUE)
    list(ind = ind, z = if (smo > 0) rnorm(nr * nc))
  })
  estboot <- foreach(i = inumgr, icnt = bdraws, .packages = 'fda.usc', 
                     .inorder = TRUE, .combine = "rbind") %dopar% {
    bmuestra <- fdataobj[icnt$ind, ]
    if (smo > 0) {
      # bmuestra[["data"]] <- bmuestra[["data"]] + mvrnorm(n = nr, rep(0, nc), varX)   # hasta 2.2.0, quitar en 2.2.2
      bmuestra[["data"]] <- bmuestra[["data"]] + t(A %*% t(matrix(icnt$z, nr, nc)))
    }
    stat <- statistic(bmuestra, ...)
    stat[["data"]]
  }
  resample <- fdata(estboot, tt, rtt, names)
  metric <- if (is.null(par.metric$metric)) metric.lp else par.metric$metric
  par.metric$metric <- NULL
  distboot <- do.call(metric, c(list(resample, estmues), par.metric))
  # dist <- max(distboot[rank(distboot) <= floor((1 - alpha) * nb)])   # hasta 2.2.0, quitar en 2.2.2
  # (2.2.1) igual sin empates; con empates en la frontera rank() los dejaba fuera
  dist <- sort(distboot)[max(1, floor((1 - alpha) * nb))]
  if (draw){
    if (is.null(draw.control)) draw.control <- list("col" = c("grey", "blue", "pink"),
                                                    "lty" = c(2, 1, 1), "lwd" = c(1, 2, 1))
    if (is.null(draw.control$lwd)) draw.control$lwd <- c(1, 2, 1)
    if (is.null(draw.control$lty)) draw.control$lty <- c(2, 1, 1)
    if (is.null(draw.control$col)) draw.control$col <- c("grey", "blue", "pink")
    plot(fdataobj, lwd = draw.control$lwd[1], lty = draw.control$lty[1], col = draw.control$col[1])
    lines(resample[distboot <= dist], lwd = draw.control$lwd[3], lty = draw.control$lty[3],
          col = draw.control$col[3])
    lines(estmues, lwd = draw.control$lwd[2], lty = draw.control$lty[2],
          col = draw.control$col[2])
    # legend(x = min(tt), y = 0.99 * max(data), ...   # hasta 2.2.0, quitar en 2.2.2
    legend("topleft",
           legend = c("original curves", estmues$names$main, "bootstrap curves IN"),
           lty = draw.control$lty, lwd = draw.control$lwd, col = draw.control$col,
           cex = 0.9, box.col = 0)
  }
  return(list("statistic" = estmues, "dband" = dist, "rep.dist" = distboot,
              "resample" = resample, fdataobj = fdataobj))
}
