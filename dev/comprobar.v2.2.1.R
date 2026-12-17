# dev/comprobaciones_2.2.1.R (17-12-2026)
# Comprobaciones rápidas de los cambios de fda.usc 2.2.1 (en lugar de testthat).
# Ejecutar con el paquete cargado (devtools::load_all() o library(fda.usc)):
# source("dev/comprobaciones_2.2.1.R")
# Si algo falla, stopifnot() para con error; si llega al final escribe "OK".
# Sustituye a dev/revision-2.2.1.R (se puede borrar).

data(tecator)
ab <- tecator$absorp.fdata
y <- tecator$y$Fat

# fdata2pc con una componente, y ncomp mayor que min(n - 1, J) (avisa y usa ncomp = 4)
pc1 <- fdata2pc(ab, ncomp = 1)
pcmax <- fdata2pc(ab[1:5], ncomp = 10)

# create.pc.basis: la reconstrucción en la escala de los datos
bpc <- create.pc.basis(ab, l = 1:3)
print(range(bpc$fdata.est$data))
print(range(ab$data))

# fregre.pc y fregre.basis con pesos
w <- rep(1:2, length.out = length(y))
f1 <- fregre.pc(ab, y, l = 1:3, weights = w)
f2 <- fregre.basis(ab, y, weights = w)
print(c(f1$sr2, f2$sr2))

# CV.S con respuesta escalar y trim
d <- metric.lp(ab)
S <- S.NW(d, h = quantile(d, 0.1))
print(CV.S(y, S, trim = 0.1))

# is.na.fdata exportada
stopifnot(!any(is.na.fdata(ab[1:3])))

# create.pc.basis, fdata2pls y fregre.pc (antes en dev/revision-2.2.1.R)
set.seed(42)
x <- fdata(matrix(rnorm(200), 20))
y2 <- rnorm(20)
b <- create.pc.basis(x, 1:2, basis = fda::create.bspline.basis(x$rangeval, 5))
d2 <- fdata2pc(x)$d^2
stopifnot(isTRUE(all.equal(b$values, d2)),
          isTRUE(all.equal(b$varprop, d2[1:2] / sum(d2))),
          max(abs(create.pc.basis(x, 1:10)$fdata.est$data - x$data)) < 1e-10,
          identical(suppressWarnings(tryCatch(create.pc.basis(x, 11), error = conditionMessage)),
                    "No principal components remain in l"),
          isTRUE(all.equal(fdata2pls(x$data, y2, ncomp = 1)$coefs, fdata2pls(x, y2, ncomp = 1)$coefs)))
m <- fregre.pc(x, y2, l = 1:2, weights = 1:20)
stopifnot(max(abs(predict(m, x) - m$fitted.values)) < 1e-10,
          max(abs(m$H %*% y2 - m$fitted.values)) < 1e-10,
          is.finite(fregre.pc(x, y2, 1:2, lambda = 1)$sr2))

# fdata.bootstrap: con set.seed() da las mismas réplicas que la versión anterior
# (valores obtenidos con la versión del commit de Luis, que genera igual que 2.2.0)
set.seed(1)
r0 <- fdata.bootstrap(ab, nb = 50)
set.seed(1)
r1 <- fdata.bootstrap(ab, nb = 50, smo = 0.05)
set.seed(1)
varX <- var(ab$data) * 0.05
old <- t(sapply(1:50, function(i) {
  bm <- ab[sample(1:nrow(ab), size = nrow(ab), replace = TRUE), ]
  bm$data <- bm$data + MASS::mvrnorm(n = nrow(ab), rep(0, ncol(ab)), varX)
  func.mean(bm)$data
}))
stopifnot(max(abs(r1$resample$data - old)) < 1e-10)
# par.metric y cuantil con nb pequeño (antes daba -Inf)
r2 <- fdata.bootstrap(ab, statistic = func.trim.FM, nb = 20,
                      par.metric = list(metric = semimetric.deriv, nderiv = 2))
stopifnot(is.finite(fdata.bootstrap(ab, nb = 5, alpha = 0.9)$dband))

cat("Comprobaciones 2.2.1: OK\n")
