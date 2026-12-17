# 15-12-2026 (revisado 17-12-2026)
# Flujo de desarrollo y publicación de fda.usc,
# dev/ está en .Rbuildignore, así que no entra en el tar.gz.
#
# Es preciso tener Rtools al tener código C/Fortran (src/):

# 0. DEPENDENCIAS---------------------------
# install.packages(c("devtools", "roxygen2", "pkgdown", "remotes"))
# pkgbuild::check_build_tools(debug = TRUE)

# 1. DOCUMENTACIÓN
devtools::document()
devtools::load_all()

# 2. COMPROBACIONES RÁPIDAS (en lugar de incluirlas en un testthat)
# source("dev/comprobar.v2.2.1.R")

# 3. REVISIONES ADICIONALES  (TILDES, Ñs, BARRAS u otros símbolos no UTF-8)
rd <- list.files("man", pattern = "\\.Rd$", full.names = TRUE)
invisible(lapply(rd, tools::checkRd))
for (f in c("DESCRIPTION", "NEWS.md")) {
  tools::showNonASCIIfile(f)
}

# 4. CONSTRUCCIÓN DEL tar.gz (deja ../fda.usc_2.2.1.tar.gz, el que se instala en el paso 6)
tarball <- devtools::build(".", binary = FALSE)
# # Comprueba que no se han colado ficheros de desarrollo
# x <- untar(tarball, list = TRUE)
# x[grepl("Rproj|/dev/|/docs/|\\.o$|\\.dll$", x)]

# 5. CHECK DEL tar.gz (como CRAN)
devtools::check_built(tarball, cran = TRUE)
# devtools::check_built(tarball, cran = TRUE, remote = TRUE,
#                       incoming = TRUE, error_on = "warning")

# 6. INSTALAR EL tar.gz
# Reiniciar R antes (Ctrl+Shift+F10); si fda.usc sigue cargado no se puede instalar.
# "fda.usc" %in% loadedNamespaces()   # debe dar FALSE
tarball <- normalizePath("../fda.usc_2.2.1.tar.gz")
utils::install.packages(tarball, repos = NULL, type = "source")

# 7. SUBIR A GITHUB
#

# 8. INSTALAR DESDE GITHUB Y COMPROBAR
# remotes::install_github("moviedo5/fda.usc", force = TRUE)
# packageVersion("fda.usc")
# library(fda.usc)
# data(tecator)
# pc1 <- fdata2pc(tecator$absorp.fdata, ncomp = 1)
# is.na.fdata(tecator$absorp.fdata[1:3])

# 9. WEB DEL PAQUETE (pkgdown)
pkgdown::check_pkgdown()
pkgdown::build_site(new_process = TRUE)
# Subir la web (GitHub Pages sirve la carpeta docs/):
# git add docs
# git commit -m "pkgdown site for fda.usc 2.2.1"
# git push
# Comprobar en https://moviedo5.github.io/fda.usc

# 10. WIN Y ENVÍO A CRAN
# devtools::check_win_devel()   # me envian un correo como manteiner
# devtools::submit_cran()
# o subir el tar.gz en https://cran.r-project.org/submit.html
