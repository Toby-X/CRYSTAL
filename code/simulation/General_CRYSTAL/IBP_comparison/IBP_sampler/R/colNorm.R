## R wrapper to the Rcpp/GSL colNorm implementation.
## Copyright (C) 2010 Dirk Eddelbuettel and Romain Francois.
## This file is part of RcppGSL and is distributed under the GNU General Public
## License, version 2 or later, without any warranty of merchantability or
## fitness for a particular purpose. See <https://www.gnu.org/licenses/>.

## old call now shadowed by auto-generated colNorm() in RcppExports.R
colNorm_old <- function(M) {
  stopifnot(is.matrix(M))
  res <- .Call("colNorm_old", M, package = "RcppGSLExample")
}
