#' @useDynLib DEM, .registration=TRUE

.onUnload <- function (libpath) {
  library.dynam.unload("DEM", libpath)
}
