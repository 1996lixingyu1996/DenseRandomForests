rfsrc.news <- function(...) {
  newsfile <- file.path(system.file(package="denseRFSRC"), "NEWS")
  file.show(newsfile)
}
