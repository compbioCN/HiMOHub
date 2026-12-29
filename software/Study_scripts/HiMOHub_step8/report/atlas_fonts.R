# Limit the local Arial search path and font cache to this R session.
font_dir <- Sys.getenv("HIMOHUB_ARIAL_DIR", "")
if (dir.exists(font_dir)) {
  cfg <- tempfile(fileext=".conf")
  writeLines(c("<fontconfig>", "<include>/etc/fonts/fonts.conf</include>",
               paste0("<dir>", normalizePath(font_dir), "</dir>"),
               paste0("<cachedir>", tempdir(), "</cachedir>"), "</fontconfig>"), cfg)
  Sys.setenv(FONTCONFIG_FILE=cfg)
}
arial <- vapply(c("Arial:style=Regular","Arial:style=Bold"),function(pattern)
    system2("fc-match",c("-f",shQuote("%{postscriptname}"),shQuote(pattern)),stdout=TRUE),character(1))
if (!identical(unname(arial),c("ArialMT","Arial-BoldMT")))
    stop("Arial and Arial Bold required. Set HIMOHUB_ARIAL_DIR to a local font folder.")
