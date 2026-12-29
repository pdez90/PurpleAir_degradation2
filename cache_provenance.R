# Cache reuse requires matching code, input metadata, runtime and analysis settings.
# Large inputs use size/mtime (not a content checksum); do not preserve timestamps
# when replacing data. Legacy caches without a signature are rebuilt.
cache_signature <- function(inputs, scripts) {
  paths <- normalizePath(inputs, mustWork = FALSE)
  info <- file.info(paths)
  list(inputs = data.frame(path = paths, size = info$size, mtime = as.numeric(info$mtime)),
       code = tools::md5sum(c(scripts, "cache_provenance.R")),
       settings = Sys.getenv(c("PA_FLAG_RULE", "PA_FAULT_HOURS")),
       R = R.version.string, data_table = as.character(utils::packageVersion("data.table")))
}
cache_matches <- function(path, signature) {
  meta <- paste0(path, ".signature.rds")
  file.exists(path) && file.exists(meta) &&
    isTRUE(tryCatch(identical(readRDS(meta), signature), error = function(e) FALSE))
}
write_cache_signature <- function(path, signature) saveRDS(signature, paste0(path, ".signature.rds"))
