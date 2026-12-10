# Shared helpers for analysis/structural_gap. Sourced by the numbered scripts.

find_repo_root <- function(start_dir) {
  dir <- normalizePath(start_dir, winslash = "/", mustWork = TRUE)
  repeat {
    if (dir.exists(file.path(dir, ".git"))) {
      return(dir)
    }
    parent <- dirname(dir)
    if (identical(parent, dir)) {
      stop("Could not find the repository root from ", start_dir)
    }
    dir <- parent
  }
}

file_sha256 <- function(path) {
  con <- file(path, open = "rb")
  on.exit(close(con))
  hex <- as.character(openssl::sha256(con))
  attributes(hex) <- NULL
  hex
}

# Download url into dir/name unless the file is already there.
# Returns one manifest row (file, url, size, sha256, download time).
download_once <- function(url, dir, name = basename(url)) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dir, name)
  if (file.exists(path) && file.size(path) > 0) {
    message("Already there: ", path)
  } else {
    message("Downloading: ", url)
    old <- options(timeout = 3600)
    on.exit(options(old))
    tmp <- paste0(path, ".part")
    download.file(url, tmp, mode = "wb", quiet = TRUE)
    file.rename(tmp, path)
  }
  data.frame(
    file = name,
    url = url,
    size_bytes = file.size(path),
    sha256 = file_sha256(path),
    downloaded_at_utc = format(file.mtime(path), tz = "UTC", usetz = TRUE)
  )
}

# Newest dated folder (YYYYMMDD) under data/raw/<source>/, or the one named
# in the environment variable env_var.
raw_folder <- function(repo, source, env_var) {
  base <- file.path(repo, "data", "raw", source)
  pick <- Sys.getenv(env_var, unset = "")
  if (!nzchar(pick)) {
    dates <- sort(grep("^[0-9]{8}$", list.files(base), value = TRUE))
    if (length(dates) < 1) {
      stop("No dated folder under ", base, ". Run 01_download.R first.")
    }
    pick <- dates[[length(dates)]]
  }
  path <- file.path(base, pick)
  if (!dir.exists(path)) stop("Missing folder ", path)
  path
}
