loader_frame <- sys.frame(1)

if (exists("CRYSTAL_PROJECT_ROOT", inherits = TRUE)) {
  crystal_project_root <- get("CRYSTAL_PROJECT_ROOT", inherits = TRUE)
} else if (!is.null(loader_frame$ofile)) {
  loader_file <- normalizePath(loader_frame$ofile, winslash = "/", mustWork = TRUE)
  crystal_project_root <- normalizePath(file.path(dirname(loader_file), ".."), winslash = "/", mustWork = TRUE)
} else {
  stop("Unable to infer the CRYSTAL project root. Set CRYSTAL_PROJECT_ROOT before sourcing code/load_crystal.R.")
}

source(file.path(crystal_project_root, "code", "legacy", "crystal_utils.R"))
source_crystal_modules(crystal_project_root)

rm(loader_frame, crystal_project_root)
