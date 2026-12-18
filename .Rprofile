# languageserver indexes every *.R under the workspace on startup and answers nothing until the scan ends.
# .pixi and .snakemake hold ~720k entries, so hover and completion hang. The option replaces the package
# defaults (first two lines below), so keep them when editing.
# Workspace indexing
options(
  languageserver.index_mode = "auto",

  languageserver.index_exclude = c(
    "**/.git/**",
    "**/.svn/**",
    "**/.hg/**",
    "**/renv/**",
    "**/packrat/**",
    "**/.Rproj.user/**",
    "**/.cache/**",
    "**/node_modules/**",
    "**/build/**",
    "**/dist/**",
    "**/.pixi/**",
    "**/.snakemake/**",
    "**/data/**",
    "**/results/**",
    "**/resources/**",
    "**/logs/**"
  ),

  languageserver.index_max_files = 500,
  languageserver.index_max_file_size_mb = 2,
  languageserver.index_persistent_cache = TRUE,

  # Memory management
  languageserver.parse_cache_max_mb = 16,
  languageserver.diagnostics_cache_max_mb = 4,

  # Debouncing
  languageserver.parse_delay = 0.3,
  languageserver.diagnostics_delay = 1.5
)
