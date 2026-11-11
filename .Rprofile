# languageserver indexes every *.R under the workspace on startup and answers nothing until the scan ends.
# .pixi and .snakemake hold ~720k entries, so hover and completion hang. The option replaces the package
# defaults (first two lines below), so keep them when editing.
options(
  languageserver.index_exclude = c(
    "**/.git/**", "**/.svn/**", "**/.hg/**", "**/renv/**", "**/packrat/**",
    "**/.Rproj.user/**", "**/.cache/**", "**/node_modules/**", "**/build/**", "**/dist/**",
    "**/.pixi/**", "**/.snakemake/**", "**/data/**", "**/results/**", "**/resources/**", "**/logs/**"
  )
)
