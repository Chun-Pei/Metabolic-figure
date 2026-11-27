############################################################
# Start the isotope tracing figure app (app.R in this folder)
#
# VS Code: open this file and click "Run Source" (or Ctrl+Shift+S)
# Any R console: source("path/to/this/folder/run_app.R")
#
# The app opens in your browser. Press Esc (or Ctrl+C) in the R
# terminal to stop it.
############################################################

app_dir <- tryCatch(
    dirname(normalizePath(sys.frame(1)$ofile)),
    error = function(e) getwd()
)

shiny::runApp(app_dir, port = 4408, launch.browser = interactive())
