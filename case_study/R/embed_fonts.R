# ==============================================================================
# Embed the fonts in a PDF figure made with pdf(). By default, R does not store Helvetica, Times and Symbol
# in the file. The figure itself does not change. Needs Ghostscript; without it, the figure is kept as it is,
# with a warning. Check: pdffonts file.pdf (every font must have "yes" under "emb").
# ==============================================================================
embed_fonts <- function(file) {
  tryCatch(grDevices::embedFonts(file, options = "-dPDFSETTINGS=/prepress"),   # without this option, the standard fonts are not embedded
           error = function(e) warning("Fonts not embedded in ", file, ": ", conditionMessage(e), call. = FALSE))
  invisible(file)
}
