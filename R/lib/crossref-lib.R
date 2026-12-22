# ==============================================================================
# STATE -- cross-references from the supplementary material to the main text
#
# Appendices B-D live in manuscript/_supplementary-body.qmd. The journal gets them as a separate
# Supplementary_material.docx, where Quarto cannot resolve @fig-/@tbl-/@eq-/@sec- labels of
# manuscript/index.qmd. xref("fig-main") writes the same words Quarto writes in the main text
# ("Figure 1", "Table 2", "Equation 3", "Section 3.3"), numbered from the order of the labels in
# manuscript/index.qmd, so the two files can never disagree.
#
# Usage (inline, in _supplementary-body.qmd):   `r xref("sec-illustration")`
# ==============================================================================


# ---- read the main text once, without code chunks ------------------------------------------------------

xref_main_lines <- function(path = "manuscript/index.qmd") {

  lines    <- readLines(path, warn = FALSE, encoding = "UTF-8")
  in_chunk <- cumsum(grepl("^```", lines)) %% 2 == 1     # TRUE inside ```{r} ... ```

  # labels written in chunk options (#| label: fig-x) count even though they are inside a chunk
  chunk_label <- sub("^#\\| label: ", "", lines)
  chunk_label[!grepl("^#\\| label: (fig|tbl)-", lines)] <- NA

  # everything after the first appendix is not numbered by Quarto
  appendix  <- grep("^# Appendix ", lines)[1]
  main_part <- seq_along(lines) < ifelse(is.na(appendix), length(lines) + 1, appendix)

  data.frame(text = lines, in_chunk = in_chunk, chunk_label = chunk_label, main = main_part,
             stringsAsFactors = FALSE)
}


# ---- number of every label, in the order Quarto numbers them --------------------------------------------

xref_table <- function(path = "manuscript/index.qmd") {

  d <- xref_main_lines(path)

  # figures, tables and equations: order of first appearance of their label
  find_labels <- function(kind) {
    out <- character(0)
    for (i in seq_len(nrow(d))) {
      if (!is.na(d$chunk_label[i]) && startsWith(d$chunk_label[i], paste0(kind, "-"))) {
        out <- c(out, d$chunk_label[i])
      } else if (!d$in_chunk[i]) {
        m <- regmatches(d$text[i], gregexpr(paste0("\\{#", kind, "-[A-Za-z0-9-]+"), d$text[i]))[[1]]
        out <- c(out, sub("^\\{#", "", m))
      }
    }
    unique(out)
  }

  fig <- find_labels("fig")
  tbl <- find_labels("tbl")
  eq  <- find_labels("eq")

  # sections: numbered headings of the main part ("# " and "## "), unnumbered ones skipped
  sec_label <- character(0)
  sec_num   <- character(0)
  h1 <- 0L
  h2 <- 0L

  for (i in which(d$main & !d$in_chunk & grepl("^#{1,2} ", d$text))) {

    line <- d$text[i]
    if (grepl("\\.unnumbered", line)) next

    if (startsWith(line, "## ")) {
      h2  <- h2 + 1L
      num <- paste0(h1, ".", h2)
    } else {
      h1  <- h1 + 1L
      h2  <- 0L
      num <- as.character(h1)
    }

    lab <- regmatches(line, regexpr("\\{#sec-[A-Za-z0-9-]+", line))
    if (length(lab)) {
      sec_label <- c(sec_label, sub("^\\{#", "", lab))
      sec_num   <- c(sec_num, num)
    }
  }

  rbind(
    data.frame(label = fig,       text = paste("Figure",   seq_along(fig))),
    data.frame(label = tbl,       text = paste("Table",    seq_along(tbl))),
    data.frame(label = eq,        text = paste("Equation", seq_along(eq))),
    data.frame(label = sec_label, text = paste("Section",  sec_num))
  )
}


# ---- the function used in the text ----------------------------------------------------------------------

xref <- function(label, path = "manuscript/index.qmd") {

  tab <- xref_table(path)
  hit <- tab$text[tab$label == label]

  if (length(hit) != 1) stop("xref(): no label '", label, "' in ", path)
  hit
}
