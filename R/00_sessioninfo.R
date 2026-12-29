# Run once, after the full pipeline, in the same R session; deposit the output.
writeLines(c(capture.output(sessionInfo()),
             "", "Mplus version (from any .out header):",
             tryCatch(grep("^Mplus VERSION", readLines(list.files(pattern = "\\.out$")[1]), value = TRUE),
                      error = function(e) "  (no .out file in working directory)")),
           "sessionInfo.txt")
cat("Wrote sessionInfo.txt to", getwd(), "\n")
