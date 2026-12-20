# Optional export from outbreaker2 1.1.4. Run in a copy of this directory.
# Keep the accompanying MIT notice with the files.
source("inputs.R")
letters <- toupper(as.character(dna))
patterns <- table(apply(letters, 2, paste0, collapse=""))
stopifnot(sum(patterns) == 10000, length(patterns) == 55,
          all(grepl("^[ACGT]{30}$", names(patterns))))
write.csv(data.frame(id=ids, sample=observed_days),
          "sample.csv", row.names=FALSE, quote=FALSE)
write.csv(data.frame(pattern=names(patterns), n=as.integer(patterns)),
          "patterns.csv", row.names=FALSE, quote=FALSE)
write.csv(answers(), "validation.csv", row.names=FALSE, quote=FALSE)
