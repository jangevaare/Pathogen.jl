# Run in the folder containing admissions.csv with incidence2 installed.
# Download the CC0 CholeraDataDK release. The R data already exclude the
# disputed 4 September admission in Frederikshavn.
base <- paste0("https://raw.githubusercontent.com/matthew-phelps/",
               "CholeraDataDK/cc37128c055b50cf268915621afdbfff24abd614/")
file <- "case_records.rda"
if (!file.exists(file)) {
  file <- tempfile(fileext=".rda")
  download.file(paste0(base, "data/case_records.rda"), file, mode="wb")
}
records <- new.env()
load(file, envir=records)
case_records <- records$case_records
d <- data.frame(town=as.character(case_records$location),
                admission_day=as.integer(case_records$date_admission-as.Date("1853-07-08")),
                days=as.integer(case_records$event-case_records$date_admission),
                outcome=ifelse(case_records$outcome == 1, "death", "discharge"))
ours <- read.csv("admissions.csv", na.strings=c("", "NA"))
stopifnot(isTRUE(all.equal(ours, d, check.attributes=FALSE)))
print(table(d$outcome, useNA="ifany"))
print(aggregate(days ~ outcome, d, mean))

# Count each calendar day in each town including days with no admissions.
counts <- incidence2::incidence(case_records, date_index="date_admission",
                                 groups="location", complete_dates=TRUE)
days <- seq(min(ours$admission_day), max(ours$admission_day))
reference <- table(day=factor(ours$admission_day, levels=days), town=ours$town)
expected <- as.data.frame(reference, responseName="count")
source_key <- paste(expected$day, expected$town)
output_key <- paste(as.integer(counts$date_index - as.Date("1853-07-08")), counts$location)
stopifnot(nrow(counts) == 118L, sum(counts$count == 0) == 36L,
          !anyDuplicated(output_key), setequal(source_key, output_key),
          identical(as.integer(counts$count[match(source_key, output_key)]), expected$count))
print(counts)
