strict_reliable_subspecies_id <- function(x) {
  z <- tolower(trimws(as.character(x)))
  z[is.na(z)] <- ""
  genome_or_multilocus <- grepl(
    "whole[ -]?genome|\\bwgs\\b|multilocus|\\bmlsa\\b", z, perl = TRUE
  )
  seca1_sequencing <- grepl("seca1", z) & grepl("sequenc", z)
  paired_rpob <- grepl("\\brpob\\b", z, perl = TRUE) &
    grepl("hsp65|seca1", z)
  validated_pcr <- grepl(
    "validated.*(subspecies|subsp).*pcr|subspecies[- ]specific.*pcr",
    z, perl = TRUE
  )
  other_discriminating_sequencing <- grepl(
    "(subspecies|subsp).*(sequenc)", z, perl = TRUE
  ) & grepl("distinguish|differentiat|three", z)
  uncertain <- grepl(
    "historical|phenotyp|unclear|not reported|^nr$|ambiguous|m[.] abscessus only",
    z, perl = TRUE
  )
  (genome_or_multilocus | seca1_sequencing | paired_rpob |
     validated_pcr | other_discriminating_sequencing) & !uncertain
}
