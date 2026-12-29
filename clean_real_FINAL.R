# Run from the repository root with:
# Rscript --vanilla clean_real_FINAL.R
# Source: US EPA NLA 2007 Trophic Condition Estimate, supplied CSV.
# EPA's variable dictionary records PTL, NTL and CHLA in micrograms/L.

raw_path <- file.path("data-raw",
                      "nla2007_trophic_conditionestimate_20091123.csv")

if (!file.exists(raw_path)) {
  stop("Source CSV missing. Run this script from the repository root.")
}

schema <- c(SITE_ID = "character", VISIT_NO = "integer", SITE_TYPE = "character",
            INDXSAMP_CHEM = "character", INDXSAMP_CHLA = "character",
            SAMPLED_CHLA = "character", PTL = "numeric", NTL = "numeric", CHLA = "numeric")
headers <- names(read.csv(raw_path, nrows = 0, check.names = FALSE))
if (anyDuplicated(headers) || !all(names(schema) %in% headers)) {
  stop("The source CSV is missing required columns or has duplicate column names.")
}
column_types <- rep("NULL", length(headers))
column_types[match(names(schema), headers)] <- schema
raw <- read.csv(raw_path, colClasses = column_types, na.strings = c("", "NA"),
                strip.white = TRUE, check.names = FALSE)
if (anyNA(raw$SITE_ID) || any(!nzchar(trimws(raw$SITE_ID))) || anyNA(raw$VISIT_NO) ||
    !all(raw$VISIT_NO %in% c(1L, 2L)) || anyDuplicated(raw[c("SITE_ID", "VISIT_NO")])) {
  stop("Unexpected site IDs or site/visit combinations in this NLA extract.")
}
first <- raw[raw$VISIT_NO == 1L, ]
second <- raw[raw$VISIT_NO == 2L, ]
if (!all(second$SITE_ID %in% first$SITE_ID)) stop("A revisit has no first-visit record.")
stopifnot(all(first$INDXSAMP_CHEM == "YES"), all(first$INDXSAMP_CHLA == "YES"),
          all(second$INDXSAMP_CHEM == "NO"), all(second$INDXSAMP_CHLA == "NO"))

# One comparable index visit per site prevents a lake from appearing in both partitions.
# Keep source row order to preserve the original seeded splits. Never substitute a revisit.
nutrients <- first[c("PTL", "NTL", "CHLA")]
missing <- !complete.cases(nutrients)
invalid <- Reduce(`|`, lapply(nutrients, function(x) !is.finite(x) | x <= 0)) & !missing
keep <- !(missing | invalid)
lakes <- data.frame(lake_id = first$SITE_ID[keep], tp = first$PTL[keep],
                    tn = first$NTL[keep], chl = first$CHLA[keep])
stopifnot(nrow(lakes) > 0L, !anyDuplicated(lakes$lake_id))

dir.create("supplement", showWarnings = FALSE)
counts <- c(raw_rows = nrow(raw), raw_columns = length(headers),
            unique_sites = length(unique(raw$SITE_ID)), visit1_rows = nrow(first),
            visit2_rows = nrow(second), repeated_site_rows = sum(duplicated(raw$SITE_ID)),
            raw_missing_tp = sum(is.na(raw$PTL)), raw_missing_tn = sum(is.na(raw$NTL)),
            raw_missing_chl = sum(is.na(raw$CHLA)), first_missing_chl = sum(is.na(first$CHLA)),
            excluded_incomplete = sum(missing), excluded_nonpositive_or_nonfinite = sum(invalid),
            analytical_lakes = nrow(lakes),
            probability_lakes = sum(first$SITE_TYPE[keep] == "PROB_Lake"),
            reference_lakes = sum(first$SITE_TYPE[keep] == "REF_Lake"),
            analytical_tn_over_10000 = sum(lakes$tn > 10000),
            analytical_chl_over_10 = sum(lakes$chl > 10),
            analytical_chl_over_50 = sum(lakes$chl > 50))
write.csv(lakes, "lakes_real_FINAL.csv", row.names = FALSE)
write.csv(data.frame(item = names(counts), count = unname(counts)),
          "supplement/cleaning_counts_FINAL.csv", row.names = FALSE)
excluded <- first[!keep, c("SITE_ID", "VISIT_NO", "SITE_TYPE", "SAMPLED_CHLA", "PTL", "NTL", "CHLA")]
excluded$reason <- ifelse(missing[!keep], "missing measurement", "nonpositive or nonfinite measurement")
write.csv(excluded, "supplement/cleaning_exclusions_FINAL.csv", row.names = FALSE)
print(counts)
