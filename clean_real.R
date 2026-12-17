# ---------------------------------------------------------
# Prepare the real NLA 2007 data  ->  lakes_real.csv
# ---------------------------------------------------------
raw <- read.csv("nla2007_trophic_conditionestimate_20091123.csv")

# 1) LOOK at the file first
dim(raw)                       # rows and columns
names(raw)                     # all column names
head(raw[, c("SITE_ID", "PTL", "NTL", "CHLA")])

# 2) Keep only what we need and rename to the names used in steps.R
lakes <- data.frame(lake_id = raw$SITE_ID,
                    tp      = raw$PTL,    # total phosphorus
                    tn      = raw$NTL,    # total nitrogen
                    chl     = raw$CHLA)   # chlorophyll-a (ug/L)

# 3) One row per lake, no missing values, only positive values
lakes <- lakes[!duplicated(lakes$lake_id), ]
lakes <- lakes[complete.cases(lakes), ]
lakes <- lakes[lakes$tp > 0 & lakes$tn > 0 & lakes$chl > 0, ]
nrow(lakes)
summary(lakes)

# 4) CHECK UNITS of tn. Typical lakes have total nitrogen of a few hundred
#    to a few thousand ug/L. If the median below is small (like 0.5), the
#    values are in mg/L and must be multiplied by 1000.
median(lakes$tn)
# Run the next line ONLY if the median above is smaller than about 20:
# lakes$tn <- lakes$tn * 1000

# 5) Save
write.csv(lakes, "lakes_real.csv", row.names = FALSE)
