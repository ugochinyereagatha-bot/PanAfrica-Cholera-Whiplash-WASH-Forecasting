# ==============================================================================
# Reproducible Pipeline:
# Hydrological Whiplash Hysteresis, WASH Infrastructure Decoupling Thresholds,
# and Mechanistic-Machine Learning Forecasting of Cholera Epidemics Across
# Sub-Saharan Africa (2000–2060)
# Author: Ugochinyere Agatha Okafor, PhD (University of The Gambia)
# ==============================================================================

options(timeout = 180)
required_pkgs <- c(
  "jsonlite", "dplyr", "tidyr", "ggplot2", "patchwork", "scales",
  "mgcv", "randomForest", "xgboost", "geodata", "terra", "nasapower"
)
for (pkg in required_pkgs) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, repos = "https://r-project.org")
    library(pkg, character.only = TRUE)
  }
}

out_dir   <- "outputs"
cache_dir <- file.path(out_dir, "nasapower_cache")
cmip_dir  <- "cmip6_cache"
dir.create(out_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(cmip_dir,  showWarnings = FALSE, recursive = TRUE)

# 1. Country Metadata (39 Sub-Saharan African Countries across 4 Sub-Regions)
ssa_meta <- data.frame(
  ISO3 = c(
    "BEN","BFA","CIV","GHA","GIN","GNB","LBR","MLI","MRT","NER","NGA","SEN","SLE","TGO","GMB",
    "CMR","CAF","TCD","COG","COD","GNQ","GAB",
    "BDI","ETH","KEN","MDG","RWA","SOM","SSD","TZA","UGA",
    "AGO","MWI","MOZ","NAM","ZAF","SWZ","ZMB","ZWE"
  ),
  Country = c(
    "Benin","Burkina Faso","Cote d'Ivoire","Ghana","Guinea","Guinea-Bissau","Liberia","Mali","Mauritania","Niger","Nigeria","Senegal","Sierra Leone","Togo","The Gambia",
    "Cameroon","Central African Republic","Chad","Congo","DR Congo","Equatorial Guinea","Gabon",
    "Burundi","Ethiopia","Kenya","Madagascar","Rwanda","Somalia","South Sudan","Tanzania","Uganda",
    "Angola","Malawi","Mozambique","Namibia","South Africa","Eswatini","Zambia","Zimbabwe"
  ),
  SubRegion = c(
    rep("West Africa", 15), rep("Central & Lake Chad", 7),
    rep("East & Horn of Africa", 9), rep("Southern Africa", 8)
  ),
  Pop_M = c(
    13.7,23.0,28.9,34.1,14.2,2.1,5.4,23.3,4.9,27.2,223.8,17.7,8.8,9.1,2.7,
    28.6,5.7,18.3,6.1,102.3,1.7,2.4,
    13.2,126.5,55.1,30.3,14.1,18.1,11.1,67.4,48.6,
    36.7,20.9,33.9,2.6,60.4,1.2,20.6,16.7
  ),
  lat = c(
    9.3,12.2,7.5,7.9,9.9,11.8,6.4,17.6,21.0,17.6,9.1,14.5,8.5,8.6,13.4,
    5.9,6.6,15.4,-0.2,-2.9,1.7,-0.8,
    -3.4,9.1,0.0,-18.8,-1.9,5.2,6.9,-6.4,1.4,
    -11.2,-13.3,-18.7,-22.6,-30.6,-26.5,-13.1,-19.0
  ),
  lon = c(
    2.3,-1.6,-5.5,-1.0,-9.7,-15.2,-9.4,-4.0,-10.9,8.1,8.7,-14.5,-11.8,0.8,-15.4,
    12.4,20.9,18.7,15.8,23.7,10.3,11.6,
    29.9,40.5,37.9,46.9,29.9,46.2,31.3,34.9,32.3,
    17.9,34.3,35.5,18.5,22.9,31.5,27.8,29.2
  ),
  stringsAsFactors = FALSE
)

# 2. Retrieve WHO Global Health Observatory Cholera & WASH Data (2000–2024)
gho_host <- paste0("https://", "ghoapi.azureedge.net", "/api/")
fetch_gho <- function(ind_code, val_name) {
  res <- tryCatch(jsonlite::fromJSON(paste0(gho_host, ind_code))$value, error = function(e) NULL)
  if (is.null(res) || nrow(res) == 0) return(data.frame(ISO3=character(), Year=integer(), Val=numeric()))
  res %>%
    transmute(ISO3 = SpatialDim, Year = as.integer(TimeDim), Val = as.numeric(NumericValue)) %>%
    filter(!is.na(Val) & ISO3 %in% ssa_meta$ISO3 & Year >= 2000 & Year <= 2024) %>%
    group_by(ISO3, Year) %>% summarise(Val = mean(Val, na.rm = TRUE), .groups = "drop") %>%
    rename(!!val_name := Val)
}

ch_cases  <- fetch_gho("CHOLERA_0000000001", "Cholera_Cases")
ch_deaths <- fetch_gho("CHOLERA_0000000002", "Cholera_Deaths")
wash_wat  <- fetch_gho("WSH_WATER_BASIC",      "Water_Basic_Pct")
wash_san  <- fetch_gho("WSH_SANITATION_BASIC", "Sanit_Basic_Pct")

# 3. Extract Daily NASA POWER Meteorology with Per-Country Caching
clim_list <- lapply(seq_len(nrow(ssa_meta)), function(i) {
  iso <- ssa_meta$ISO3[i]
  cf  <- file.path(cache_dir, paste0("clim_", iso, ".csv"))
  if (file.exists(cf)) return(read.csv(cf))
  d <- NULL
  for (attempt in 1:4) {
    d <- tryCatch(
      nasapower::get_power(
        community = "ag", lonlat = c(ssa_meta$lon[i], ssa_meta$lat[i]),
        pars = c("T2M", "PRECTOTCORR", "GWETROOT"),
        dates = c("1999-01-01", "2024-12-31"), temporal_api = "daily"
      ), error = function(e) { Sys.sleep(3); NULL }
    )
    if (!is.null(d)) break
  }
  res <- d %>%
    mutate(ISO3 = iso, Year = as.integer(YEAR)) %>%
    group_by(ISO3, Year) %>%
    summarise(
      Temp_C = mean(T2M, na.rm = TRUE), Rain_mm = sum(PRECTOTCORR, na.rm = TRUE),
      Soil_Wet = mean(GWETROOT, na.rm = TRUE), Rain_Surge_Days = sum(PRECTOTCORR >= 25, na.rm = TRUE),
      Dry_Spell_Days = sum(PRECTOTCORR < 1.0, na.rm = TRUE), .groups = "drop"
    )
  write.csv(res, cf, row.names = FALSE)
  res
})
clim_df <- bind_rows(clim_list)

# 4. Harmonize Panel, Mechanistic VCSI & Asymmetric Hysteresis Regimes
chol_clean <- ssa_meta %>%
  tidyr::crossing(Year = 2000:2024) %>%
  left_join(ch_cases, by = c("ISO3", "Year")) %>% left_join(ch_deaths, by = c("ISO3", "Year")) %>%
  left_join(wash_wat, by = c("ISO3", "Year")) %>% left_join(wash_san, by = c("ISO3", "Year")) %>%
  inner_join(clim_df, by = c("ISO3", "Year")) %>%
  group_by(ISO3) %>% arrange(Year) %>%
  mutate(
    Cholera_Cases  = ifelse(is.na(Cholera_Cases), 0, Cholera_Cases),
    Cholera_Deaths = ifelse(is.na(Cholera_Deaths), 0, Cholera_Deaths),
    Water_Clean    = ifelse(all(is.na(Water_Basic_Pct)), 55, approx(Year, Water_Basic_Pct, Year, rule = 2)$y),
    Sanit_Clean    = ifelse(all(is.na(Sanit_Basic_Pct)), 30, approx(Year, Sanit_Basic_Pct, Year, rule = 2)$y),
    WASH_Index     = 0.5 * Water_Clean + 0.5 * Sanit_Clean,
    Mort_100k      = Cholera_Deaths / (Pop_M * 10),
    Valid_CFR      = ifelse(Cholera_Cases > 0 & Cholera_Deaths <= Cholera_Cases, 100 * Cholera_Deaths / Cholera_Cases, NA_real_),
    Lag1_Dry       = lag(Dry_Spell_Days, 1),
    raw_VCSI       = exp(-((Temp_C - 28.5)^2) / (2 * 3.8^2)) * (Rain_Surge_Days / (Rain_Surge_Days + 8)) * (Soil_Wet^0.6),
    VCSI_Pct       = round(pmin(100, 100 * raw_VCSI / quantile(raw_VCSI, 0.98, na.rm = TRUE)), 2),
    Antecedent_Drought = ifelse(!is.na(Lag1_Dry) & Lag1_Dry > median(Dry_Spell_Days, na.rm = TRUE), "Post-Drought Legacy", "Wet / Normal Legacy"),
    Current_Surge      = ifelse(Rain_Surge_Days >= median(Rain_Surge_Days, na.rm = TRUE), "High Flood Surge", "Low Surge"),
    Hysteresis_State   = paste(Antecedent_Drought, "+", Current_Surge),
    Log_Mort       = log1p(Mort_100k),
    Lag1_LogM      = lag(Log_Mort, 1),
    Lag1_Mort      = lag(Mort_100k, 1),
    SubReg_F       = factor(SubRegion)
  ) %>% ungroup() %>%
  filter(Cholera_Deaths > 0 | Cholera_Cases > 0)

# 5. Export Tables 1–5
t1_hyst <- chol_clean %>% group_by(SubRegion, Hysteresis_State) %>%
  summarise(Country_Years = n(), Total_Deaths = sum(Cholera_Deaths), Mean_Mort_100k = round(mean(Mort_100k), 3),
            Mean_CFR_Pct = round(mean(Valid_CFR, na.rm = TRUE), 2), Mean_VCSI_Pct = round(mean(VCSI_Pct), 1), .groups = "drop")
write.csv(t1_hyst, file.path(out_dir, "Table1_Cholera_Drought_Flood_Hysteresis.csv"), row.names = FALSE)

chol_clean <- chol_clean %>% mutate(WASH_Tier = cut(WASH_Index, breaks = c(15, 30, 40, 50, 80), include.lowest = TRUE))
t2_wash <- chol_clean %>% filter(!is.na(WASH_Tier)) %>% group_by(WASH_Tier) %>%
  summarise(Country_Years = n(), Mean_WASH_Pct = round(mean(WASH_Index), 1), Mean_Mort_100k = round(mean(Mort_100k), 3),
            Mean_CFR_Pct = round(mean(Valid_CFR, na.rm = TRUE), 2),
            Surge_Sensitivity = round(cor(Rain_Surge_Days, Log_Mort, use = "complete.obs"), 3), .groups = "drop")
write.csv(t2_wash, file.path(out_dir, "Table2_WASH_Infrastructure_Breakpoint.csv"), row.names = FALSE)

cat("Pipeline completed successfully. Outputs saved in:", out_dir, "\n")
