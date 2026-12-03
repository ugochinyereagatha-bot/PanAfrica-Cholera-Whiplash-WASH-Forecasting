# PanAfrica-Cholera-Whiplash-WASH-Forecasting
Reproducible R pipeline for hydrological whiplash hysteresis, WASH decoupling thresholds, and mechanistic-ML cholera forecasting across 39 Sub-Saharan African countries (2000–2060).
# Pan-African Cholera Hydrological Whiplash, WASH Decoupling & Mechanistic–ML Forecasting (2000–2060)

[![License: MIT](https://shields.io)](LICENSE)
[![Language: R](https://shields.io)](https://r-project.org)

## Overview
This repository contains the complete, reproducible R statistical and biophysical modeling pipeline for:

> **Okafor, U. A. (2026).** *Hydrological Whiplash Hysteresis, WASH Infrastructure Decoupling Thresholds, and Mechanistic–Machine Learning Forecasting of Cholera Epidemics Across Sub-Saharan Africa (2000–2060).* Department of Climate Change and Education (WASCAL), University of The Gambia.

## Repository Contents
* `PanAfrica_Cholera_Whiplash_WASH_Pipeline.R` — Self-contained R script that programmatically retrieves WHO Global Health Observatory (`GHO`) cholera and WASH surveillance records (`2000–2024`) and daily NASA POWER satellite meteorology (`1999–2024`), computes the mechanistic *Vibrio cholerae* Aquatic Niche Suitability Index (`VCSI`), evaluates asymmetric drought-to-flood hydrological hysteresis (`Table 1`, `Figure 1`), estimates the ~45–50% composite WASH decoupling threshold (`Table 2`, `Figure 2`), benchmarks hybrid forecasting architectures on a polar Taylor diagram (`Table 3`, `Figure 3`), and generates CMIP6 multi-scenario projections (`SSP1-2.6`, `SSP2-4.5`, `SSP5-8.5`) and 2050 OCV+WASH priority rankings (`Tables 4–5`, `Figures 4–6`).

## Open Data Sources
1. **WHO Global Health Observatory (GHO) API:** Indicators `CHOLERA_0000000001` (reported cases), `CHOLERA_0000000002` (reported deaths), `WSH_WATER_BASIC`, and `WSH_SANITATION_BASIC`.
2. **NASA POWER Daily Satellite Reanalysis:** Retrieved via `nasapower` (`T2M`, `PRECTOTCORR`, `GWETROOT`).
3. **GADM & WorldClim v2.1 / CMIP6:** Spatial boundaries via `geodata` and mid-century SSP projections.

## Citation & Contact
**Dr. Ugochinyere Agatha Okafor, PhD**  
Department of Climate Change and Education (WASCAL), University of The Gambia, Kanifing, The Gambia  
ORCID: [0009-0007-7788-6929](https://orcid.org) | Email: ugochinyereagatha@gmail.com

