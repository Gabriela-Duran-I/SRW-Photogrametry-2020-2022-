# Foraging ecology, reproductive state, and interannual variation as drivers of body condition in a capital-breeding marine mammal

Dataset DOI: 10.5061/dryad.1g1jwsvdt

## Description of the data and file structure

This dataset contains the data and R scripts required to reproduce the statistical analyses and figures reported in Duran et al. (Ecology and Evolution). Data are from drone-based photogrammetry surveys and stable isotope analysis of New Zealand southern right whales (Eubalaena australis) conducted at the Maungahuka Auckland Islands wintering grounds during 2020–2022.

### Files and variables

#### File: SRW_photogrammetry_isotopes.csv

**Description:** The primary analysis dataset. One row per individual, with body condition (BCI) measurements and, where available, stable isotope values.

##### Variables

* SampleID: Unique individual identifier
* Year: Survey year (2020, 2021, 2022)
* Month: Month of sampling
* Julian.day: Day of year
* Rep.class: Reproductive class (Adult, Lactating, Calf, Juvenile); Lactating is recoded to "Cow" in all scripts
* Sex: Genetic sex (M, F; NA if unknown)
* Demo.class: Demographic class, sex-split (Adult F, Adult M, Adult NA, Cow, Juvenile, Calf)
* Total.length.m: Total body length (metres)
* Volume.m3: Estimated body volume (cubic metres)
* Standardized.Volume: Volume / total length
* Expected.Volume: Expected volume for a whale of that length (baseline)
* Body.Condition.BCI: Body Condition Index, (Volume - Expected) / Expected
* BCI.quartile: Upper/lower quartile label (Positive, Negative, Other)
* D13C: Stable carbon isotope ratio (δ13C, ‰); NA if no biopsy
* D15N: Stable nitrogen isotope ratio (δ15N, ‰); NA if no biopsy
* C.N: Carbon:nitrogen ratio of the skin sample

Missing values are coded as NA.

#### File: SRW_data_BC.csv

**Description:** Body measurements needed to run the sensitivity analysis (05_sensitivity_analysis.R). One row per individual, in the same order as SRW_photogrammetry_isotopes.csv (n = 164).

##### Variables

* SampleID, Year, Rep.class, Sex, Demo.class: as in SRW_photogrammetry_isotopes.csv
* Length.measurability: Image quality score for body length (1 = good, 2 = medium; Christiansen et al. 2018)
* Width.measurability: Image quality score for body widths (1 = good, 2 = medium, 3 = poor)
* Total.length.m: Total body length (metres)
* Width.5.proc.m to Width.95.proc.m: Body width (metres) at 5% intervals of body length from the rostrum
* Body.Condition: Body Condition Index (identical to Body.Condition.BCI in SRW_photogrammetry_isotopes.csv)

Missing values are left blank.

#### File: 01_BCI_calculation.R

**Description:** Converts raw photogrammetry pixel measurements to metres, applies height-width ratios (Christiansen et al. 2019), calculates body volume using a segmented elliptical model, and computes BCI as the proportional deviation from expected volume based on an Australian SRW baseline (Christiansen et al. 2022). Raw photogrammetry pixel measurements are not publicly archived as they are primary unpublished data; SRW_photogrammetry_isotopes.csv contains the pre-calculated outputs (body volume, expected volume and BCI), which are sufficient to reproduce all statistical analyses in the manuscript.

#### File: 02_model_selection_for_BCI.R

**Description:** Fits the reference demographic-group model (Body.Condition ~ Rep.class, n = 164), then performs exhaustive AIC model selection (MuMIn::dredge, maximum likelihood) on the known-sex subset (Adult F / Adult M / Cow, n = 95). The global linear model contains Year, Demo.class, Total.length.m and Julian.day and all two-way interactions except Year:Demo.class, which is not estimable because no adult females were sampled in 2020. Outputs the candidate set as Table S1 and identifies the best-supported model (Body.Condition ~ Year + Demo.class).

#### File: 03_descriptives_and_models.R

**Description:** Summary statistics by demographic class, year and reproductive class; fits the demographic-group model (n = 164) and the final selected model (Body.Condition ~ Year + Demo.class, n = 95), with Tukey-adjusted post hoc contrasts (emmeans). Produces Figure 3.

#### File: 04_isotopic_niche_analysis.R

**Description:** Bayesian isotopic niche analysis with nicheROVER (set.seed(123), 10,000 posterior draws). Estimates the niche region size (posterior area of the 95% niche region, nicheROVER::niche.size) and directional niche overlap for reproductive class, year and BCI quartile groups (top/bottom 17 individuals by BCI). Produces the summary tables behind Tables 4–6 and Figure 4.

#### File: 05_sensitivity_analysis.R

**Description:** Bootstrap sensitivity analysis for photogrammetric measurement uncertainty (Supplementary Figs S1 and S2). For 1,000 iterations, length and width measurements are resampled with error, body volume and BCI are recomputed, and the demographic-group and final models are refitted. This script documents the method in section 2.3 and reads data/SRW_data_BC.csv (body lengths, widths and image quality scores, archived here).

#### File: 06_TextS1_temporal_GAM.R

**Description:** Complementary temporal analysis reported in Supplementary Text S1. Adults of known and unknown sex are pooled and compared against cows (calves and juveniles excluded; n = 107). Fits a GAM of BCI with year × class and a Julian-day factor smooth by class (REML, mgcv), checks the basis dimension (gam.check), and runs a one-way ANOVA of year within each class with Tukey tests. Writes TextS1_stats.txt and produces Figure S6.

## Code/software

All analyses were run in R version 4.4.1 (R Core Team, 2024).

Packages: readxl, dplyr, tidyr (script 01); tidyverse, MuMIn, mgcv (02); tidyverse, car, broom, emmeans, ggplot2 (03); dplyr, ggplot2, tidyr, purrr, nicheROVER, ggforce, ggpubr (04); dplyr (05); dplyr, mgcv, ggplot2 (06).

To run the scripts:

1. Create a project folder containing a subfolder named data, and place SRW_photogrammetry_isotopes.csv and SRW_data_BC.csv in it.
2. Place the R scripts in the project folder (or a scripts subfolder).
3. Set the R working directory to the project folder; all scripts read data/SRW_photogrammetry_isotopes.csv and write their tables and figures to the working directory.
4. Run the scripts in numbered order (01 requires raw pixel measurements that are not archived; see above).

## Access information

Data were derived from the following sources:

* Field surveys at Port Ross, Maungahuka Auckland Islands (2020–2022), under New Zealand Department of Conservation permits 84845-MAR and 87513-MAR.
