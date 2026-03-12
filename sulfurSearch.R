
# === Clear session ===
# Detach all loaded packages, remove all variables, free memory, and clear console
lapply(names(sessionInfo()$otherPkgs), function(pkg) {
  detach(paste0("package:", pkg), unload = TRUE, character.only = TRUE)
})
rm(list = ls())
gc()
cat("\014")

#################################################################################################################
cat("Initial Set-up")
#################################################################################################################

# Load external functions -- isotopehunter8, removenoise4, KRHS1picker
source("https://raw.githubusercontent.com/kheal/Example_Untargeted_Metabolomics_Workflow/master/XCMS_funs.R")

# Load required packages
library("xcms")
library("CHNOSZ")
library("OrgMassSpecR")
library("IPO")
library("ChemmineR")
library("fuzzyjoin")
library("cowplot")
library("RColorBrewer")
library("xfun")
library("fastmap")
library("Rdisop")
library("tidyverse")
library("parallel")


# === Define core variables ===
experiment <- "TEST"
method <- "hilic"
fractionList <- "HILICNeg" 
fraction_shortName <- "HN"
fileExtension <- ".mzML"
num_cores <- 2 # Set number of cores for parallel processing

#################################################################################################################
cat("Defining new Variables with information you have provided...")
#################################################################################################################

# === Define paths ===
dat_dir <- paste0("data/", experiment, "/", method)
res_dir <- paste0("results/", experiment, "/", method)
rawDat_dir <- paste0("data/", experiment, "/", method, "/mzData_Files")
hunterHits <- paste0(res_dir, "/hunterHits")

# Print setup summary
cat("We are working on the experiment with the abbreviations: ", experiment, "\n",
    "Your data files are housed in: ", dat_dir, "\n",
    "Checking subdirectory that houses .mz files: ", rawDat_dir, "\n",
    "Number of files found: ", length(list.files(rawDat_dir, pattern = paste0("\\", fileExtension))), "\n",
    "All isotope hit results will be housed in: ", res_dir)

cat("The number of cores to execute script commands is ", num_cores, "\n",
    "You can adjust this amount based on your system's MEM resources or run via Hipergator!") 

#################################################################################################################
cat("Section 1: Performing Isotope Search with the Sulfur HalogenHunter:")
#################################################################################################################

# === Define core isotope search function ===
halogenhunter <- function(isotopepattern, mzxcms, timerange, background, peakwidth, savefile) {
  results <- isotopehunter8(mzxcms, isotopepattern, timerange)
  print(paste('Results:', nrow(results)))
  
  cleanresults <- Removenoise4(results, background, peakwidth)
  print(paste("Cleaned results:", nrow(cleanresults)))
  
  cleanresults <- cleanresults[order(cleanresults[, 4], decreasing = TRUE), ]
  
  if (nrow(cleanresults) > 1) {
    XCMSreport(savefile, mzxcms, cleanresults, isotopepattern, timerange)
  }
  
  return(cleanresults)
}

cat("Beginning Halogen Hunter across FractionList for Sulfur Isotopes", "\n",
    "The FractionList contains the following separation strategies: ", fractionList)
cat("This process will take awhile. Are you craving a coffee??" , '\n',
    "Time Start: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))

# Loop through fraction(s), apply isotope search across all mzML files
OverallStart <- Sys.time()
for (fraction in fractionList) {

  parameters <- read.csv("data/searchParameters.csv") # These can be adjusted
  
  timeMin <- parameters %>%
    filter(Conditions == "RTMIN") %>%
    select(all_of(fraction)) %>%
    pull(all_of(fraction))
  timeMax <- parameters %>%
    filter(Conditions == "RTMAX") %>%
    select(all_of(fraction)) %>%
    pull(all_of(fraction))
  timerange <- c(timeMin, timeMax)
  background <- 500  # Minimum signal intensity
  peakwidth <- 2  # Expected peak width in seconds
  
  # Get list of mzXML files
  mzdatafiles <- list.files(rawDat_dir, recursive = FALSE, full.names = TRUE, pattern = paste0("\\", fileExtension))
  mzdatafilenames <- list.files(rawDat_dir, recursive = FALSE, full.names = FALSE, pattern = paste0("\\", fileExtension))
  
  # Get list of isotope files containing the isotope patterns you are trying to look for
  isotopes <- list.files("data", recursive = FALSE, full.names = TRUE, pattern = "isotope.*\\.csv")
  isotopenames <- list.files("data", recursive = FALSE, full.names = FALSE, pattern = "isotope.*\\.csv")
  
  # Perform the hunt
  process_mzxml <- function(i) {
    mzxcms <- xcmsRaw(mzdatafiles[i], profstep = 0.01, profmethod = "bin", profparam = list(), includeMSn = FALSE)
    
    for (j in 1:length(isotopes)) {
      if (!dir.exists(hunterHits)) {
        dir.create(hunterHits, recursive = TRUE)
      }
      savefile <- file.path(hunterHits, paste0(gsub(fileExtension, "", mzdatafilenames[i]), "__", gsub(".csv", "", isotopenames[j])))
      
      cleanresults <- halogenhunter(isotopes[j], mzxcms, timerange, background, peakwidth, savefile)
      
      if (nrow(cleanresults) > 0) {
        subset_cleanresults <- if (nrow(cleanresults) >= 10) cleanresults[1:10, ] else cleanresults
        print(subset_cleanresults)
      } else {
        print("No results found after cleaning.")
      }
    }
  }
  # This will perform 2 files at a time. The number depends on core number
  mclapply(1:length(mzdatafiles), process_mzxml, mc.cores = num_cores)
}
endTime <- Sys.time() - OverallStart
endTime

#################################################################################################################
cat("Section 2: TIDYING UP YOUR ISOTOPE HITS FOUND IN HALOGEN HUNTER...")
#################################################################################################################

# === Section 2: Combine and clean hits from isotope search ===
filelist <- list.files(hunterHits, recursive = FALSE, full.names = TRUE, pattern = "\\.txt")
filenames <- sub(paste0(hunterHits, "/"), "", filelist)
isotope_label = "S1isotope"
Blank_Identifier = "InjBL"

  list <- filelist[grepl(isotope_label, filelist)]
  
  DFs <- lapply(list, FUN = function(file) {
    df1 <- read.table(file, header = TRUE) %>% tibble
    colnames(df1)
    df2 <- df1 %>% mutate(X32S.mass = X32S.mass, X32S.intensity = X32S.intensity)
    return(df2)
  })
  
  DFs <- mapply(cbind, DFs, "SampleID" = filenames, SIMPLIFY = FALSE)
  
  FullDF <- do.call(rbind, DFs) %>% 
    mutate(UT_ID = paste(round(X32S.mass, digits = 1), 
                         round(time, digits = -2), sep = "_")) %>% 
    mutate(mzFile = paste0(dat_dir, "/mzData_Files/", SampleID)) %>%
    mutate(mzFile = gsub(paste0("__", isotope_label, ".txt"), fileExtension, mzFile)) %>%
    mutate(isoType = isotope_label) %>% relocate(isoType, .before = scan) 

# Save  
write.csv(FullDF, file.path(paste0(res_dir, "/"), 
                              paste0(isotope_label, "_allList_", fractionList,".csv")), row.names = FALSE)
  
  # === Section 2.5: Background filtering, replicate checks ===
  AveBlk <- FullDF %>%
    filter(str_detect(SampleID, Blank_Identifier)) %>%
    group_by(UT_ID) %>%
    reframe(aveBlk = mean(X32S.intensity, na.rm = TRUE))
  
  SmpAve <- FullDF %>%
    filter(!str_detect(SampleID, Blank_Identifier)) %>%
    group_by(UT_ID) %>%
    reframe(avesmp = mean(X32S.intensity, na.rm = TRUE), numberSmp = n()) 
  
  DFFiltered <- FullDF %>% 
    left_join(AveBlk, by = "UT_ID") %>%
    left_join(SmpAve, by = "UT_ID") %>%
    drop_na(numberSmp) %>% 
    replace_na(list(aveBlk = 0)) %>%
    filter(numberSmp > (.2 * sum(!grepl(Blank_Identifier, filenames)))) %>%
    filter(avesmp > 5 * aveBlk) %>%
    filter(!grepl(Blank_Identifier, SampleID)) %>% 
    distinct(UT_ID, .keep_all = TRUE) %>%
    arrange(desc(X32S.mass))
  
  DFFiltered <- DFFiltered %>% 
    arrange(desc(X32S.intensity)) %>%
    mutate(timeMIN = time / 60,
           GoodPeak = NA) %>% 
    mutate(cmpd_id = paste0("ut", fraction_shortName, "_", UT_ID)) %>% 
    relocate(cmpd_id, .before = scan) 
    
# Save
S1_fileName <- paste0("results/", experiment, "/hilic/isoS1_intermed_", fractionList, ".csv")
write.csv(DFFiltered, S1_fileName, 
          row.names = F)

#################################################################################################################
#################################################################################################################
cat("Section 3: IDENTIFYING THE SULFURS WE KNOW...")
#################################################################################################################
#################################################################################################################

data = DFFiltered

Target.Compounds <- read_csv(file.path("data/meta_sulfurs.csv")) %>%
      filter(column_z == fractionList) %>%
      mutate(targetMass = as.numeric(mz)) %>%
      select(Empirical_Formula, RT_min, Compound_Name, targetMass) %>%
      mutate(targetTime = RT_min)
    
# Add 13C, wO, and wH2O variants to targets
    Targets13C <- Target.Compounds %>%
      mutate(Empirical_Formula = paste(Empirical_Formula, "_w13C", sep = ""), 
             Compound_Name = paste(Compound_Name, "_w13C", sep = ""), 
             targetMass = targetMass + 1.003355)
    TargetswO <- Target.Compounds %>%
      mutate(Empirical_Formula = paste(Empirical_Formula, "_wO", sep = ""), 
             Compound_Name = paste(Compound_Name, "_wO", sep = ""), 
             targetMass = targetMass + 15.9949146)
    TargetswH2O <- Target.Compounds %>%
      mutate(Empirical_Formula = paste(Empirical_Formula, "_wH2O", sep = ""), 
             Compound_Name = paste(Compound_Name, "_wH2O", sep = ""), 
             targetMass = targetMass + 18.010565)
    
# Combine original and variant targets
Target.Compounds <- bind_rows(Target.Compounds, Targets13C, TargetswO, TargetswH2O)
    
# Fuzzy join with 0.005 tolerance
DFFilteredwTargeted <- 
      difference_left_join(data, Target.Compounds, by = c("X32S.mass" = "targetMass"), 
                           max_dist = 0.005, distance_col = NULL) %>%
      mutate(MassDiff = abs(X32S.mass - targetMass),
             TimeDiff = abs(targetTime - timeMIN),
             ppm = (MassDiff / X32S.mass * 10^6))
    
# Save
write.csv(DFFilteredwTargeted, 
          paste0(res_dir, "/sulfur_CleanHits/", isotope_label, "_", fractionList, "_sulfurHits", ".csv"),
          row.names = FALSE)


#################################################################################################################
#################################################################################################################
cat("Section 4: HELP US DECIDE IF FOUND PEAKS ARE GOOD OR BAD....")
#################################################################################################################
#################################################################################################################

# === Section 4: Run user-visual QC interface to evaluate peaks ===
Dirs <- read.csv("data/Dirs.csv") %>% select(-X)
row.names(Dirs) <- Dirs[, "FractionList"]
Fraction = fractionList
sres_dir <- paste0("./results/", experiment,"/hilic/sulfur_CleanHits")
DFFiltered <- read_csv(paste0(res_dir, "/", isotope_label, "_", fractionList, "_sulfurHits", ".csv"))

# Running the interface now...
KRHS1picker(DFFiltered)

# Rename the file the above function outputted 
file.rename(
  from = paste0(sres_dir, "/Culled_S1_List_wtihTargets_Checked.csv"),
  to   = paste0(sres_dir, "/", isotope_label, "_", fractionList, "_sulfurHits_peakQCd.csv")
)

# Save
DFFilteredChecked <- read.csv(paste0(sres_dir, "/", isotope_label, "_", fractionList, "_sulfurHits_peakQCd.csv"))

#################################################################################################################
#################################################################################################################
cat("Section 5: LET'S CONSIDER ADDUCT INFORMATION NOW...")
#################################################################################################################
#################################################################################################################

# === Part 1: Prepare Adduct information ===
  adducts <- read_csv("data/adducts_update.csv") %>%
    filter(
      if (Fraction == "HILICNeg") ionMode == "Neg" else ionMode == "Pos"
    ) %>%
    filter(charge == 1) %>%
    mutate(
      adduct_mz_charge = if (Fraction == "HILICNeg") {
        adduct_mz + 1.007276
      } else {
        adduct_mz - 1.007276
      }
    ) %>%
    select(adduct, adduct_mz, adduct_mz_charge) %>%
    distinct()

# === Part 2: Consider Adduct information ===
data = read.csv(paste0(sres_dir, "/", isotope_label, "_", fractionList, "_sulfurHits_peakQCd.csv"))

  # Split mass differences per RT window
  PooCull <- data %>%
    filter(GoodPeak == "GOOD") %>%
    mutate(timeRound = round(time, digits = -1))
  
  PooList <- split(PooCull, PooCull$timeRound)
  
  for (i in 1:length(PooList)) {
    ThisDF <- as.data.frame(PooList[[i]])
    Masses <- as.data.frame(ThisDF$X32S.mass)
    MassMatrix <- as.data.frame(t(outer(Masses[, 1], Masses[, 1], `-`)))
    colnames(MassMatrix) <- Masses[, 1]
    
    MassesLong <- MassMatrix %>% ungroup %>% 
      pivot_longer(cols = everything(), names_to = "X32S.mass", values_to = "massDifference") %>%
      difference_left_join(., adducts, by = c("massDifference" = "adduct_mz_charge"), max_dist = .05) %>% 
      filter(!is.na(adduct)) %>%
      select(X32S.mass, adduct, adduct_mz_charge) %>%
      mutate(X32S.mass = as.numeric(X32S.mass)) %>% 
      distinct 
    
    if (nrow(MassesLong) == 0) {
      cat("No adduct matches for RT window", i, "\n")
      next
    }
    
    PooList[[i]] <- left_join(PooList[[i]], MassesLong, relationship = "many-to-many")
  }

# Collapse adducts and samples into lists
PooList2 <- do.call(rbind, PooList) %>% 
  select(-X, -mzFile) %>% 
  relocate(SampleID, .after = everything()) %>% 
  select(-adduct_mz_charge) %>%
  group_by(across(-adduct)) %>%
  summarise(possible_adducts = list(unique(adduct)), .groups = "drop") %>% 
  distinct %>% ungroup() %>% 
  group_by(across(-SampleID)) %>%
  summarise(sampleID_list = list(unique(SampleID)), .groups = "drop") %>% 
  distinct

# Save final output
write.csv(PooList2, 
            paste0(res_dir, "/sulfur_CleanHits/", isotope_label, "_", fractionList, "_sulfurHits_final.csv"), 
            row.names = FALSE)












