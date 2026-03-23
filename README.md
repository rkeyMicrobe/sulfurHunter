**sulfurHunter**

---

Author: Rebecca Key, PhD
Adapted from: Katherine Heal, PhD
R-prepared Pipeline. 

---

## Overview

The main goals of this workflow are to (1) process untargeted metabolomics data (`.mzML`), to (2) detect sulfur-containing compounds via isotope pattern matching. It performs the following steps:

- Handles XCMS-based raw data  
- Performs isotope pattern detection  
- Performs noise filtering and replicate validation  
- Then undergoes target matching (using known sulfur compounds)  
- Pushes you to a manual QC interface, where you confirm detected peaks are good or bad  
- Lastly, adduct annotation  

The pipeline was optimized for bryophyte plant exudates and marine metabolomics samples.

---

## Dependencies

You will the following packages installed in Rstudio: 

### R Packages

- xcms
- CHNOSZ
- OrgMassSpecR
- IPO
- ChemmineR
- fuzzyjoin
- cowplot
- RColorBrewer
- xfun
- fastmap
- Rdisop
- tidyverse
- parallel

### External Functions

From others, a series of functions are called upon while executing code lines. This will need to be fetched for a modified halogenHunter function. 

Loaded from:  
https://raw.githubusercontent.com/kheal/Example_Untargeted_Metabolomics_Workflow/master/XCMS_funs.R

---

## Directory Structure

I recommend setting up your project folder as I have. Or, you will need to change pathways within the script (ie. where are samples housed? where is your known sulfur file to index?)

```
project/
├── data/
│   ├── <experiment>/<method>/mzData_Files/
│   ├── isotope*.csv
│   ├── searchParameters.csv
│   ├── meta_sulfurs.csv
│   ├── adducts_update.csv
│   └── Dirs.csv
│
├── results/
│   ├── <experiment>/<method>/
│   │   ├── hunterHits/
│   │   └── sulfur_CleanHits/
│
└── scripts/
    └── sulfurHunter.R
```

---

## Usage

The code was developed to make the process the most easiest for the user. One must define parameters at the beginning of the script. These are: 

```r
experiment <- "TEST"
method <- "hilic"
fractionList <- "HILICNeg"
fileExtension <- ".mzML"
num_cores <- 2
```

Then, you run the pipeline. I recommend provide at least 2 CPUs (ie. cores) for parallelized runs. This will speed up the process. If you system exhausts its RAM, drop down to 1 CPU. 

---

## Pipeline Stages

This is a brief overview for users. It highlights major conditions within each piepline stage. 

### 1. Isotope Detection
- Reads `.mzML` via xcms
- Searches isotope patterns
- Outputs per-file isotope hits

### 2. Hit Aggregation & Filtering
- Combines hits
- Removes blanks
- Requires ≥20% replicate presence
- Signal must be >5× blank

### 3. Target Matching
- Matches to known sulfur compounds
- ±0.005 Da tolerance
- Includes +13C, +O, +H2O variants

### 4. Manual QC
- Interactive validation via KRHS1picker
- Labels peaks GOOD/BAD

### 5. Adduct Annotation
- Matches mass differences to adduct database
- Produces final annotated candidates

---

## Inputs

You will need the following, in order to run the script:

- `.mzML` files = contains full MS1 spectra across retention time. You need m/z values, intensity, retention time columns. 
- isotope*.csv = input for isotopehunter8(). It should contain mass differences between isoptes (32S, 34S), expected intensity ratio, and pattern structure.  
- searchParameters.csv = specifications for searches. Important columns are RTMIN, RTMAX. 
- meta_sulfurs.csv = Curated database of known sulfur-containing metabolites.
- adducts_update.csv = Reference table of expected adduct mass shifts.

If you have questions on how these dataframes should look like, reach out to me (rkyMicrobe[at]proton[dot]me). I can provide mock data. 

---

## Citation

Key, R. S. et al. (in prep). Sulfur metabolite detection across marine gradients using LC–MS and isotope-informed workflows.
