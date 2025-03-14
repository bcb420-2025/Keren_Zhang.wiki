# Assignment 2 - Differential Gene expression and Preliminary ORA

## Data Import
Before the import  begins, these are the R packages that I used for this assesment: 

**Libraries**
```
library(GEOquery)
library(knitr)
library(ggplot2)
library(edgeR)
library(biomaRt)
library(dplyr)
library(tidyr)
library(limma)
library(circlize)
library(gprofiler2)
library(ComplexHeatmap)
```

### Download
Then, I used the `getGEO` function from the `GEOquery` package to fetch the dataset associated with the provided GEO Series ID. The function is set with GSEMatrix=FALSE to retrieve the full GEO accession object, not just the expression data matrix.

```
data_set_geoid <- "GSE276387" 

# Obtain Data from GEO
gse <- getGEO(data_set_geoid ,GSEMatrix=FALSE)

#Sumamry of Dataset
gse@header$summary
```

**Platforms Information:**
- Determining the number of platforms associated with the dataset using `GPLList(gse)` and prints this information.
- Retrieves the IDs of the first and second platforms and prints their titles, last update dates, and the organisms they are based on. 

```
# Check the number of platforms found
number_of_platforms <- length(names(GPLList(gse)))
print(paste("Number of platforms available:", number_of_platforms))

# Retrieve first platform IDs (GPL) associated with the GSE
gpl_1 <- names(GPLList(gse))[[1]]

print("First Platform:")
#Retrieve detailed information about the platform used in the GEO series
gpl_1_info <- Meta(getGEO(gpl_1))

gpl_1_info$title

gpl_1_info$last_update_date

gpl_1_info$organism


# Retrieve second platform IDs (GPL) associated with the GSE
gpl_2 <- names(GPLList(gse))[[2]]

print("Second Platform:")
#Retrieve detailed information about the platform used in the GEO series
gpl_2_info <- Meta(getGEO(gpl_2))

gpl_2_info$title

gpl_2_info$last_update_date

gpl_2_info$organism
```

## Load Normalized Data

