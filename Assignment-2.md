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

## Load Normalized Data

```{r}
normalized_luad_data <- read.csv("normalized_luad_log2.csv")
```

```{r}
data_set_geoid <- "GSE276387" 
```

## Differential Gene Expression

The normalized dataset includes 5 Patient Derived Organoid (PDO) samples, 5 Metastasis Derived Organoid (MDO) samples, and 4 Human Tumor samples. These sample types will serve as the primary factors in the DGE analysis due to their direct relevance and distinct biological origins.

### Limma MDS

As `Limma` has been updated to include improved tools for RNASeq data, it will be used to generate the Multi-Dimensional Scaling (MDS) plot for the normalized data.

```{r}
luad_matrix <- normalized_luad_data[, -1]

rownames(luad_matrix) <- normalized_luad_data$X  # Since 'X' contains gene names or IDs
colnames(luad_matrix) <- colnames(normalized_luad_data[, 2:ncol(normalized_luad_data)])


limma::plotMDS(luad_matrix, labels=NULL, pch=1,
               col = c("blue", 
                       "purple", "green")[factor(sample_type_df$`Cell Type`)])
title("Figure 1: MDS plot of different sample types of lung cancer")
legend("topleft",
       legend=levels(factor(sample_type_df$`Cell Type`)),
       pch=c(1), col=c("blue", "purple", "green"),
       title = "Sample Types", bty='n', cex=0.75)

```

![image](https://github.com/user-attachments/assets/75e2ab7c-047f-4099-bcf2-47c0958e400f)

### Model Setup

```{r}
# Ensure that the factor is correctly ordered if necessary
sample_type_df$`Cell Type` <- factor(sample_type_df$`Cell Type`, levels = c("Tumor", "MDO", "PDO"))

# Create the model design matrix
model_design <- model.matrix(~ sample_type_df$`Cell Type`)

# Display the first few rows of the design matrix
model_design[1:5,]
```

### DGE - EdgeR

#### 1.1 Calculate p-values for each of the genes in your expression set.

To evaluate the differential expression across different cell types in the lung adenocarcinoma dataset, I performed the following steps using the `edgeR` package in R:

1. **Data Preparation**:
   - Loaded count data into a `DGEList` object, specifying groups according to cell type (`Tumor`, `MDO`, `PDO`).

    ```r
    d = DGEList(counts=luad_matrix, group=sample_type_df$`Cell Type`)
    ```

2. **Estimation of Dispersion**:
   - Dispersion parameters were estimated to account for variability across samples not explained by the experimental design alone.

    ```r
    d <- estimateDisp(d, model_design)
    ```

3. **Model Fitting**:
   - Fitted a generalized linear model to the data to assess differences in gene expression.

    ```r
    fit <- glmQLFit(d, model_design)
    ```

4. **Statistical Tests**:
   - Conducted likelihood ratio tests comparing MDO and PDO groups to the Tumor group.

    ```r
    qlf.Tumor_vs_MDO <- glmQLFTest(fit, coef='sample_type_df$`Cell Type`MDO')
    qlf.Tumor_vs_PDO <- glmQLFTest(fit, coef='sample_type_df$`Cell Type`PDO')
    ```
#### 1.2 How many genes were significantly differentially expressed?

```{r}
# For MDO vs. Tumor Comparison
qlf_MDO_hits <- topTags(qlf.Tumor_vs_MDO, sort.by = "PValue",
                  n = nrow(luad_matrix))

DGE_MDO <- length(which(qlf_MDO_hits$table$PValue < 0.05))

print(paste("# of significantly differentially expressed genes MDO vs. Tumor:", DGE_MDO))

# For PDO vs. Tumor Comparison
qlf_PDO_hits <- topTags(qlf.Tumor_vs_PDO, sort.by = "PValue",
                  n = nrow(luad_matrix))

DGE_PDO <- length(which(qlf_PDO_hits$table$PValue < 0.05))

print(paste("# of significantly differentially expressed genes PDO vs. Tumor:", DGE_PDO))

```
#### 1.3 What thresholds did you use and why

In the differential expression analysis performed using `edgeR`, a quasi-likelihood model was employed to identify genes that are differentially expressed between different sample types. This type of model is particularly advantageous in RNA-seq data analysis due to its strength in handling overdispersed count data, which is common in sequencing experiments.

A p-value threshold of 0.05 was applied. A p-value of 0.05 is widely recognized as a standard benchmark for identifying statistically significant results. It implies that there is only a 5% chance that the observed differences (or more extreme) would occur if there were no true differences (null hypothesis is true).

#### 2.1 Multiple hypothesis testing - correct your p-values using a multiple hypothesis correction method. Which method did you use? And Why?

The False Discovery Rate (FDR) built into `edgeR` is employed as the method for correcting p-values for multiple hypothesis testing. FDR is designed to control the expected proportion of incorrectly rejected null hypotheses (false discoveries). This is especially important in high-throughput data like RNA-seq, where conducting thousands of tests can lead to many false leads if only raw p-values are considered.

`EdgeR` calculates the FDR using the `Benjamini-Hochberg` procedure by default when performing tests like `glmQLFTest`. This method is well-integrated into the output from `edgeR`, where the FDR values are directly provided alongside the p-values for each gene tested.

#### 2.2 How many genes passed correction?

```{r}
length(which(qlf_MDO_hits$table$FDR < 0.05))

length(which(qlf_PDO_hits$table$FDR < 0.05))
```

It appears that no genes passed the correction for false discovery rate (FDR) in both comparisons—Tumor vs. MDO (Metastasis-Derived Organoids) and Tumor vs. PDO (Patient-Derived Organoids).

#### 3.1 Show the amount of differentially expressed genes using an MA Plot

Since no genes has passed thre correction, the MA Plot is created using the pre-correction analysis.

```{r}
# For MDO vs. Tumor Comparison
edgeR::maPlot(logAbundance=qlf_MDO_hits$table$logCPM, 
              logFC=qlf_MDO_hits$table$logFC,
              de.tags=which(qlf_MDO_hits$table$PValue < 0.05),
              lowess=TRUE,
              xlab="log(counts per million)",
              ylab="log(fold-change)",
              main="Figure 2: MA Plot of significantly differentially 
              expressed genes (PValue < 0.05) for MDO vs Tumor")
legend("topright", title="Significance",
       legend=c("not significant",
                "significant (PValue < 0.05)"),
       col=c("black", "red"), pch=1, cex=0.8)
```
![image](https://github.com/user-attachments/assets/3eaff6b1-8dcc-4168-be24-a7e0cd88ab82)


I will not repeat the code here, but it is essentially the same thing for PDO:

![image](https://github.com/user-attachments/assets/bb4a8f88-dba3-4def-ad7b-98510d0bab0f)

**Figure 2** visualizes the differential expression analysis results for genes comparing Metastasis-Derived Organoids (MDO) to Tumor samples. In this plot, the log fold change (logFC) is plotted against the log counts per million (logCPM), providing a clear visualization of how gene expression varies between these two cell types. The red points indicate genes that are significantly differentially expressed with a p-value less than 0.05, highlighting those genes that stand out based on their expression changes, despite none passing the FDR correction for multiple testing. The inclusion of a LOWESS line (locally weighted scatterplot smoothing) helps to identify overall trends in the data, emphasizing systematic shifts in gene expression or potential biases.

Similarly, the MA plot in **Figure 3** for the comparison between Patient-Derived Organoids (PDO) and Tumor samples illustrates the log fold changes versus logCPM. Here again, genes with p-values less than 0.05 are marked in red, indicating significant differential expression before correction for multiple comparisons.

#### 3.2 Show the amount of differentially expressed genes using an Volcano Plot

```{r}
# Basic volcano plot setup
plot(qlf_MDO_hits$table$logFC, -log10(qlf_MDO_hits$table$PValue),
     main="Figure 4: Volcano Plot of Significantly Differentially 
     Expressed Genes MDO vs Tumor",
     xlab="Log(fold change)",
     ylab="-log10(p-value)",
     pch=20, col="grey")  # Start with all points in grey

# Highlighting significantly differentially expressed genes by p-value
points(qlf_MDO_hits$table$logFC[which(qlf_MDO_hits$table$PValue < 0.05)],
       -log10(qlf_MDO_hits$table$PValue)[which(qlf_MDO_hits$table$PValue < 0.05)],
       col="blue", pch=20)

# Highlighting significantly differentially expressed genes by FDR
points(qlf_MDO_hits$table$logFC[which(qlf_MDO_hits$table$FDR < 0.05)],
       -log10(qlf_MDO_hits$table$PValue)[which(qlf_MDO_hits$table$FDR < 0.05)],
       col="red", pch=20)

# Adding a legend to the plot
legend("topright", title="Significance",
       legend=c("Not significant",
                "Significant (PValue < 0.05)",
                "Significant (FDR < 0.05)"),
       col=c("grey", "blue", "red"), pch=20, cex=0.8)

```

![image](https://github.com/user-attachments/assets/c558f0c1-916e-4751-9bda-21edb90b875e)


Likewise for PDO:

![image](https://github.com/user-attachments/assets/a4762094-2c90-4dbf-9adc-b0fff041d8ea)


As it could be observed from the volcano plot, there are no red points, which parallels the fact that there are no genes that passed the correction.

#### 4.1 Visualize your top hits using a heatmap.

```{r}
tops <- rownames(qlf.Tumor_vs_MDO$table)[
  qlf.Tumor_vs_MDO$table$PValue < 0.05]

top_genes_MDO_matrix = t(scale(
  t(luad_matrix[which(rownames(luad_matrix) %in% tops),]) ))


if(min(top_genes_MDO_matrix) == 0){
heatmap_col = colorRamp2(c( 0, max(top_genes_MDO_matrix)),
c( "white", "red"))
} else {
heatmap_col = colorRamp2(c(min(top_genes_MDO_matrix), 0,
max(top_genes_MDO_matrix)),
c("blue", "white", "red"))
}


# annotations


unique_celltype <- unique(sample_type_df$`Cell Type`)
unique_celltypecolors <- rainbow(n = length(unique_celltype))
names(unique_celltypecolors) <- unique_celltype


unique_tissuetype <- unique(sample_type_df$`Tissue Type`)
unique_tissuecolors <- rainbow(n = length(unique_tissuetype))
names(unique_tissuecolors) <- unique_tissuetype


ha_pat <- HeatmapAnnotation(df = data.frame(cell_type = sample_type_df$`Cell Type`, 
                                            tissue_type = sample_type_df$`Tissue Type`),
                                            col = list(cell_type = unique_celltypecolors, 
                                                       tissue_type = unique_tissuecolors),
                                            show_legend = TRUE)

current_heatmap <- Heatmap(as.matrix(top_genes_MDO_matrix),
                          top_annotation = ha_pat,
                          cluster_rows = TRUE,
                          cluster_columns = TRUE,
                          show_row_dend = TRUE,
                          show_column_dend = TRUE, 
                          col=heatmap_col,
                          show_column_names = FALSE,
                          show_row_names = FALSE,
                          show_heatmap_legend = TRUE,
                          name="colour scale",
                          column_title = ("Figure 6: Heatmap of top hits across different cell types"))
current_heatmap
```

![image](https://github.com/user-attachments/assets/7b53f69d-544d-448b-b278-2504544c14e0)


The heatmap was colored using a gradient that transitions from blue (representing lower expression levels) to white (median expression levels), and then to red (higher expression levels). This color scheme was chosen to intuitively display the range of expression levels, where drastic color changes correspond to significant differences in gene expression.

Additionally, I annotated the heatmap with metadata on cell type and tissue type, providing further context to the expression data. Each cell type and tissue type was assigned a unique color, and these annotations were aligned with the corresponding columns in the heatmap. This allows for easy observation of patterns or clusters in gene expression relative to specific cell or tissue types, which could indicate shared biological functions or conditions influencing gene expression.

The resulting heatmap, titled 'Figure 6: Heatmap of top hits across different cell types,' provides a comprehensive visual summary of the data, highlighting the gene expression variances across cell types and potentially pointing to biological mechanisms involved in tumor progression and metastasis. By clustering both the rows (genes) and columns (samples), the heatmap not only displays the gene expression but also suggests groups of genes or samples that behave similarly, which could be critical for identifying new targets for therapeutic intervention or for better understanding the molecular underpinnings of cancer metastasis."