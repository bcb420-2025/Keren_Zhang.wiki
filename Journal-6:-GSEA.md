# GSEA Assignment

## Task

To perform a GSEA preranked analysis for the [mesenchymal vs immuno rank file](https://github.com/bcb420-2020/Student_Wiki/blob/master/MesenvsImmuno_RNASeq_ranks.rnk) and the genesets from the [Bader Lab genesets](http://download.baderlab.org/EM_Genesets/) collection from January 1, 2025 using the following parameters:
* maximum geneset size of 200
* minimum geneset size of 15
* gene set permutation

### Time
Date: March 18th, 2025

Estimated Time: 1 hour

Time Taken: 2.5 hours

## GSEA
### Setup
Downloaded the GSEA software from the [GSEA website](https://www.gsea-msigdb.org/gsea/downloads.jsp)

### Load Data
![image](https://github.com/user-attachments/assets/21e02426-cde7-492c-a667-b351cff2b5d2)

The gmt and the rnk file is loaded into the software. 

### Run GSEA
Run GSEA using the following parameters:
![image](https://github.com/user-attachments/assets/55f1b671-81d0-4ab6-9222-a59b346f183b)

## Homework Questions
### 1. Explain the reasons for using each of the above parameters.
- **Rank File:** The ranked list is crucial for GSEA because the analysis method evaluates whether sets of genes (defined by gene sets) are statistically significantly concentrated at the top or bottom of the list, indicating association with one of the conditions under study.
- **Maximum Geneset Size of 200:** By limiting the size to 200 genes, the analysis avoids the inclusion of overly broad gene sets that could introduce noise into the results. This size threshold helps maintain the specificity of the analysis, making it more likely that if a gene set is identified as significantly enriched, it is closely related to the biological or clinical phenotype being studied.
- **Minimum Geneset Size of 15:** A minimum threshold helps ensure that each gene set has enough members to provide statistical reliability. With at least 15 genes, a gene set is more likely to represent a robust biological pathway or process, and its enrichment in the data can be interpreted with greater confidence. This size helps balance between not missing potentially interesting biological signals and avoiding spurious results from overly small clusters of genes.
- **Gene Set Permutation:** Tests whether the rank distribution of genes within a particular set is different from what would be expected by chance in the given ranked list.


### 2.1 What is the top gene set returned for the Mesenchymal sub type? 
#### What is its pvalue, ES, NES and FDR associated with it.
 *  pvalue: 0.000
 * ES: 0.86477774
 *  NES: 2.57
 *  FDR: 0.000
#### How many genes in its leading edge?
145
#### What is the top gene associated with this geneset.
[FBN1](https://ensembl.org/Search/Results?q=FBN1)

![image](https://github.com/user-attachments/assets/fa380196-d0b1-463c-bfa7-691f96252c05)

![image](https://github.com/user-attachments/assets/9ca0d97c-653e-42c1-9ee1-b89ba59700ee)
![image](https://github.com/user-attachments/assets/7339e964-4472-408e-958f-3cbb1e7e4b2b)

### 2.2 What is the top gene set returned for the Immunoreactive subtype?
#### What is its pvalue, ES, NES and FDR associated with it.
 *  pvalue: 0.000
 * ES: -0.8557666
 *  NES: -2.8742568
 *  FDR: 0.000
#### How many genes in its leading edge?
79
#### What is the top gene associated with this geneset.
[PROCR](https://ensembl.org/Search/Results?q=PROCR)

![image](https://github.com/user-attachments/assets/62f0ead8-4e28-40c2-9af9-b4f6cc26353b)

![image](https://github.com/user-attachments/assets/dc971e0c-36ea-4068-ae11-de8486fe5fda)

![image](https://github.com/user-attachments/assets/dcf0629d-5625-4f8e-8a17-7c1ca0338f2d)



