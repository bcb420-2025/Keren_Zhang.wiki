## Data Selection 
### Selection Criteria
* Must be RNASeq data
* Must be associated with a publication
* Must be able to be retrieved computationally
* Must have good coverage
* Must not be older than ten years (quality!)
* Must have sufficient numbers of replicates
* Must be collected under interesting conditions
* Contains at least 2 classes, or conditions to enable differential expression calculation
* Must be mapped to unique human gene identifiers


### Search Parameters 
The topic that I am interested in is cancer, specifically, Non-small cell lung cancer (NSCLC). There are multiple different types of NSCLC, but I decided to focus on Lung Adenocarcinoma. Using suggestion from the lecture, I searched the Gene Expression Omnibus (GEO) for related datasets with the following  search details: 

<code>
(("adenocarcinoma of lung"[MeSH Terms] OR Lung Adenocarcinoma[All Fields]) AND ("rna"[MeSH Terms] OR RNA[All Fields])) AND ("Homo sapiens"[Organism] AND "Expression profiling by high throughput sequencing"[Filter] AND "published last year"[Filter] AND "TXT"[Supplementary Files])
</code>

### Chosen Dataset 
There were 3 dataset that I was interested in: 
* [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287504 GSE287504]
* [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270310 GSE270310]
* [https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276387 GSE276387]

<br> </br>

**Accession GSE287504:** Although it is a very interesting study that involves bulk RNA sequencing of sorted B cells from primary lung cancer, it unfortunately does not have a related publication. Thus, it has to be passed. 

**Accession GSE270310:** This study was listed in the search results, but it is not really related to lung cancer. 

**Accession GSE276387:** This study is selected as the final dataset as it successfully meets the above criteria, with the following characteristics:
* Is RNASeq data and contains raw counts
* Is associated with a [https://pmc.ncbi.nlm.nih.gov/articles/PMC11513837/#_ad93_ publication] 
* Raw Counts could be manually downloaded from GEO or retrieved using R package
* Has good coverage, as describe in "RNA-seq and data analysis" in the Methods section
* Less than 10 years old: published Oct, 2024
* Contains 17 Patient Derived Organoid samples, 5 Metastasis Derived Organoid samples, and 4 Human Tumor Samples. 
* Maps to unique human gene identifiers 
* Is homo sapiens
* Expression profiling by high throughput sequencing (Illumina HiSeq 2500, Illumina NovaSeq 6000)
* Models Lung Adenocarcinoma Metastases, as per my interest

## Docker Modification
To keep the environment consistent and reproducible, I added the following line the to Dockerfile to install the GEOQuery package. 

<code>
RUN R -e 'BiocManager::install("GEOquery")'
</code>

I then rebuilt the docker image using the following command:

<code>
docker build -t bcb420:version-2 . 
</code>

<img src="https://github.com/user-attachments/assets/c55c584e-2496-4782-8002-5defef08d453" alt=Docker update>

When trying to run the docker image with <pre><code>docker run -e PASSWORD=changeit   -v "$(pwd)":/home/rstudio/projects   -p 8787:8787   bcb420:version-2</code></pre>, I encountered the following issue related to the port already being used: 
<img src="https://github.com/user-attachments/assets/eb4c8f31-78b9-4173-8215-5019992b12cc" alt=Error Message>

I had to check docker processes with <code> docker ps</code> and manually stop the previous container with <code>docker stop <CONTAINER ID> </code>

<img src="https://github.com/user-attachments/assets/0daed439-84d6-4ac6-915e-eb98bfc386ff">

Then the problem is fixed.

## Data Import
<pre>
library(GEOquery)

data_set_geoid <- "GSE276387" 

# Obtain Data from GEO
gse <- getGEO(data_set_geoid ,GSEMatrix=FALSE)

#Sumamry of Dataset
gse@header$summary

</pre>

## Data Assessment
## Data Mapping
## Data Import
## Data Cleaning
### Outliers Removal