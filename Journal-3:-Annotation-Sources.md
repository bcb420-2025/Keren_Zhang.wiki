# The Cancer Genome Atlas (TCGA)

### Time
Date: Feb 20th -Feb 24th, 2025 

Estimated Time: 10 hour 

Time Taken: 7 hours 

### 1. What sort of data is it? What sort of information does it offer?
TCGA provides comprehensive genomic profiles across many types of data for each of over 11,000 tumors from 33 of the most prevalent forms of cancer. Each step in the characterization pipeline generated numerous data points, such as:
* **_Clinical Data:_** 
  * Includes comprehensive patient information such as demographic details, treatment histories, and survival data.
* **_Biospecimen Data:_**
  * Information about how samples were processed and handled, which is crucial for understanding the quality and characteristics of the molecular data derived from these samples.
* **_Pathology Reports:_**
  * Detailed reports for select cases that provide insights into the histological findings and the pathologist's interpretations, which are key for validating molecular research findings.
* **_Molecular Characterization Data:_** This encompasses a wide range of genomic and molecular data types, including:
  * Genomic DNA Sequencing: Both low-pass and whole genome sequencing of tumors, providing insights into genetic alterations.
  * Exome Sequencing: Focused sequencing of the coding regions of the genome, which are rich with mutations that can alter protein function.
  * Copy Number Variation: Data from SNP microarrays that help in identifying genomic regions that have gained or lost DNA segments, impacting gene dosage.
  * Methylation: Information on DNA methylation patterns that affect gene expression without altering the DNA sequence.
  * miRNA and mRNA Expression: Sequencing data that reveal the levels of miRNA and mRNA, important for understanding the regulation of gene expression and its impact on cancer.
  * Protein Expression: Data from reverse-phase protein arrays that provide protein levels in tumor samples, essential for linking genetic changes to functional protein changes.
* **_Imaging Data:_**
  * Includes diagnostic images from tissue slides and radiological scans like MRI, CT, and PET scans, providing a visual assessment of the cancer’s physical characteristics.
* **_Derived Data:_** 
  * Such as mutation calls, gene expression levels, and methylation profiles. These are processed from raw sequencing data and are crucial for bioinformatics analyses.

### 2. When and where was it published? Was it published?
* The TCGA project was launched in 2006, and data collection and publication have been ongoing. 
* The TCGA Pan-Cancer Atlas findings were published in a collection of 27 papers in 2018, primarily in the journals Cell and its associated journals.
  * The entire collection of papers comprising the PanCancer Atlas are available through a [portal on cell.com](http://www.cell.com/pb-assets/consortium/PanCancerAtlas/PanCani3/index.html%20) 
* Three summary papers published on April 5, 2018, recap the core findings, and marked the culmination of the TCGA program, which was formally completed in 2018.
  * [Cell-of-Origin Patterns](http://www.cell.com/cell/fulltext/S0092-8674(18)30302-7?utm_campaign=STMJ_1522958526_SC&utm_channel=WEB&utm_source=WEB&dgcid=STMJ_1522958526_SC)
  * [Oncogenic Process](http://www.cell.com/cell/fulltext/S0092-8674(18)30313-1?utm_campaign=STMJ_1522958526_SC&utm_channel=WEB&utm_source=WEB&dgcid=STMJ_1522958526_SC)
  * [Signaling Pathways](http://www.cell.com/cell/fulltext/S0092-8674(18)30359-3?utm_campaign=STMJ_1522958526_SC&utm_channel=WEB&utm_source=WEB&dgcid=STMJ_1522958526_SC)
![image](https://github.com/user-attachments/assets/098b8017-9b93-4a3a-9ef2-6cba7c57d922)

### 3. Is this annotation set updated regularly or is it a static source?
Since TCGA has officially concluded, the Pan-Cancer Atlas itself is a static source. However, the data continues to be used and referenced in new research. Additionally, the datasets are maintained in databases like the Genomic Data Commons (GDC) where they can be combined with new data for ongoing research.

### 4. Where can I find this data? (link to the download web address or ftp site or publication where it can be found)
The TCGA data, including the Pan-Cancer Atlas, is not hosted on an FTP site for direct download due to the size and complexity of the data, as well as the need for controlled access to sensitive patient information. Instead, the data is available through the Genomic Data Commons (GDC) Data Portal.
![image](https://github.com/user-attachments/assets/910610e6-f1a6-460b-bfea-541ad70f2261)
* [Genomic Data Commons (GDC)](https://portal.gdc.cancer.gov/) Portal:
  * data can be accessed via the GDC Portal, which provides user-friendly access to both open and controlled data. The portal offers tools for searching, viewing, and downloading the comprehensive datasets collected by TCGA.
* [GDC Data Transfer Tool](https://docs.gdc.cancer.gov/Data_Transfer_Tool/Users_Guide/Getting_Started/)
  * For downloading large datasets, the GDC Data Transfer Tool could be used. It is designed to support high-volume data transfer, providing a more efficient way to download data than a web browser.
* [GDC APIs](https://docs.gdc.cancer.gov/API/Release_Notes/API_Release_Notes/)
  * For programmatic access, GDC provides APIs (Application Programming Interfaces) that allow researchers to query and download data based on specific parameters and needs.


### 5. How is the data formatted and released? Does it exist in some sort of standard file format?
The data from the Pan-Cancer Atlas is available in standard bioinformatics file formats, including raw sequencing data (BAM), variant data (VCF), gene expression (TXT, CSV), protein expression data, and images (SVS for slide images), etc. 

### 6. What identifiers are associated with these annotations?
The TCGA Pan-Cancer Atlas annotations are associated with a variety of identifiers that help track and organize the extensive data collected for each sample. These identifiers ensure precise linkage of genomic data with corresponding clinical information, biospecimen details, and other relevant data types. For instance: 
- **[TCGA Barcode](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/)**: Unique identifier for each sample incorporating project, site, and sample details.
- **[UUID (Universally Unique Identifier)](https://docs.gdc.cancer.gov/Encyclopedia/pages/UUID/)**: 128-bit identifier used across the GDC to track files and samples.

### More Information
* [Pan-Cancer Atlas](https://www.cell.com/pb-assets/consortium/pancanceratlas/pancani3/index.html)
* [NIH completes in-depth genomic analysis of 33 cancer types](https://www.cancer.gov/news-events/press-releases/2018/tcga-pancancer-atlas)