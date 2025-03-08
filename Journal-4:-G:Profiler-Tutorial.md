# G:Profiler Tutorial

## Exercise 1 - run g:Profiler
Perform gene-set enrichment analysis using g:Profiler with specific pathway databases and explore the results.

## Setup
- **Required File**: `Pancancer_genelist.txt`
  - Save this file in the module directory of your CBW work directory.
  - Ensure all files are saved in a personal project data folder.

## Step-by-Step Instructions

### Step 1: Launch g:Profiler
- **URL**: [g:Profiler Website](https://biit.cs.ut.ee/gprofiler/gost)

### Step 2: Input Query
- Paste the gene list from `Pancancer_genelist.txt` into the Query field.
- Ensure that the organism for analysis is set to *Homo sapiens*.

### Step 3: Adjust Parameters
- **Significance Threshold**: Set to Benjamini-Hochberg FDR with a user threshold of 0.05.
  - **Tip**: If no results, increase the threshold to 0.1, then 1, to check for successful run without significant results.
- **Data Sources**:
  - Unselect all, then select:
    - GO Biological Process (with no electronic GO annotations)
    - Reactome
    - WikiPathways

### Step 4: Run Query
- Click on the **Run query** button and address any ambiguous gene mappings if prompted.

### Step 5: Explore the Results
- View results under "Detailed Results" for GO:BP, Reactome, and WikiPathways.
- Adjust the term size for more relevant results:
  - Max term size from 10000 to 250
  - Min term size from 1 to 3

### Step 6: Save the Results
- Save results in GEM format for different term sizes:
  - **File 1**: `gProfiler_hsapiens_lab2_results_GEM_termmin3_max10000.gem.txt`
  - **File 2**: `gProfiler_hsapiens_lab2_results_GEM_termmin3_max1000.gem.txt`
  - **File 3**: `gProfiler_hsapiens_lab2_results_GEM_termmin3_max250.gem.txt`

### Step 7: Download Pathway Database Files
- Optional: Combine multiple data sources into a single GMT file for use in Cytoscape.

### Step 8: Version Control
- Record the version of g:Profiler used for analysis to ensure reproducibility.
  - **Version Example**: `g:Profiler_e111_eg58_p18_b51d8f08`

## Tips
1. Always check and record the version of tools used to facilitate future reproducibility.
2. If g:Profiler returns no results, consider relaxing the FDR threshold to test for tool functionality.
3. Save and organize all output files systematically in a results data folder for easy access and analysis continuity.