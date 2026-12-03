# Comparative Analysis of TP53 Protein Conservation Across Vertebrate Species

## Research Question

How conserved is the TP53 protein across different vertebrate species, and which functional regions show the highest levels of amino acid conservation throughout evolution?

## Introduction

The TP53 gene encodes the p53 protein, which plays an important role in regulating cell growth, responding to DNA damage, and preventing uncontrolled cell division. Because of these functions, TP53 is an important gene to study when investigating evolutionary conservation.

This project uses bioinformatics tools to compare TP53 protein sequences from 12 vertebrate species. By examining amino acid conservation and sequence identity, the project investigates how similar TP53 is across species and identifies which functional regions are the most conserved.

The analysis combines Python, Biopython, Clustal Omega, R, and Bash to retrieve biological sequences, perform multiple sequence alignment, calculate conservation, and create visualizations.

## Methods

### 1. Sequence Retrieval

TP53 protein sequences were retrieved from the National Center for Biotechnology Information (NCBI) using Python and Biopython. The analysis included 12 vertebrate species representing mammals, birds, amphibians, and fish.

The human TP53 protein sequence (accession NP_000537.3) was used as the reference sequence. Candidate RefSeq protein records were selected based on sequence length and annotations to identify suitable full-length TP53 sequences.

### 2. Multiple Sequence Alignment

The 12 protein sequences were aligned using Clustal Omega through the EMBL-EBI REST API. The alignment was performed automatically using a Python script.

The final alignment contained 412 positions.

### 3. Conservation Analysis

Python was used to calculate amino acid conservation at each alignment position. Conservation was calculated by identifying the most common amino acid at each position and determining its percentage among sequences without gaps.

Positions represented by at least 10 of the 12 species were used for the main conservation analysis. Sequence coverage was also calculated to show how many species contributed to each position.

### 4. Functional Region Analysis

Human TP53 amino acid positions were mapped to the multiple sequence alignment. Five functional regions were compared:

- Transactivation domain (positions 1–61)
- Proline-rich region (positions 64–92)
- DNA-binding domain (positions 102–292)
- Tetramerization domain (positions 325–356)
- C-terminal regulatory domain (positions 363–393)

Regional conservation was calculated using positions represented by at least 10 species.

### 5. Pairwise Sequence Identity

Python was used to calculate pairwise amino acid identity between every pair of species. Positions containing a gap in either sequence were excluded from each pairwise comparison.

The results were saved as a 12 × 12 identity matrix.

### 6. Data Visualization

R and the ggplot2 package were used to create four visualizations:

- Overall TP53 amino acid conservation
- Sequence coverage across alignment positions
- Conservation across functional regions
- Pairwise sequence identity heatmap

### 7. Workflow Automation

A Bash script was created to automate the complete workflow, including sequence retrieval, alignment, analysis, and visualization.

## Results

### 1. Overall TP53 Conservation

A total of 12 TP53 protein sequences were successfully retrieved and compared. The multiple sequence alignment contained 412 positions.

The average amino acid conservation across all alignment positions was 74.61%. When considering only positions represented by at least 10 species, average conservation was 75.25%. A total of 358 positions met this coverage requirement.

The analysis identified 10 positions with 100% conservation across all 12 species.

### 2. Functional Region Conservation

The DNA-binding domain showed the highest average conservation at 83.96%, followed by the tetramerization domain at 74.48%.

The C-terminal regulatory domain had an average conservation of 68.72%, while the transactivation domain had 62.21%. The proline-rich region showed the lowest average conservation at 55.44%.

| Functional Region | Average Conservation |
|---|---:|
| Transactivation Domain | 62.21% |
| Proline-Rich Region | 55.44% |
| DNA-Binding Domain | 83.96% |
| Tetramerization Domain | 74.48% |
| C-Terminal Regulatory Domain | 68.72% |

### 3. Pairwise Sequence Identity

Pairwise comparisons showed that closely related species generally had higher TP53 sequence identity.

Examples included:

- Dog and cat: 87.40%
- Xenopus tropicalis and Xenopus laevis: 88.67%
- Human and rabbit: 86.92%
- Human and medaka fish: 44.18%
- Human and fugu fish: 45.87%

These results demonstrate differences in TP53 sequence similarity across the vertebrate species included in the study.

### 4. Visualizations

Four graphs were generated using R:

1. `tp53_conservation.png` – amino acid conservation across alignment positions.
2. `tp53_coverage.png` – sequence coverage across alignment positions.
3. `tp53_functional_regions.png` – conservation across the five functional regions.
4. `tp53_pairwise_identity.png` – pairwise identity heatmap across all 12 species.

## Discussion

The results show that TP53 is relatively conserved across the vertebrate species examined. The average conservation of 74.61% across all alignment positions suggests that many amino acids have remained similar throughout evolution.

The DNA-binding domain was the most conserved functional region, with an average conservation of 83.96%. This finding is consistent with the important role of this domain in allowing p53 to interact with DNA and regulate gene expression. Changes in this region may affect important protein functions, which could help explain its strong evolutionary conservation.

In contrast, the proline-rich region showed the lowest average conservation at 55.44%. This suggests that this region has experienced more amino acid variation among the species included in the analysis. However, only 19 of its 29 positions met the minimum coverage requirement, so this result should be interpreted cautiously.

Pairwise identity results also showed that species with closer evolutionary relationships generally shared greater TP53 sequence similarity. For example, the two Xenopus species had 88.67% identity, while human TP53 showed lower identity with the two fish species.

### Limitations

This study has several limitations:

- Only 12 vertebrate species were included, and mammals were more heavily represented than other vertebrate groups.
- Some species could not be included because suitable full-length RefSeq protein records were not identified.
- One fish sequence (Takifugu rubripes) came from a predicted RefSeq record rather than a curated record.
- Sequence selection was based on available annotations and length criteria rather than experimental confirmation of orthology.
- Functional region boundaries are approximate and may vary between scientific annotations.
- Conservation and sequence identity describe sequence similarity but do not directly measure protein activity or biological function.

## Conclusion

This project demonstrates that TP53 protein sequences are conserved across a range of vertebrate species, with the DNA-binding domain showing the highest average conservation.

The findings support the idea that important functional regions of p53 have experienced strong evolutionary constraints. Combining Python, Biopython, Clustal Omega, R, and Bash made it possible to retrieve, align, analyze, and visualize biological sequence data through a reproducible bioinformatics workflow.

Overall, this project demonstrates how computational tools can be used to investigate evolutionary relationships and protein conservation across species.

## Software and Tools

The following tools and packages were used:

- Python 3.8.20
- Biopython 1.83
- pandas 2.0.3
- NumPy 1.24.4
- Matplotlib 3.7.5
- Seaborn 0.13.2
- R 4.2.3
- ggplot2 4.0.4
- Clustal Omega through the EMBL-EBI REST API
- Bash
- pytest 8.3.5

## How to Run the Project

1. Activate the Python environment containing the required packages.
2. Open Terminal in the main project directory.
3. Run the complete workflow using:

```bash
bash bash/run_analysis.sh
```

The script automatically retrieves TP53 sequences, performs multiple sequence alignment, calculates conservation and pairwise identity, analyzes functional regions, and generates visualizations.

## Testing

The project includes automated tests written with pytest.

Run the tests using:

```bash
pytest -v
```

All seven tests passed during project validation.

## Project Files

- `data/` – Retrieved TP53 protein sequences.
- `python/` – Python scripts for retrieval, alignment, and analysis.
- `R/` – R visualization script.
- `bash/` – Automated analysis workflow.
- `results/` – Alignment files, analysis tables, and graphs.
- `tests/` – Automated project tests.
- `README.md` – Project documentation.