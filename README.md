MSc in Applied Bioinformatics, Democritus University of Thrace.

# Transmembrane-Region-Prediction-R
Prediction of potential transmembrane regions in protein sequences using R, based on amino acid hydrophobicity and sliding window analysis. The program supports user-defined sequences and includes three synthetic tests, graphical visualization and comparison of the PD-L1 prediction with UniProt reference data.


## Objective

Prediction of potential transmembrane regions in protein sequences based on amino acid hydrophobicity.

## Methodology

- Hydrophobicity values taken from the `hydrophobicity.txt` file and incorporated into the R code.
- Hydrophobicity classification and symbolic representation of amino acids.
- Protein sequence validation.
- Sliding window of 19 consecutive amino acids with a step size of 1, based on the approach described by Kyte and Doolittle (1982, pp. 107 and 119).
- Calculation of mean hydrophobicity for each window.
- Comparison of four thresholds: 0.50, 0.60, 0.65 and 0.75.
- Identification of highly hydrophobic windows and grouping of consecutive positive windows into potential transmembrane regions using a threshold of 0.75.
- Graphical visualization of the results.

All overlapping windows are retained. The selected thresholds are exploratory and are not validated biological cutoffs.

## Testing

Three synthetic protein sequences were used to test the algorithm:

- Test 1: Detection of one candidate region.
- Test 2: No candidate regions.
- Test 3 Detection of two candidate regions.

All three tests produced the expected results.

## Experimenting with Protein Sequences

Section 13 allows users to experiment with the algorithm by replacing the example sequence directly in the R code.

## PD-L1 Application

The algorithm was also applied to the PD-L1 protein to evaluate how closely the prediction matches the UniProt reference data.

| Parameter | Result |
|---|---|
| UniProt transmembrane region | 239–259 |
| Highest-scoring predicted window | 241–259 |
| Maximum mean hydrophobicity | 0.8158 |
| Reference coverage | 90.48% |
| Prediction overlap | 100% |

The algorithm also detected an additional hydrophobic window at positions 3–21. According to UniProt, the signal peptide is located at positions 1–18. These two regions share 16 amino acid positions (3–18).

This illustrates a limitation of the method: hydrophobicity alone cannot distinguish signal peptides from transmembrane segments.

The comparison is based on the UniProt annotation and does not constitute independent experimental validation.

## Interactive Protein Sequence Analysis

Section 15 allows users to enter one or more protein sequences through standard input without modifying the code.

Each sequence is validated and analyzed independently.

- Minimum sequence length: 19 amino acids.
- Uppercase and lowercase letters are accepted.
- Numbers and unsupported amino acid symbols are not accepted.
- No predefined maximum number of sequences.

## How to Run

Open the `Transmembrane_Region_Prediction.R` script and execute the sections sequentially.

Run the final command separately when pasting the code into the R console:

```r
input_results <- run_standard_input()
```

Enter a protein sequence and press Enter.

- Select **1** to run the analysis.
- Select **2** to add another protein sequence.

No external R packages are required. The `hydrophobicity.txt` file is provided for reference and is not required for execution.

## References

- Glykos, N. M. UNIX/Linux course material, MSc in Applied Bioinformatics, Democritus University of Thrace, including the hydrophobicity.txt file.
- Kyte, J. and Doolittle, R. F. (1982). A simple method for displaying the hydropathic character of a protein. Journal of Molecular Biology, 157(1), 105–132. https://doi.org/10.1016/0022-2836(82)90515-0
- UniProt – PD-L1 (Q9NZQ7): https://www.uniprot.org/uniprotkb/Q9NZQ7/entry
