# Erratum: QUADOL — A Quality-Driven Approximate Logic Synthesis Method Leveraging Dual-Output LUTs for Modern FPGAs

## 1. Correction to Table V

During the aggregation of the Average Runtime results in Microsoft Excel, calculation formulas were inadvertently copied instead of their evaluated numerical values, resulting in incorrect runtime values in Table V.
The corrected Average Runtime results are presented below.

**Corrected Table V: Average Runtime (s)**

| Benchmark | Xiang's Method | ALSRAC | QUADOL+ |
|---|---:|---:|---:|
| apex1 | 1946 | 478 | 515 |
| apex3 | 2211 | 519 | 632 |
| apex4 | 5396 | 789 | 1164 |
| cps | 730 | 323 | 396 |
| dalu | 305 | 211 | 220 |
| des | 8124 | 1082 | 1171 |
| ex5p | 2098 | 497 | 1324 |
| rd84 | 115 | 129 | 168 |
| rot | 152 | 186 | 211 |
| seq | 5385 | 835 | 1077 |
| table3 | 917 | 323 | 372 |
| table5 | 664 | 280 | 308 |
| vda | 449 | 232 | 355 |
| **Arithmean** | **2192** | **453** | **609** |

Based on the corrected results, QUADOL+ achieves a reduction of 72.23% in average runtime compared with Xiang's Method, while its average runtime is approximately 1.35 times that of ALSRAC.

The corrected results demonstrate better relative runtime performance of QUADOL+ than originally reported and do not alter the overall conclusions regarding runtime performance.

## 2. Corrections to Fig. 5 and Fig. 7

An inconsistent unit conversion was identified during the post-processing of the experimental results in Fig. 5 and Fig. 7.
Specifically, the MRED values of all methods in the affected comparisons, except for EvoApproxLib, were inadvertently divided by a factor of 100. A scaling error also affected the reported ER values.

The affected data have been corrected, and both figures have been regenerated using consistent units across all methods.
The corresponding numerical descriptions in the manuscript have also been updated.

After reviewing the corrected experimental results, we found that these corrections do not alter the qualitative interpretation of the figures or any conclusions in the paper.
The corrected figures and revised numerical descriptions are available in the updated author version of the paper.

## 3. Revised Manuscript

The revised manuscript incorporating the above corrections is available on our official website:

[Revised Manuscript (PDF)](https://gc.sjtu.edu.cn/~wkqian/papers/QUADOL_A_Quality-Driven_Approximate_Logic_Synthesis_Method_Leveraging_Dual-Output_LUTs_for_Modern_FPGAs_DATE.pdf)

We sincerely apologize for these errors and any confusion they may have caused. We appreciate the careful examination of our work and the identification of these issues.
