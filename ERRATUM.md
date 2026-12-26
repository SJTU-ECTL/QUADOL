# Erratum: Correction to the Average Runtime Results in Table V of QUADOL

An error has been identified in the Average Runtime results reported in Table V of our QUADOL paper.

This error occurred during the experimental data aggregation process in Microsoft Excel. Due to an oversight, the calculation formulas, rather than their evaluated numerical values, were inadvertently copied into the corresponding cells. Consequently, the reported runtime values did not accurately reflect the actual experimental results and exhibited an erroneous ratio of approximately 2:1:1.5 among the three methods.

The corrected Average Runtime results are provided below.

**Corrected Average Runtime Results in Table V (in seconds)**

| Benchmark | Xiang's Method | ALSRAC | QUADOL+ |
|---|---:|---:|---:|
| apex1 | 1946 | 478 | 515 |
| apex3 | 2211 | 519 | 632 |
| apex4 | 5396 | 789 | 1164 |
| C3540 | 501 | 239 | 267 |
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
| **Arithmean** | **2071** | **437** | **584** |

Based on the corrected results, QUADOL+ achieves a reduction of approximately 71.78% in average runtime compared with Xiang's Method, while its average runtime is approximately 1.336 times that of ALSRAC.

The corrected results demonstrate better relative runtime performance of QUADOL+ than originally reported and do not alter the overall conclusions regarding runtime performance.

We sincerely apologize for this oversight and any confusion caused by the incorrect results. We appreciate the careful examination of our work and the identification of this error.
