# Root-diameter redundancy in the root economics space (RES)

Supporting analysis for the manuscript section that asks whether the collaboration
gradient of the RES can represent nodulation investment, and whether its loading
trait (root diameter, RD) is redundant with specific root length (SRL) and root
tissue density (RTD).

## Files

| File | Content |
|---|---|
| `Fig_RD_redundancy.R` | analysis + both figures + stats table |
| `RD_redundancy_regression.png/.pdf` | (a) observed vs predicted log10 RD from SRL + RTD; (b) residuals |
| `RES_PCA_RD_redundancy.png/.pdf` | RES PCA (a) as originally defined, (b) with RD removed, (c) with RD replaced by the nodule:root mass ratio |
| `RD_redundancy_stats.csv` | variance explained, treatment R² per axis, PERMANOVA, Procrustes, axis correlations |

## Input

`RawData/SoybeanProperties.csv` (15 pots: CK, M, NPK; 5 replicates each).
Traits are computed as in the manuscript:

* SRL = (root length/100) / root dry weight
* RTD = root dry weight / root volume
* RD = average root diameter
* RN = root nitrogen concentration
* RS = root dry weight / shoot dry weight
* Nod_root = nodule fresh weight / root dry weight
* Nod_inv = nodule fresh weight / (shoot dry weight + root dry weight)

All traits are log10-transformed, then centred and scaled before PCA.

## Run

From the repository root (`E:/Github/Soil legacy effect`):

```r
Rscript Fig.5/RD_redundancy/Fig_RD_redundancy.R
```

Requires R (>= 4.2) with `readr`, `dplyr`, `ggplot2`, `patchwork`, `vegan`,
`tibble`, `ggrepel`.

## Key results (15 pots)

**Root diameter is encoded in SRL and RTD.** log10 RD ~ log10 SRL + log10 RTD,
R² = 0.991; residual SD = 0.0053 against a raw SD of 0.0555 (about a tenfold
reduction). This follows geometrically from RD² ∝ root volume / root length
combined with SRL (length per mass) and RTD (mass per volume).

**Removing RD leaves the conservation axis intact.** PC1 scores correlate at
r = 0.990 with the original space, and the PC1 treatment R² is essentially
unchanged (0.858 vs 0.862). PC1 explains 71.7% of variance without RD versus
59.5% with it, because RD contributed little variance but loaded heavily on PC2.

**Axis 2 is not preserved, because RD was its main loading.** PC2 scores
correlate only r = 0.71 with the original axis, and PC2 treatment R² rises from
0.300 to 0.586 once RD is removed. Replacing RD with a measured nodulation trait
gives PC2 treatment R² of 0.491 (nodule:root mass ratio) and 0.402 (nodule
investment), i.e. most of the gain from removing RD is retained, while the axis
acquires a biological loading (Nod_root or Nod_inv).

| Space | Traits | PC1 % | PC2 % | PC1 treatment R² | PC2 treatment R² | PC1 r vs a | Procrustes r |
|---|---|---|---|---|---|---|---|
| a original | SRL+RTD+RD+RN+RS | 59.5 | 24.4 | 0.858 | 0.300 | 1.000 | — |
| b no RD | SRL+RTD+RN+RS | 71.7 | 23.1 | 0.862 | 0.586 | 0.990 | 0.918 |
| c RD → Nod_root | SRL+RTD+RN+RS+Nod_root | 72.2 | 22.2 | 0.925 | 0.491 | 0.979 | 0.904 |
| d RD → Nod_inv | SRL+RTD+RN+RS+Nod_inv | 66.9 | 22.7 | 0.924 | 0.402 | 0.973 | 0.885 |

All Procrustes tests P = 0.001 (999 permutations). PERMANOVA R² of the trait
matrices: 0.629 (a), 0.755 (b), 0.779 (c), 0.722 (d); all P = 0.001.
