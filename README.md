# mosum

Implementations of MOSUM-based statistical procedures and algorithms for detecting multiple change points. 
This comprises the MOSUM procedure for estimating multiple mean changes from [Eichinger and Kirch (2018)](https://doi.org/doi:10.3150/16-BEJ887) and the multiscale algorithmic extension from [Cho and Kirch (2022)](https://doi.org/doi:10.1007/s10463-021-00811-5), as well as the bootstrap procedure for generating confidence intervals about the locations of change points as proposed in [Cho and Kirch (2022)](https://doi.org/doi:10.1016/j.csda.2022.107552). 
For multivariate time series, the package provides the multivariate MOSUM procedure (`mosum.mv`) and its multiscale extension with localised pruning (`multiscale.localPrune.mv`) from Cho, Kirch and Stoffregen (2026), *Multivariate data segmentation via multiscale moving sum procedures with localized pruning*.
See also [Meier, Kirch and Cho (2021)](https://doi.org/doi:10.18637/jss.v097.i08) which accompanies the R package and provides detailed guidance.

## Installation

To install `mosum` from CRAN:

```
install.packages("mosum")
```


To install the latest version from GitHub:

```
devtools::install_github("https://github.com/haeran-cho/mosum")
```

## Acknowledgement

Claude (Anthropic) has been used to merge the existing code for univariate data segmentation in this package with the code for multivariate data segmentation, i.e. the implementation of the procedures of Cho, Kirch and Stoffregen (2026).
