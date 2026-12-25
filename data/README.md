# Data

`analysis_data.csv` is the analysis data set of the paper: 197 exposure groups from 42 studies (29,713 participants).
The values were taken from the publications listed in Appendix B of the paper.

| Column | Content |
|---|---|
| `row` | Identifier of the group. Rows up to 144 are the EFSA data, and the following rows are the studies of the additional search. |
| `source` | `EFSA data` or `Additional search` |
| `study` | First author and year of the publication |
| `study_code` | Integer code of the study (study random effect) |
| `sex` | `female`, `male` or `combined` |
| `mean_age` | Mean age of the group in years. Groups with a mean age of 50 years or older form the older age group. |
| `UCd_GM`, `UCd_GSD`, `UCd_n` | Urinary cadmium: geometric mean (µg/g creatinine), geometric standard deviation and number of participants |
| `b2MG_GM`, `b2MG_GSD`, `b2MG_n` | Urinary β2-microglobulin: geometric mean (µg/g creatinine), geometric standard deviation and number of participants |

A GSD is empty when the publication does not report it (β2MG: 14 groups, urinary cadmium: 4 groups).
For these groups `dispersion_other.csv` gives the reported statistic (95% confidence interval of the geometric mean,
range or interquartile range) with its lower and upper value and the sample size, and `R/01_prepare_data.R` converts it
to the standard deviation of the log values (Wan et al. 2014; Higgins et al. 2024).

`groups_without_age.csv` lists the six exposure groups that were not used because the age is not reported (Table B2).
