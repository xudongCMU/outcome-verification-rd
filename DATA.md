# Source workbooks and outcome definitions

Obtain the files from the original deposits under the applicable terms. Preserve row order, sheet names and cell values. Avoid opening and saving a new copy. The MD5 values below identify the exact workbook bytes used in this analysis. They are local fingerprints, without independent authentication of remote files.

## CL01 · ANACO II

Carlos Cerdán Santacruz (2025). ANACO II, Mendeley Data, version 1. [Data](https://doi.org/10.17632/w75fnc3gjz.1) · [Article](https://doi.org/10.1007/s10151-026-03458-7) · [Repository record](https://data.mendeley.com/datasets/w75fnc3gjz/1)

- Extract `Base definitiva.xls`. Use sheet `Sheet1`, 2,389 records. MD5 of the inner workbook is `ea40468ce285c841cd10a09835cc8450`.
- The publication describes 2,388 patients. The workbook has 2,389 distinct record identifiers. Patient linkage remains unverified. We exclude missing status, missing grade among leaks and missing ASA class. There are 2,369 records and 126 grade B/C events in the masking cohort. The missing-grade sensitivity analysis expands that cohort.
- The optional check verifies six fields, the recorded leak and missing-grade totals, and the occurrence of a positive follow-up flag among graded leaks. The flag alone does not identify missing grades. No onset or grade is inferred.

## CL02 · Rectal cancer subset

Youngbae Jeon, Sun Jin Sym, Won-Suk Lee and Jeong-Heum Baek (2026). [S1 Dataset](https://doi.org/10.1371/journal.pone.0359416.s003) · [Article](https://doi.org/10.1371/journal.pone.0359416) · [Catalog record](https://datasetcatalog.nlm.nih.gov/dataset?q=0003348795)

- Use `journal.pone.0359416.s003.xlsx`, sheet `DB_Journal_submission`, 2,122 records. MD5 is `2fc57f51239bface256ebe60d6bd4b6e`.
- We included 771 rectal cancer records and 40 grade B/C events. The indicator agrees with B/C status. The ascertainment window was unclear. Interpret estimates in sparse groups with caution.

## CL03 · Rectal cancer and discordant fields

Eun Jung Park, Jeonghyun Kang, Hyuk Hur, Byung Soh Min, Seung Hyuk Baik, Kang Young Lee and Nam Kyu Kim (2018). [S1 Data](https://doi.org/10.1371/journal.pone.0208572.s001) · [Article](https://doi.org/10.1371/journal.pone.0208572) · [Catalog record](https://datasetcatalog.nlm.nih.gov/dataset?q=0001728141)

- Use `pone.0208572.s001.xlsx`, sheet `Sheet1`, 2,035 records. MD5 is `8bbffae98da41e92e11624dca6aacd9c`.
- The reference definition requires grade B/C and a nonzero subtype. The 133 reference events exclude 22 discordant records. Reclassifications and time windows are hypothetical. Timing alone cannot confirm clinical outcome status. Do not publish detailed differences between overlapping windows.

## Transformations and terms

We selected eligible records, recoded outcomes and baseline characteristics, calculated crude risk differences, simulated masking and review, and summarized hypothetical completions. The contrasts are age ≥70 versus younger, recorded male versus female sex, and higher versus lower ASA class (III–IV versus I–II in CL01, III versus lower elsewhere). CL03 coding inferences and endpoint details are described in the manuscript. These analyses do not identify causal effects.

The CL01 repository and the two linked NLM catalog entries list [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Check the applicable source record, attribution and local requirements before reuse. Credit the original investigators and identify modifications. These metadata do not determine the license for the R code, authorize disclosure of personal information or establish an ethics determination for secondary use.

Keep all workbooks, derived rows and generated outputs outside the repository. No downloads or cross-dataset patient linkage are performed. Aggregate results may still require disclosure review.
