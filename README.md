# Choosing which records to verify for risk differences

Companion to *Which records should researchers verify to estimate risk differences? A simulation study with colorectal surgery data*.

**Question.** With a fixed number of records to check, does narrowing the range of possible risk differences also reduce point estimation error? We compared 11 verification strategies after masking outcomes in two cohorts. We also studied missing grades and conflicting outcome fields using hypothetical assignments.

**Scope.** The main error comparison was chosen after viewing results in both cohorts. We used these cohorts in development and evaluation. See [Analysis decisions](DECISIONS.md) for the original comparison, later analyses and selection history. There was no prospective registration or independent clinical validation.

## Start without participant data

Use a UTF-8 session with R 4.5 or later and `tools::sha256sum`. Run from the directory containing this file. The companion checks the ten code and documentation files and, when present, the two release metadata files against `SHA256SUMS` before each action. `--files` performs only that check.

```sh
Rscript --vanilla verify.R --summary
```

Expect switching minus random review to equal **0.000000** in CL01 and **−0.164839** in CL02, in percentage points of mean absolute error (MAE). This smoke test uses stored training moments, synthetic examples and 176 saved summary rows. It skips fitting on new draws, masking and workbook checks.

## Reproduce from source workbooks

1. Follow [Data sources](DATA.md) to obtain the three original workbooks separately. Install `readxl` and its dependencies beforehand. See [Environment and resumption](ENVIRONMENT.md).
2. Create private directories `../private/input` and `../private/output` outside this repository. Put the three workbooks in the input directory. Start with an empty output directory.
3. Run each command on one line. The first checks CL01 source fields without printing cross-tabulations. The second runs all numerical analyses. The scripts work offline. Some progress messages are in Chinese.

```sh
Rscript --vanilla verify.R --cl01 "../private/input/Base definitiva.xls"
Rscript --vanilla verify.R --excel "../private/input/Base definitiva.xls" "../private/input/journal.pone.0359416.s003.xlsx" "../private/input/pone.0208572.s001.xlsx" "../private/output"
```

4. Require a successful exit and the final 74/74 check. Replace `YYYYMMDD_HHMMSS` below with the timestamp on that run's manifest. Keep the files together.

```sh
Rscript --vanilla verify.R --manifest "../private/output/Step3.15-R0_Clinical_Manifest_YYYYMMDD_HHMMSS.csv"
```

The companion checks 70 CSVs, a report, an RDS archive, a diagnostic PDF and a log. The manifest and 106 checkpoint units are separate. It reaggregates 176 cohort–rule–mechanism rows into 22 rows of 11 metrics and checks all 242 entries against both the output table and `REFERENCE.csv` (absolute tolerance below 1e−8). This count includes identity contrasts omitted in print. It also checks denominators, grid rankings, the CL02 feasibility range and CL03 window results. Checksums verify bytes. Reported results still require interpretation.

## Read the results

MAE in percentage points, averaged over three contrasts and eight equally weighted mechanisms in 16,000 paired experiments. Smaller values indicate less error.

| Cohort | Reviewed / masked | Random | Greedy95 | Gate_Full0 | ExpectedVariance_RD |
|:--|--:|--:|--:|--:|--:|
| CL01 | 15 / 71 | 0.3122 | 0.3564 | 0.3122 | 0.3054 |
| CL02 | 5 / 23 | 0.5535 | 0.3935 | 0.3887 | 0.3591 |

Switching (Gate_Full0) always chose random review in CL01. In CL02 it reduced MAE and increased age sign errors from 13.41% to 20.20%. ExpectedVariance_RD had lower MAE than switching in both cohorts. The comparison with this variance ranking was post hoc.

[Results map](RESULTS_MAP.csv) links 42 manuscript exhibits and checks to the numerical outputs. Match the short names in `OutputTables` to the portion between `Step3.15-R0_Clinical_` and the timestamp. Multiple names are separated by a vertical bar. The four-page PDF redraws selected results. The original artwork, analytical proofs and editorial checklist require separate review. In particular, the private diagnostic for Figure 4 shows precise estimates. The manuscript uses only the signs in panel A. Do not distribute the diagnostic in its place.

## Scope of this distribution

The numerical analysis is Step3.15-R0. Step3.20-R0 provides a separate distribution of that analysis. The output prefix still names the numerical analysis. See [Release notes](#changes-for-distribution) below. Use the five documented modes of the companion. Never place personal data in issues, pull requests or CI logs.

### Changes for distribution

- `reproduce.R` reads only the explicitly selected workbooks. It derives subgroup margins, sign bounds and finite composition capacities at runtime. Window estimates are cross-checked using two local calculations. The sign-feasibility search uses a general dynamic program. For adjacent cutoffs, the script selects the five Greedy95 records before counting assignments. It checks all 32 patterns against the corresponding subset in a separate enumeration.
- `verify.R` validates local outputs and checks CL01 totals and the interpretation of the follow-up field without printing small cell counts. `REFERENCE.csv` provides aggregate simulation metrics. The code also contains fitted parameters, training moments and simulation benchmarks. These materials have no participant rows. They do not provide a guarantee of anonymity.
- Keep all generated artifacts outside the repository. The full analysis deliberately produces detailed tables for private verification. In particular, withhold small cross-tabulations, overlapping-window contrasts, local logs, checkpoints, audit plots and R archives from public distribution. The included file allowlist does not protect previously tracked files.
- OpenAI ChatGPT assisted with code, numerical checks, figure scripts and documentation. R performed the analyses. Investigators should verify the procedures against their study question and local conditions.

## Citation and rights

For a published version use the creators and version in `CITATION.cff` and cite the corresponding software version DOI when available. The paper and source datasets are separate works. Cite the original data deposits as described in DATA.md.

A released copy includes `LICENSE` and `CITATION.cff` together. If either file is missing, treat the directory as an internal review copy with no license grant from this notice. The software license covers the original code and accompanying documentation to the extent controlled by the rights holders. The license does not cover third-party data, external dependencies, the article, third-party material or rights in source data reflected in aggregate benchmarks.
