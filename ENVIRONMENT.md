# Environment, random numbers and audit trail

## Software

Use a clean, UTF-8 R session with standard packages and `tools::sha256sum` (tested under R 4.5.0). Use R 4.5 or later for both scripts. Use Linux or a recent Windows UTF-8 environment. Keep original byte sequences and LF line breaks. The repository disables Git text conversion.

Workbook import uses `readxl`. No third-party package is needed for the summary or manifest checks. Install dependencies in advance. There is no automatic installation, data download or connection to a registry. A version inventory describes the runs below. It does not lock system libraries or compiler versions.

| Numerical run | R | readxl | cellranger | tibble | vctrs | rlang |
|:--|:--|:--|:--|:--|:--|:--|
| Windows 11, x64, project mode | 4.6.1 | 1.6.0 | 1.1.0 | 3.3.1 | 0.7.3 | 1.3.0 |
| Linux, x86-64, workbook mode | 4.5.0 | 1.4.5 | 1.1.0 | 3.2.1 | 0.6.5 | 1.1.5 |

The earlier internal Windows mode starts from a ZIP for CL01. The portable interface uses the extracted workbook. This changes the recorded input filename, byte count and file hash. For comparison use the analytical tables and numerical tolerances, rather than byte equality of archives, PDFs or logs. The original Windows archive supplies the aggregate Table 2 benchmarks. A separate output manifest is required for file-level verification of any run.

## Recreate the design

- The paired replay uses the frozen switching score. It independently rebuilds the training grid and estimates the score as a separate numerical check. The paired results do not depend on the freshly fitted coefficients.
- For cohort index c = 1, 2, mechanism index m = 1,…,8 and replicate i = 1,…,1000, the seed is `17200000 + 100000*c + 2000*m + i`. Mechanisms in order are Random, Clinical, Event, Weak, Reference, Strong, ReverseClinical and ReverseEvent. Strategies share masks and random priorities. R uses Mersenne-Twister, Inversion and Rejection.
- The training grid uses `16900000 + N`, with common random streams at equal sample size. The screening and second grids use `17100000 + Cell` with a combined cell index. Inspect the functions constructing the grids and the exported GridPlan. There are 144,000 training examples and 115,200 examples per evaluation grid, with eight mechanisms and 100 allocations per cell. Shared streams and cohort templates limit independence.
- The mean paired difference is the equally weighted average of eight within-mechanism differences. Its Monte Carlo standard error is `sqrt(sum(SE_m^2)) / 8`, where each SE_m comes from 1,000 paired differences. The calculation conditions on cohorts and the decision rule. See DECISIONS.md for other uncertainty sources.

## Resume and diagnose

Use a private output directory to which only trusted users have write access. Checkpoints are serialized R objects. Never load checkpoints or R archives from an untrusted source. Do not run concurrent jobs in the same folder.

To resume, repeat the identical full command with the same inputs, script, folder and environment. The core checks 106 checkpoint units, including input, platform and code information. An interrupted unit repeats, potentially including the entire composition enumeration. For any change in source, code, R, libraries or platform, start in a new empty folder. The checkpoint signatures cover only part of the environment. Start a fresh run when moving from the internal edition to this distribution. The new signature separates the two.

After a run, inspect the exit status and final console check. A successful status in the archive precedes creation and checking of the manifest. For a failed check, keep the log privately, verify input hashes and confirm the timestamp. The companion reads manifest-listed archives as bytes only. It cannot diagnose a mismatched scientific definition from checksums alone. Inspect the source definitions and manuscript alongside the results map.

## What stays local

The CL01 input check inspects all workbook columns locally to check for duplicate rows after excluding the record identifier. Only counts enter the corresponding diagnostic table. Full mode also reads the other two workbooks as local tables. Use private, trusted storage and an appropriate temporary directory. The optional CL01 companion check reads a six-field subset. File hashes identify the input versions used and do not verify authorization.

A clean release directory contains 13 files including SHA256SUMS. The review copy contains 11. Verify the package before opening it, and use an unmodified copy to run the companion. Preserve the entire directory including the two dotfiles. A .git directory is optional. The script does not require Git.
