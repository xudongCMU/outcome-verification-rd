# Analysis decisions and timing

This study was not preregistered. Both masking cohorts informed development and evaluation. **We chose the main comparison for reporting after seeing its results in both cohorts.** The initial comparison remains in the manuscript.

This retrospective record follows the project sequence documented in the analysis archives. Step numbers identify stages. The 31 December 2026 date on the Step3.15-R0 run records numerical reproduction only. It cannot date earlier decisions or establish prospective registration.

## What changed

1. **Initial question (Step1.163–1.165).** We compared Greedy95 with random review on the mean proportional narrowing of identification intervals for three crude risk differences by age, sex and American Society of Anesthesiologists (ASA) class. Greedy95 aims to protect the least improved contrast while retaining at least 95% of the attainable mean narrowing at each review count.

2. **Rule development and reuse of cohorts (Step1.169–1.175).** We used templates based on CL01 and CL02 to train a score for the difference in estimation error between Greedy95 and random review. Among 27 candidate rules, Gate_Full0 ranked first for lowest maximum regret at screening and fifth on a second synthetic grid. We retained the screening choice. It selects Greedy95 when high ASA prevalence is at most 10% and the score is negative. Otherwise it selects random review. We evaluated the rule using the same two source cohorts. Neither the second grid nor the cohort analyses establish external validity.

3. **Reporting decision (Step1.176).** After examining both cohorts, we prioritized Gate_Full0 minus random review on mean absolute error (MAE). Ridge logistic regression supplied probabilities for unresolved outcomes. We averaged absolute errors across the age, sex and ASA contrasts and weighted eight masking mechanisms equally. We masked 3% of records and rounded the 20% review budget up to 15 of 71 masked records in CL01 and 5 of 23 in CL02. A negative MAE difference favors switching.

4. **Additional analyses (Step2).** We examined simpler rules, variance rankings, probability sampling, alternative estimators, finite optimality and the incremental changes when adding Greedy95 components in a fixed order. The comparisons with P10_VisibleStructure, Uncertainty and ExpectedVariance_RD were post hoc. We also studied missing grades in CL01 and conflicting fields in CL03 under hypothetical outcome assignments, dependence assumptions and alternative windows. These analyses did not adjudicate clinical outcomes.

5. **Post hoc checks during manuscript review (Step3.12–3.14).** Internal review prompted additional diagnostics. Step3.14 added the no-review baseline, a hindsight calculation of the minimum reviews needed to establish all three signs in CL02, and adjacent time windows in CL03. These checks did not determine the original selection rule or the main reporting comparison.

6. **Reproduction and reporting (Step3.15–3.17).** Step3.15-R0 replayed the paired experiments using fixed score coefficients and regenerated training and both synthetic grids separately. Step3.16 and Step3.17 reconciled manuscript files and clarified source definitions, retaining the results. No independent cohort was added.

7. **Software distribution (Step3.18–3.19).** We separated private source checks from public documentation. Subgroup counts and sign-bound coefficients are computed from the workbooks. We retained the original selection rules, seeds, comparison and estimators. The distribution process adds no registration or independent validation.

## How to audit the interpretation

The full run writes `Chronology` and `Scope`. Inspect `GridPlan` and `GridRanks` for rule selection, `Table2` and `PairedCells` for both comparisons, and `PrePost`, `CL02Histogram` and `AdjacentCL03` for the later checks. The summary-only mode uses stored aggregates.

In CL01, Greedy95 narrowed intervals more than random review but had higher MAE. In CL02, switching reduced average error while increasing sign errors for age. ExpectedVariance_RD achieved lower MAE than switching in both cohorts. Monte Carlo standard errors describe simulation variability conditional on the cohorts and rules. They do not account for sampling participants, fitting the switching score or choosing which results to emphasize.

8. **Disclosure review (Step3.20).** We withheld selected subgroup counts, complementary cells and paired-window magnitudes in the article. The private workbook run retains full calculations. A general dynamic program now checks sign feasibility without fixing the direction or the group event margins. For the post hoc adjacent-window comparison, the earlier routine stored the maximum count over all subsets. We now score the selected Greedy95 subset directly, compare each pattern with its enumerated counterpart and verify attainment of the maximum. The rule does not see those comparisons when selecting records. These checks do not constitute validation on new cohorts.
