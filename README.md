# Beyond Average Dice

Data and Python code for *Beyond Average Dice: A Critical Review of Fusion Ablations and Sequence Dependence in Brain Tumor Segmentation* by Milad Rostamian and Motahare Shekari.

## Review data and code, version 10.5

[Zenodo archive and DOI](https://doi.org/10.5281/zenodo.25505441) · [GitHub revision archived in Zenodo](https://github.com/milad67/Beyond-Average-Dice/tree/d6bf3f9cd163bb84976a8622a40cfad08159aa7a)

To cite the dataset, use Rostamian, M., & Shekari, M. (2026). *Beyond Average Dice — Data and code for a critical review of fusion ablations and sequence dependence in brain tumor segmentation* (Version 10.5) [Data set]. Zenodo. https://doi.org/10.5281/zenodo.25505441

Start with [extraction.csv](extraction.csv) for R identifiers in the paper. Each row combines the comparison, source table, reference, variant and scores. R1 to R227 cover 223 distinct comparisons in the initial 50 reports. A comparison can have more than one metric. The report ID in Table 6 refers to a paper. The R identifier refers to a metric row. For example, R119 and R120 refer to different loss terms in Table 2 of report 34.

| Question | Files |
| --- | --- |
| Which articles contributed to each analysis? | [Report register](report_status.csv), [evidence copies](sources.csv), [core catalogue](all_reports.csv) |
| Which scores produced the 112 profiles? | [All 1,680 input sets and 5,040 regional scores](subsets.csv) |
| How were the 54 paired comparisons calculated? | [Input scores for ET](Paired/Analysis/expanded_cells_ET.csv), [contrasts](Paired/Analysis/expanded_results.csv), [sensitivity analyses](Paired/README.md) |
| What did the searches retrieve? | [Core update](update_screen.csv), [paired search hits](Paired/Search/retrieval.csv), [eligibility decisions](Paired/Search/screen.csv) |
| Which terms govern reuse? | [Code and table licences](LICENSE.md) |

Run python3 build_extraction.py to regenerate the table and python3 build_extraction.py --check to check it without writing. This release preserves the scores and study selection of version 10.4. The three case illustrations are separate from the review analyses. The archive contains no individual MRI images, masks or model checkpoints.

## Paired evidence

The [paired analysis](Paired/README.md) adds 28 comparisons from 11 reports to 26 core comparisons. Across 19 reports, 25 of 54 comparisons improved enhancing-tumor Dice on all 15 input sets. Withholding contrast-enhanced T1 produced a larger full-input penalty in 10 of these 25. Excluding repeated baseline profiles left 3 of 11. Four of the 219 supplementary search records remain unresolved. The 66-report core is fixed. The [retrieval log](Paired/Verification/batch10.csv) gives the 46 final decisions. [Regional results](Paired/Analysis/regional10.csv) cover all three tumor regions.

The [source index](Paired/Verification/score_check.csv) links the nine profiles from the final retrieval to their original tables. The [mean checks](Paired/Verification/printed_means10.csv) show the rounding allowance for each regional mean. The checks did not change the extracted scores or results.

Use the commands in Paired/README.md after running the core scripts below. Analysis/expanded_results.csv in that directory stores the increase in the removal penalty. Its sign is opposite to the manuscript contrast A. The 61-comparison sensitivity set is separate. This repository distributes numerical evidence and scripts. It excludes patient images, weights and third-party papers.

## Audit the main results

Run python3 check_review.py from this directory with Python 3.10 or later. It uses the standard library and the archived CSV files. The script reconstructs T1ce contrasts from individual scores.

- The [report register](report_status.csv) lists 66 core reports and 11 additional reports in the primary paired analysis. It distinguishes the bibliographic record from the evidence copy. Publication format does not certify peer review. The numeric columns count entries in the 38-profile and 54-comparison analyses.
- The [matching assessment](protocol_review.csv) covers 42 candidate operator comparisons from 16 reports. One comparison documented identical cases. None documented all assessed conditions. Unknown means the evidence did not establish a match.
- T1ce contributed more to enhancing-tumor Dice on average across seven matched inputs than on removal from the full input in 36 of 38 profiles.
- Among the 25 comparisons with gains on all 15 inputs, four increases in the T1ce penalty exceeded one point. Three had identical baseline profiles across reports and one shared a baseline within MESG-Net. Profile identity refers to the 15 displayed enhancing-tumor scores. It does not establish that weights or cases were shared.
- Removing every comparison in a repeated group left 26 comparisons. Eleven gained on all input sets. Three of these, from two reports, had larger penalties (0.10 to 0.36 points). Keeping only the standard U-Net reference for FMC-Net in the full analysis left 53 comparisons, 24 gains on all sets and 10 increases among those gains.

## Architecture diagrams

[Diagram sources](Diagrams/architecture_sources.csv) link Figures 4, 5 and 8 to the original methods. To draw the vector diagrams, install ReportLab and Pillow in a Python 3.10+ environment and run the following command from the repository root. Use Arial or Liberation Sans for the original typography.

~~~sh
python3 Diagrams/architecture.py
~~~

The script writes PDF files to Diagrams/figures/ and SVG files to Diagrams/vector/. The public copy of Figure 8 uses sequence labels in place of the MRI panels. The manuscript uses MRI from case B. No model inference is needed.

MMITS (S031) changes several components relative to RFNet. The 15 input sets for both models enter comparison 54. MCU-Net (S150) reports sequential additions as means. Its three individual profiles illustrate sequence dependence in Figure 13. The primary paired analysis and all numerical results are unchanged.

## Reproduce the core results

Use Python 3.10 or later. No additional packages, network access or model files are required for the numerical analysis. Run in a fresh copy. The scripts overwrite the derived CSV files.

~~~sh
python3 analyse.py
python3 check_results.py
~~~

## Trace a result

1. Find the report number in all_reports.csv and its paper and evidence copy in sources.csv. For IDs 1–50, use row_index.csv to locate the published comparison in ablations.csv. Each E identifier groups metrics for one comparison. For example, report 3 (mmFormer) starts at R5. Report 5 is a different study.
2. For a profile, join subsets.csv on source, BraTS edition and configuration. Read masks as text in FLAIR, T1, T1ce, T2 order. The mask 1101 omits only T1ce. Dice is in percentage points on a 0 to 100 scale.
3. For each region, L is the full score minus the score after removing one sequence. C averages the contribution of that sequence over seven nonempty sets of remaining sequences. See summary.csv and matched_contexts.csv.
4. For one of the 26 comparisons in pair_index.csv, A is the gain without the sequence minus the gain with it. For GSS with mmFormer on BraTS 2020, the ET row in paired.csv gives 0.65 minus 1.67, or −1.02 points. A negative value means a larger removal penalty. See interaction.csv for the seven contexts.
5. The 26 comparisons come from eight reports. Shared controls and overlapping cases limit inference. See protocol_review.csv for the 42 operator comparisons and 26 paired comparisons. Unknown means the condition could not be established in the targeted check. Report-level resampling is descriptive. See report_bootstrap.csv and paired_stress_test.csv.

## Complete search update

The 84 hits represented 81 DOI records. All records have a decision in update_screen.csv. The first 50 reports include two from the six searches. Reassessment of 18 records added 16 quantitative reports. U081 described expected results. U066 described its segmentation metrics as placeholders. Neither contributed scores.

The core extraction covers **66 reports**. Of these, 45 provided **112 complete profiles**, or 1,680 sets and 5,040 regional scores. The main description uses 38 profiles from 30 reports. For ET, the mean T1ce contribution exceeded the full-input penalty in 36 of 38. Omitting Guided-learning, which used specialized models for different inputs, gives 36 of 37. The 26 comparisons from eight core reports form the first part of the 54 comparisons from 19 reports.

## File guide

- all_reports.csv links all IDs to the study catalogue and the evidence map. study_matrix.csv gives the intervention and missing-input mechanism. For the first 50 reports only, report_map.csv records the example used in Table 6. The 227 initial metric rows represent 223 contrasts. The 97 settings in ft_ablation_arms.csv are experimental arms, some with shared endpoints. Do not add them to the contrast count.
- subsets.csv is the combined input for all 112 profiles. summary.csv, profiles.csv and matched_contexts.csv report the regional results. The 2019 ReHyDIL profile also appears in additional_inputs.csv. Each profile enters the combined input once.
- IDs 51–54 use additional_inputs.csv and additional_ablations.csv. The field source_Dice retains the source endpoint when separate regions were unavailable. Fail-SafeAI scores were multiplied by 100. U025 has two conflicting reported drops. extension.py checks these files.
- IDs 55–66 use the ft_ files. ft_decisions.csv also includes excluded record U066. ft_index.csv gives page, table and printed means. Join ft_grids.csv by profile. source_position follows the order of the input sets in the source. ft_partial.csv retains selected incomplete grids. The P2MC values come from SSRN 5958820. The associated journal DOI identifies the same work and was not used for extraction.
- fulltext.py runs from analyse.py. It checks all 45 printed means from reports 56–66 against the cells. Twelve absolute differences exceeded 0.01 points. Six exceeded half the largest cell increment plus half the mean increment under rounding to nearest. See ft_mean_checks.csv. These checks are separate from the 144 checks in the core paired analysis.
- ft_factorial.csv gives conditional component gains in U028 and U041. ft_paired_contexts.csv and ft_paired_sensitivity.csv examine U031 separately. The hypothetical exchange of T1 and T1ce is a sensitivity test. Both scenarios retain the original mask codes in FLAIR, T1, T1ce, T2 order. The primary pair index excludes this architecture comparison.
- ft_scenarios.csv applies each restriction to the 38 main profiles. The flagged-profile analysis removes U064 and U065. ft_impact.csv compares the earlier 27 profiles with the 11 additions. regional_stress_test.csv adds final paired variants on the three eligible editions to obtain 62 profiles.
- The counts describe published configurations. A profile can combine scores from different fitted models. Shared controls and overlapping benchmark populations limit inference.
