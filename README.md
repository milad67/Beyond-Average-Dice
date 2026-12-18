# Beyond Average Dice

Data and Python code for *Beyond Average Dice: A Critical Review of Fusion Ablations and Sequence Dependence in Brain Tumor Segmentation* by Milad Rostamian and Motahare Shekari.

## Paired extension for version 9.1

The [supplementary search and analysis](Paired/README.md) extend the 26 core comparisons to **53 comparisons from 18 reports**. ET Dice improved across all 15 input sets in 24 comparisons. In 10 of those 24, removing T1ce from the complete input cost more after the intervention. Excluding all members of repeated ET reference groups left 3 of 10. The full search record includes 46 unresolved records. The latest review of 17 full texts added five pairs from two studies. The other 15 studies contribute separate descriptive results. The review is targeted.

Use the commands in Paired/README.md after running the core scripts below. Analysis/expanded_results.csv in that directory stores the increase in the removal penalty. Its sign is opposite to the manuscript contrast A. The 60-comparison sensitivity set is separate. This repository distributes numerical evidence and scripts. It excludes patient images, weights and third-party papers.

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

The core extraction covers **66 reports**. Of these, 45 provided **112 complete profiles**, or 1,680 sets and 5,040 regional scores. The main description uses 38 profiles from 30 reports. For ET, the mean T1ce contribution exceeded the full-input penalty in 36 of 38. Omitting Guided-learning, which used specialized models for different inputs, gives 36 of 37. The primary paired analysis retains 26 comparisons from eight reports.

## File guide

- all_reports.csv links all IDs to the two manuscript tables and the evidence map. study_matrix.csv gives the intervention and missing-input mechanism. For the first 50 reports only, report_map.csv records the example used in Table 6. The 227 initial metric rows represent 223 contrasts. The 97 settings in ft_ablation_arms.csv are experimental arms, some with shared endpoints. Do not add them to the contrast count.
- subsets.csv is the combined input for all 112 profiles. summary.csv, profiles.csv and matched_contexts.csv report the regional results. The 2019 ReHyDIL profile also appears in additional_inputs.csv. Each profile enters the combined input once.
- IDs 51–54 use additional_inputs.csv and additional_ablations.csv. The field source_Dice retains the source endpoint when separate regions were unavailable. Fail-SafeAI scores were multiplied by 100. U025 has two conflicting reported drops. extension.py checks these files.
- IDs 55–66 use the ft_ files. ft_decisions.csv also includes excluded record U066. ft_index.csv gives page, table and printed means. Join ft_grids.csv by profile. source_position follows the order of the input sets in the source. ft_partial.csv retains selected incomplete grids. The P2MC values come from SSRN 5958820. The associated journal DOI identifies the same work and was not used for extraction.
- fulltext.py runs from analyse.py. It checks all 45 printed means from reports 56–66 against the cells. Twelve absolute differences exceeded 0.01 points. Six exceeded half the largest cell increment plus half the mean increment under rounding to nearest. See ft_mean_checks.csv. These checks are separate from the 144 checks in the primary paired analysis.
- ft_factorial.csv gives conditional component gains in U028 and U041. ft_paired_contexts.csv and ft_paired_sensitivity.csv examine U031 separately. The hypothetical exchange of T1 and T1ce is a sensitivity test. Both scenarios retain the original mask codes in FLAIR, T1, T1ce, T2 order. The primary pair index excludes this architecture comparison.
- ft_scenarios.csv applies each restriction to the 38 main profiles. The flagged-profile analysis removes U064 and U065. ft_impact.csv compares the earlier 27 profiles with the 11 additions. regional_stress_test.csv adds final paired variants on the three eligible editions to obtain 62 profiles.
- The counts describe published configurations. A profile can combine scores from different fitted models. Shared controls and overlapping benchmark populations limit inference. The follow-up did not undergo duplicate independent extraction.
