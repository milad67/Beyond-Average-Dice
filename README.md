# Beyond Average Dice

Data and Python code for *Beyond Average Dice: A Critical Review of Fusion Ablations and Sequence Dependence in Brain Tumor Segmentation* by Milad Rostamian and Motahare Shekari.

## Reproduce the results

Use Python 3.10 or later. No additional packages, network access or model files are required for the numerical analysis. Run in a fresh copy. The scripts overwrite the derived CSV files.

~~~sh
python3 analyse.py
python3 check_results.py
~~~

## Trace a result

1. Find the report number in report_map.csv and its paper and evidence copy in sources.csv. Use row_index.csv to locate the published comparison in ablations.csv. Each E identifier groups metrics for one comparison. For example, report 3 (mmFormer) starts at R5. Report 5 is a different study.
2. For a profile, join subsets.csv on source, BraTS edition and configuration. Read masks as text in FLAIR, T1, T1ce, T2 order. The mask 1101 omits only T1ce. Dice is in percentage points on a 0 to 100 scale.
3. For each region, L is the full score minus the score after removing one sequence. C averages the contribution of that sequence over seven nonempty sets of remaining sequences. See summary.csv and matched_contexts.csv.
4. For one of the 26 comparisons in pair_index.csv, A is the gain without the sequence minus the gain with it. For GSS with mmFormer on BraTS 2020, the ET row in paired.csv gives 0.65 minus 1.67, or −1.02 points. A negative value means a larger removal penalty. See interaction.csv for the seven contexts.
5. The 26 comparisons come from eight reports. Shared controls and overlapping cases limit inference. See protocol_review.csv for the 42 operator comparisons and 26 paired comparisons. Unknown means the condition could not be established in the targeted check. Report-level resampling is descriptive. See report_bootstrap.csv and paired_stress_test.csv.

## Search update

The initial extraction covers 50 reports, 223 distinct comparisons and 96 complete regional profiles. The follow-up contributes four reports, including one more complete profile. The 27 main profiles and 26 pairs are unchanged. The full set comprises 54 reports and 97 profiles. Do not count the follow-up as four additional pairs.

Use update_screen.csv for the 81 DOI decisions and search_queries.csv for the six requests. Thirteen full texts remained unavailable on 18 December 2026. Their eligibility remains open. U025, U074, U077 and U078 link to additional_inputs.csv and additional_ablations.csv. The field source_Dice retains the source endpoint when separate regions were unavailable. Fail-SafeAI scores were multiplied by 100. Only the displayed channels were considered. ReHyDIL uses all 15 masks and three regions. The script extension.py recomputes additional_checks.csv. The two inconsistent drops in U025 are flagged in the ablation file.

## Scope of this release

This release contains extracted numerical evidence, study identifiers, screening decisions and analysis scripts. It excludes patient images, individual predictions, model weights, raw database responses and publication files. Original studies are linked in sources.csv. Publication year and benchmark edition are separate fields.
