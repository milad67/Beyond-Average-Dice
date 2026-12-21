# Supplementary paired evidence, version 10.1

The primary set contains 54 comparisons from 19 reports. Seven more comparisons have uncertain sequence labels or publication status. S031 is comparison 54. Run the without_MMITS sensitivity analysis in expand.py to omit this comparison. crosscheck.py verifies the 61 calculations on the same input data.

## Reproduce the analysis

From the extracted Paired directory with Python 3.10 or later, use the standard library only.

    python3 Search/verify.py
    python3 Analysis/paired_update.py
    python3 Analysis/expand.py
    python3 Analysis/crosscheck.py
    python3 Analysis/contexts.py
    python3 Analysis/robustness.py
    python3 Analysis/followup.py
    python3 Analysis/regional10.py

The analysis scripts overwrite derived results. Arithmetic checks use the archived transcription and require no network access. The source documents remain with their publishers.

## Search and disposition

Search/Protocol.md and retrieve.py have local checksums in plan.sha256. The plan predates the supplementary queries. PubMed replaced Europe PMC after HTTP 503 errors in the main and retry queries. OpenAlex OA3 added terminology after the first two searches. The final PubMed queries corrected an initial invalid field expression. The discarded test results do not contribute to any totals. The PubMed responses flag missing phrases including “missing MR”, “incomplete brain tumor”, “missing multimodal” and “missing multi-modal”, and no term match for M2SegMamba. See the exact queries, warnings, timestamps and archived responses in manifest.csv and raw/. The archive reflects the database contents when queried. Indexing and publication dates can change.

Search/verify.py reconstructs the query order, row identifiers and DOI or normalized title linkage offline. The screen.csv file gives one decision per cluster, including 53 links to previous quantitative reports. A version match can merge distinct records. Absence of a pair in accessible material is provisional. The access column describes available material during triage. The previous extraction supplies the older reports. The supplementary queries did not recover all 66 previous reports. Supplementary discovery used 26 web queries with selected results recorded in web.json and 151 local PDFs with hashes in local_files.csv. These routes supported retrieval and table checks. Their records do not enter the database flow separately. The broader review remains targeted.

Four records still lack decisive tables. DOI_requests.csv lists them. Search/recheck.csv records the first follow-up on 70 initially unresolved records. Verification/batch91.csv covers the next 17 reports. Verification/batch10.csv records 42 retrieved reports or abstracts and four pending decisions, with links by record ID to Search/screen.csv. Verification/batch.csv lists the seven reports and two publisher copies used to check author versions. publisher_check.csv compares 225 regional values and 15 printed means for S060 and S105. GSS_overlap.csv compares 360 previously reported cells in S161 with the ICCV tables. The authorship and title for S183 follow the first medRxiv version in PMC13086099. The current DOI metadata have changed. The 2027 issue dates for S159 and S161 follow online publication in November 2026.

## Data and estimates

Analysis/pair_index.csv, subsets.csv, paired_stress_test.csv, paired_mean_audit.csv (except S031) and pair_protocols.csv preserve the relevant v7.1 inputs. The last two historical 2015 rows of pair_protocols.csv do not belong to the present study period. The current pair numbering follows pair_index.csv then new_pairs.csv, in file order. Use the source and arm names to link scenarios that renumber comparisons. The added extraction consists of new_profiles.csv, new_pairs.csv and new_means.csv. Table 4 of S070 repeats the MTL endpoint in Table 2. That profile is stored once. S027 reports scores on the 0–1 scale and has no printed 15-set mean. Of 58 profiles in new_profiles.csv, 46 enter the expanded set. S122 has no complete vector of printed regional means. other_profiles.csv includes the four journal GSS configurations used for the alternative reference and a separate S033 profile. Table 1 of S033 has conflicting region labels in its caption. Its row identities follow Table 2 and the corresponding reported means. ancillary.csv gives 52 selected supplementary settings, including nonregional summaries. These are outside the primary profile counts. Some reproduce controls in earlier studies.

The unprefixed results cover the original 26 comparisons. The prefixes expanded, all_printed and RMM_swapped cover 54, 61 and 59 comparisons. The last excludes the preprint and interchanges T1 and T1ce only in S187. In comparison.csv, two_tables_one_each retains only the final variant per new reference, including S105. The retained author-version transcriptions for S060 and S105 match the publisher PDFs. S187 has unexpectedly high ET Dice with T1 alone relative to T1ce alone across all four unmodified systems under the printed labels. Label uncertainty remains unresolved.

- Each FNCT field represents presence of FLAIR, T1, T1ce and T2 in that order. Store as text to preserve leading zeros. WT, TC and ET denote whole tumour, tumour core and enhancing tumour.
- In results.csv, wins counts improved input sets. In sensitivity.csv and by_report.csv, wins counts comparisons with improvement on all 15 sets. The increase column is the change in removal penalty, opposite in sign to the paper's A. An event requires a gain on all sets and a strictly positive increase. A_per_context.csv follows the manuscript sign convention for each of the seven sets. A_sensitivity.csv gives opposite signs among all comparisons, including denominators at each threshold. The one-point threshold for both absolute changes addresses a different question from the one-point event threshold.
- conditional pools qualifying comparisons. macro_conditional averages event fractions over reports with qualifying comparisons. ratio_of_report_means divides the mean of within-report event rates by the mean of within-report gain rates. macro_joint averages the within-report proportion meeting both criteria across all reports. Missing conditional estimates remain blank. Neither repeated controls nor report weights identify patient-level dependence.
- expanded_resampling.csv gives the exact report-bootstrap percentiles. expanded_overlap.csv lists matching or related controls. cluster_check.csv removes all members of a duplicated ET group within a scope or keeps its first or last member. The unique_family row also limits the new variants per shared reference. Backbone matches use normalized reference labels only. The stored precision check uses the decimal places in the archived data.
- The flagged-mean analysis combines the original regional flags with new rounding bounds from displayed precision. Pairs with no reported mean are retained. The exploratory cutoffs are in Dice points.

## Reading the additional checks

The expanded list preserves the first 40 comparisons and appends S122, S144 and S161 in rows 41–48. Rows 49–51 compare the mixture-of-experts encoder, semantic-guided decoder and both against the same baseline. Rows 52–53 compare graph-attention fusion alone or with the adversarial common feature constraint against the model with neither component. Row 54 compares RFNet and MMITS. Rows 55–61 are sensitivities. The incremental_GSS scenario replaces the four unmodified references with the corresponding GSS grids as printed in the journal. GSS+ component Table 10 is kept apart. The first_FMC_only scenario retains vanilla U-Net and omits the second contrast sharing the endpoint. The 2023 S144 experiment concerns meningioma. The two S144 backbones also differ in preprocessing and training. S060 has complete-input values matching its teacher rows. S070 supplies a repeated MTL endpoint.

A_sensitivity.csv and robustness.csv distinguish thresholds on both estimates from the separate event threshold on the full penalty alone. The conditional bootstrap averages report proportions only over reports with qualifying gains. Exact discrete convolution gives all ordered draws, with multiplicity. For the 54 comparisons there are 19 reports and seven without gains on every input. The report-level joint proportion instead gives those seven reports a value of zero. The first two blocks of new_means.csv and all later checks use the original table precision. Restrict new_means.csv to source, edition and arms in the extension rows of new_pairs.csv to obtain 117 means from the first 44 additional profiles. Six S031 means in paired_mean_audit.csv bring the total to 123 means from 46 profiles. The 52 original arms follow the order of the core inputs, with 144 eligible mean checks.

## Follow-up full texts

Verification/batch91.csv lists 17 PDF fingerprints, pages and table locators. S077 appeared online on 11 December 2026. Analysis/source_rows_91.csv preserves printed input order for S083 and S193. The latter uses the Dice columns in the second block of Table II. The 315 regional values and 21 means enter the profile files above. Analysis/followup.py
    python3 Analysis/regional10.py checks the mask mapping, transcriptions and mean bounds. It also reproduces the S083 factorial contrast from Table 2 and six matched incomplete-input contrasts for S074 from Table 3. Neither calculation adds a primary pair. factorial91.csv reports the difference between decoder gains with and without the mixture-of-experts encoder. partial_contexts91.csv reports the gain without T1ce minus the gain with it.

Analysis/partial91.csv records selected outcomes for the other 15 reports in Table 10. A blank denotes an unavailable matched reference. For S134 both values are positive magnitudes of reported losses. For S215 the contrast removes T1ce within one configuration. The outcomes have different denominators. Do not pool these rows or count them as primary pairs.

## Independent extraction

Share only Verification/blind.csv and the original source papers with the second reader. Use a copy of the form. Preserve all identifiers and enter WT, TC and ET on the 0–100 scale. The rows cover 52 original paired arms, 58 additional profiles and seven illustrative grids and five other profiles, and the previous 97 ablation arms and 15 supplementary profiles. Leave unverifiable cells blank and document the reason separately. For S187 follow the printed header and record concerns separately. For S070 verify the common MTL endpoint against both tables.

    python3 Verification/check_second.py filled.csv

The checker compares entries with key.csv and reports missing or discrepant values. Reconcile differences against the source before analysis. The paired scores were checked against the original tables. The review did not use duplicate extraction of the entire corpus. token_audit.csv records an automated page-level check of the previous ET values, allowing for multiplicity. Matching numerical tokens cannot confirm column identity or input order. The independent computation in crosscheck.py also starts from the same transcription.

## Final retrieval and analysis

The 18 December 2026 search cutoff is unchanged. The final retrieval on 21 December supplied one primary contrast from S031. Its shared partition and matching means link the tables. No new inference was run for this study. The baseline run is not independently documented. We also report the prior set without S031.

The last 135 rows of Verification/blind.csv cover 30 input rows from S031 and 105 from seven further profiles. [The source index](Verification/score_check.csv) links the checked WT, TC and ET scores to the PDF page, table and model. Each position counts input sets from one along the specified axis. The code links to blind.csv and key.csv. The check covers the regional scores from five reports. The verification column in [the retrieval log](Verification/batch10.csv) identifies those reports.

[The mean checks](Verification/printed_means10.csv) compare the printed regional means with the arithmetic means of the 15 displayed scores. The difference is the recalculated value minus the printed value. The rounding allowance equals half the mean of the cell increments plus half the increment of the printed mean. All 27 differences fall within that allowance.

The seven profiles in single10.csv illustrate context dependence and are excluded from the core and primary paired counts. FNCT denotes FLAIR, native T1, T1ce and T2. In LC10.csv, L is the full-input penalty and C the mean contribution over seven matched sets. The suffix denotes the withheld sequence.

regional10.csv gives the 12 region and sequence combinations. Gains require a strictly positive change for every input. Events require such gains and a larger penalty. In group10.csv the first row keeps all references. Subsequent rows drop comparisons naming one reference, or all matching score vectors in the final three rows. The group mean averages event fractions in groups with qualifying comparisons. reference10.csv gives their membership. This grouping cannot establish patient independence.

architecture10.csv gives selected component and replacement comparisons. cost10.csv and federated_cost10.csv distinguish inference from training costs. ET_contexts.csv contains the 25 rows of Figure 14, with positive A for a smaller penalty. catalogue10.csv combines the 66 core report IDs, test conditions and profile counts. The primary input and output tables use the original precision wherever available.
