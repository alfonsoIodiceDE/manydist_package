# Coauthor review progress

Updated 2026-12-17 (short manuscript now the working draft).

## Carlo’s follow-up — 17 December

These three additions are in coral in `article_short.qmd`. They do not change the fitted models, distance specifications or reported results.

| Passage | Status | Response |
|---|---|---|
| Section 6.3, after Table 6 | Addressed | Report how often `u_mix` had higher balanced accuracy than Gower, computed from the paired results. The rerun gave 4/5, a mean difference of +0.049954, and +0.022106 without the largest difference. Retain all five folds in the paper and the caution about tuning. |
| Section 4.2, after the summary | Addressed | Connect the zero diagonal in Equation (5) with the distinct-pair mean: 6 × 249/248 = 6.0241935…, which matches the printed 6.0242. |
| Section 5.1, comparison of LOVO profiles | Addressed | Identify Unbiased Gower as equivalent to `u_indep` on these training data. Maximum absolute difference in the penguin check: 3.55 × 10⁻¹⁵. No equivalence claimed for out-of-range new observations. |

## Michel’s final read — 17 December

The 22 annotations below are from two additional PDFs. Page numbers refer to the annotated copies. Edits are in `article_short.qmd`; the original `article.qmd` is unchanged. Earlier review totals below do not include these marks.

| Annotated file / page | Marks | Status | Response |
|---|---:|---|---|
| article_17_12.pdf, 2 | 4 | Addressed | Start a paragraph at “Common distances”, remove “However”, move “for an overview” before the citation, and omit the early list of categorical methods. |
| article_short_vdv.pdf, 5–6 | 3 | Addressed | Remove “instead” and “equivalently”. Explain the risk of overweighting a near-constant variable before introducing the cap. Retain the formula, training-scale guidance, zero-mean behaviour and default. |
| 7 | 3 | Addressed | Join the PC paragraphs with “However”, then use “To avoid this” and “can apply” to identify the optional block weighting. |
| 8 | 1 | Addressed | Refer to Boriah et al. and Sulc et al. and retain the pointer to the full method registry. |
| 11 | 2 | Addressed | Remove the repeated qualification on the mean (defined in Section 3.2) and make the explanation after the u_mix call a complete sentence. |
| 16 | 2 | Addressed | Introduce benchmark_variants explicitly and clarify automatic labelling. |
| 20 | 1 | Addressed | Removed the final two sentences comparing the WDI and JCGS category counts. Retained the simple-matching example in coral. |
| 26 | 1 | Adapted | Say “MDS configuration or a clustering solution” because these are the two downstream LOVO diagnostics in the paper. Classification is a separate workflow. |
| 26 | 4 | Addressed | Join the penguin example to the opening; adjust “Moreover”, “Finally” and “become” in the limitations paragraph. |
| 26 | 1 | Addressed | Replaced the future-work paragraph with the approved closing statement on constructing distances, diagnosing variable contributions and assessing clustering and prediction. |

Review build: render `article_short.qmd` directly, then run `Rscript --vanilla build_submission.R --short` in this directory. The separate `dist/jss-submission-short.zip` is for review only. The approved conclusion is in dark green. The submission materials are separate in `dist/jss-upload/`; the standalone replication ran in 30.832 seconds against the upload archive. See README.md for checksums and reproduction notes. No journal submission has been made.

## Author review — teal

| Passage | Status | Agreed revision |
|---|---|---|
| Abstract | Applied | Explain how equalising average variable contributions addresses importance bias and introduce association-aware distances within each variable type. |
| Abstract, diagnostics and benchmarking | Applied | Replace the description of distance choice as “inspectable” with a direct statement about assessing variable contributions and the sensitivity of results to the choice of distance. |
| Introduction and Section 5, commensurability | Applied | Use mean contributions in the simple matching example, the definition and weighting rule, and the opening of Section 5. Retain “expected mismatch” for the theoretical result in Section 6.2. |
| Section 3, Equations (1) and (4) | Applied | Place the second equals sign at the end of the first row and align the sums vertically. Mark the moved signs in teal. |
| Sections 3.1 and 4, Equation (5) and Table 3; Carlo’s comment 3 | Applied | Added the optional `comm_eps` safeguard to the package and documented its default (`NULL`), weighting rule and effect on mean contributions and scaling equivalence. Tested numerical and categorical contributions, recipes, new data, block scaling and benchmark specifications. |

## Michel’s December review

The page numbers below refer to Michel’s 37-page annotated draft (`article_07_12_26_mvdv.pdf`). In the revised manuscript, Michel’s changes are dark green and Carlo’s are coral. The older PDF annotation counts below are separate and unchanged.

| Passage | Status | Agreed revision |
|---|---|---|
| Abstract, p. 1 | Addressed | Merged the closing sentences; the new wording does not imply both applications use a tidymodels workflow object. |
| Importance bias, p. 2 | Addressed | Described the JCGS contribution as a framework for constructing unbiased distances. |
| Independent and association-aware distances, p. 2 | Addressed | Defined both terms, explained double counting, and deferred total variation to Section 3. |
| Scope of manydist, p. 2 | Addressed | Distinguished distances within the JCGS framework from other supported distances. |
| Final mdist() bullet and package features, p. 3 | Addressed | Clarified the retained preprocessing information and separated diagnostics from modelling interfaces. |
| Paper outline, p. 3 | Addressed | Described the MDist object and the applications, leaving the choice of notation for Section 3. |
| Gower implementations, p. 4 | Addressed | Removed the repeated discussion of importance bias. Retained the clarification that Gower is one of several metrics in `cluster::daisy()`, in line with Michel’s earlier M-042. M-057 concerns the separate Table 2 entry. |
| Explicit weighting, p. 4 | Addressed | Described how weights balance numerical and categorical contributions, avoiding possible confusion with principal components. |
| References for distmix(), p. 4 | Addressed | Cited Budiaji (2022) in the text and moved the list of six formulations to the Table 2 entry for `kmed::distmix()`. |
| Adaptive distances and clustering, p. 4 | Addressed | Gave each family its own paragraph. Introduced `kdml::dkss()` first and limited the contrast with `manydist` to the clustering procedures `kamila::kamila()` and `clustrd::cluspcamix()`. |
| Applying fitted distances, pp. 4–5 | Addressed | Kept a brief comparison and a reference to Section 6. Removed the detailed leakage explanation and the repetition after Table 2. |
| Closing summary, p. 5 | Addressed | Removed the feature summary already covered in the Introduction. Section 2 now ends with package availability and documentation. |
| Section 3 opening, p. 5 | Addressed | Introduced the framework and the focus on its implementation in `manydist`. |
| Multivariate additivity, p. 5 | Addressed | Removed the original Equation (2), which repeated the first line of Equation (1). Retained the definition, the sufficient condition for a metric and the proof citation. |
| Observation notation, p. 5 | Addressed | Defined the observed vector and its numerical and categorical subvectors. Removed unused notation and the random-vector formulation in Section 3.1. Equation (1) is unchanged. |
| Numerical scaling, p. 6 | Addressed | Replaced the three formulas after Equation (3) with verbal definitions. Removed the comparison of sensitivity to extremes and deferred commensurability to Section 3.1. |
| Categorical dissimilarities, p. 6 | Addressed | Defined the category dissimilarity matrix before the indicator matrix, specified that indicator vectors are stacked as rows, and omitted the explanation of zero and one entries. |
| Entrywise dissimilarity, p. 6 | Addressed | Removed the original Equation (5) and the repeated explanation of the two matrices. Kept a single sentence interpreting the entry of the observation-level matrix. |
| Variable-wise commensurability, pp. 7–8 | Addressed | Equations (5) and (6) in the revised paper use all I² training entries and observed relative frequencies. Checked their equivalence for unequal frequencies under matching and a nonbinary dissimilarity matrix. The teal author follow-up above supersedes the earlier guidance on zero and near-zero means. The separate block scaling convention is unchanged. |
| Association-aware numerical distances, p. 8 | Addressed | Introduced Mahalanobis distance and the additive principal-component alternative. Distinguished equal mean contributions per component from a single weight on the Manhattan distance between whitened scores, targeting Q_n over distinct training pairs. Removed the claim that whitening and block scaling preserve the original importance of the components. |
| Conditional relative frequencies, p. 8 | Addressed | Removed the repeated introduction of the category-dissimilarity matrix. Defined the conditional relative frequency matrix for observed categories of k so that the diagonal category-count matrix is invertible. Retained the 2024 citation. |
| Comparing categories, pp. 8–9 | Addressed | Stated the zero-dissimilarity condition in terms of identical observed conditional relative frequencies, not population independence. Kept both references. Removed the repeated zero-contribution sentence from Section 3.2; Carlo’s guidance remains in coral in Section 3.1. |
| Response-aware distances, p. 9 | Addressed | Defined the response-aware construction by replacing the other categorical variable with the response in the conditional relative frequency matrix. Retained the 2024 reference and left implementation details in Section 4. |
| Section 4 opening, p. 9 | Addressed | Kept the single sentence outlining distance construction with mdist(). Removed the repeated distinction between construction and analysis and the preview of later sections. |
| Penguins data, p. 9 | Addressed | Described the four numerical and three categorical variables and identified species as the response. |
| Input requirements, pp. 9–10 | Addressed | Moved the explanation of factors, integer variables, character data and binary coding from Section 4.2 to 4.1. Explained how missing values are handled and named the excluded variable, year, without claiming it is uninformative. |
| Training and test sets, p. 9 | Addressed | Kept the reason for the split and deferred the response argument to its use. |
| Additional author-approved simplification, Section 4.1 | Complete | Removed redundant factor conversion, separate from Michel’s annotations. Verified identical prepared data (333 observations), training indices and training/test sets (249/84) using seed 2026. |
| Commensurability and numerical defaults, p. 10 | Addressed | Replaced “expected” with “mean” in the commensurable bullet and, for consistency, Table 3. Used “if” for both conditions determining the method_num default. |
| First mdist() example, p. 11 | Addressed | Michel suggested “usage” in place of “the interface”. To avoid another “To illustrate”, the example now opens with “Consider the default distance specification.” Retained the footnote on selecting predictors by name. |
| Numerical scaling after the default example, p. 11 | Addressed | Replaced the derivation with a reminder and a link to Section 3.1, dropped the pc_scores aside and started the MDist description in a new paragraph. Kept “on the training data” for accuracy and moved the range-clipping note to the new_data discussion. Verified equivalence to rounding precision on the penguins training data and clipping at both training limits in a separate test. |
| Distance object, p. 11 | Addressed | Identified `d_default$distance` as a `dist`-compatible object without the redundant training-to-training qualification. Kept the example of converting it to a square matrix. |
| Gower distance, p. 12 | Addressed | Replaced “unnormalized” with “non-averaged” and explained how dividing the sum by the number of predictors gives the averaged distance. For all 30,876 training pairs, dividing by six agreed with cluster::daisy(), gower::gower_dist() and the gower preset to rounding precision. |
| Distance presets, p. 13 | Author-approved edit | No annotation from Michel here. Shortened the introduction to Section 4.3, formatted the argument names as code and retained the Table 4 reference. Removed the Gower comparison already made in Section 4.2. |
| Supervised distances, p. 14 | Addressed | Removed “simply” and clarified the two uses of distances to new observations. Replaced the sentence about commensurable = FALSE with an explanation that, when enabled, commensurability weights are estimated exclusively from training data. The example remains unchanged. |
| Order of LOVO diagnostics, p. 15 | Addressed | Introduced the direct distance diagnostics by naming `lovo_mdist()`. Merged the earlier paragraph on subsequent analyses into the introduction to MDS and clustering after the direct diagnostic plot and numerical results. |
| Relative distance and visualisation, p. 15 | Addressed | Shortened the definition, indented the unchanged equation and interpretation under relative_distance, and introduced the two direct metric choices and default for autoplot(). |
| Section 5.1 wording, W01, p. 16 | Addressed | Distinguished direct distance diagnostics from MDS diagnostics before giving the example. Retained the sentence on when MDS is relevant. |
| Section 5.1 wording, W02, p. 17 | Addressed | Identified the two partitions compared using the ARI and clarified how to interpret larger clustering importance values. |
| Section 5.1 wording, W05, p. 18 | Addressed | Kept “List names serve as display labels.” Section 5.2 illustrates automatic labelling. |
| Section 5.1 wording, W07, p. 20 | Addressed | Introduced the qualification for association-aware specifications. Retained Carlo’s citation; see D02 for the revised TVD example. |
| Section 5.1 wording, W08, p. 20 | Addressed | Shortened the sentence on the influence of variables and variable types. The next sentence remains unchanged. |
| Section 5.2 wording, W10, p. 20 | Addressed | Named the specs argument of benchmark_mdist(), listed its four required columns and distinguished preset rows from custom specifications. |
| Section 5.2 wording, W11, pp. 20–21 | Addressed | Distinguished the preset name gower from a user-supplied list name before and after the benchmark example. No code change. |
| Section 6.1 wording, W15, p. 23 | Addressed | Adopted “From direct prediction to a distance-based learning workflow” to describe the progression beyond the nearest-neighbour example. |
| Section 6.1 wording, W16, p. 23 | Addressed | Revised the penguin introduction, typeset the outcome column `species` as code and retained the live Section 4 reference. |
| Section 6.1 wording, W18, p. 24 | Addressed | Explained the test-to-training matrix requirement before giving the penguin example’s dimensions (84 test rows and 249 training columns). |
| Section 6.1 wording, W20, p. 25 | Addressed | Shortened the prediction comparison after Box 2. Retained the code, output and explanation of what step_mdist() stores. |
| Section 6.1 wording, W21, p. 25 | Addressed | Distinguished the initial training/test split from the analysis and assessment sets used in cross-validation. |
| Section 6.2 wording, W24, p. 26 | Addressed | Focused the opening on comparing country partitions across distances and algorithms. Income prediction is introduced in Section 6.3. |
| Section 6.2 wording, W25, p. 26 | Addressed | Explained that four clusters are fixed for illustration to isolate differences between distances and algorithms. No tuning or code changes. |
| Section 6.2 wording, W26, p. 27 | Addressed | Clarified how to compare silhouette widths for a given distance and why comparisons across distances require caution. Distinguished ARIs in Table 5 from Figure 6 without repeating the definition. |
| Section 6.3 wording, W28, p. 27 | Addressed | Identified `income` as each country’s World Bank income group and introduced the common resampling design for comparing distances and tuning the number of neighbours. The column name and code are unchanged. |
| Section 6.3 wording, W31, p. 31 | Addressed | Introduced final evaluation with last_fit() after tuning. Retained both refitting on the full training set and evaluation on the test set. |
| Section 5 wording, W03, W04, W06, W09, W12, W13 | Addressed | Revised the LOVO and benchmarking examples and clarified the summary default and metric selection. |
| Section 6 wording, W14, W17, W19, W22, W23, W27, W29, W30 | Addressed | Revised the workflow introductions, data-input instructions, subsection headings and descriptions of tuning and ranking. |
| Conclusion wording, W32, W33 | Addressed | Shortened the descriptions of the diagnostics and the two examples. |

Author’s style decisions (15 December): use “mixed-type data” and “mixed-variable distances”. Use `\pkg{}` for package names, keeping function names in code type. These manuscript-wide edits are separate from the coauthor colours.

Use the short subscripts n and c for both block distances, matching the variable counts and subvector notation. Package argument names are unchanged.

Retained both lines of the categorical contribution to connect scalar and matrix notation. The revised scaling paragraph in Section 3.1 distinguishes translation invariance from cancellation of scale under variable-wise commensurability.

Section 3.2 opening: linked commensurability to the two dissimilarities in Equation (1) without repeating the definition from the Introduction.

15 December wording review: all 33 proposals (72 marks) applied in dark green. Of the 46 other marks on pp. 16–34, grouped into 16 topics, the LOVO transition is already covered and the comment on marginal standard errors has been superseded by Carlo’s paired-fold paragraph. All [14 decisions](michel-wording-review-2026-12-15.html#other) have been applied. W25 keeps four clusters fixed; tuning the cluster count is a separate optional extension.

| Decision | Status | Agreed revision |
|---|---|---|
| Section 5.1, D01, pp. 16, 22 | Addressed | Explained how to request MDS diagnostics, the two-dimensional default and the dims argument. Started clustering in a separate paragraph. |
| Section 5.1, D02, p. 20 | Addressed | Explained why mdist() warns and uses simple matching with one categorical predictor and no response. Removed the additional LOVO explanation and retained Carlo’s citation. |
| Section 5.1, D03, p. 20 | Addressed | Linked Figures 3 and 4 through the Unbiased Gower example. Verified relative contributions of 1/6 and PAM importance of 0.445 for sex versus at most 0.012 for other predictors (rounded). |
| Section 5.2, D04, pp. 20–21 | Addressed | Explained how list entries become rows and their names become display labels. Kept the direct-construction footnote and example; omitted block_comm and replaced the status-field explanation with the rule for successful comparisons. |
| Sections 5 and 6.2, 16 December | Author-approved edit | Removed both explicit FIFA mentions. Retained Carlo’s JCGS references and the comparison of 25 versus seven categories in coral. Verified on pp. 13 and 25 of the revised paper. |
| Section 5.2, D05, p. 22 | Addressed | Moved the benchmark measures and unchanged relative-distance formula before the example, referred to Section 5.1 for MDS settings, distinguished PAM ARI from LOVO importance and removed the explanation of the omitted column and row. Checked pp. 19–20 of the revised paper. |
| Section 6.1, D06, pp. 24–25 | Addressed | Removed the confusion matrix and accuracy discussion. Combined both all.equal() checks with c() after Box 2. Reran the penguin example and verified the result [1] TRUE TRUE. |
| Section 6.2, D07, p. 26 | Addressed | Split Box 3 into Prepare, Define, Preprocess and Cluster. Define lists the five distance presets. Reran the unchanged R code and checked that the four phases and caption fit on p. 24. |
| Section 6.2, D08, p. 27 | Addressed | Box 3 ends with “Cluster and compare” and computes all 15 Table 5 values (p. 24). Added Figure 6 code and a Section 5.2 cross-reference; removed the repeated ARI explanation. Verified that the printed example and regenerated script reproduce all 20 ARIs and that the rendered plot is unchanged (pp. 25–26). |
| Section 6.3, D09, p. 28 | Addressed | Explained the exclusions and regional recoding before tuning. Retained preparation in Box 4 for consistency with Box 3. Replaced the count table with a sentence giving the sample size and group-size range. Verified 179 countries (63, 21, 48 and 47 across the four groups). |
| Section 6.3, D10, p. 29 | Addressed | Distinguished the association-aware specifications from their response-aware use here: u_dep and u_mix estimate category dissimilarities using income labels from each analysis set. Omitted the comparison with the other three specifications. Verified the revised paragraph on p. 27. |
| Section 6.3, D11, p. 29 | Addressed | Box 4 loads the WDI data and defines the presets and neighbour grid. Mentioned alternative yardstick metrics and removed the repeated tuning sentence. Verified in a clean R session that the five workflows can be assembled without the clustering example and all four income groups occur in every assessment fold. |
| Section 6.3, D12, pp. 30–31 | Addressed | Added the Summarise phase to Box 6 for Table 6 and placed the plotting code on the same page as Figure 7. |
| Author follow-up to D12, manuscript and replication script | Applied | Use `package::function()` for external functions in prose and examples. Keep base R, manydist and locally defined functions unqualified. |
| Section 6.3, D13, p. 32 | Addressed | Defined multiclass balanced accuracy at first use. Reported the selected distance and neighbour count after Figure 7, and test performance after last_fit() with a reference to Table 7. |
| Section 7, D14, pp. 33–34 | Addressed | Shortened the conclusion and outlook, replacing repeated workflow claims with findings from the examples. Removed the pair-count formula and kept one sentence in coral on the cost of repeating distance calculations for each omitted variable. |

Verification: both lovo_mdist() and benchmark_mdist() ran with mds = TRUE and dims = 3. With one categorical predictor and no response, u_mix emitted the matching fallback warning. The working replication script article_jss.R was regenerated on 16 December. It includes the code for Tables 5–6 and Figures 6–7. The manuscript and regenerated replication script ran end to end in clean sessions. Table 6, all 30 tuning points and test scores matched the previous results before rounding. The 9 December submission archive has not been refreshed.

## Earlier joint review

Progress copy: [Annotated PDF with colour-coded comments](article_cc_mvdv_progress.pdf).

The [original annotated PDF](article_cc_mvdv.pdf) is unchanged. A [backup of the progress copy before this update](review-history/article_cc_mvdv_progress_before-2026-10-30-78dc90d7.pdf) preserves the preceding colours and the author's manually added answers. The updated progress copy retains those answers too.

This review compares annotations with the saved `article.qmd` source. The annotated PDF still contains the original manuscript text and its original 36 pages; it is not a newly typeset version of the revised article. The current manuscript PDF was rebuilt separately from the annotation-colour update and now has 37 pages.

## Colour convention and current totals

- **Green: 69** — addressed through revisions or explicitly confirmed as addressed by the author, including removal from the visible paper even if helper code remains hidden.
- **Light blue: 3** — answered without changing the manuscript in the corresponding update.
- **Original colours: 27** — fourteen addressed comments awaiting a colour update, one partial case, and 12 pending comments.
- All 99 original annotation records remain editable, with reviewer names, comment bodies, rich text, and reply relationships preserved. The author's appended answer is retained verbatim. No annotations were deleted or flattened.
- Colour is an editorial progress assessment, not blanket approval of the surrounding passage. On 2026-10-30 the author confirmed all Section 5 comments addressed after further manuscript edits: all 48 Section 5 annotations (R2-027 to R2-073, plus R2-075) are green. Fourteen Section 6 annotations (R2-076–078, R2-080–088, R2-090 and R2-093) await the next green-colour update.

## Addressed — green

| Annotation | Reviewer | Original PDF page | Evidence |
|---|---|---:|---|
| R2-001 | Carlo | 1 | The author confirmed on 2026-10-27 that the abstract comment is addressed; its green colour has now been applied. |
| R2-003 | Carlo | 3 | The introduction now describes the progression from a direct distance-based learning interface to tidymodels workflows for clustering and classification. |
| R2-004 | Carlo | 5 | Both related-software CSVs now use cluspcamix, matching the existing prose. |
| R2-005 | Carlo | 8 | Table 4 includes u_dep_bw; Section 4.3 explains the numerical-block construction and gives its equivalent block_comm = TRUE settings. |
| R2-007 | Carlo | 11 | The presets introduction has been replaced by an explanation of specifying components versus selecting presets; the flagged wording has been removed. |
| R2-008 | Michel | 11 | The first distance example now explicitly states that species, stored in the first column, is excluded from the predictors. It uses the new default rather than retaining the struck unnormalised-Gower introduction. |
| R2-011 | Michel | 11 | The default and additional Gower examples now use penguin_train[, -1], as suggested, with the name-based alternative retained in a footnote. |
| R2-012 | Michel | 11 | The default remains the first worked example. At the author's request, a second, assignment-only mdist call now constructs d_gower_sum with range/matching/FALSE settings. The accompanying text distinguishes summed contributions from the variable-averaged Gower implementations and the gower preset, qualified to complete equally weighted data. No Gower print or equality-check output is displayed. |
| R2-013 | Michel | 11 | The flagged normalised-Gower comparison chunk, all.equal output, and following sentence have been removed. The separate MDist return-object explanation is now provided using d_default for R2-014. |
| R2-014 | Michel | 11 | The author chose to replace the Gower example with the current default. Added print(d_default) before Other distance specifications, explained the settings, and distinguished the MDist object from d_default$distance and its full matrix conversion. The exact example and full manuscript rendered successfully on 2026-10-27. |
| R2-015 | Michel | 11 | Replaced the Gower construction example with explicit d_default using method_num = none, method_cat = tvd, and logical commensurable = TRUE, followed by the equivalent argument-free call. Used the package's newly agreed actual default none rather than the earlier std suggestion. Executed and verified identical distances for both calls and u_mix, and rendered the updated manuscript. |
| R2-016 | Michel | 11 | The presets section now identifies preset = "gower" as the averaged Gower distance used by the referenced implementations. |
| R2-017 | Michel | 11 | The presets introduction now explicitly distinguishes component specifications from named presets, including non-additive constructions. |
| R2-019 | Carlo | 12 | The Table 4 caption now starts with the plural "Distances implemented via presets". |
| R2-020 | Michel | 12 | Removed the redundant d_u_mix \|> print() call from the presets example; the MDist object has already been illustrated with print(d_default). The author also confirmed the predictor selection should be [, -1], which has been corrected. |
| R2-021 | Carlo | 13 | The supervised-distance introduction now reads "In supervised settings". |
| R2-022 | Michel | 13 | The response-aware example explicitly supplies method_cat = tvd and custom settings rather than a preset. On 2026-10-29 the author confirmed that all Section 4.4 comments are addressed and requested green. This closes the earlier partial status by author confirmation; no new package warning fix or independent verification is claimed in this update. |
| R2-023 | Michel | 13 | On 2026-10-29 the author confirmed that all Section 4.4 comments, including this strikeout, are addressed and requested green. This records author acceptance of the current treatment; no additional wording change was made in this update. |
| R2-024 | Michel | 13 | The new_data explanation now names the fitted categorical dissimilarities and numerical scaling quantities used for the training observations. It is aligned with the robust/tvd/FALSE example and explicitly states that no commensurability weights are estimated in that example. |
| R2-025 | Michel | 13 | The training and new-data calls consistently use robust/tvd/FALSE, with test responses excluded and matching prose. On 2026-10-29 the author confirmed all Section 4.4 comments are addressed and requested green, accepting the current presentation. This supersedes the earlier partial status; no separate unsupervised example or matrix-dimension text was added in this update. |
| R2-026 | Michel | 13 | On 2026-10-29 the author confirmed that all Section 4.4 comments, including the test-response handling comment, are addressed and requested green. This records author acceptance; no package error-message change was made in this update. |
| R2-027 | Michel | 13 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-028 | Carlo | 14 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-029 | Carlo | 14 | The additional-diagnostics example now uses "e.g.,". |
| R2-030 | Carlo | 14 | The same sentence now uses the plural "clusters". |
| R2-031 | Michel | 14 | The paragraph now begins "Additional diagnostics". |
| R2-032 | Michel | 14 | The mad_importance bullet now uses a colon rather than "is". |
| R2-033 | Michel | 14 | The relative_distance bullet now uses ": normalized version" rather than "is the normalized version". |
| R2-034 | Michel | 14 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-035 | Michel | 14 | The interpretive sentence no longer says "as the relative"; the requested "the" has been removed. |
| R2-036 | Michel | 14 | The interpretive sentence now uses "relative LOVO contributions" in the plural. |
| R2-037 | Michel | 14 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-038 | Michel | 14 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-039 | Michel | 14 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-040 | Carlo | 15 | Replaced the spectral-defaults placeholder with the implemented defaults: Gaussian affinity, median distinct-pair dissimilarity bandwidth (spectral_sigma = NULL), and 50 k-means starts (spectral_nstart = 50). Bandwidth is determined separately for the full and each reduced matrix. |
| R2-041 | Carlo | 15 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-042 | Michel | 15 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-043 | Michel | 15 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-044 | Michel | 16 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-045 | Michel | 16 | The lengthy formatting code is omitted from the visible manuscript through include: FALSE and echo: FALSE. The author confirmed the Section 5.1 treatment, including the related R2-044, addressed on 2026-10-29. |
| R2-046 | Carlo | 17 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-047 | Carlo | 17 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-048 | Michel | 17 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-049 | Michel | 17 | On 2026-10-29 the author confirmed the Section 5 introduction and Section 5.1 comments addressed, except R2-053 to R2-055 on page 19, and requested green. This records author acceptance of the current treatment; no additional implementation changes are implied. |
| R2-050 | Michel | 17 | The comparative LOVO distance plot now calls ggplot2::autoplot(lovo_comparison), using its default metric. |
| R2-051 | Carlo | 19 | The named-preset example now correctly describes Gower, unbiased independent, and unbiased mixed, matching the author-selected gower/u_indep/u_mix call. The duplicate unbiased wording is gone; the same selection remains as an alternative to the LOVO-list example. |
| R2-052 | Carlo | 19 | The flagged distant-based wording has been corrected to distance-based; the revised opening also distinguishes LOVO from full-distance benchmarking. |
| R2-053 | Michel | 19 | Added the reorder = FALSE default and explained within-type ranking with reorder = TRUE using the mean selected diagnostic across specifications. Removed reorder = TRUE from the PAM comparison plot so both figures use the same default variable order; verified the two plot orders match in R. |
| R2-054 | Michel | 19 | Replaced the u_dep caveat with a u_mix example and the precise TVD condition: without a response, omitting a predictor that leaves only one categorical predictor causes a warning and fallback to matching. Explained that the LOVO effect then includes a construction change. Verified the warning with one categorical predictor and its absence with two predictors or with a response. |
| R2-055 | Michel | 19 | Added a closing paragraph explaining that LOVO comparisons reveal how distance choices affect the relative influence of variables and variable types, can expose disproportionate contributions, and help assess relevance to the intended analysis. |
| R2-056 | Michel | 19 | Section 5.2 now introduces benchmark_mdist and defines specs as a data frame/tibble with one candidate per row before explaining its four required columns. |
| R2-057 | Michel | 19 | The rewritten paragraph explicitly introduces named presets and explains that their component columns are NA because the preset determines its settings. |
| R2-058 | Michel | 19 | Each row of the specs data frame is explicitly defined as one candidate; custom rows use the component columns. The current example prints the complete three-row specification table. |
| R2-059 | Michel | 19 | Explicit method lists convert to benchmark tables with optional names, compact generated labels, validated defaults, and optional block scaling. Section 5.2 shows two matching-based custom entries and Gower, labelled My distance, custom_1, and gower; named LOVO lists and the three-preset selection remain supported. |
| R2-060 | Michel | 19 | Explained the 413 grid candidates as 59 categorical methods times five non-commensurable plus two commensurable numerical options. Distinguished this grid from an explicit list, which is neither expanded nor pruned, and qualified affine redundancy to training-distance comparisons. |
| R2-061 | Michel | 19 | The manuscript now correctly identifies none and pc_scores as the two retained numerical options for commensurable grids, matching the implementation and preserving the author's correction. |
| R2-062 | Michel | 19 | Explained that any data frame/tibble with the required columns can be supplied directly, printed the specification-table structure, and added a concrete one-candidate tibble construction in a footnote. |
| R2-063 | Michel | 19 | Defined successful computation using result, ok, and error: ok = TRUE means mdist completed without an error, not that a distance is substantively preferable. Pairwise comparisons use these completed candidates. |
| R2-064 | Michel | 19 | Explicitly distinguished benchmark ari_pam (agreement between full-predictor PAM partitions under different distances) from LOVO pam_importance (one minus ARI after omitting a predictor within one distance), including the opposite directions of interpretation. |
| R2-065 | Michel | 19 | The author removed x = from the benchmark call, supplying the predictors positionally as in earlier examples. Verified the source and marked the comment green; no further code edit was needed. |
| R2-066 | Carlo | 20 | The text now states the scale limitation of relative distance. The author confirmed all Section 5 comments addressed on 2026-10-30; closed by author acceptance, without claiming a new candidate normalization. |
| R2-067 | Michel | 20 | The summary selects PAM ARI and explains the default. Both benchmark tables and heatmaps omit the empty final row, retain the last method as a column, and preserve all pairwise results; tests and manuscript updated. |
| R2-068 | Michel | 20 | Visual inspection confirms this bare highlight marks the empty final row in the MAD table. The new row omission addresses it together with R2-067. |
| R2-069 | Michel | 20 | The approved explanation distinguishes numerical and downstream agreement, different MAD normalizations, and direct ARI versus LOVO importance. The queued green colour is now applied following author confirmation of Section 5. |
| R2-070 | Carlo | 21 | The author confirmed all Section 5 comments, including this strikeout, addressed on 2026-10-30. No further manuscript edit was made in this colour update. |
| R2-071 | Carlo | 21 | The shortened Section 5.2 no longer contains the flagged algorithn(s) wording; the author confirmed the section addressed. |
| R2-072 | Michel | 21 | Closed by the author's confirmation of all Section 5 comments and acceptance of the current cross-reference to Section 5.1. No additional alienation example or package metric-name change is claimed. |
| R2-073 | Michel | 21 | The helper accepts optional names and generates compact labels for unnamed custom entries and presets. The revised example and plots use My distance, custom_1, and gower, with full settings retained in the candidate table. Marked green at the author's request on 2026-10-30. |
| R2-075 | Michel | 22 | This final Section 5.2 comment precedes the Section 6 heading. Closed by the author's acceptance of the current presentation on 2026-10-30; no plotted-metric switch is claimed. |

## Replied without manuscript changes — light blue

### R2-006 — Michel — original PDF p. 9

The author replied in the PDF that the existing penguins data should not be duplicated merely to drop a variable and missing cases, and that this is a useful minimal-preparation example. Manuscript unchanged for this suggestion; mark light blue.

Author's answer appended to the PDF, verbatim:

> I would keep this, I would not define a dataset that is already availble just to drop one variable and some missings. Also, I believe it serves as an example of minimal data preparation

### R2-009 — Michel — original PDF p. 11

On 2026-10-29 the author confirmed that `library(manydist)` should stay at its current location. Marked the corresponding comment light blue to record this decision. No manuscript change was made in this update; the existing PDF comment text is preserved.

### R2-018 — Carlo — original PDF p. 12

On 2026-10-29 the author confirmed that `gudmm` should remain unchanged in Table 4 because this is the name used by its authors. Marked the naming comment light blue to record this decision. No manuscript or bibliography change was made; this status records the author's response rather than a new independent terminology check.

## Section 5.1 closing comments now addressed

After the author approved the proposed additions, R2-053 (reordering), R2-054 (association-aware LOVO fallback), and R2-055 (closing interpretation remark) on original PDF page 19 were addressed in the manuscript source and marked green. Both comparison plots now use the same default ordering. Section 5.2 comments are tracked separately below.

## Section 5.2 addressed — green

- **R2-056 to R2-058:** Introduced the benchmark and its input table before explaining the four columns, named presets, and custom rows. The current example prints a three-candidate table.
- **R2-059:** Added `all_dist_method_specs(methods = variants)` with preserved order, validated defaults and optional block scaling. Names are now optional, and the manuscript illustrates supplied and generated labels with two custom matching specifications and Gower. Named LOVO lists remain reusable; the existing three-preset selection remains as an alternative.
- **R2-060 to R2-061:** Explained the 413 grid candidates as 59 categorical methods times five non-commensurable and two commensurable numerical choices; correctly uses `none` and `pc_scores`.
- **R2-062:** Explained direct data-frame/tibble input and added a concrete manually constructed candidate in a footnote.
- **R2-063:** Defined successful computation through `result`, `ok`, and `error`, distinguishing it from substantive distance quality.

The package documentation, vignette, and tests are updated. All nine test files passed without warnings. The 37-page manuscript rendered successfully using a temporary package installation; the revised pages were checked visually. The regular R library and pkgdown website were not updated in that implementation step. The annotation colours have now been applied separately at the author's request.

## Custom labels addressed — green applied

- **R2-073:** The example now uses the arbitrary display name `My distance` for one custom entry, automatic `custom_1` for an unnamed custom entry, and `gower` for an unnamed preset. Supplied names are preserved; generated labels avoid collisions and reach both summaries and plots. Full settings remain in the candidate table. The new example uses no TVD. The descriptive fallback for directly supplied tables without a label column is unchanged.

## Section 5 completed — author confirmation

On 2026-10-30 the author confirmed that all Section 5 comments are addressed after further edits. Applied green to the six remaining annotations: R2-066, R2-069, R2-070, R2-071, R2-072, and R2-075. All other Section 5 annotations were already green. This records author acceptance; it does not imply that every original suggestion was implemented literally. The original-page-22 Section 6 comments, including R2-074, remain unchanged.

## Partial — original colour retained

- **R2-074** (p. 22): The abstract was softened, but no leakage demonstration was restored and the overall author decision has not yet been explicitly confirmed.

All other comments remain open for the author's step-by-step review. [coauthor-review-status.json](coauthor-review-status.json) records the original annotation IDs, statuses, evidence, colour values, and source hashes.

## Section 6 checkpoint — addressed in source, colours pending

| Annotation | Evidence |
|---|---|
| R2-076 | The flagged opening word "this" has been replaced by "the fit-and-apply principle". |
| R2-077 | Section 6.1 explicitly names manydist::knn_dist(). |
| R2-078 | The direct vectors are named data_preds and distance_preds. The separate evaluation tibble was subsequently removed under R2-080. |
| R2-082 | Removed the sentence calling the mdist return value a matrix; Box 1 correctly extracts d_knn_test$distance. |
| R2-083 | Removed the redundant column-order warning; the example uses the same training object for distances and outcomes. |
| R2-084 | Box 1's introduction, caption, side-by-side calls, and equality check explain the two equivalent interfaces. |
| R2-085 | Section 6 prose, the Section 6.1 heading, and Box 1 labels/caption now use data input and distance input, matching the direct prediction vector names data_preds and distance_preds. |
| R2-086 | Section 6.1 briefly explains parsnip's common modelling interface and cites the package reference, Kuhn and Vaughan (2026), with its DOI. The manydist model specification is correctly attributed. |
| R2-080 | Replaced bind_cols()/yardstick::accuracy() with a predicted-by-observed species table computed directly from the prediction vector. The diagonal accounts for all 84 test cases (accuracy 1). |
| R2-081 | Before Box 1, replaced the ambiguous training-matrix contrast with the dimensions and orientation of the distance input: 84 test rows by 249 training columns. |
| R2-087 | Highlight only, with no written request. Replaced ‘consumed’ with a direct description: step_mdist() supplies distances to training observations in place of the original predictors. |
| R2-088 | Highlight only, with no written request. Qualified manydist::nearest_neighbor_dist() in Box 2 and clarified its role as the five-neighbour classification model specification; no model settings changed. |
| R2-090 | Defined a recipe at first use in Section 6 and explained that purrr::map() creates one recipe per distance preset in Box 3. |
| R2-093 | Clarified before Box 3 that clustering_recipes$u_mix contains instructions for computing the distances, not the distance matrix itself. |

R2-079 remains open for author confirmation; the evaluation tibble it queried is now unnecessary. Other Section 6 and conclusion decisions are unchanged.

## New checks and corrections in this pass

- **2026-12-09, Carlo’s follow-up (coral manuscript revisions):** Added JCGS signposts in Sections 5 and 6, distinguished mean distance contributions from downstream influence, and attributed the shared numerical-block weight to the group-weighting principle. Section 3 describes the existing zero-denominator convention and the absence of a user-set positive floor; no package change was made. Kept the penguin figures: none of their four specifications uses TVD. Added the WDI category-count context and a paired, descriptive comparison of tuned balanced accuracies. The Conclusion notes the computational cost of full pairwise and LOVO calculations; no comparative timing study or claim about the legacy JCGS simulation was added. This follow-up is separate from the numbered PDF annotations; their statuses and colours are unchanged.
- **2026-12-02, synchronized submission snapshot:** Refreshed the full extracted R script and LaTeX/figure/template export; added build_submission.R, updated instructions and validation, corrected computational/bibliography versions, and rebuilt the 37-page paper. Created dist/submission and dist/jss-submission.zip with source files, all seven figures, data inputs, a fresh manydist 0.5.2 source archive, session information and 34 checksummed files plus manifest. Independently installed the included archive and ran the script in a clean session: seven plots, both prediction checks TRUE, matching selected u_mix/9-neighbour model and test accuracies 0.800/0.717. One pre-existing tidyselect formatting deprecation warning, no replication errors. Exported LaTeX compiles independently to 37 pages without unresolved references. Checksums and archive integrity pass. Private review files are excluded; open reviewer decisions remain open. No annotation, website, regular-library, Git or publication changes.
- **2026-12-02, Section 6.1 terminology, parsnip, and prediction names:** Addressed R2-085 with data input/distance input labels and prose; addressed R2-086 with a brief parsnip explanation and its official package reference. At the author's request, renamed prediction objects to data_preds, distance_preds, knn_preds, and workflow_preds (R2-078), updating comparisons and evaluation references. Other substantive questions remain open/to be discussed. No analysis or package changes. Status totals are 77 addressed, three replied without change, one partial, and 18 pending; eight green-colour updates are queued. Physical annotation colours are unchanged.
- **2026-11-23, reduce excessive whitespace:** Replaced stretched page-filling spacing with natural vertical spacing, removed the forced page break before Box 5 while retaining its one-page setting, relaxed oversized space guards, and kept Box 6 together. Reformatted the four income counts as a compact horizontal table; values remain 63, 21, 48, and 47. All 107 other R expressions are unchanged. Added two small guards to avoid isolated paragraph lines. Rebuilt the paper from 38 to 37 pages; Box 5 and its caption are on page 29. Visually checked the affected pages and representative earlier pages, and verified unchanged prediction checks and performance values. No package or review-status/colour changes were made.
- **2026-10-30, compact benchmark columns and canonical LOVO name:** Removed the structurally empty first column from benchmark summaries and plots, complementing the existing final-row omission. All stored and returned pairs remain unchanged; two successful candidates display one cell. Removed mad_normalized from LOVO result columns, plot options, and print/summary fallbacks in both single and comparative diagnostics; relative_distance calculations are unchanged. Updated help, NEWS, tests, vignette, and manuscript wording. All nine test files pass without warnings. Rebuilt the 38-page paper using a temporary package installation and visually checked pages 16, 22, 23, and 27. No review statuses or PDF annotation colours changed; the five queued Section 6 colours remain pending.
- **2026-10-30, tracking reconciliation:** Consolidated the latest Section 6 layout work and checked the saved text against the corresponding review comments. Marked R2-076, R2-077, R2-082, R2-083, and R2-084 addressed with green colours queued. Status totals: 74 addressed, three replied without change, one partial, 21 pending. Physical PDF colours remain 69 green, three light blue, and 27 original. No manuscript, package, or PDF edits were made.
- **2026-10-30, keep Box 5 on one page:** Made the cross-validation box unbreakable and started it on a clean page, preserving font size, code, title, and caption. Its four phases and caption are now together on page 30. Increased the page-space guard before Box 6 to avoid a stranded first phase. Verified that only three pagination settings changed, rebuilt the 38-page paper, and visually checked pages 29-34. No package changes, review-status changes, or annotation edits.
- **2026-10-30, box numbers at the start of captions:** At the author's request, moved Box 1-7 prefixes from the title bars to the captions below each callout. Retained titles, automatic numbering, linked prose references, and continued headers. Rebuilt the 37-page paper and verified/visually checked all seven captions and their titles. No code, results, review statuses, or annotation colours changed.
- **2026-10-30, homogeneous numbered boxes throughout Section 6:** Added a shared automatic Box counter/style, seven descriptive captions, linked prose references, and consistent right-hand phase labels. Grouped the direct comparison, penguins workflow, country clustering, income preparation, cross-validation, tuning-result inspection, and final evaluation. Results and figures remain outside; short tables are kept together. Confirmed that all 108 R expressions are preserved and all prose outside Section 6 is unchanged apart from the new preamble definitions. Rebuilt the 37-page manuscript, checked prediction equality and unchanged performance estimates, and visually checked the revised pages. No annotation colours/statuses or package source changed.
- **2026-10-30, Section 6.1 two-column box:** Matched the income application's grey box style for tabular knn_dist versus mdist plus knn_dist on precomputed distances. Kept the prediction-equivalence check and shared test accuracy outside the box. Preserved the author's concurrently saved wording, including manydist::knn_dist and the shorter interface description, then re-rendered the merged source. Verified identical predictions, an 84-by-249 test-to-training matrix, and test accuracy 1. The 37-page PDF compiled successfully; pages 23-24 were visually checked and the final source hash is recorded. No review statuses, annotation colours, package source, or regular R-library installation were changed.
- **2026-10-30, Section 5 complete:** Applied six green colours at the author's request, including the final Section 5.2 comment at the top of original page 22. Preserved all 99 review annotations, all comment text/replies/metadata, all other colours and appearance streams, and all 36 original page-content streams. Saved a dated backup and visually checked pages 20 to 22. Totals: 69 green, three light blue, and 27 original colours (one partial and 26 pending). No manuscript, package, or rendered-paper changes were made.
- **2026-10-30, shorten Section 5.2:** Replaced repeated diagnostic descriptions with cross-references to Section 5.1, adding its sec-lovo anchor. Kept the comparison target, the different relative-distance normalization, the scale caveat, and direct ARI versus 1-ARI interpretation explicit. Formula, figure caption, and executable examples are unchanged. R2-069 remains addressed with green queued; no PDF updates or package changes were made.
- **2026-10-30, benchmark interpretation:** Applied the agreed clarification for R2-069 and revised the relative-distance figure caption. Checked the saved source; formula, code chunks, candidate settings, and other author edits are preserved. Recorded the response and queued green for the next requested PDF-colour update. No rendering, package changes, or PDF edits were performed.
- **2026-10-30, consistent LOVO variant names:** `compare_lovo_mdist()` now shares the benchmark helper's label generator, accepting supplied, partial, or omitted names. Stored methods, results, summaries, and plot legends retain those labels. Tested blank/NA names, generated-name collisions, duplicate supplied names, unchanged diagnostics, and LOVO-specific response/PCA arguments. All nine test files passed without warnings. Regenerated help and updated NEWS, the vignette, and manuscript wording. No article PDF rendering, package installation, or annotation-colour changes were performed in this step.
- **2026-10-30, custom-label colour update:** Marked R2-073 green at the author's request. Preserved all 99 review annotations, comment contents, replies, every other annotation colour/appearance, and all 36 page-content streams. Saved a dated backup and visually checked original page 21. Current totals: 63 green, three light blue, and 33 original colours (one partial and 32 pending). No manuscript or package changes were made.
- **2026-10-30, optional method names:** Relaxed only the outer list naming requirement; scalar-argument validation, duplicate supplied-name checks, and grid/list conflict checks remain strict. Added tests for mixed/unnamed lists, blank/NA names, collisions with names supplied later in the list, deterministic labels, unchanged distances, and summary/plot labels. All nine test files passed without warnings; naming tests were rerun after changing the example label to `My distance`. Updated help, NEWS, source vignette, and Section 5.2; rebuilt and visually checked the 37-page paper using a temporary installation. No annotation PDF changes were made.
- **2026-10-29, compact benchmark displays:** Removed the empty final row from benchmark summary tables and all heatmap facets, while retaining the last method as a column and every pairwise value. Added regression tests, documentation, and paper explanations. Also fixed default metric selection in benchmark autoplot and wrapped the MDist summary footer so the author's regular-font setting fits the page. All nine test files passed without warnings. Rebuilt the 38-page manuscript with a temporary installation and checked the relevant output. R2-067 and the visually verified empty-row highlight R2-068 are green; interpretation comments R2-066/R2-069 remain open.
- **2026-10-29, benchmark chunk:** Verified the author's removal of `x =` in the Section 5.2 benchmark call and marked R2-065 green. No manuscript or package changes were made. All other colours, annotation text/replies, and original page contents are preserved.
- **2026-10-29, R2-064:** Added the benchmark ARI versus LOVO importance distinction to the Section 5.2 clustering discussion and marked Michel's corresponding comment green. No package changes were needed. The manuscript source is updated for the next render; its PDF was not rebuilt. All other annotation colours, comment bodies, replies, and page contents are unchanged.
- **2026-10-29, apply completed colours:** Applied green to R2-056 through R2-063 and the visibly corrected R2-051/R2-052: ten newly green comments. Preserved every other colour, all comment bodies, replies, and all 36 page-content streams; retained all 99 review annotations. Saved a dated backup. No article source or manuscript PDF changes were made.
- **2026-10-29, optional benchmark MDS:** Added `mds = FALSE` to `benchmark_mdist()`, matching LOVO. MDS fitting and its columns are omitted unless enabled; `dims` is relevant only with MDS, and missing MDS metrics give actionable errors. Distance and clustering diagnostics remain independent. Updated documentation, tests, vignettes, and the Section 5.2 example (`mds = TRUE`), then rebuilt the 37-page manuscript using a temporary installation. All nine test files passed without warnings. No annotation colours were changed.
- **2026-10-29, package and Section 5.2:** Implemented the author-approved named-list conversion, preserved existing grid selection, updated documentation/tests and the manuscript, and rebuilt the 37-page paper. Selected one ARI summary table to avoid splitting the expanded output. R2-056 to R2-063 are recorded as addressed with PDF colours pending; the annotation PDF is unchanged.
- **2026-10-29, closing Section 5.1 comments:** Added the approved three paragraphs, changed the PAM comparison plot to default ordering, and marked R2-053 to R2-055 green. Checked the plot orders in R and the TVD fallback behaviour. Preserved all PDF page-content streams, existing annotation text, replies, and other colours. The manuscript PDF was not rebuilt; changes are saved in article.qmd.
- **2026-10-29, ARI citation:** Added Hubert and Arabie (1985), "Comparing Partitions" (DOI 10.1007/BF01908075), to the bibliography and cited it at the ARI introduction in Section 5.1. Removed the later reference placeholder and corrected capitalization. The publisher record was checked; no PDF or colour changes were made.
- **2026-10-29, Sections 5 and 5.1:** R2-027 through R2-050 are green following author confirmation; 15 annotations were newly recoloured. R2-053 to R2-055, the last three Section 5.1 comments on page 19, remain open and unchanged. Section 5.2 was not recoloured. Added the verified spectral defaults to the manuscript source, replacing the placeholder; the manuscript PDF was not rebuilt. All original page-content streams, annotation texts, and reply relationships are preserved.
- **2026-10-29:** Changed only R2-009 to light blue at the author's explicit request. Preserved all other annotation colours, comment contents, replies, and all 36 page-content streams. Saved a dated backup before the change. No article source or rendered manuscript changes were made.
- **2026-10-29, subsequent update:** Changed only R2-018 to light blue at the author's explicit request to retain the Table 4 naming. Preserved all other annotations, including the light-blue R2-009, and all original page-content streams. Saved another dated backup; no manuscript changes were made.
- **2026-10-29, Section 4.4 confirmation:** The author confirmed all comments in Section 4.4 addressed. R2-021 through R2-026 are now green, with four newly recoloured annotations. R2-022 and R2-025 are no longer partial. The next-section R2-027 is outside this request and remains unchanged. All existing PDF comments/replies and all page-content streams were preserved, including additions since the previous update. No manuscript or package changes were made.
- Corrected the `u_mix` example to `penguin_train[, -1]`, as the author explicitly confirmed. No other manuscript changes were made in this pass.
- **Resolved after this colour update:** the author aligned both response-aware calls to `method_num = "robust", method_cat = "tvd", commensurable = FALSE`. The prose now refers to fitted category dissimilarities and robust numerical preprocessing, explicitly noting that no commensurability weights are estimated. The progress PDF colours are unchanged.
- The specification-grid paragraph now uses `none` and `pc_scores`; R2-061 is addressed and now green.
- The theoretical statement about preserving PCs' relative importance remains to be reconciled with whitening in the explicit blockwise construction. No mathematical wording was changed.

