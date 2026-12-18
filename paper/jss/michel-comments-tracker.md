# Michel comments tracker

This is the working log for Michel’s annotations. The extracted comments remain unchanged in [michel-comments-0708.md](michel-comments-0708.md).

## Current checkpoint — 2026-12-03

Current-round status: **83 addressed, three replied without change, one partial, 12 pending**. The original 140-comment round below is historical.

R2-080: replaced the accuracy-only output with a predicted-by-observed species table. R2-081: identified the 84 test rows and 249 training columns before Box 1. For the two highlights without written comments, R2-087 and R2-088, clarified what the recipe supplies and what the five-neighbour model does, and qualified the model constructor in Box 2. R2-079 remains open for author confirmation: the separate evaluation tibble is no longer needed.

R2-090 and R2-093: Defined a recipe at first use in Section 6 and explained that purrr::map() creates one recipe per distance preset in Box 3. Clarified before Box 3 that clustering_recipes$u_mix contains instructions for computing the distances, not the distance matrix itself.

Fourteen Section 6 annotations are queued for green (R2-076–078, R2-080–088, R2-090 and R2-093); neither annotated PDF was changed. Other open decisions are unaffected.

### 2026-12-02 — Section 6.1 terminology, reference, and prediction names

- Addressed R2-085: data input/distance input in Section 6 prose, the Section 6.1 heading, and Box 1 labels/caption.
- Addressed R2-086: briefly explained parsnip's common modelling interface, cited the installed package's official reference (Kuhn and Vaughan, 2026; version 1.6.0; DOI 10.32614/CRAN.package.parsnip), and attributed nearest_neighbor_dist to manydist.
- Addressed R2-078 using the author's chosen names data_preds, distance_preds, knn_preds, and workflow_preds. Updated comparisons and evaluation references; no computational or return-type change. R2-079 and the remaining substantive questions stay open/to be discussed.
- Green colours are queued for these three comments. No edits to either annotated PDF, package source, regular R library, archive, or website.

### 2026-12-02 — Submission files and clean-session verification

- Added build_submission.R and a Makefile target; documented current versus historical replication paths. Refreshed article_jss.R mechanically from all current manuscript R chunks. Corrected bundle_overleaf.R to include the referenced figure directory and JSS template assets.
- Updated computational-details versions from the live rendering session and corrected the manydist bibliography version to 0.5.2. Rebuilt the 37-page PDF; visually checked changed pages and verified seven box captions, the one-page Box 5, both prediction checks, and unchanged performance values.
- Created dist/submission and dist/jss-submission.zip with 34 checksummed files plus the manifest, excluding private review files. Built a fresh source archive inside this output directory; historical root archives and the regular R library are untouched.
- Installed that archive in a fresh temporary library and ran article_jss.R with Rscript --vanilla in an independent directory: successful exit, seven plot pages, two TRUE prediction checks, selected u_mix with nine neighbours, test balanced accuracy 0.800 and accuracy 0.717. One pre-existing tidyselect deprecation warning occurs in related-software formatting; no errors. CSV results and session information are produced.
- Independently compiled the exported LaTeX with BibTeX to the same 37 pages and no unresolved references. All manifest checksums and ZIP integrity pass; helper-script validation passes. No reviewer statuses beyond R2-078/085/086 were closed, no annotation colours changed, and nothing was uploaded, committed or pushed. The website was checked read-only; the author confirmed that Articles work, so it was left unchanged.

## Baseline

- Started: 2026-08-31
- Manuscript: [article.qmd](article.qmd)
- Git commit: `6bc38990bf1b2647be31ce46cbb46d82839086f9`
- Baseline `article.qmd` hash: `c6e2599f6bd41ed0749b2f96c29d58aaea4c85e2`
- Source: Michel’s annotated `jss paper 0708.pdf`, represented by the immutable extraction above
- Annotations: 140 across 20 PDF pages

The author edits `article.qmd`. After each reported batch, the tracker and [michel-response.md](michel-response.md) are reconciled against the manuscript diff and the rendered paper is checked.

## Status conventions

- `open`: not yet assessed or changed
- `needs discussion`: a substantive author decision is required
- `in progress`: an edit has begun but is not yet complete or verified
- `resolved`: the comment is fully addressed and verified
- `partially resolved`: some, but not all, of the concern is addressed
- `already addressed`: the current manuscript already addresses the old-PDF comment
- `superseded`: later restructuring or rewriting made the original comment inapplicable
- `declined`: no change was made; the reason is recorded

## Progress

| Status | Count |
|---|---:|
| Open | 0 |
| Needs discussion | 42 |
| In progress | 1 |
| Partially resolved | 4 |
| Resolved | 80 |
| Superseded | 13 |
| All other statuses | 0 |
| **Total** | **140** |

## Comments

| ID | PDF item | Type | Marked-text anchor | Status | Current manuscript location | Decision / change |
|---|---:|---|---|---|---|---|
| M-001 | 1.1 | Highlight | through multivariate addi tivity and commensurability. | resolved | Abstract | Replaced the technical property list with a direct statement that the distances account for the biases. |
| M-002 | 1.2 | StrikeOut | and | resolved | Abstract | Recast the contribution list and removed the marked conjunction. |
| M-003 | 1.3 | Highlight | and the | resolved | Abstract | Moved pipeline integration into a separate, copyedited sentence describing unsupervised and supervised pipelines. |
| M-004 | 1.4 | Highlight | The Palmer penguins data | resolved | Abstract | Now explicitly links the Palmer penguins example to construction, diagnostics, and benchmarking. |
| M-005 | 1.5 | Highlight | A World Development Indicators snapshot then places the distance inside clustering and… | resolved | Abstract | Now identifies the World Development Indicators snapshot, unsupervised and supervised pipelines, clustering and classification, and resample-specific refitting in a grammatically complete sentence. |
| M-006 | 1.6 | Text | [general note] | resolved | Overall organization | Reorganized the article around the introduction, a dedicated software review, the unified framework, construction, diagnostics, pipelines, and conclusion. |
| M-007 | 2.1 | Highlight | Numerical variables face the mirror image of this problem through scaling. | resolved | Introduction — importance bias | Deleted the “mirror image” sentence. |
| M-008 | 2.2 | Highlight | of a matching categorical | resolved | Introduction — importance bias | Removed the marked comparison in the rewritten Gower discussion. |
| M-009 | 2.3 | Highlight | to favor categorical contributions | needs discussion | Introduction — importance bias | The phrase remains, and the annotation contains no written explanation; confirm whether Michel wants the alternative “categorical variables tend to dominate.” |
| M-010 | 2.4 | Highlight | to correct one variable at a time. | superseded | Introduction — importance bias | The containing sentence was replaced, so the requested preposition change is no longer applicable. |
| M-011 | 2.5 | Highlight | the resulting mean pairwise distance is typically small relative to that of a matching… | partially resolved | Introduction — importance bias | Rewritten around a mean numerical distance below one; discuss whether “much smaller than one” and “categorical variables tend to dominate” are needed for the intended argument. |
| M-012 | 2.6 | Highlight | Skewness compounds the effect: | resolved | Introduction — importance bias | Adopted “Skewed distributions for the numerical variables amplify this effect” and corrected the spelling of “distributions.” |
| M-013 | 2.7 | Highlight | heavy-tailed | resolved | Introduction — importance bias | Replaced “heavy-tailed” with “long-tailed.” |
| M-014 | 2.8 | StrikeOut | while other scaling choices can amplify or attenuate the same variable unpredictably. | resolved | Introduction — importance bias | Deleted the marked clause. |
| M-015 | 2.9 | Highlight | distortions | superseded | Introduction — importance bias | Replaced the containing passage with a new statement about undesirable factors in the overall distance. |
| M-016 | 2.10 | Highlight | Because these distortions follow from measurement type and scale rather than from… | superseded | Introduction — importance bias | Replaced the containing sentence with the reformulated problem statement and citation. |
| M-017 | 2.11 | Highlight | are hard to anticipate and to correct one variable at a time. | resolved | Introduction — importance bias | Replaced the passage with Michel’s proposed framing of the undesirable factors and the general construction. |
| M-018 | 2.12 | Highlight | van de Velden et al. (2026) formalize unbiased mixed-variable distances through two… | resolved | Introduction — additivity and commensurability | Reframed these as two essential properties of the proposed unbiased distances. |
| M-019 | 2.13 | Highlight | requires | needs discussion | Introduction — additivity and commensurability | “Requires” remains; decide whether “entails” or “specifies” is preferable. |
| M-020 | 2.14 | StrikeOut | so that each variable enters the total additively. | needs discussion | Introduction — additivity and commensurability | The marked explanatory clause remains. |
| M-021 | 2.15 | Highlight | Importantly, a variable-specific contribution need not depend on that variable alone;… | resolved | Introduction — additivity and commensurability | Deleted the potentially confusing anticipatory explanation. |
| M-022 | 2.16 | Highlight | the | needs discussion | Introduction — additivity and commensurability | Current wording still begins “the variable-specific distances”; clarify the intended “individual variable” revision. |
| M-023 | 2.17 | StrikeOut | drawn from a more dispersed dis tribution, | resolved | Introduction — additivity and commensurability | Deleted the marked phrase. |
| M-024 | 2.18 | Highlight | are commensurable | resolved | Introduction — additivity and commensurability | Changed to “are defined to be commensurable.” |
| M-025 | 2.19 | Highlight | so that | needs discussion | Introduction — additivity and commensurability | The sentence still uses “so that”; decide whether to split it and begin “Hence, no variable…”. |
| M-026 | 2.20 | Highlight | For | resolved | Introduction — additivity and commensurability | Changed “For the general additive formulation” to “In the general additive formulation.” |
| M-027 | 2.21 | Highlight | this is | needs discussion | Introduction — additivity and commensurability | “This is achieved” remains; decide whether to make commensurability the grammatical subject. |
| M-028 | 2.22 | StrikeOut | - while still allowing a variable to be up- or down-weighted deliberately when… | resolved | Introduction — additivity and commensurability | Deleted the marked qualification. |
| M-029 | 2.23 | Highlight | this framework. | resolved | Introduction — package contribution | Now states that `manydist` implements the unbiased framework as well as distances outside it. |
| M-030 | 2.24 | Highlight | and the discipline required to use an estimated distance inside a resampled workflow. | resolved | Introduction and Other software | Replaced “discipline” with a copyedited learning-pipeline contribution and an explicit training-only fit-and-apply explanation. |
| M-031 | 2.25 | Highlight | a | partially resolved | Introduction — `mdist()` capabilities | The list covers construction, commensurability, aggregation, and reuse; where to introduce association- and response-aware construction remains unsettled. |
| M-032 | 3.1 | Highlight | Association-aware distances | partially resolved | Introduction and framework | A dedicated association-aware subsection is present, but the first introduction and placement of the overview paragraph remain under discussion. |
| M-033 | 3.2 | Text | [general note] | needs discussion | Introduction — blue review paragraph | The awareness paragraph is explicitly marked for removal or relocation. |
| M-034 | 3.3 | Highlight | Scale- and type-aware | needs discussion | Introduction — blue review paragraph | The terminology remains inside the paragraph marked for removal or relocation. |
| M-035 | 3.4 | Highlight | pairwise benchmarking of candidate distances, | resolved | Introduction and roadmap | Replaced the opaque phrase with “pairwise comparisons of candidate distances” and “comparisons between candidate distances.” |
| M-036 | 3.5 | Highlight | Several R packages provide distances for homogeneous numerical, categorical, or binary… | resolved | Other software | Created a dedicated `Other software` section and moved the review there. |
| M-037 | 3.6 | Highlight | clustering, ordination, and nearest-neighbour met hods. | needs discussion | Other software | The specific method list remains; decide whether to replace it with “distance-based data analysis methods.” |
| M-038 | 3.7 | StrikeOut | manydist builds on rather than replaces these tools, computing comparable per-block… | resolved | Other software | Removed the sentence from rendered output by commenting it out. |
| M-039 | 4.1 | Highlight | matrices, | resolved | Other software — homogeneous packages | Changed “numerical matrices” to “numerical data” and corrected the punctuation. |
| M-040 | 4.2 | Highlight | extensible | needs discussion | Other software — homogeneous packages | “Extensible catalogue” remains and may need a plainer explanation. |
| M-041 | 4.3 | Highlight | provides frequency-weighted similarities. | needs discussion | Other software — homogeneous packages | The description remains; clarify `nomclust` and the Boriah-family coverage. |
| M-042 | 4.4 | Highlight | cluster::daisy(), | needs discussion | Other software — mixed packages | The text still presents `daisy()` only with the Gower implementations; its broader numerical capabilities are not yet noted. |
| M-043 | 4.5 | Highlight | of the same underlying construction | needs discussion | Other software — mixed packages | The phrase remains without explaining precisely how the implementations differ. |
| M-044 | 4.6 | Highlight | and its tendency to give relatively greater influence to categorical variables when… | needs discussion | Other software — mixed packages | The Gower property remains embedded in the package comparison. |
| M-045 | 4.7 | Highlight | for mixed data | needs discussion | Other software — mixed packages | Consider Michel’s clearer formulation “packages implementing mixed-variable distances.” |
| M-046 | 4.8 | Highlight | controls the relative influence of numerical and categorical information through… | needs discussion | Other software — mixed packages | The family description remains unchanged. |
| M-047 | 4.9 | Highlight | Gower, Podani, Wishart, Huang, Harikumar, and Ahmad | needs discussion | Other software — mixed packages | References for the named formulations have not yet been added. |
| M-048 | 4.10 | Highlight | learns an adaptive | needs discussion | Other software — mixed packages | The “adaptive distance” wording remains; Michel’s data-estimation wording has not been adopted. |
| M-049 | 4.11 | StrikeOut | automatically, | needs discussion | Other software — mixed packages | The marked word remains in the `kproto()` description. |
| M-050 | 4.12 | Highlight | Related to | needs discussion | Other software — mixed packages | “Related to this family” remains. |
| M-051 | 4.13 | Highlight | a weighting | needs discussion | Other software — mixed packages | Singular “a weighting” remains. |
| M-052 | 4.14 | Highlight | Both address the balance between variable types as part of a clustering procedure, | needs discussion | Other software — mixed packages | The text does not yet explain that the procedures do not yield a separate distance matrix. |
| M-053 | 4.15 | Highlight | it differs from the commensurable distances developed here, which explicitly equalize… | superseded | Other software — mixed packages | Removed the containing comparison rather than revising it. |
| M-054 | 4.16 | StrikeOut | likewise | resolved | Other software — mixed packages | Removed the marked word with the containing sentence. |
| M-055 | 4.17 | Highlight | the estimated quantities must be refit within a resampling scheme, exactly as recipes… | resolved | Other software — resampling paragraph | Replaced the generic refitting language with an explicit fit-and-apply description: `manydist` estimates data-dependent quantities from the training data only, holds them fixed for test-to-training distances, and explains the leakage that would result from fitting on the complete data set. |
| M-056 | 4.18 | Highlight | To our knowledge no other mixed-data distance implementation exposes a fitted… | resolved | Other software — resampling paragraph | Deleted the broad novelty claim and replaced it with an explicit description of the resampling behavior. |
| M-057 | 4.19 | Highlight | Gower dissimilarity for numerical, nominal, ordinal and binary variables. | needs discussion | Other software table | The table description of `daisy()` has not yet been broadened. |
| M-058 | 4.20 | Highlight | variants | needs discussion | Other software table | The meaning of “variants” remains unexplained. |
| M-059 | 4.21 | Highlight | share a consequence | superseded | Other software | Removed the containing claim. |
| M-060 | 4.22 | Text | [general note] | needs discussion | Other software table | The three families described in the prose are not yet made visible in the table. |
| M-061 | 5.1 | Highlight | The remainder | resolved | Introduction — roadmap | Moved the roadmap before the dedicated `Other software` section. |
| M-062 | 5.2 | StrikeOut | These tools are useful, but their variable contributions can depend on scale,… | resolved | Other software — concluding paragraph | Deleted the marked sentence. |
| M-063 | 5.3 | Highlight | them | resolved | Other software — concluding paragraph | Recast the transition as “complements this ecosystem.” |
| M-064 | 5.4 | Highlight | association-aware and response-aware | partially resolved | Introduction, Other software, and framework | The terms are retained and explained elsewhere, but the introductory overview containing their first explanation is still marked for possible removal. |
| M-065 | 5.5 | Highlight | develops | needs discussion | Introduction — roadmap | The roadmap still uses “develops” and section labels rather than Michel’s proposed direct section-by-section wording. |
| M-066 | 5.6 | Highlight | fitted preprocessing. | needs discussion | Introduction — roadmap | “Fitted preprocessing” remains. |
| M-067 | 5.7 | Highlight | pairwise benchmarking | resolved | Introduction — roadmap | Changed the roadmap wording to the broader “benchmarking of candidate distances.” |
| M-068 | 5.8 | Highlight | embeds distances | resolved | Introduction — roadmap | Recast the roadmap sentence as “shows how distances can be embedded in `tidymodels` workflows.” |
| M-069 | 5.9 | Highlight | I | needs discussion | Framework — notation | The `I`, `Q_n`, and `Q_c` notation remains unchanged. |
| M-070 | 6.1 | Highlight | the contribution | needs discussion | Framework — general setup | The text still uses “contribution” rather than “distance contribution.” |
| M-071 | 6.2 | Highlight | Each component may depend on all elements of the two observations; the index… | resolved | Framework — additivity | Retained the metric statement but added a citation to the proof in van de Velden et al. |
| M-072 | 6.3 | Highlight | Scale- and type-aware distances | resolved | Framework — additivity and commensurability | Replaced the heading with “Multivariate additivity and commensurability.” |
| M-073 | 7.1 | Highlight | The formulation also permits constrained weights, such as common weights within… | resolved | Framework — commensurability | Deleted the constrained-weights paragraph. |
| M-074 | 7.2 | StrikeOut | beyond commensurability | resolved | Framework — association-aware distances | Removed “beyond commensurability” from the heading. |
| M-075 | 7.3 | Highlight | Association-aware distances: | in progress | Framework — association-aware numerical distances | The current purple trial whitens the retained PCA scores and then applies one factor to scale the complete numerical Manhattan distance to mean $Q_n$. This is distinct from the package's current component-wise empirical scaling, and the final choice remains to be agreed. |
| M-076 | 7.4 | StrikeOut | by itself | resolved | Framework — association-aware distances | Removed “by itself.” |
| M-077 | 7.5 | Highlight | When several variables encode the same underlying source of variation, that variation… | resolved | Framework — association-aware distances | Replaced the earlier opening with a concise distinction between commensurability and within-block association awareness. |
| M-078 | 9.1 | Highlight | whitening, | resolved | Framework — numerical variables | Defines whitening as PCA rotation followed by division by $\sqrt{\lambda_h}$, so that the retained coordinates are uncorrelated with unit variance. The current trial uses this transformation before block scaling. |
| M-079 | 9.2 | Highlight | Figure 1: | resolved | Framework — association-aware figure | Added an explicit textual reference to Figure 1 and revised its third panel to show the block-scaled whitened coordinates. The figure retains its concise three-panel layout. |
| M-080 | 9.3 | Highlight | whitening | resolved | Framework — numerical variables | Distinguishes decorrelation by PCA rotation from whitening, which additionally standardizes the PC variances, and explains that the subsequent common block factor does not undo this relative rescaling. |
| M-081 | 9.4 | Highlight | to remove linear redundancy. | resolved | Framework — numerical variables | The revision distinguishes PCA rotation, whitening, block-level Manhattan calibration, component-wise empirical scaling, and Mahalanobis distance; Euclidean distance on all whitened PCs is Mahalanobis, while Manhattan distance is not. |
| M-082 | 10.1 | Highlight | Common transformations include: • standard-deviation scaling: (x - x)/sx, which uses… | resolved | Framework — general setup | Moved the numerical construction and transformation list before multivariate additivity, commensurability, and the association-aware discussion. |
| M-083 | 11.1 | Highlight | Indicator-based dissimilarities treat a binary indicator representation as numerical.… | needs discussion | Framework — categorical variables | The paragraph remains. Decide whether to delete it or reduce it to a single sentence needed to explain the available categorical presets. |
| M-084 | 11.2 | Highlight | Association-based dissimilarities incorporate relationships among categorical… | partially resolved | Framework — categorical variables | The passage is shorter, corrects the conditional-distribution notation to $\mathbf{R}^{k'\mid k}$, and states the zero-mean problem explicitly: identically zero dissimilarities cannot be reciprocal-mean scaled. The package still needs an agreed zero-contribution or fallback rule. |
| M-085 | 11.3 | Highlight | The same construction accommodates a response. When an outcome is supplied, the… | needs discussion | Framework — categorical variables | The response-aware paragraph remains substantially unchanged and is still bold as revision markup. Reorganize it around the `response` argument, what is fitted, the single-predictor behavior, and the absence of a response-aware numerical counterpart. |
| M-086 | 12.1 | StrikeOut | [general note] | superseded | Distance construction — opening | The punctuation marked in the earlier passage disappeared when the section opening was rewritten. |
| M-087 | 12.2 | Highlight | A preset identifies a complete distance specification. | resolved | Distance construction — basic interface | Introduced `x`, `method_num`, `method_cat`, and `commensurable`, including defaults and main options, before discussing presets; the `MDist` object follows the preset table. |
| M-088 | 12.3 | Highlight | u_dep | needs discussion | Distance construction — preset example | `u_dep` remains the principal worked preset, but the annotation contains no written explanation. Confirm whether Michel intended a different example or only marked the term. |
| M-089 | 12.4 | Highlight | carries | resolved | Distance construction — `MDist` object | Replaced “carries” with “contains” in the rewritten object description. |
| M-090 | 12.5 | Highlight | consumed by downstream | resolved | Distance construction — `MDist` object | Removed the marked wording; the text now states simply that `to_dist()` returns the standard R `dist` representation. |
| M-091 | 12.6 | Highlight | hclust () and cmdscale (). | resolved | Distance construction — `MDist` object | Removed the arbitrary list of downstream functions and stopped at the returned R `dist` representation. |
| M-092 | 13.1 | Highlight | in the gower, euclidean, and hl presets. | resolved | Distance construction — presets | Added a dedicated preset subsection and table, together with an explanation of the `u_` family and the comparison presets. |
| M-093 | 14.1 | Highlight | The custom preset exposes the three choices directly through the method_num,… | resolved | Distance construction — basic interface | Moved component specification before presets and clarified that `preset = "custom"` is the default, so it need not be requested explicitly. |
| M-094 | 14.2 | Highlight | Table 3 summarizes the presets | resolved | Distance construction — presets | Explained why the presets are included and why some require dedicated implementations outside the three-component custom interface. |
| M-095 | 15.1 | Highlight | A distance is an intermediate data representation, so its sensitivity should be… | resolved | Diagnostics — opening | Replaced the prescriptive claim with an objective motivation and explicitly separated direct distance diagnostics from downstream MDS and clustering diagnostics. |
| M-096 | 15.2 | Highlight | one predictor | resolved | Diagnostics — LOVO | Replaced “predictor” with “variable” throughout the LOVO introduction. |
| M-097 | 15.3 | Highlight | The diagnostics | resolved | Diagnostics — LOVO | Connected the diagnostic quantities directly to the change produced by recomputing the distance after each variable is omitted. |
| M-098 | 15.4 | Highlight | relative_distance | resolved | Diagnostics — LOVO | Added an itemized explanation of `mad_importance`, normalized `relative_distance`, MDS diagnostics, and optional clustering diagnostics. |
| M-099 | 15.5 | Highlight | the alienation between the full and reduced configurations. | resolved | Diagnostics — MDS-based LOVO | Introduced classical MDS, the default dimensionality, the compared configurations, and the congruence/alienation relationship before interpretation. |
| M-100 | 15.6 | Text | in the [O, | superseded | Diagnostics — MDS-based LOVO | The malformed notation disappeared with the rewritten passage. |
| M-101 | 15.7 | Highlight | measuring the configuration variance left unexplained | resolved | Diagnostics — MDS-based LOVO | Removed the unsupported variance-explained interpretation and now defines alienation as $\sqrt{1-c_j^2}$, interpreted as change in the selected MDS representation. |
| M-102 | 15.8 | Highlight | Reporting both is deliberate: a variable can shift many pairwise distances while… | resolved | Diagnostics — LOVO | Separated direct and downstream diagnostics and states that they describe different objects; MDS measures are explicitly conditional on interest in an MDS representation. |
| M-103 | 15.9 | Highlight | benchmarking | needs discussion | Diagnostics — section title | The annotation has no written explanation. The term remains in the section title because the exported function is `benchmark_mdist()`, while the prose now generally uses “comparison.” |
| M-104 | 16.1 | Highlight | Figure 2: Relative | resolved | Diagnostics — LOVO figure | Added an explicit textual reference to the figure and explained what it shows and why it is useful. |
| M-105 | 16.2 | Highlight | lovo_gower$autoplot( = metric "relative_distance", + reorder= + TRUE +) + = ggplot2::… | resolved | Diagnostics — LOVO figure | Simplified the call to `ggplot2::autoplot(lovo_gower, ...)`; retained explicit `metric` and `reorder` arguments so the displayed diagnostic and ordering are reproducible. |
| M-106 | 16.3 | Highlight | The two metrics disagree | superseded | Diagnostics — LOVO interpretation | Removed the “disagree” framing; the revision states that the measures describe different objects. |
| M-107 | 17.1 | Highlight | Comparing distance specifications | resolved | Diagnostics — subsection structure | Split the material into “Comparing LOVO diagnostics across distance specifications” and “Comparing candidate distance specifications,” making the two operations explicit. |
| M-108 | 18.1 | Highlight | Figure 3: Stability | resolved | Diagnostics — comparative LOVO figure | Added an explicit reference and a detailed explanation of the plotted within-distance PAM LOVO quantities. |
| M-109 | 18.2 | Highlight | and can disagree, | resolved | Diagnostics — organization | Removed the marked wording and replaced it with a direct-versus-downstream distinction. |
| M-110 | 18.3 | Highlight | The pairwise diagnostics | resolved | Diagnostics — candidate comparison | Reorganized candidate comparison to begin with direct magnitude measures and then separately introduce MDS and clustering comparisons. |
| M-111 | 18.4 | Highlight | changes in magnitude from changes in geometry. | resolved | Diagnostics — candidate comparison | Avoided the geometry claim and now distinguishes original dissimilarity matrices from the results of specified MDS or clustering procedures. |
| M-112 | 18.5 | Highlight | every pair of successful distances. | resolved | Diagnostics — candidate comparison | Replaced “successful distances” with “every pair of distances that could be computed.” |
| M-113 | 18.6 | Highlight | The MDS congruence coefficient and its corresponding alienation coefficient compare… | resolved | Diagnostics — candidate comparison | Now specifies classical MDS, the default two-dimensional representation, and that congruence and alienation compare those representations. |
| M-114 | 18.7 | Highlight | If is specified, 0 cluster_ k benchmark_mdist also applies each requested clustering… | resolved | Diagnostics — candidate comparison | Moved clustering into its own paragraph and explains separately when it is run and how partitions are compared. |
| M-115 | 18.8 | Highlight | Benchmarking | needs discussion | Diagnostics — terminology | Most prose now uses “compare” or “comparison,” but “benchmarking” remains in the section title and exported function name; confirm the preferred article terminology. |
| M-116 | 18.9 | Highlight | evaluates an explicit table of distance spec ifications. | resolved | Diagnostics — candidate specifications | Replaced the opaque description with a direct explanation that specifications may be supplied or generated with `all_dist_method_specs()`. |
| M-117 | 19.1 | Highlight | benchmark_pairs <- benchmark_comparisons(distance_benchmark) | needs discussion | Diagnostics — benchmark output | Updated the example to obtain the pairwise tibble with `summary(distance_benchmark)` and removed the separate extractor from the package, but the annotation contains no written explanation; confirm whether further change was intended. |
| M-118 | 19.2 | Highlight | candidate_specs <- all_dist_method_specs( mode = "presets_only", + preset = c("gower",… | resolved | Diagnostics — benchmark example | Simplified the example by removing the `dplyr::mutate()` label manipulation and retaining only preset selection and the benchmark call. |
| M-119 | 19.3 | Highlight | under pairs of distances; | resolved | Diagnostics — direct comparisons | Recast the passage explicitly for two candidate distances and defines both MAD and the symmetric relative-distance measure. |
| M-120 | 19.4 | Highlight | low-dimensional geometry, | resolved | Diagnostics — MDS comparisons | Replaced the broad geometry wording with the more precise “chosen classical MDS representations.” |
| M-121 | 19.5 | Highlight | determines | resolved | Diagnostics — clustering comparisons | Uses “measure agreement” rather than “determines.” |
| M-122 | 19.6 | Highlight | whether those changes alter the partition. | resolved | Diagnostics — clustering comparisons | Now explains that decreasing ARI indicates increasingly different assignments and measures how much partitions differ. |
| M-123 | 19.7 | Highlight | are therefore complementary rather than alternative rankings. | resolved | Diagnostics — synthesis | States more strongly that the diagnostics describe different objects and should not be interpreted as alternative estimates of one quantity. |
| M-124 | 19.8 | Highlight | renders any pairwise diagnostic autoplot () as an annotated triangular heatmap. | resolved | Diagnostics — benchmark figure | Added a concrete `autoplot()` call, an explicit figure reference, and an explanation of the displayed relative-distance comparison. |
| M-125 | 19.9 | Highlight | An error in one specification is captured | superseded | Diagnostics — candidate comparison | Removed the implementation-error discussion from the article. |
| M-126 | 19.10 | Highlight | a benchmark remains a sensitivity analysis rather than a model-selection rule. | resolved | Diagnostics — synthesis | Rephrased cautiously: the diagnostics describe different aspects of candidate distances but do not by themselves select a preferred distance. |
| M-127 | 19.11 | Highlight | Gower | superseded | Diagnostics — removed results narrative | Removed the containing numerical comparison rather than retaining the ambiguous shorthand. |
| M-128 | 19.12 | Highlight | has more than twice the alienation | superseded | Diagnostics — removed results narrative | Removed the unsupported ratio interpretation. |
| M-129 | 19.13 | Highlight | a much lower PAM ARI. | resolved | Diagnostics — clustering comparison | The new text defines ARI as agreement between partitions and explicitly states that it does not establish preference. |
| M-130 | 19.14 | Highlight | This | superseded | Diagnostics — removed results narrative | Removed the vague pronoun with the containing narrative. |
| M-131 | 20.1 | Highlight | distance, and so the same gap from the Gower | superseded | Diagnostics — removed results narrative | Removed the unclear comparison with the containing narrative. |
| M-132 | 20.2 | Highlight | Taken together, the diagnostics indicate how much of an analysis rests on the choice… | resolved | Diagnostics — synthesis | Replaced the strong conclusion with a cautious statement that usefulness depends on intended use and that the diagnostics do not alone choose a distance. |
| M-133 | 20.3 | Highlight | Distance-based learning pipelines | resolved | Pipelines — opening | Added a substantive introduction explaining why data-adaptive distances must be fitted on fitting data, named the unsupervised and supervised settings, and distinguished the outer training/test split from the analysis/assessment splits used in resampling. |
| M-134 | 20.4 | Highlight | Refitting the distance within resamples | resolved | Pipelines — organization | Section 6.1 now works through direct `mdist()`/`nearest_neighbor_dist()` use and the equivalent `step_mdist()` workflow. Retained WDI clustering and classification; removed the data-leakage experiment at the author's request. |
| M-135 | 20.5 | Highlight | recipe. | resolved | Pipelines — workflow introduction | Defines a `tidymodels` recipe before introducing `step_mdist()`. |
| M-136 | 20.6 | Highlight | The fitted step stores the training data and preprocessing parameters, so the distance… | resolved | Pipelines — workflow introduction | Condensed the repeated explanation and removed the unclear “pipeline-level counterpart” sentence. |
| M-137 | 20.7 | Highlight | Its | resolved | Pipelines — workflow representations | Names `step_mdist()` explicitly when introducing its `output` argument. |
| M-138 | 20.8 | Highlight | required by the downstream task: for clustering and "pai rwise" for prediction.… | resolved | Pipelines — workflow representations | Distinguishes square training distances from rectangular test-to-training distances and explains row/column alignment. Retained the clustering application and its `output = "pairwise"` representation. |
| M-139 | 20.9 | Highlight | whereas nearest-neighbour prediction | resolved | Pipelines — workflow representations | Introduces supervised nearest-neighbour classification before explaining its required representation and later provides a dedicated application subsection. |
| M-140 | 21.1 | Highlight | a fixed snapshot | needs discussion | Pipelines — WDI data | The phrase “fixed snapshot” remains and the annotation contains no written explanation; confirm whether Michel intended it to be removed or clarified. |

## Verification notes

### 2026-08-31 — Abstract and partial introduction

- Reconciled `M-001`–`M-005` and `M-007`–`M-028`; `M-006` remains open because it concerns the paper’s overall organization.
- Follow-up: completed the abstract and introduction copyedits, including “which constructs,” “distributions,” “integrate … into,” the clustering/classification sentence, doubled spaces, and “mixed-variable distance.”
- `M-009`, `M-019`, `M-020`, `M-022`, `M-025`, and `M-027` are explicitly parked for discussion.
- Rendered `article.qmd` successfully to a 33-page PDF. Visual inspection of pages 1–3 found no clipping, overlap, broken references, or other layout defects.

### 2026-09-01 — Introduction, software review, and framework revisions

- Reconciled `M-006`, `M-029`–`M-078`, `M-080`, and `M-081`; `M-079` remains open because the figure-reference issue was not changed.
- The manuscript now has a dedicated `Other software` section, a revised package-summary transition, explicit training-to-test resampling language, consolidated additivity/commensurability headings, and a whitening/Mahalanobis footnote.
- The resampling paragraph after `kdml::dkss()` should explicitly name `manydist` or be moved to the package-summary paragraph; as written, it appears to describe DKSS.
- Follow-up: corrected “seamless,” the package-implementation sentence, “distance computations,” “the package’s main function,” the punctuation after “For numerical data,” and the comma splice in the blue awareness paragraph.
- `git diff --check` still reports trailing whitespace in the paragraph marked `TO BE REMOVED` and after the whitening footnote; these lines are part of unresolved review material.
- Review markers remain intentionally visible for the awareness paragraph, constrained weights, and the association-aware subsection.
- Follow-up: `M-055` is closed after the revised paragraph explicitly names `manydist`, separates fitting from application, and states the leakage consequence. The shorter resampling statement after the mixed-software table now repeats the same point and should be consolidated with the detailed paragraph.
- Technical follow-up for `M-075`/`M-081`: `manydist/R/ndist.R` uses `step_normalize()` followed by `step_pca()` and then divides each component-wise distance by its empirical mean. The manuscript currently writes the distinct whitening transformation $\mathbf{X}\mathbf{V}\bm{\Lambda}^{-1/2}$. Preserve the Mahalanobis equivalence as a definition of whitening, but do not imply that the implemented commensurable Manhattan construction is itself Mahalanobis distance.
- `M-079` is now assessed: the figure label exists, but no `@fig-independence-association` reference appears in the prose.
- `M-082`–`M-085` are now assessed and parked for discussion. A balanced two-factor test confirmed that exact categorical independence produces zero total-variation category dissimilarities and `NaN` commensurable distances because the component means are zero; the implementation and corresponding manuscript statement need an explicit zero-contribution or fallback rule.

### 2026-09-03 — Framework reordering and render repair

- `M-082` is resolved: the numerical construction and its common transformations now precede the association-aware discussion.
- Replaced the block-level `\new{...}` wrapper around the moved equations and list with a scoped LaTeX colour group. This preserves the blue review markup while allowing Quarto to process equation identifiers and cross-references.
- Rendered the complete 34-page manuscript successfully and visually checked pages 5–10; the moved blue block, equations, references, page breaks, and Figure 1 render correctly.

### 2026-09-08 — Distance construction through learning pipelines

- Reconciled `M-086`–`M-140`; all 140 annotations have now been assessed and documented in the response log.
- In this batch, 42 comments are resolved and 8 are superseded by the rewritten material. Five remain for discussion: `M-088`, `M-103`, `M-115`, `M-117`, and `M-140`.
- Rendered the complete 35-page manuscript successfully and visually checked pages 11–32. The revised sections, code blocks, tables, plots, and section transitions have no clipping, overlap, or missing cross-references.
- Final copy/layout fixes identified in the rendered PDF: change the Table 3 caption from “clustering function” to `mdist()`; remove the manually written “Figure” before the references to Figures 2, 3, 4, and 6; replace “subsetted” with “subset”; and change the `dkss` description from kernel product to kernel summation similarity.
- Table 4 currently breaks across pages 13–14 with only the `u_mix` row on the second page. Consider tightening or repositioning it during the final layout pass.
- Terminology follow-up: the pipeline section now reserves *training/test* for the initial split and final evaluation, and uses *analysis/assessment* for the fitting and held-out portions of each resample. “Subsetted” was corrected to “subset” in the same pass. The resulting 35-page PDF compiled successfully, and pages 21–31 were visually checked without finding new layout defects.

### 2026-09-08 — Section 3 formula audit and block-level proposal

- Replaced the numerical part of the association-aware subsection with the proposed block-level construction and marked the complete passage in purple. The text explicitly states that this is a proposal and does not yet describe the current package implementation.
- Corrected the sample-correlation normalization to $1/(I-1)$; defined the unscaled principal-coordinate Manhattan distance, its mean over distinct ordered pairs, and the factor that makes the complete numerical block have empirical mean $Q_n$.
- Added the normal-theory component means, which are proportional to $\sqrt{\lambda_h}$; clarified that the construction is block- rather than component-level commensurability; and documented the consequences of retaining $\mathcal{D}<Q_n$ components, tied eigenvalues, and omitting whitening.
- Updated Figure 1 and its interpretation to show the proposed block-scaled principal coordinates, explain why the point clouds differ principally by rotation and common scaling, and display the unequal PC contributions explicitly in a fourth panel.
- Corrected the conditional-distribution notation in the categorical subsection to $\mathbf{R}^{k'\mid k}$ and $\mathbf{R}^{y\mid k}$, stated the observed-category condition, and retained the unresolved zero-mean/fallback issue explicitly.
- Implementation follow-up remains: the package currently commensurates principal components separately, uses means that include diagonal zeros, and in some new-to-training paths estimates scale factors from the rectangular distance matrix. The implementation and affected results must be updated only after the proposal is agreed.
- Rendered the complete 35-page manuscript successfully and visually checked the revised Section 3 pages. The coloured text, equations, Figure 1, and transition into Section 4 have no clipping, overlap, or broken layout.

### 2026-09-08 — Whitened block-scaling trial

- Replaced the variance-preserving PCA trial with a whitened alternative at the author's request. PCA rotation decorrelates the numerical coordinates; division by $\sqrt{\lambda_h}$ additionally gives them unit variance; a single subsequent factor scales their complete Manhattan distance to mean $Q_n$.
- Under joint normality, each whitened component has expected absolute pairwise difference $2/\sqrt{\pi}$ and, after block scaling, expected contribution $Q_n/\mathcal{D}$. Outside normality, their empirical mean absolute contributions need not be exactly equal.
- Replaced $K$ by $\mathcal{D}$ for the number of retained components, reserving $K$ for the number of clusters in later sections.
- Revised Figure 1 makes the direction-specific rescaling visible through the approximately circular whitened configuration. After reviewing a four-panel trial, the contribution bar chart was removed and the concise three-panel layout restored.
- The methodological decision remains open. Whitening deliberately amplifies low-variance directions; the common block factor controls only the total numerical weight and does not undo that amplification.
- Condensed the surrounding explanation after the trial, retaining the definition, block balance, Mahalanobis relationship, and dimensionality choice.
- The author shortened the passage further by removing the rendered normal-theory and singularity commentary; the defining equations and principal interpretation remain intact.
- Rendered the complete manuscript successfully and visually checked the revised Section 3 pages. The equations, three-panel figure, caption, and page transitions have no clipping or overlap.

### 2026-10-07 — Learning workflow revision

- Rewrote Section 6.1 to begin with a five-neighbour penguin classifier using the training and test-to-training matrices returned by `mdist()`, fitted directly through `nearest_neighbor_dist()` and `parsnip::fit_xy()`.
- Added the equivalent complete `step_mdist()` recipe/workflow, including fitting and prediction on the original predictors. Both routes produce identical predictions on the 84 test observations; the distance columns are explicitly aligned with the 249 training outcomes.
- Removed the commented data-leakage experiment and its stale table reference in the conclusion. Retained the complete WDI clustering application (Section 6.2) and supervised income classification (Section 6.3).
- Moved WDI classification preparation and resampling into its own subsection. Updated the results narrative and tuning-figure caption to agree with the freshly executed results, and kept the confusion table and caption together.
- Updated responses to `M-134` and `M-138` without changing their resolved status. Rendered all examples successfully into a 40-page PDF and visually checked pages 26–37; there are no unresolved cross-references, clipped text, or overlapping elements in the revised material.

### 2026-10-08 — Default pairwise comparison palette

- Changed the package-level `autoplot.MDistBenchmark()` fill gradient to the logo colours: teal `#2A9D8F` for lower values and coral `#E76F51` for higher values. This applies to MAD, relative distance, MDS congruence, alienation, and ARI, including faceted clustering comparisons.
- Retained black cell labels for readability and the ability to replace the fill scale through normal ggplot additions. Updated package help and release notes; the benchmark test file passes, including palette checks for every supported metric family.
- Installed the updated package in the local R library and rendered the paper successfully. Visually checked Figures 5 and 6 on pages 25 and 30: both use the new default gradient without article-specific palette overrides, with legible labels and no clipping or overlap. No Michel-comment statuses changed.

### 2026-10-08 — Pairwise palette refinement

- At the author's request, replaced teal with the Muvisu slides' blue and set the final gradient direction to coral `#E76F51` for lower values and blue `#008CFF` for higher values.
- Changed tile labels to bold white text across all pairwise benchmark metrics. Updated help, release notes, and regression checks for the gradient endpoints and label style; the benchmark test file passes.
- Reinstalled the package and rendered the paper successfully. Visually checked Figures 5 and 6 on pages 25 and 30: the requested gradient direction and white labels render correctly, without clipping or overlap. No Michel-comment statuses changed.

### 2026-10-08 — Fixed ARI colour scale and blank diagonal

- Fixed the package's ARI heatmap colour limits at 0 and 1, including the method-specific ARI aliases and faceted plots. Colours are now comparable across observed ranges. Negative ARIs remain numerically labelled and use the low-end colour rather than disappearing.
- Removed diagonal self-comparison tiles and labels from all pairwise benchmark heatmaps, retaining every method on both axes. Other metrics retain their data-dependent colour ranges.
- Added regression checks for fixed ARI limits, consistent colours across observed ranges, negative-value handling, blank diagonals, and retained axes. Updated package help, release notes, and the Figure 6 caption; the benchmark test file passes.
- Reinstalled the updated package and rendered the 40-page paper successfully. Visually checked Figures 5 and 6 on pages 25 and 30: diagonals are blank and Figure 6's legend spans 0 to 1, with readable white labels and no clipping or overlap. No cross-references are unresolved and no Michel-comment statuses changed.
- Final font refinement: changed white tile labels from bold to regular weight (`fontface = "plain"`) at the author's request. Updated package help, release notes, and regression expectations; tests pass. Reinstalled the package, rendered the paper, and visually verified the regular labels in Figures 5 and 6.

### 2026-10-08 — Benchmark summary interface

- Kept `benchmark_mdist()` as the full benchmark object and `print()` as the run overview. `summary()` now displays and invisibly returns the complete pairwise-results tibble; removed `benchmark_comparisons()` and migrated the paper, replication script, and package vignettes.
- M-117 remains marked “needs discussion”: its original highlight has no written explanation.
- Verification: all four package test files passed; the updated package was installed locally; the 40-page JSS PDF rebuilt successfully, with no references to the removed function. The revised example and adjacent plot were visually checked on pages 24–25. Generated website pages were not changed or published.

### 2026-10-08 — Simplified direct kNN example in Section 6.1

- Removed the unnecessary training-to-training distance calculation and the distance-column preparation from the direct penguin example. It now computes only the test-to-training matrix using `mdist()` and uses `fit_knn_dist()` with `predict_knn_dist_class()`.
- Explained that Gower's ranges are estimated from training data and that prediction requires the test-to-training distances in the same column order as the training outcomes. Introduced `nearest_neighbor_dist()` in the subsequent `step_mdist()` workflow rather than in the direct example.
- Executed the exact revised example chunks: direct and workflow predictions are identical for all 84 test observations, with accuracy 1. No Michel-comment statuses changed.
- Rebuilt the 40-page manuscript successfully and visually checked Section 6.1 on pages 26–28. Added a page-break guard so the direct fitting/prediction code starts together rather than leaving its opening line on the preceding page. The rendered workflow comparison returns `TRUE`.

### 2026-10-08 — Public direct kNN interface

- Added public `knn_dist()` for direct class predictions, class probabilities, and numeric regression. It accepts either precomputed test-to-training distances with `y`, or tabular training/test data with a distance function. The `response` argument selects the training outcome by name and excludes it from both predictor inputs; test labels are ignored.
- Retained the lower-level fit/predict functions as tidymodels engine implementation and for compatibility. Fixed shared prediction edge cases for single test rows, a single class level, and empty precomputed test matrices.
- Updated Section 6.1 to use `knn_dist()` directly and demonstrate tabular input with `response = "species"`, followed by the existing recipe/workflow interface. Updated package help, the kNN vignette overview, and release notes.
- All five package test files pass. The exact manuscript chunks give identical predictions in all three interfaces for 84 test observations. Installed the updated package locally. No Michel-comment statuses changed.
- The installed help examples run successfully. Rebuilt the 40-page PDF and visually verified pages 26–28: both direct interfaces and the workflow comparison render cleanly and return `TRUE`.

### 2026-10-08 — Type-preserving LOVO plot ordering

- Changed `reorder = TRUE` in LOVO and LOVO-comparison plots to rank variables within their categorical and numerical groups, keeping categorical variables first so the blue/red background bands identify types correctly. Comparison rankings still use the mean selected metric across methods; `top_n` selection remains global.
- Updated package help and release notes. Regression tests check ordering in both metric directions, background boundaries, global top-variable selection, the no-type-information fallback, and single-method LOVO consistency. All five test files pass; a reordered mixed-type comparison plot was visually checked. No Michel-comment statuses changed.

### 2026-10-08 — Simplified specification tables and current-article review

- Removed `spec_type` from generated specifications and benchmark output; inference now uses `preset = "custom"` versus a named preset. Legacy input columns are ignored. Removed the redundant generic-custom catalogue row, retaining 482 candidates in the complete grid. Updated active source vignettes, help, and regression tests; all five test files pass and the package was installed locally.
- Updated only the manuscript's candidate-specification paragraph and two colour-markup/reference defects. Checked against the pre-edit snapshot that the author's other current article changes were preserved. The shortened 34-page paper rebuilt successfully; pages 8 and 18–19 were visually checked and no literal unresolved equation labels remain.
- Reviewed the author's shortened Sections 3–5 and recorded findings in `article-review-2026-10-08.md`. The streamlined structure is clearer, but the block-whitening description, complete preset table, MDS opt-in instructions, draft placeholders, and computational versions need attention.
- Important open implementation findings: test-batch-dependent commensurability weights, inconsistent mixed-data Gower normalization between training and new-data paths, and disagreement between the formula's distinct-pair mean and square-matrix averaging in ordinary commensurability. These were reproduced but not patched in this API task. Existing fit-and-apply claims need revalidation before submission. No Michel-comment statuses changed.

### 2026-10-08 — Training-only commensurability correction

- Fixed numerical and categorical normalization, including indicator-based methods, to use each variable's training-to-training mean before aggregation. Test observations never enter these denominators. Means can be computed from sorted numerical values or categorical frequencies and category dissimilarities without allocating a full training square solely for normalization.
- Fixed an additional test-dependent preprocessing issue: robust scaling now uses training medians and IQRs rather than test-batch summaries.
- Regression tests cover numerical, categorical, and mixed data; enlarged and reordered test batches; individual test observations; the `step_mdist()` interface; and training/new-data consistency. Preserved the existing variable-wise full-square mean convention. The distinct-pair averaging discrepancy and the separate Gower denominator issue remain open.
- On the manuscript's seeded penguin split (five neighbours, 84 test observations), training matrices are unchanged for Gower, `u_indep`, `u_mix`, `u_dep`, and `u_dep_bw`. Gower test distances are unchanged. All predictions remain unchanged except one under `u_dep` (accuracy 1 to 83/84); this holds in both predictor-only and response-aware comparisons.
- Package help and release notes updated. The manuscript source was not edited and no Michel-comment statuses changed. The earlier review's first implementation issue is marked resolved.
- All six package test files pass. Reinstalled the corrected package locally; the rendered PDF was not rebuilt in this implementation task.

### 2026-10-08 — Gower and HLeucl new-data consistency

- Corrected the Gower test-to-training denominator to count original predictors, not dummy columns. Training Gower distances and the unaveraged sum are unchanged.
- Replaced both `HLeucl` Euclidean cross-distance calls after reproducing zero distances from the previous backend on larger examples. This fixes non-commensurable and commensurable `HLeucl` and the categorical part of `hl`. Removed the unused Rfast dependency. The training representation, its coefficients, and training-distance construction are unchanged.
- Added larger-data regression tests, independent Euclidean and Gower references, self-application, single-row and enlarged-batch checks, and recipe consistency. All seven test files pass. The broader 72-specification audit has 71 complete passes; `kulczynski_s` rejects sparse profiles with a non-finite-value error. The three presets without new-data support continue to reject those calls explicitly.
- On the paper's seeded penguin split, Gower predictions remain unchanged. Corrected `hl` changes three of 84 predictions, increasing accuracy from 81/84 to 84/84. The averaging-convention issue remains open. The review records the resolved issues; no Michel-comment statuses or manuscript text changed, and the PDF was not rebuilt.
- Installed the corrected package and confirmed training/new-data agreement for Gower and `hl` in a fresh installed-package session. Independent numerical reference checks, including reduced PCA, are also retained as regression tests; all seven test files pass after this addition.

### 2026-10-16 — Downstream LOVO figure presentation

- Reformatted the author's new MDS/clustering diagnostic figure as two horizontal panels with a shared variable axis, readable variable labels and units, concise panel titles, and no redundant method legends. Preserved the metric values, variable ordering, and categorical/numerical background shading. Each metric retains its own horizontal scale starting at zero.
- Added a numbered figure reference and a caption defining the alienation coefficient comparison and the complete-linkage, three-cluster `1 - ARI` comparison. Kept the two `autoplot()` calls visible and moved publication formatting into a non-echoing figure chunk. Added a page-break guard to prevent the following specification list from splitting across pages.
- Rendered the manuscript with the current installed package and checked the figure and neighbouring pages visually. No Michel-comment statuses changed.
- At the author's request, restored variables to the horizontal axes. Shortened labels to Island, Sex, Bill length, Bill depth, Flipper length, and Body mass, using two lines for the longer names and smaller, unrotated tick labels. Removed axis flipping and axis collection, retained side-by-side panels, and corrected the caption to refer to different vertical scales. Rebuilt the 35-page PDF and visually checked the revised figure on page 16 and the following page.
- Made `patchwork::wrap_plots(a, b, nrow = 1)` visible beneath the two `autoplot()` calls, moving only the label/font/theme adjustments into a hidden styling chunk. Rebuilt the 35-page PDF and verified that the assembly command appears with the unchanged figure on page 16, with no unresolved references.
- Streamlined the across-specification LOVO subsection: removed repeated metric definitions and larger-value interpretation keys from its prose and captions. Retained the within-specification comparison point, absence of species labels, and association-aware fallback caveat. Preserved the author's latest edits, including the visible styling chunk and shortened single-LOVO caption. This wording-only revision was not rendered; no Michel-comment statuses changed.

### 2026-10-16 — Argument-filtered distance specification grids

- Removed `mode` from `all_dist_method_specs()`. `preset = NULL` returns custom combinations; preset names return only the selected named presets; `"all"` returns all named presets. Including `"custom"` in a selection also returns the component-filtered custom grid. Component filters without custom rows now give an explicit error rather than being silently ignored.
- Reduced commensurable custom grids to `std` and `pc_scores`, removing the redundant `robust` rows while retaining the previous exclusions of `none` and `range`. `mdist()` itself is unchanged. The grid contains 413 custom combinations, 10 named presets, or 423 combined rows (59 fewer than the former combined grid).
- Updated package help, release notes, source vignettes, paper examples and replication-script calls, plus compatibility calls in the slide and draft-vignette sources. Response-aware selection now uses explicit names or method metadata. Qualified the paper's affine-equivalence statement for training distances and the existing range-clipping behavior on new observations.
- All eight package test files pass, covering selection semantics, mixed selections, filters, redundant scalings, invalid inputs, and absence of `mode`. Installed the revised package locally and checked its API in a fresh session. Preserved the author's other manuscript edits; no Michel-comment statuses changed and the PDF was not rebuilt.

### 2026-10-16 — Simplified public kNN interface and reordered Section 6.1

- Removed `dist_fun` from public `knn_dist()`: non-NULL `new_data` selects tabular input and an internal `mdist()` call, with distance settings passed through `dist_args`. With `new_data = NULL`, `x` contains precomputed test-to-training distances. The lower-level tidymodels engine functions are unchanged.
- Reordered Section 6.1 to introduce tabular prediction first, externally computed test-to-training distances second, and the fitted recipe/workflow last. Retained response-column selection, training-only preprocessing, the matrix orientation and outcome-order requirements, and exact prediction comparisons. Preserved the author's other article edits.
- Updated help, examples, the kNN vignette introduction, release notes, and regression tests. Tests check automatic `mdist()` dispatch, argument forwarding, matrix predictors, outcome exclusion, validation, classification/probabilities/regression, and continued precomputed input support. All eight test files pass, and the updated package was installed locally.
- Executed the exact revised manuscript chunks and installed help examples: all three interfaces agree for 84 test penguins (accuracy 1). No Michel-comment statuses changed.
- Rebuilt the 35-page PDF and visually checked Section 6.1 and its transition on pages 21–24. Both prediction comparisons print `TRUE`; there are no unresolved references or `dist_fun` mentions in the rendered manuscript. Added a page-break guard before the workflow introduction.

### 2026-10-16 — Phase-labelled boxes in Section 6.3

- Following the author's clarification, restored Section 6.1's fixed-five-neighbour penguin workflow and equivalence check. Removed the interim penguin cross-validation example and its box; tabular, precomputed, and tidymodels predictions again agree for all 84 test penguins.
- Applied the box treatment to the existing WDI pipeline in Section 6.3 without changing its analysis. The cross-validation box labels Preprocess, Specify, Assemble, and Tune, in that order. A second box labels Select, Finalize, and Evaluate; the existing `last_fit()` call continues to combine final fitting, prediction, and test scoring. Retained the intervening tuning comparisons and figures.
- Rebuilt the 35-page PDF. Visually checked the restored workflow on page 23 and the complete boxes on pages 28 and 30. All phase labels stay with their code; there are no unresolved references. WDI still selects Unbiased mixed with nine neighbours (test balanced accuracy 0.800, accuracy 0.717). No package behavior or Michel-comment statuses changed; other author edits are preserved.

### 2026-10-16 — Right-aligned pipeline phase labels

- Moved the phase names in both Section 6.3 boxes from code comments to a dedicated, right-aligned grey label column. Labels remain attached to their corresponding code; analysis and results are unchanged.
- Rebuilt the 35-page PDF and visually checked pages 28 and 30: labels align with their phases, code stays readable, and neither box splits across pages. No Michel-comment statuses changed.

### 2026-10-16 — Upper-triangular benchmark summaries

- `summary.MDistBenchmark()` now displays a labelled upper-triangular table for each available measure, leaving the diagonal and lower triangle blank. `metric` selects one or more measures; `"ari"` selects all available clustering ARIs. All measures are shown by default, with configurable display rounding through `digits`.
- Preserved the complete, unrounded, invisible tibble return value for existing analysis code. The summary uses stored diagnostics without recomputing distances. Added coverage for measure selection, omitted cells, missing values, failed specifications, validation, and unchanged return values. All eight test files pass; installed the revised package and verified it in a fresh session.
- Updated package help, the benchmarking vignette, release notes, and the paper's summary-method description. Rebuilt the 36-page PDF: the five tables appear together on page 20. No Michel-comment statuses changed.

### 2026-10-16 — Refreshed pkgdown website

- Rebuilt the local website in `manydist/docs` from the current package documentation, executing all seven articles and refreshing reference pages, figures, changelog, search index, sitemap, and Markdown mirrors.
- Removed the two obsolete generated `benchmark_comparisons` reference files; their previous versions remain recoverable through Git. Verified the new benchmark summary reference and updated benchmarking article in a browser. The site build and its final checks completed successfully.
- No publication, Git commit/push, package-version change, or source archive build was performed. The existing GitHub Pages workflow deploys `manydist/docs` on a push to `main`. No Michel-comment statuses changed.

### 2026-10-26 — R2-004: mixed-data clustrd function name

- Addressed Carlo's annotation R2-004 (annotated PDF p. 5): changed `cluspca` to `cluspcamix` in both related-software table data files. The prose in `article.qmd` already uses `clustrd::cluspcamix()`.
- Source correction complete; the rendered PDF has not yet been rebuilt. Other second-round annotations remain unassessed.

### 2026-10-26 — Explicit block_comm argument (related to R2-005)

- At the author's request, added `block_comm = FALSE` to `mdist()` and `step_mdist()`. For custom `method_num = "pc_scores"`, `commensurable = TRUE`, setting it to `TRUE` exposes the existing whitened-PC Manhattan numerical-block treatment outside the `u_dep_bw` preset. Categorical methods remain independently selectable and individually commensurated.
- `u_dep_bw` now resolves to these same explicit options, without changing its distances. Custom benchmark rows may carry an optional `block_comm` column; the default grids and existing componentwise calculations are unchanged. Preserved the existing distinct-training-pair convention for the numerical block; the previously noted difference from the variable-wise averaging convention was not changed.
- Updated package help, the presets vignette, and release notes. All eight test files pass without warnings; tests cover preset/manual equivalence, retained components, fixed training-only operators and weights, categorical contributions, invalid settings, recipe use, and benchmark forwarding. Installed the revised package locally.
- Manuscript wording for Carlo R2-005 remains pending the author's revision and review. No manuscript text, PDF, website, or source archive was rebuilt in this step.

### 2026-10-26 — R2-005: identify groupwise commensurability in the presets section

- Addressed at the author's requested location: added `u_dep_bw` to Table 4 and explained its whitened-PC Manhattan numerical-block scaling immediately below the table in Section 4.3. The paragraph gives the equivalent custom arguments, including `block_comm = TRUE`, and distinguishes the default componentwise option. Section 3 remains free of these interface details and was left unchanged.
- The table marks numerical commensurability as "blockwise" rather than implying that individual PC contributions are all equalized. Categorical TVD contributions remain individually commensurated. Added a page-break guard to keep the following example together.
- Rebuilt the manuscript PDF and checked the table and accompanying text on pages 12-13. The earlier `cluspcamix()` correction is also present in the rebuilt Table 2. Fixed a missing space before the introduction's `@sec-pipelines` reference, without changing its wording. No other second-round comments were marked addressed by this step.
- Subsequent author wording preference: Table 4 now uses "principal-component scaling" for both `u_dep` and `u_dep_bw`, with "blockwise" retained in the latter's unbiased column. The paragraph below still explains whitening explicitly; no mathematical definition or package behavior changed. This final label adjustment is source-only, pending the next PDF render.

### 2026-10-26 — Render repair: function-name underscore

- Fixed an unescaped underscore in the new Gower comparison sentence: `\pkg{gower::gower_dist()}` is now `\pkg{gower::gower\_dist()}`. This caused the reported LaTeX `Missing $ inserted` error. Other underscored names inside JSS `\code{}` macros do not need this repair.
- Rebuilt the 36-page PDF successfully and visually checked the corrected passage on page 11. The preceding Table 4 label adjustment is now included in the PDF as well. Preserved the author's other ongoing revisions; no additional reviewer comments were assessed or marked addressed.

### 2026-10-26 — Use none as the commensurable numerical default

- At the author's request, `mdist()` now resolves its default `method_num = NULL` to `"none"` with `commensurable = TRUE`, and to `"std"` otherwise. Explicit numerical methods are preserved. `u_indep` and `u_mix` use `"none"`; their redundant standard-deviation preprocessing is removed without changing the mathematical distances. PCA presets and the standard scaling in `euclidean`/`hl` are preserved. Recipe preset resolution is consistent.
- Commensurable custom grids now retain `"none"` and `"pc_scores"` instead of `"std"` and `"pc_scores"`; there are still 413 custom specifications. Updated package help, release notes, and the relevant source vignettes. All eight test files pass without warnings; installed the updated package locally.
- Equivalence is qualified: range scaling clips out-of-range new observations and was not silently replaced. Variable-wise and blockwise averaging conventions are unchanged.
- The manuscript is left for the author's revisions. Follow-up wording needed: the main-argument default, descriptions of `u_indep`/`u_mix`, their Table 4 numerical-preprocessing entries, and the specification-grid representative. No PDF, website, or source archive was rebuilt for this package-only change; no additional reviewer annotations were marked addressed.

### 2026-10-26 — Green annotation progress copy

- Compared the saved manuscript source with the second-round annotations and created `article_cc_mvdv_progress.pdf`, leaving `article_cc_mvdv.pdf` unchanged. Green marks clearly addressed annotations; original colours are retained for partial or pending ones. The annotated PDF's original manuscript text and page numbers are not changed.
- Marked 18 annotations addressed: R2-003, 004, 005, 007, 012, 013, 016, 017, 019, 021, 029, 030, 031, 032, 033, 035, 036, and 050. R2-013 records removal of the flagged Gower comparison chunk; the separate returned-object explanation in R2-014 remains open.
- Five partially addressed annotations retain their original colours: R2-001, 044, 045, 061, and 074. Other annotations remain pending. In particular, hiding plotting-formatting code is not treated as completing the separate request to change package defaults.
- Detailed evidence and partial-case explanations are in `coauthor-review-progress-2026-10-26.md`; `coauthor-review-status.json` records every annotation ID, status, rationale, and the manuscript/source-PDF hashes for this pass.
- Verified that all 36 pages, 99 annotation records, reviewer identities, comment bodies, positions, replies, and unchanged annotation appearances are preserved. Updated both annotation colour metadata and visible appearance streams; no annotations were flattened or deleted. Visually checked mixed completed/pending annotations on pages 11 and 14. The manuscript and package were not edited in this step.

### 2026-10-26 — Removed visible code counts as addressed

- At the author's clarification, marked R2-045 green: the lengthy Figure 2 formatting code is removed from the visible manuscript, which satisfies its editorial deletion request even though the helper chunk remains hidden in the source. Physical deletion is not required. The related broader package-default discussion in R2-044 remains partial.
- The progress copy and status/evidence files now record 19 addressed annotations and 80 retaining their original colours. All 99 annotation records and all 36 pages are preserved. No manuscript or package edits were made.

### 2026-10-27 — Abstract comment confirmed addressed

- The author confirms that Carlo's abstract comment R2-001 is addressed. Recorded that status in `coauthor-review-status.json`, with a pending colour update so it will turn green in the next progress PDF revision.
- Did not regenerate or recolour the PDF now: it still contains 19 green annotations. The separate leakage-demonstration annotation R2-074 remains unchanged.

### 2026-10-27 — Light blue for replies without manuscript changes

- Agreed on a third colour: light blue means replied to without changing the manuscript. Green continues to indicate changes made in response to a comment; partial/pending comments retain their original colours.
- The author identifies R2-006 (Michel, annotated PDF p. 9, start of Data preparation, prepared penguins-data suggestion) as the first reply-only item. Recorded `replied_no_change` and queued its light-blue colour for the next progress-copy update. The reply text itself has not been supplied, so no substantive answer was invented.
- PDF unchanged for now. Its next update should include R2-001 in green and R2-006 in light blue.

### 2026-10-27 — R2-014: explain the mdist return object before other specifications

- Added a visible `print(d_gower)` chunk and explanatory prose before "Other distance specifications". The text distinguishes the overall `MDist` object, its printed construction settings, and the `dist`-compatible `d_gower$distance` component; `as.matrix(d_gower$distance)` gives the full square matrix.
- Executed the exact current training split and distance call: 249 observations, four numerical and two categorical variables, range scaling, matching, and `commensurable = FALSE`. Verified the object/component classes and 249-by-249 matrix dimensions.
- R2-014 is addressed in the saved source and queued for green. Did not regenerate the manuscript or progress PDFs: the author's preceding paragraph currently contains a malformed/unclosed footnote, which was left untouched. No other manuscript wording was changed.

### 2026-10-27 — Package print method: relevant PCA fields only

- Updated the actual `MDist` R6 print method in `manydist/R/mdist_class.R`: principal-component counts and inertia thresholds are omitted unless `method_num = "pc_scores"`. A `NULL` inertia threshold is omitted even for PC scores and when fields are explicitly selected with `show`.
- Added print regression tests covering non-PC methods, component counts, non-NULL/NULL thresholds, explicit field selection, and the existing blockwise-PC count/scale display. All nine test files pass without warnings. Updated release notes and installed the package locally.
- This is a package-level display change, not a manuscript-specific workaround. Distances, stored parameters, manuscript source, and annotation colour states are unchanged by this step.

### 2026-10-27 — R2-015: replace the Gower example with the actual default

- At the author's explicit request, replaced the Gower construction example with `d_default`: first the explicit `none`/`tvd`/logical `TRUE` settings, then `mdist(penguin_train[, -1])`, followed by `print(d_default)`. Retained and adapted the returned-object explanation for R2-014, including `$distance` and matrix conversion.
- Updated the local default description, Table 3 effective numerical default, Table 4's `u_indep`/`u_mix` preprocessing, and the equivalent `u_mix` explanation. The presets section retains the averaged-Gower definition without referring back to the removed example. Removed the obsolete inactive Gower comparison block. Retained the author's name-based-selection footnote using native Quarto footnote syntax.
- Executed the manuscript's exact data preparation and split: the explicit default, short call, and `u_mix` distance objects contain identical distances. Print output contains the relevant `none`, `tvd`, and `TRUE` settings only. Rebuilt the 36-page PDF successfully and visually checked pages 10-12; no unresolved references were detected.
- R2-015 is addressed and queued for green; R2-014 remains queued with its updated object name. The progress PDF itself was not recoloured in this step. The later grid paragraph's old `std` wording is left for the author's review under R2-061.

### 2026-10-27 — Restore the concise Gower sum-versus-average explanation

- At the author's clarification, retained the default construction/print example first, and added a second assignment-only `mdist()` call with `range`, `matching`, and `commensurable = FALSE`, naming its result `d_gower_sum`. No Gower print or equality-check output was added to the manuscript.
- Restored the useful distinction: the component-based call sums contributions, while conventional Gower implementations and the `gower` preset average them. Qualified division by the number of predictors to the complete, equally weighted data used in the example.
- Verified numerically that dividing the sum by six predictors matches `cluster::daisy(metric = "gower")` and the `gower` preset. Rebuilt the 36-page manuscript PDF and visually checked pages 11-12. Updated R2-012's evidence; no annotation colours were changed in this step.

### 2026-10-27 — Illustrate summary after print for d_default

- Added a visible `summary(d_default)` example after the print explanation. Introduced descriptive statistics and basic checks, and stated that statistics for this `dist` result use all distinct pairs while diagonal/symmetry checks use a small preview block and the triangle check samples triples within it. No claim of exhaustive metric verification is made.
- The summary's sampled check is run with a fixed seed in hidden setup, restoring the preceding random-number state afterwards so later stochastic analyses are unchanged. Executed the example and verified RNG-state restoration; the package summary function itself is unchanged.
- Used a local smaller monospaced display and a page-break guard to keep the output together and prevent its long concluding line from overrunning the margin. No progress-copy colour states were changed by this addition.
- Rebuilt the 37-page manuscript successfully and visually verified the complete summary on page 12 and the following presets subsection on page 13. No unresolved references were detected. The existing distinction between variable-wise training-square means and distinct-pair summary statistics is unchanged.

### 2026-10-27 — Apply queued colours and review the latest revisions

- Updated the existing progress PDF, rather than rebuilding from the pristine original, so the author's manually appended answer to R2-006 is preserved. Saved the previous progress copy in `review-history/article_cc_mvdv_progress_before-2026-10-27-8d5be1a2.pdf`.
- Applied the queued green colours for R2-001, R2-014, and R2-015, and the queued light blue for R2-006. Also marked R2-008, R2-011, R2-020, and R2-024 green based on the latest predictor-selection wording/code, removal of redundant print output, and explicit commensurability-weight terminology.
- R2-022 and R2-025 are partial: the association-aware custom training example has been revised, but the response-warning question and the complete train/test illustration are not resolved. The training example uses robust/FALSE and the new-data example uses u_mix (none/TRUE). No distance settings were changed on the author's behalf.
- At the author's explicit clarification, corrected the `u_mix` predictor selection from `penguin_train[, 1]` to `penguin_train[, -1]`. This is the only manuscript edit in this colour-update pass. The manuscript PDF was not regenerated.
- Current progress-copy totals: 26 green, one light blue, and 72 original-colour annotations (five partial and 67 pending). All 99 annotations and all 36 original pages are preserved, including comment bodies, rich text, authors, timestamps, reply links, and unchanged annotation appearances. The original annotated PDF hash is unchanged. Visually checked pages 1, 9, and 13; all queued colour updates are now applied.
- Refreshed `coauthor-review-status.json` and `coauthor-review-progress-2026-10-26.md` with the current evidence, the actual R2-006 answer, and remaining consistency issues.

### 2026-10-27 — Align the train/test explanation with the non-commensurable example

- Verified the author's correction: both calls use `method_num = "robust"`, `method_cat = "tvd"`, and `commensurable = FALSE`, with the test response excluded.
- At the author's request, changed the surrounding prose to refer to training-fitted categorical dissimilarities and numerical scaling/preprocessing, rather than estimated commensurability weights. Explicitly states that no such weights are estimated in this example.
- Updated R2-024's evidence and removed the obsolete mismatch warning from the current progress notes. R2-025 remains partial only for its separate unsupervised-new-data example and matrix-dimension requests. No annotation colours or PDF files were changed; the wording is saved in the manuscript source for the next render.

### 2026-10-29 — Keep library(manydist) in its current location

- At the author's explicit request, marked Michel's R2-009 (original PDF page 11) light blue, recording the decision to keep `library(manydist)` at its current location. No manuscript change was made in this update.
- Updated the existing progress PDF while preserving every other annotation, comment body, reply relationship, and all page-content streams. The original annotated PDF is unchanged. Saved the previous progress copy in `review-history/article_cc_mvdv_progress_before-2026-10-29-83a68a29.pdf`.
- Current totals: 26 green, two light blue, and 71 original-colour annotations (five partial and 66 pending).

### 2026-10-29 — Retain gudmm naming in Table 4

- At the author's explicit request, marked Carlo's R2-018 (original PDF page 12) light blue. The author wishes to retain the Table 4 naming because this is how its authors call it. No table, bibliography, or other manuscript changes were made, and no independent terminology check is implied.
- Preserved all other annotations, comment text, replies, and all 36 page-content streams. Saved the preceding progress copy in `review-history/article_cc_mvdv_progress_before-2026-10-29-54a0fc14.pdf`; the original annotated PDF remains unchanged.
- Current totals: 26 green, three light blue, and 70 original-colour annotations (five partial and 65 pending).

### 2026-10-29 — Author confirms Section 4.4 comments addressed

- At the author's explicit confirmation, marked all six Section 4.4 annotations R2-021 through R2-026 green. R2-021 and R2-024 were already green; R2-022, R2-023, R2-025, and R2-026 are newly green. R2-027 belongs to Section 5 and was not changed.
- Closed the earlier partial statuses of R2-022 and R2-025 by author confirmation of the current treatment. This colour update does not claim a new package warning/error fix, a newly added unsupervised example, or an additional manuscript edit.
- Updated the existing progress copy, preserving all comments and replies, including additions since the previous saved hash. All 36 original page-content streams and all other annotation colours/appearances are unchanged. Saved `review-history/article_cc_mvdv_progress_before-2026-10-29-f472eb33.pdf` before editing.
- Current totals: 30 green, three light blue, and 66 original-colour annotations (three partial and 63 pending). No package changes or manuscript rendering were performed.

### 2026-10-29 — Sections 5 and 5.1, with three page-19 exceptions

- At the author's confirmation, marked R2-027 through R2-050 green (24 annotations, 15 newly recoloured). R2-053, R2-054, and R2-055 are the three closing Section 5.1 comments on original page 19 and remain open with unchanged colours. R2-051, R2-052, and R2-056 onwards belong to Section 5.2 and were not changed.
- Closed R2-044's earlier partial status by author acceptance of the current presentation. No new plotting-default or mathematical implementation changes are implied.
- At the author's additional request, replaced the spectral-defaults placeholder in article.qmd: Gaussian affinity; spectral_sigma = NULL selects the median distinct-pair dissimilarity separately for each full/reduced distance matrix; spectral_nstart = 50. Checked these settings against the implementation and a small executed example. No manuscript PDF rendering was performed.
- Preserved all page-content streams, annotation texts, colours outside this selection, and replies. Saved the preceding progress copy in `review-history/article_cc_mvdv_progress_before-2026-10-29-12b64f36.pdf`.
- Current totals: 45 green, three light blue, and 51 original-colour annotations (two partial and 49 pending).

### 2026-10-29 — Add the adjusted Rand index reference

- Added Hubert and Arabie (1985), "Comparing Partitions", Journal of Classification, 2(1), 193--218, DOI 10.1007/BF01908075, to `manydist_refs.bib`. Verified the bibliographic details against the publisher's record.
- Cited it at the first ARI introduction in Section 5.1 and removed the later `ARI; reference` placeholder, correcting capitalization to "Rand". No annotation colours were changed; the manuscript PDF was not rebuilt.

### 2026-10-29 — Address the three closing Section 5.1 comments

- Added the author-approved discussion at the end of Section 5.1: default/reordered plot axes (R2-053), the unsupervised TVD fallback illustrated with u_mix (R2-054), and the purpose of comparing LOVO profiles across distances (R2-055).
- Removed `reorder = TRUE` from the PAM comparison plot so both comparison figures use the same default ordering. Executed the two plot calls on the penguins comparison and verified identical variable levels. The preceding diagnostic check confirmed that the TVD warning is triggered with one categorical predictor and no response, not simply by starting with two categorical predictors.
- Marked R2-053 through R2-055 green in the existing progress PDF. Preserved all 99 review annotations, their contents/replies, all other colours/appearances, and all 36 page-content streams. Saved the preceding copy in `review-history/article_cc_mvdv_progress_before-2026-10-29-262872a6.pdf`; the pristine original is unchanged.
- Current totals: 48 green, three light blue, and 48 original-colour annotations (two partial and 46 pending). No package changes or manuscript PDF rendering were performed.

### 2026-10-29 — Reusable method lists and clearer Section 5.2 inputs

- Added the author-approved `methods` argument to `all_dist_method_specs()`, appended to preserve positional compatibility. Each named list entry becomes one row, in order, with its name as the display label. Custom omissions follow mdist defaults; optional block_comm is retained. No explicit candidates are expanded or deduplicated. Invalid names, vector-valued settings, unsupported options, ignored preset/component overrides, and mixed list/grid requests are rejected explicitly.
- Preserved all existing grid selection semantics and the 413-row default grid. Updated function and benchmark documentation, NEWS, and the source benchmarking vignette. Added validation, backward-compatibility, default-resolution, block-scaling, label-preservation, direct-distance equivalence, and LOVO-list reuse tests. All nine test files passed without warnings; edited package files passed the whitespace check.
- Reorganized the Section 5.2 opening to introduce the benchmark and one-row-per-candidate input, explain the required and optional columns, reuse the four LOVO variants, retain the author's three-preset selection as an alternative, explain the 413 combinations, show direct tibble construction in a footnote, and define successful computation without implying substantive quality. Updated the benchmark figure to four candidates.
- Displayed only metric = 'ari_pam' in summary while explaining that omitting metric shows all measures and the invisible return contains all diagnostics. R2-067 remains partial for the separate empty-final-row request.
- Recorded R2-056 through R2-063 as addressed, with pdf_colour_update_pending = true. The annotation PDF was not modified. Its 48 green and three blue colours are unchanged; the 48 original-colour annotations now include eight completed/queued comments, two partial, and 38 pending.
- Rebuilt the 37-page manuscript using an isolated temporary installation of the updated package. Verified the new list interface and ARI output in the PDF, no unresolved-reference markers, and visual layout of the revised pages. The regular R library, tarball, and pkgdown website were not updated; the package must be reinstalled before rendering with the regular library.

### 2026-10-29 — Make benchmark MDS optional, consistently with LOVO

- At the author's request, appended `mds = FALSE` to `benchmark_mdist()` without changing existing argument positions. Previously MDS was always fitted. With the new default, neither MDS configurations nor congruence/alienation comparisons are computed, and those columns are omitted even for empty pairwise results. With `mds = TRUE`, the previous calculations are available and `dims` defaults to two.
- Validate `mds` as a single logical value. Validate dimensions only when MDS is enabled; explicitly supplying dimensions while MDS is disabled gives the same warning as LOVO. Printing reports whether MDS was requested; summary and autoplot explain how to enable unavailable MDS metrics.
- Tests verify no MDS/congruence calls occur with MDS disabled, distance and PAM diagnostics are unchanged between on/off modes, empty outputs have the correct columns, invalid flags/dimensions are handled, and unavailable metrics fail clearly. All nine test files passed without warnings; an isolated installed-package smoke test also passed.
- Updated help, NEWS, benchmarking and general vignettes, and Section 5.2. The paper's worked benchmark explicitly sets `mds = TRUE`; the WDI clustering-only benchmark leaves it disabled. Rebuilt and visually checked the relevant pages of the 37-page manuscript with a temporary installation, with no unresolved-reference markers.
- The regular R library, tarball, website, and annotated progress PDF were not changed. Existing eight queued colour updates remain queued; no comment statuses were changed by this additional author-requested feature.
- Final layout check: increased the local page-space guard so the benchmark summary call and output stay together. A trial raw minipage wrapper caused a LaTeX error and was removed; the final source rendered successfully to 37 pages, with both the summary call and output on page 22. The stored source/PDF hashes refer to this successful final render.

### 2026-10-29 — Apply completed Section 5.2 annotation colours

- At the author's request, applied the eight queued green colours for R2-056 through R2-063. Also marked the visibly corrected R2-051 (preset names agree with gower/u_indep/u_mix) and R2-052 (distance-based wording) green. These are ten newly green annotations; R2-053 to R2-055 were already green.
- Left R2-064 onwards unchanged, including partial R2-067 (empty final summary row still open). All light-blue decisions remain unchanged. No package, manuscript source, or rendered article edits were made.
- Preserved all 99 review annotations, all comment contents/replies/metadata, every unselected appearance, and all 36 page-content streams. Saved `review-history/article_cc_mvdv_progress_before-2026-10-29-c3b985b1.pdf` before editing; the pristine annotated PDF is unchanged.
- Current totals: 58 green, three light blue, and 38 original-colour annotations (two partial and 36 pending). No queued colour updates remain.

### 2026-10-29 — R2-064: distinguish benchmark ARI from LOVO importance

- Added a paragraph immediately after the Section 5.2 clustering-comparison explanation. `ari_pam` compares partitions using all predictors under different distance specifications; larger values mean more agreement. `pam_importance` is one minus the ARI between full and reduced partitions under one specification; larger values mean greater sensitivity to omission. No package change is required.
- Marked Michel's R2-064 green and updated the response/status files. Preserved all other annotation colours and appearances, all comment bodies/replies/metadata, all 99 review annotations, and all 36 original page-content streams. Saved `review-history/article_cc_mvdv_progress_before-2026-10-29-c1814666.pdf` before editing; the pristine original is unchanged.
- Current totals: 59 green, three light blue, and 37 original-colour annotations (two partial and 35 pending). The source wording will appear at the next manuscript render; no article PDF rendering was performed in this update.

### 2026-10-29 — Restore regular font for summary(d_default)

- At the author's request, removed the local `fontsize = scriptsize` override around `summary(d_default)`. It now inherits the regular code/output font, while the existing `samepage` setting and page-space guard remain unchanged.
- Source-only formatting change; no package, annotation-colour, or rendered PDF changes were made.

### 2026-10-29 — R2-065: positional predictor argument in benchmark chunk

- Verified the author's edit: the Section 5.2 benchmark call supplies `penguin_train[,-1]` as its first argument without `x =`, consistent with preceding examples. Marked Michel's R2-065 green at the author's request. No additional manuscript or package change was made.
- Preserved all other annotation colours/appearances, comment contents/replies, all 99 review annotations, and all 36 page-content streams. Saved `review-history/article_cc_mvdv_progress_before-2026-10-29-80bbf371.pdf` before editing; the original annotated PDF is unchanged.
- Current totals: 60 green, three light blue, and 36 original-colour annotations (two partial and 34 pending). No manuscript PDF rendering was performed.

### 2026-10-29 — R2-067/R2-068: omit empty final benchmark rows

- At the author's request, benchmark summary tables omit the final row of the displayed upper triangle, and benchmark heatmaps omit the last method from the row axis. The method remains a column; no stored/returned pairs, numbers, method labels, or colours are removed or changed. Truncation applies to the selected displayed methods; n = 1 now explains why no pairwise table can be shown.
- Added tests for two/three methods, limited summaries, preserved return values, failed candidates, all plot metrics, and faceted clustering plots. The new coverage also exposed and fixed the existing missing-metric default in benchmark autoplot. All nine test files passed without warnings. Documentation, NEWS, source vignette, and manuscript descriptions are updated.
- The render check exposed an overlong footer after the author's restoration of the regular MDist summary font. Wrapped only the descriptive footer to the configured output width, retaining the regular font and all diagnostic calculations; added a regression test for wrapping and unchanged return value.
- Marked R2-067 green. Visual inspection of original page 20 confirms the bare R2-068 highlight marks the same empty last row, so it is green too. R2-066/R2-069 interpretation concerns are not closed by this display-only change. Preserved all 99 review annotations, comment contents/replies/metadata, all other appearances/colours, and all 36 original page-content streams. Saved `review-history/article_cc_mvdv_progress_before-2026-10-29-1cc691e2.pdf` before the colour edit; the original PDF is unchanged.
- Current colour totals: 62 green, three light blue, and 34 original-colour annotations (one partial and 33 pending). Package verification uses a temporary installation; the regular R library, tarball, and pkgdown website are not updated by this step.
- Rebuilt the 38-page manuscript successfully with the updated package, including the compact three-row/four-column benchmark display, the latest ARI-versus-LOVO explanation, and the regular-font MDist summary with a wrapped footer. No unresolved-reference markers were detected. The recorded source/PDF hashes refer to this final successful render.

### 2026-10-30 — Optional names and a mixed three-entry benchmark example

- At the author's request, relaxed the outer-list naming requirement in `all_dist_method_specs(methods = ...)`. Fully named, partly named, and unnamed lists are accepted. Supplied nonblank names remain unchanged and must be unique; missing, NA, empty, and whitespace-only names are treated as unnamed. Unnamed custom entries receive custom_1, custom_2, etc.; unnamed presets use their preset names. Generated labels reserve every supplied name before assignment and avoid collisions with earlier generated labels.
- Kept all specification validation, block scaling, conditional mdist defaults, list/grid conflict checks, input order, and existing grid semantics unchanged. No global relabelling of raw specification tables or new wrapping argument was introduced. Existing fully named LOVO lists remain reusable, but compare_lovo_mdist itself still requires names.
- Updated package help, NEWS, the source vignette, and Section 5.2 with two custom matching specifications and one Gower preset. At the author's clarifications, the example uses no TVD and the supplied name is `My distance`, an arbitrary display label rather than a categorical-method name. The other entries are unnamed and display as custom_1 and gower. The earlier four-variant LOVO example is unchanged.
- Added tests for missing/partial/blank/NA names, duplicate supplied names, collisions with later supplied names, repeated presets, deterministic identifiers, unchanged settings/distances, and consistent summary/plot labels. All nine test files passed without warnings; targeted naming tests passed again after the final label change. Verified the installed example and visually checked the rebuilt 37-page paper, with no unresolved-reference markers.
- Updated R2-059 evidence and recorded R2-073 as addressed with its green colour queued for the next requested annotation update. No annotated-PDF content or colours changed. The regular R library, package archive, and pkgdown website are not updated; reinstall the package before using the new interface in a separate R/render session.

### 2026-10-30 — R2-073: apply green to the custom-label comment

- At the author's request, marked the corresponding comment on original PDF page 21 green. This records the implemented optional-name and compact-label solution; broader interpretation comments remain open.
- Preserved all 99 review annotations, reviewer metadata, comment text and replies, every other annotation colour/appearance, and all 36 original page-content streams. Saved review-history/article_cc_mvdv_progress_before-2026-10-30-555ed9a5.pdf before editing and visually checked the changed page. The original annotated PDF is unchanged.
- Current totals: 63 green, three light blue, and 33 original colours (one partial and 32 pending). No queued colour updates remain. No package or manuscript changes were made in this colour-only update.

### 2026-10-30 — Align LOVO and benchmark variant names

- `compare_lovo_mdist()` now accepts fully named, partly named, and unnamed method lists, sharing the benchmark helper's label generator. Supplied nonblank names are preserved and must be unique; unnamed custom entries use custom_1, custom_2, etc., and unnamed presets use their preset names. Generated labels avoid collisions with every supplied name and earlier generated labels.
- Retained LOVO-specific per-method response and PCA controls rather than restricting inputs to the benchmark table's supported fields. Labels are stored on the methods and carried through results, summaries, and plot legends; distance settings and diagnostics are unchanged.
- Added regression coverage for optional/blank/NA names, collisions, duplicates, unchanged input lists and diagnostics, display labels, and per-method response/PCA settings. All nine test files passed without warnings. Regenerated help and updated NEWS, the source vignette, and manuscript wording. No package installation, article PDF rendering, or annotation changes were made.

### 2026-10-30 — Keep the benchmark narrative on candidate_specs

- Removed the separate preset_specs example at the author's request and revised the helper introduction. The example now continues with candidate_specs throughout; the brief explanation of grid selection remains. Preserved the author's latest candidate settings, including eskin for My distance. Source-only editorial change; no package, annotation, or rendered-PDF changes.

### 2026-10-30 — R2-069: clarify the purpose and scale sensitivity of comparisons

- Inserted the author-approved explanation before the relative-distance formula: numerical agreement between dissimilarities is distinct from agreement between downstream MDS configurations or clustering partitions. Explained why these comparisons are relevant and that low ARI does not determine which partition is preferable.
- Clarified that relative_distance is dimensionless but does not remove scale differences between candidates, so proportional matrices can yield nonzero discrepancies. Revised the figure caption and removed the now-redundant sentence after the formula. Retained the formula, computations, selected candidates, and displayed measure.
- Recorded R2-069 as addressed with green queued for the next requested annotation update. Other review statuses are unchanged. Source checked; no package changes, manuscript rendering, or PDF edits were performed.

### 2026-10-30 — Shorten Section 5.2 by referring back to Section 5.1

- At the author's request, replaced repeated measure descriptions with cross-references to Section 5.1, adding its sec-lovo anchor. Retained the all-predictor comparison target, benchmark normalization versus relative LOVO contributions, and direct ARI versus 1-ARI importance. Preserved the formula, scale caveat, revised caption, and executable examples.
- Updated the R2-069 evidence without changing its addressed status or queued colour. Source-only editorial revision; no package changes, rendering, or annotated-PDF updates.

### 2026-10-30 — All Section 5 comments green by author confirmation

- After further manuscript edits, the author confirmed all Section 5 comments addressed and requested green. Applied six new green colours: R2-066, R2-069, R2-070, R2-071, R2-072, and R2-075. All 48 Section 5 annotations (R2-027 through R2-073, plus R2-075) are now green. R2-075 is at the top of original page 22 before the Section 6 heading; Section 6 annotations on the same page were left unchanged.
- This records author acceptance of the current presentation, not independent confirmation that every original subrequest was implemented literally. No new normalization, alienation example, or plotted-metric switch was made in this colour-only update. Preserved the author's current article.qmd edits without modification.
- Preserved all 99 review annotations, comment text, rich text, reviewer metadata, replies, every other colour and appearance stream, and all 36 page-content streams. Saved review-history/article_cc_mvdv_progress_before-2026-10-30-78dc90d7.pdf and visually checked pages 20 to 22. The original annotated PDF is unchanged.
- Current totals: 69 green, three light blue, and 27 original colours (one partial and 26 pending). No queued colour updates remain. No package changes or manuscript rendering were performed.

### 2026-10-30 — Two-column direct-kNN comparison in Section 6.1

- Added a grey, titled, two-column box matching the income-classification styling: tabular knn_dist on the left, externally computed mdist distances followed by knn_dist on the right. Kept the matrix dimensions/order explanation, equality check, and shared accuracy calculation beneath the box. The later workflow example is unchanged.
- A concurrent save from the author's editor restored the earlier layout during the first render. Reapplied only the requested box changes to the newly saved source, preserving the author's revised manydist::knn_dist wording and shortened description. Rebuilt again and verified that the saved source hash remained unchanged throughout the final render; unsaved editor content cannot be independently verified.
- Verified identical predictions from both paths, 84 test rows by 249 training columns, and test accuracy 1. The merged 37-page manuscript rendered successfully; visually checked pages 23-24, with the box on page 24. Used a temporary package installation, not the regular R library. No review statuses or annotation colours changed.

### 2026-10-30 — Numbered, captioned code boxes throughout Section 6

- At the author's request, introduced one shared paperbox environment with automatic numbering independent of figures/tables, consistent grey styling, descriptive captions beneath the boxes, linked prose references, and right-hand phase labels. Continued boxes keep their original number and gain a continued header.
- The seven boxes cover: direct kNN interfaces (page 24), the fitted penguins workflow (25), country clustering (26), income data/resampling (28), cross-validation (29-30), tuning-result inspection (30), and final evaluation (32). The direct comparison retains its two-column layout. Results, figures, and interpretation remain outside the main code boxes.
- Split or regrouped executable chunks only where needed for phase labels and separating printed results. Verified that all 108 parsed R expressions are preserved, allowing reordering of independent statements. All manuscript prose outside Section 6 is preserved; only shared box definitions were added to the preamble. Preserved the author's latest saved wording, including removal of the earlier matrix-dimension paragraph.
- Rebuilt the 37-page manuscript and visually checked the revised section. Verified both prediction-equivalence checks, the unchanged selected u_mix/9-neighbour configuration, balanced accuracy 0.800, and accuracy 0.717. Added page-space guards so the income counts, ranking table, and final explanation are not split awkwardly. No unresolved-reference markers remain.
- Updated render hashes. Package source, regular R library, annotated PDF, comment colours, and review statuses are unchanged. The temporary package installation was used only to verify the render.

### 2026-10-30 — Move box numbering to the captions

- At the author's request, removed the Box 1-7 prefixes from the top title bars and placed them at the beginnings of the captions below the callouts. Kept the descriptive titles, automatic counter, linked prose references, and continued-title treatment.
- Caption numbers are resolved from their existing box labels, so they remain stable outside the callout environment and renumber automatically if boxes are inserted. Verified the seven numbers in sequence and visually checked each affected box, including the continued cross-validation box.
- Rebuilt the 37-page paper and updated render hashes. Executable code, calculations, package source, regular R library, review statuses, and annotated PDF are unchanged.

### 2026-10-30 — Keep Box 5 on one page

- At the author's request, made the cross-validation box unbreakable. Added a clean page break before it to avoid stretching the preceding page's paragraphs, and increased the page-space guard before Box 6 so its short first phase is not stranded below Box 5.
- Verified that all four phases of Box 5 and its caption appear together on page 30. Font size, code, title, caption, manuscript text, and calculations are unchanged; only three pagination settings differ from the preceding saved source.
- Rebuilt the paper, which now has 38 pages after reflow, and visually checked pages 29-34. All seven caption numbers and references remain valid. Updated render hashes; no package-source changes, regular-library installation, review-status changes, or annotation-colour updates.

### 2026-10-30 — Reconcile current Section 6 tracking

- Consolidated the completed layout work in a current checkpoint above the historical review log. The saved source and latest 38-page render agree with the recorded hashes; Box 5 remains on page 30. No further manuscript or rendering change was needed.
- Marked five comments addressed in the source: R2-076 (ambiguous demonstrative removed), R2-077 (manydist::knn_dist named explicitly), R2-082 (misleading return-matrix sentence removed; correct $distance extraction shown), R2-083 (redundant alignment warning removed), and R2-084 (equivalent input interfaces explained by Box 1 and its equality check).
- Recorded precise evidence and queued green for the next requested colour update. Did not close the other Section 6 issues merely because the code is now boxed, or infer author approval of unresolved substantive decisions. Current statuses: 74 addressed, three replied without change, one partial, 21 pending. Physical PDF colours remain 69 green, three light blue, and 27 original; no PDF was modified.

### 2026-10-30 — Remove empty benchmark column and the old LOVO metric alias

- At the author's request, benchmark summary tables and heatmaps now omit the empty first column as well as the already omitted final row. The first method remains a row and the final method a column; all pairwise values, stored comparisons, invisible summary results, metric selection, facets, and truncation semantics are retained. Two successful candidates now produce a one-cell display.
- Removed the legacy mad_normalized result column and plot option from lovo_mdist and compare_lovo_mdist, together with print/summary fallback code. relative_distance is the sole normalized-MAD field and plot name; its calculation is unchanged. This intentionally removes compatibility with the old metric name.
- Updated tests for compact axes, summary headers, failed candidates, all plot metrics/facets, two-candidate plots, alias rejection, unchanged normalization, and comparative summary values. All nine test files passed without warnings. Regenerated package help and updated NEWS, the source vignette, and Section 5.2 wording.
- Rebuilt the 38-page paper with a temporary installation. Visually checked the alias-free LOVO table, the compact benchmark summary, and Figures 5 and 6 on pages 16, 22, 23, and 27; no unresolved references remain. Box 5 stays on page 30. Updated render hashes. The regular R library, package archive, pkgdown website, annotation PDF, and review statuses are unchanged.

### 2026-11-23 — Tighten the layout without changing results

- At the author's request, adjusted layout rather than numerical results. Disabled vertical page-filling stretch, removed the forced page break before Box 5 but retained its unbreakable setting, reduced oversized space guards, and kept Box 6 together. Added modest paragraph guards to avoid single-line fragments.
- Replaced the vertical income-count output and its visible formatting code with a compact horizontal table showing the same four categories and counts (63, 21, 48, 47). This changes presentation only. Verified all 107 other R expressions against the pre-edit source; no analysis, model, numerical result, or font-size change.
- Rebuilt the paper successfully: 37 pages instead of 38, with all four phases of Box 5 and its numbered caption together on page 29. Verified the seven caption numbers, both prediction-equality checks, unchanged selected u_mix/9-neighbour configuration, and test balanced accuracy 0.800/accuracy 0.717.
- Visually checked the revised classification pages and representative front/LOVO/benchmark pages. Updated render hashes and this current checkpoint. Comment statuses and PDF colours are unchanged; the five queued Section 6 green updates remain pending. Package source, regular R installation, package archive, and website were not changed.
