# Mental Demand Declines while Perceived Usefulness Tracks Display Content: Open Data, Analysis Pipeline, Corpus, and Stimuli

Companion open-science repository for *"Mental Demand Declines while Perceived Usefulness Tracks Display Content: A Five-Session Study of Information Withdrawal in Automated Vehicles"* (manuscript under anonymous peer review).

Executing `Rscript run_all.R` from the repository root reproduces every descriptive statistic, Aligned Rank Transform (ART) model, linear mixed-effects growth curve, Bayes factor, hybrid Mundlak model, targeted robustness specification, and publication PDF figure directly from the de-identified raw survey exports.

## Repository Structure

| Path | Description |
|---|---|
| `run_all.R` | Single-command master script running the complete four-stage R pipeline (`01` to `04`). |
| `analysis/01_primary_analysis.R` | Data preparation, scale construction, omnibus ART models, growth curves, Bayes factors, element preferences, and free-text export. |
| `analysis/02_addendum_models.R` | Holm cross-session simple-effect contrasts, hybrid Mundlak models, dropout/attrition checks, and immersion models. |
| `analysis/03_revision_models.R` | Deduplicated cell attrition (`N=137`), Session-1 vs. pooled reliabilities, six Usefulness robustness models, reconciled Session 3--5 restoration tables, baseline trajectory comparisons, and sign-aligned (`-TLX`) joint models. |
| `analysis/04_publication_figures.R` | Two-sided 95% confidence intervals on partial $\eta^2_p$ and publication PDF figures (`Figures 4` to `7`). |
| `data/raw/*.csv` | De-identified raw LimeSurvey session exports across all 11 experimental cells (`P01`--`P84` completers, `D01`--`D53` dropouts). |
| `data/codebook.md` | Variable dictionary, scale formulas, and de-identification documentation. |
| `corpus/` | Labeled 142-publication structured corpus (`corpus_categorized_papers.csv`, `corpus_categories_summary.csv`, `forward_search_filtering.csv`, and `corpus_references.bib`). |
| `results/` | Pre-computed CSV result tables (`results/tables/` and `results/revision/`), LaTeX result macros, and de-identified free-text exports. |
| `figures/` | Publication-ready vector PDF plots (`tlx_interaction.pdf`, `usefulness_interaction.pdf`, `satisfying_interaction.pdf`, `event_locked.pdf`, `element_preferences.pdf`). |
| `stimuli/screenshots/` | All 21 Unity $360^\circ$ simulation screenshots from the main text and Appendix D. |

## Reproducing All Results and Figures

Tested with R 4.6.1 using standard CRAN packages only (zero external GitHub dependencies):

```r
install.packages(c(
  "dplyr", "tidyr", "readr", "purrr", "ggplot2",
  "ARTool", "emmeans", "lme4", "lmerTest",
  "psych", "BayesFactor", "FSA", "see", "effectsize"
))
```

Run the full pipeline from the repository root:

```bash
Rscript run_all.R
```

## License

Code in `run_all.R` and `analysis/` is released under the MIT License. De-identified survey data, structured corpus files, result tables, figures, and stimulus screenshots are released under CC-BY-4.0 (see `LICENSE`).
