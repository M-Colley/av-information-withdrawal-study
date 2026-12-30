# Mental Demand Declines while Perceived Usefulness Tracks Display Content: Open Data, Analysis Pipeline, Corpus, and Stimuli

Companion open-science repository for:

> Mark Colley, Jonas Neumayer, Pascal Jansen, Carina Manger, and Andreas Riener. 2027. Mental Demand Declines while Perceived Usefulness Tracks Display Content: A Five-Session Study of Information Withdrawal in Automated Vehicles. In *Proceedings of the 2027 CHI Conference on Human Factors in Computing Systems (CHI '27)*. ACM, New York, NY, USA. https://doi.org/10.1145/3856830.3877153

Executing `Rscript run_all.R` from the repository root reproduces every descriptive statistic, Aligned Rank Transform (ART) model, linear mixed-effects growth curve, Bayes factor, hybrid Mundlak model, targeted robustness specification, and publication PDF figure directly from the de-identified raw survey exports.

## Repository Structure

| Path | Description |
|---|---|
| `run_all.R` | Single-command master script running the complete five-stage R pipeline (`01` to `05`). |
| `analysis/01_primary_analysis.R` | Data preparation, scale construction, omnibus ART models, growth curves, Bayes factors, element preferences, and free-text export. |
| `analysis/02_addendum_models.R` | Holm cross-session simple-effect contrasts, hybrid Mundlak models, dropout/attrition checks, and immersion models. |
| `analysis/03_revision_models.R` | Deduplicated cell attrition (`N=137`), Session-1 vs. pooled reliabilities, six Usefulness robustness models, reconciled Session 3--5 restoration tables, baseline trajectory comparisons, and sign-aligned (`-TLX`) joint models. |
| `analysis/04_publication_figures.R` | Two-sided 95% confidence intervals on partial $\eta^2_p$ and publication PDF figures (`Figures 4` to `7`). |
| `analysis/05_corpus_summary.R` | Number of publications per corpus category and their share of the 127 corpus publications (`Tables 2`, `10`, and `11`). |
| `data/raw/*.csv` | De-identified raw LimeSurvey session exports across all 11 experimental cells (`P01`--`P84` completers, `D01`--`D53` dropouts). |
| `data/codebook.md` | Variable dictionary, scale formulas, and de-identification documentation. |
| `corpus/` | Labeled structured corpus of 127 unique publications (`corpus_categorized_papers.csv`, `corpus_categories_summary.csv`, `forward_search_filtering.csv`, and `corpus_references.bib`). The searches returned 142 records; 127 publications remain after duplicate records were merged. The labels are also available in [Sysrev](https://www.sysrev.com/u/8251/p/120101). |
| `results/` | Pre-computed CSV result tables (`results/tables/` and `results/revision/`), LaTeX result macros, and de-identified free-text exports. |
| `figures/` | Vector PDF figures of the paper (`corpus_flow.pdf`, `tlx_interaction.pdf`, `usefulness_interaction.pdf`, `satisfying_interaction.pdf`, `event_locked.pdf`, `element_preferences.pdf`). `figures/source/corpus_flow.tex` is the source of Figure 1. |
| `stimuli/screenshots/` | All 21 Unity $360^\circ$ simulation screenshots from the main text and Appendix D. |

## Reproducing All Results and Figures

Tested with R 4.6.1 using standard CRAN packages only (zero external GitHub dependencies):

```r
install.packages(c(
  "dplyr", "tidyr", "readr", "purrr", "ggplot2",
  "ARTool", "emmeans", "lme4", "lmerTest",
  "psych", "BayesFactor", "FSA", "see", "effectsize", "Hmisc"
))
```

Run the full pipeline from the repository root:

```bash
Rscript run_all.R
```

## License

Code in `run_all.R` and `analysis/` is released under the MIT License. De-identified survey data, structured corpus files, result tables, figures, and stimulus screenshots are released under CC-BY-4.0 (see `LICENSE`).
