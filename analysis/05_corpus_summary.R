# =============================================================================
#  05_corpus_summary.R
#  Counts and shares behind Tables 2, 10, and 11: unique publications per
#  category and their share of the corpus after duplicate records were merged.
# =============================================================================
suppressPackageStartupMessages(library(readr))

papers     <- read_csv("corpus/corpus_categorized_papers.csv", show_col_types = FALSE)
categories <- read_csv("corpus/corpus_categories_summary.csv", show_col_types = FALSE)

n_corpus <- length(unique(tolower(papers$bibtex_key)))
keys     <- strsplit(tolower(categories$citation_keys), "\\s*;\\s*")
stopifnot(all(unlist(keys) %in% tolower(papers$bibtex_key)))

categories$paper_count  <- lengths(lapply(keys, unique))
categories$corpus_share <- sprintf("%.0f%%", 100 * categories$paper_count / n_corpus)

write_csv(categories, "corpus/corpus_categories_summary.csv")
cat("Corpus:", n_corpus, "publications;", nrow(categories), "categories written\n")
