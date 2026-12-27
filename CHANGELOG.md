# Changelog

Versions follow [Semantic Versioning](https://semver.org).

## 2.0.0

### Breaking changes

- The project is now called `pubmed-query-by-example`, and it is a Python package with the `pubmed-qbe` command.
- Python 3.11, 3.12 or 3.13 is required.
- `--dir` is replaced by `--output`, which saves the results in a CSV or JSON file. The XML of the articles and the files
  of the model are no longer saved.
- `--max_topics` is removed. With `--coherence`, the maximum is the value of `--topics`.
- 100 articles are compared by default, instead of 10, and PubMed sorts them by relevance.

### Added

- `--top`, `--min-frequency` and `--email`.
- Use from Python.
- Evaluation of the ranking, tests and continuous integration.

### Changed

- NLTK, BeautifulSoup and lxml are no longer needed, and no language files are downloaded.
- Names with digits, such as CD4 or IL-6, are used in the comparison.

### Fixed

- Abstracts were assigned to the wrong article, or the program stopped, if any of the articles had no abstract.
- The results couldn't be saved with current versions of Biopython.
- The program stopped if the output directory didn't exist.
- The long options `--processors`, `--topics` and `--max_topics` didn't accept a value.
- The program stopped if the coherence couldn't be calculated, and it tried more topics than possible.
- The same search could give slightly different results each time.

## 1.0.0

- Version presented as a master's thesis.
