# pubmed-query-by-example

[![CI](https://github.com/lrcortizo/pubmed-query-by-example/actions/workflows/ci.yml/badge.svg)](https://github.com/lrcortizo/pubmed-query-by-example/actions/workflows/ci.yml)

Find the PubMed articles that are most similar to a text, such as an abstract that you have already read or the
description of your own study.

A PubMed search can return thousands of articles, and choosing the relevant ones by hand is one of the slowest parts of
a systematic review. This tool takes the results of a search and sorts them by their similarity to an example.

It is the project of my master's thesis, *Query-by-example for systematic scientific literature searches* (Universidade
de Vigo, 2019, supervised by David Olivieri), updated in 2026.

## Example

[examples/tcr_repertoire.txt](examples/tcr_repertoire.txt) describes a study of how the T cell receptor repertoire
changes after vaccination. These are the first results among 300 articles found with a generic search, in December 2026:

```console
$ pubmed-qbe -s "t cell receptor repertoire" -f examples/tcr_repertoire.txt -n 300 --top 5
  1. 0.844  Can We Improve Vaccine Efficacy by Targeting T and B Cell Repertoire Convergence?
            https://pubmed.ncbi.nlm.nih.gov/30814993/
  2. 0.818  Clustering and Annotation of T Cell Receptor Repertoires.
            https://pubmed.ncbi.nlm.nih.gov/37258905/
  3. 0.787  Identification of SARS-CoV-2-specific T cell and its receptor.
            https://pubmed.ncbi.nlm.nih.gov/38539271/
  4. 0.779  Detecting T-cell clonal expansions and quantifying clone survival using deep profiling of immune repertoires.
            https://pubmed.ncbi.nlm.nih.gov/38633256/
  5. 0.775  Next-generation sequencing analysis of the human T-cell and B-cell receptor repertoire diversity before and after hepatitis B vaccination.
            https://pubmed.ncbi.nlm.nih.gov/30945971/

292 articles compared, 8 without abstract
```

## Installation

It requires Python 3.11, 3.12 or 3.13. With [uv](https://docs.astral.sh/uv/):

```bash
uv tool install --python 3.13 git+https://github.com/lrcortizo/pubmed-query-by-example
```

Or with pip:

```bash
pip install git+https://github.com/lrcortizo/pubmed-query-by-example
```

## Usage

```bash
pubmed-qbe -s "<PubMed search>" -f <example.txt>
```

| Option              | Description                                                             | Default  |
| ------------------- | ----------------------------------------------------------------------- | -------- |
| `-s`, `--search`    | Search, with the same syntax as in PubMed                               | Required |
| `-f`, `--file`      | Text file with the example, in English                                  | Required |
| `-n`, `--results`   | Articles to download and compare                                        | 100      |
| `--top`             | Articles to show                                                        | 10       |
| `-o`, `--output`    | CSV or JSON file to save all the results                                |          |
| `-t`, `--topics`    | Topics of the model, or the maximum to try with `--coherence`           | 20       |
| `-c`, `--coherence` | Choose the number of topics by their coherence                          | No       |
| `--min-frequency`   | Times that a word must appear in a text to be used                      | 2        |
| `-p`, `--processors`| Processes used by `--coherence`                                         | 1        |
| `--email`           | Contact email that NCBI asks for. Also read from `NCBI_EMAIL`           |          |
| `-v`, `--verbose`   | Show the progress                                                       | No       |

It can also be used from Python:

```python
from pubmed_query_by_example import fetch, rank, search

articles = fetch(search("t cell receptor repertoire", max_results=300))
ranking = rank(articles, example_text)
for result in ranking.results[:10]:
    print(result.similarity, result.article.title, result.article.url)
```

## How it works

1. **Search.** The articles are downloaded with the NCBI E-utilities. Those without an abstract are left out.
2. **Text processing.** Stop words are removed and the rest are reduced to their stem. Words that appear only once in a
   text are ignored.
3. **Model.** Words are weighted with TF-IDF, and latent semantic indexing (LSI) groups them into topics. This way, two
   texts can be similar even if they don't use exactly the same words.
4. **Ranking.** Articles are sorted by the cosine similarity between their topics and the ones of the example.

With `--coherence`, a model is trained for each number of topics, and the one with the best C<sub>v</sub> coherence is
used.

## Evaluation

[evaluation](evaluation) has 20 texts about four subjects. Each one is used as the example to rank the others, and the
precision is the proportion of texts of its same subject among the first four:

| Topics | Sport | Politics | Biology | Mechanics | Mean |
| -----: | ----: | -------: | ------: | --------: | ---: |
|      2 |  0.65 |     0.50 |    0.95 |      0.90 | 0.75 |
|      3 |  0.65 |     0.95 |    0.95 |      0.90 | 0.86 |
|  **4** |  0.95 |     1.00 |    0.95 |      1.00 | **0.97** |
|      5 |  0.95 |     0.90 |    0.95 |      1.00 | 0.95 |
|     10 |  0.85 |     0.70 |    0.90 |      1.00 | 0.86 |
|     20 |  0.85 |     0.75 |    0.80 |      0.95 | 0.84 |

The best result is obtained with as many topics as subjects. It is a small set with very different subjects, so it checks
that the method works, but it doesn't measure its precision with PubMed articles.

## Limitations

- The similarity depends on the articles of the search, so values of different searches can't be compared.
- Only abstracts in English are supported.
- LSI is a classic method. Models based on embeddings can find similarities that it doesn't.

## Development

```bash
uv sync
uv run pytest
uv run ruff check .
uv run python evaluation/evaluate.py
```

## License

[MIT](LICENSE), except [evaluation/texts.txt](evaluation/texts.txt), with excerpts from Wikipedia articles under
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
