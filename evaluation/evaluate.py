"""
Evaluation of the ranking with a small set of texts whose subject is known.

Each text is used as the example to rank the other ones. The precision is the proportion of texts
of its same subject among the first four, which are all the other ones of that subject.
"""

from pathlib import Path

from pubmed_query_by_example import Article, rank

SUBJECTS = ("Sport", "Politics", "Biology", "Mechanics")
TEXTS_BY_SUBJECT = 5
TEXTS_FILE = Path(__file__).with_name("texts.txt")


def load_articles() -> list[Article]:
    """Read the texts, one per line and sorted by subject. The subject is used as the title."""
    texts = TEXTS_FILE.read_text(encoding="utf-8").splitlines()
    return [
        Article(str(position), SUBJECTS[position // TEXTS_BY_SUBJECT], text)
        for position, text in enumerate(texts)
    ]


def evaluate(topics: int, min_frequency: int = 2) -> dict[str, float]:
    """Return the mean precision by subject."""
    articles = load_articles()
    hits = dict.fromkeys(SUBJECTS, 0)
    for example in articles:
        others = [article for article in articles if article != example]
        ranking = rank(others, example.abstract, topics, min_frequency=min_frequency)
        first_results = ranking.results[: TEXTS_BY_SUBJECT - 1]
        hits[example.title] += sum(
            result.article.title == example.title for result in first_results
        )
    return {
        subject: total / (TEXTS_BY_SUBJECT * (TEXTS_BY_SUBJECT - 1))
        for subject, total in hits.items()
    }


if __name__ == "__main__":
    print(f"{'Topics':<8}" + "".join(f"{subject:>11}" for subject in (*SUBJECTS, "Mean")))
    for number in (2, 3, 4, 5, 10, 20):
        precision = evaluate(number)
        values = (*precision.values(), sum(precision.values()) / len(precision))
        print(f"{number:<8}" + "".join(f"{value:>11.2f}" for value in values))
