import sys
from pathlib import Path

import pytest

from pubmed_query_by_example import Article, RankingError, rank

sys.path.append(str(Path(__file__).parents[1] / "evaluation"))
from evaluate import evaluate, load_articles  # noqa: E402

ENGINE_EXAMPLE = (
    "The engine burns fuel. A piston engine needs fuel, and the piston moves the engine."
)


def test_most_similar_articles_go_first():
    articles = load_articles()

    ranking = rank(articles, ENGINE_EXAMPLE, topics=4)

    assert [result.article.title for result in ranking.results[:4]] == ["Mechanics"] * 4
    similarities = [result.similarity for result in ranking.results]
    assert similarities == sorted(similarities, reverse=True)
    assert len(ranking.results) == len(articles)
    assert ranking.topics == 4
    assert ranking.coherence is None


def test_identical_text_is_the_most_similar():
    articles = load_articles()

    result = rank(articles, articles[7].abstract).results[0]

    assert result.article == articles[7]
    assert result.similarity == pytest.approx(1, abs=1e-5)


def test_ranking_is_reproducible():
    articles = load_articles()

    assert rank(articles, ENGINE_EXAMPLE) == rank(articles, ENGINE_EXAMPLE)


def test_topics_are_limited_by_the_number_of_articles():
    assert rank(load_articles()[:3], load_articles()[0].abstract, topics=50).topics <= 3


def test_choose_topics_by_coherence():
    ranking = rank(load_articles(), ENGINE_EXAMPLE, topics=5, use_coherence=True)

    assert 2 <= ranking.topics <= 5
    assert ranking.coherence is not None
    assert ranking.results[0].article.title == "Mechanics"


def test_article_without_relevant_words_goes_with_similarity_zero():
    empty = Article("99", "Empty", "Short text.")

    ranking = rank([*load_articles(), empty], ENGINE_EXAMPLE, topics=4)

    assert next(r.similarity for r in ranking.results if r.article == empty) == 0


@pytest.mark.parametrize("total", [0, 1])
def test_not_enough_articles(total):
    with pytest.raises(RankingError, match="two articles"):
        rank(load_articles()[:total], ENGINE_EXAMPLE)


def test_example_without_words_in_common():
    with pytest.raises(RankingError, match="in common"):
        rank(load_articles(), "Lorem ipsum lorem ipsum")


def test_evaluation_precision():
    precision = evaluate(topics=4)

    assert sum(precision.values()) / len(precision) >= 0.8
