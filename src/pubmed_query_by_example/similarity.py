"""Ranking of articles by their similarity to an example text."""

import logging
import math
from collections.abc import Sequence
from dataclasses import dataclass

from gensim.corpora import Dictionary
from gensim.models import CoherenceModel, LsiModel, TfidfModel
from gensim.similarities import MatrixSimilarity

from .pubmed import Article
from .text import DEFAULT_MIN_FREQUENCY, preprocess

logger = logging.getLogger(__name__)

DEFAULT_TOPICS = 20
MIN_TOPICS = 2
SEED = 0


class RankingError(Exception):
    """The articles can't be compared with the example."""


@dataclass(frozen=True)
class Result:
    article: Article
    similarity: float
    """Cosine similarity, from -1 to 1."""


@dataclass(frozen=True)
class Ranking:
    results: list[Result]
    topics: int
    """Number of topics of the model."""
    coherence: float | None = None
    """Coherence of the topics, if it was used to choose their number."""


def rank(
    articles: Sequence[Article],
    example: str,
    topics: int = DEFAULT_TOPICS,
    *,
    use_coherence: bool = False,
    min_frequency: int = DEFAULT_MIN_FREQUENCY,
    processors: int = 1,
) -> Ranking:
    """
    Sort the articles from most to least similar to the example.

    The abstracts are weighted with TF-IDF and projected with latent semantic indexing (LSI).

    :param topics: number of topics, or the maximum to try if ``use_coherence`` is enabled
    :param use_coherence: train a model for each number of topics and keep the most coherent one
    :param min_frequency: times that a word must appear in a text to be used
    :param processors: processes used to calculate the coherence
    """
    if len(articles) < 2:
        raise RankingError("At least two articles with an abstract are needed")

    texts = [preprocess(article.abstract, min_frequency) for article in articles]
    dictionary = Dictionary(texts)
    bow_corpus = [dictionary.doc2bow(text) for text in texts]
    tfidf = TfidfModel(bow_corpus)
    corpus = tfidf[bow_corpus]
    query = tfidf[dictionary.doc2bow(preprocess(example, min_frequency))]
    if not query:
        raise RankingError("The example has no relevant words in common with the articles")

    # A model can't have more topics than articles or words
    max_topics = min(topics, len(articles), len(dictionary))
    coherence = None
    if use_coherence:
        model, coherence = _most_coherent_model(corpus, dictionary, texts, max_topics, processors)
    else:
        model = _train(corpus, dictionary, max_topics)

    model_topics = len(model.projection.s)
    index = MatrixSimilarity(model[corpus], num_features=model_topics)
    similarities = index[model[query]]
    results = [
        Result(article, float(similarity))
        for article, similarity in zip(articles, similarities, strict=True)
    ]
    results.sort(key=lambda result: result.similarity, reverse=True)
    return Ranking(results, model_topics, coherence)


def _train(corpus, dictionary: Dictionary, topics: int) -> LsiModel:
    return LsiModel(corpus, id2word=dictionary, num_topics=topics, random_seed=SEED)


def _most_coherent_model(
    corpus, dictionary: Dictionary, texts: list[list[str]], max_topics: int, processors: int
) -> tuple[LsiModel, float]:
    best_model, best_coherence = None, -math.inf
    for topics in range(MIN_TOPICS, max_topics + 1):
        model = _train(corpus, dictionary, topics)
        coherence = CoherenceModel(
            model=model,
            texts=texts,
            dictionary=dictionary,
            coherence="c_v",
            processes=processors,
        ).get_coherence()
        logger.info("Coherence with %d topics: %.4f", topics, coherence)
        # It is not a number if the words of a topic never appear together
        if not math.isnan(coherence) and coherence > best_coherence:
            best_model, best_coherence = model, float(coherence)
    if best_model is None:
        raise RankingError("The coherence can't be calculated with these articles")
    return best_model, best_coherence
