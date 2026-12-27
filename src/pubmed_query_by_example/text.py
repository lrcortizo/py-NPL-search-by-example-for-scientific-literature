"""Conversion of a text into the terms that are compared."""

import re
from collections import Counter
from collections.abc import Iterator

from gensim.parsing.porter import PorterStemmer
from gensim.parsing.preprocessing import STOPWORDS

WORD = re.compile(r"[^\W_]+(?:-[^\W_]+)*")

DEFAULT_MIN_FREQUENCY = 2

_stemmer = PorterStemmer()


def preprocess(text: str, min_frequency: int = DEFAULT_MIN_FREQUENCY) -> list[str]:
    """
    Return the stems of a text without stop words, numbers and single letters.

    Stems that appear fewer times than the minimum frequency are removed, to keep the main subject.
    """
    stems = [
        _stemmer.stem(word)
        for word in _split_words(text.lower())
        if len(word) > 1 and word not in STOPWORDS and any(char.isalpha() for char in word)
    ]
    frequency = Counter(stems)
    return [stem for stem in stems if frequency[stem] >= min_frequency]


def _split_words(text: str) -> Iterator[str]:
    """
    Split a text into words.

    Hyphens are ignored in names with digits, so IL-6 is the same as IL6. In other words they
    are separators, so T-cell is the same as T cell.
    """
    for word in WORD.findall(text):
        if any(char.isdigit() for char in word):
            yield word.replace("-", "")
        else:
            yield from word.split("-")
