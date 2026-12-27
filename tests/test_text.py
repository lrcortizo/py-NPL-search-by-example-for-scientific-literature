from pubmed_query_by_example.text import preprocess


def test_stop_words_numbers_and_punctuation_are_removed():
    assert preprocess("The cells, and the 2019 cell (a cell).", min_frequency=1) == ["cell"] * 3


def test_infrequent_words_are_removed():
    assert preprocess("Receptor binding. Receptors bind an antigen.") == [
        "receptor",
        "bind",
        "receptor",
        "bind",
    ]


def test_biomedical_names_are_kept():
    assert preprocess("IL-6 IL6 CD4 p53", min_frequency=1) == ["il6", "il6", "cd4", "p53"]


def test_hyphens_dont_change_the_words():
    assert preprocess("T-cell", min_frequency=1) == preprocess("T cell", min_frequency=1)


def test_empty_text():
    assert preprocess("") == []
