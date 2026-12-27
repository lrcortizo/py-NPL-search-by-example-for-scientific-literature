from io import BytesIO, StringIO
from urllib.error import URLError

import pytest

from pubmed_query_by_example import pubmed
from pubmed_query_by_example.pubmed import Article, PubMedError, fetch, parse_articles, search


def article_xml(pmid: str, title: str, abstract: str) -> str:
    return f"""<PubmedArticle><MedlineCitation><PMID Version="1">{pmid}</PMID><Article>
        <ArticleTitle>{title}</ArticleTitle>{abstract}</Article>
        <CommentsCorrectionsList><CommentsCorrections><PMID>999</PMID></CommentsCorrections>
        </CommentsCorrectionsList></MedlineCitation></PubmedArticle>"""


def abstract_xml(*texts: str) -> str:
    return (
        f"<Abstract>{''.join(f'<AbstractText>{text}</AbstractText>' for text in texts)}</Abstract>"
    )


def articles_xml(*articles: str) -> str:
    return f"<PubmedArticleSet>{''.join(articles)}</PubmedArticleSet>"


def test_articles_without_abstract_dont_change_the_others():
    xml = articles_xml(
        article_xml("1", "First", abstract_xml("Abstract 1")),
        article_xml("2", "Second", ""),
        article_xml("3", "Third", abstract_xml("Abstract 3")),
    )

    assert parse_articles(xml) == [
        Article("1", "First", "Abstract 1"),
        Article("3", "Third", "Abstract 3"),
    ]


def test_parse_sections_and_inner_tags():
    xml = articles_xml(
        article_xml(
            "1", "Role of <i>TP53</i>", abstract_xml("Ca<sup>2+</sup>\n levels.", "Results.")
        )
    )

    assert parse_articles(xml) == [Article("1", "Role of TP53", "Ca2+ levels. Results.")]


def test_parse_invalid_response():
    with pytest.raises(PubMedError, match="invalid response"):
        parse_articles("<html>")


def test_article_url():
    assert Article("123", "", "").url == "https://pubmed.ncbi.nlm.nih.gov/123/"


def test_search(monkeypatch):
    requests = []

    def esearch(**params):
        requests.append(params)
        return StringIO()

    monkeypatch.setattr(pubmed.Entrez, "esearch", esearch)
    monkeypatch.setattr(pubmed.Entrez, "read", lambda _: {"IdList": ["1", "2"]})

    assert search("t cell", 5, "me@example.com") == ["1", "2"]
    assert requests == [{"db": "pubmed", "term": "t cell", "retmax": 5, "sort": "relevance"}]
    assert pubmed.Entrez.email == "me@example.com"


def test_fetch_in_batches(monkeypatch):
    requests = []

    def efetch(id, **_):
        requests.append(id)
        articles = [article_xml(pmid, pmid, abstract_xml("Text")) for pmid in id.split(",")]
        return BytesIO(articles_xml(*articles).encode())

    monkeypatch.setattr(pubmed, "FETCH_SIZE", 2)
    monkeypatch.setattr(pubmed.Entrez, "efetch", efetch)

    assert [article.pmid for article in fetch(["1", "2", "3"])] == ["1", "2", "3"]
    assert requests == ["1,2", "3"]


@pytest.mark.parametrize(
    ("function", "call"),
    [("esearch", lambda: search("term", 5)), ("efetch", lambda: fetch(["1"]))],
)
def test_connection_error(monkeypatch, function, call):
    def fail(**_):
        raise URLError("no connection")

    monkeypatch.setattr(pubmed.Entrez, function, fail)

    with pytest.raises(PubMedError, match="no connection"):
        call()
