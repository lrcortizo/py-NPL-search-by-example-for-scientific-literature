"""Search and download of PubMed articles with the NCBI E-utilities."""

import logging
import warnings
import xml.etree.ElementTree as ET
from collections.abc import Iterable
from dataclasses import dataclass
from http.client import HTTPException
from itertools import islice

from Bio import Entrez

logger = logging.getLogger(__name__)

FETCH_SIZE = 200


class PubMedError(Exception):
    """PubMed can't be queried or its response is not valid."""


@dataclass(frozen=True)
class Article:
    pmid: str
    title: str
    abstract: str

    @property
    def url(self) -> str:
        return f"https://pubmed.ncbi.nlm.nih.gov/{self.pmid}/"


def search(term: str, max_results: int, email: str | None = None) -> list[str]:
    """Return the PubMed IDs that match a search term, sorted by relevance."""
    _identify(email)
    try:
        with Entrez.esearch(db="pubmed", term=term, retmax=max_results, sort="relevance") as handle:
            pmids = [str(pmid) for pmid in Entrez.read(handle)["IdList"]]
    except (OSError, HTTPException, RuntimeError, ValueError) as error:
        raise PubMedError(f"PubMed could not be searched: {error}") from error
    logger.info("%d articles found for '%s'", len(pmids), term)
    return pmids


def fetch(pmids: Iterable[str], email: str | None = None) -> list[Article]:
    """Download the articles. Those without an abstract are left out, as they can't be compared."""
    _identify(email)
    articles = []
    remaining = iter(pmids)
    while batch := list(islice(remaining, FETCH_SIZE)):
        logger.info("Downloading %d articles", len(batch))
        try:
            with Entrez.efetch(db="pubmed", id=",".join(batch), retmode="xml") as handle:
                articles += parse_articles(handle.read())
        except (OSError, HTTPException) as error:
            raise PubMedError(f"The articles could not be downloaded: {error}") from error
    return articles


def parse_articles(xml: str | bytes) -> list[Article]:
    """Read the articles with an abstract from a PubMed XML."""
    try:
        root = ET.fromstring(xml)
    except ET.ParseError as error:
        raise PubMedError(f"PubMed returned an invalid response: {error}") from error

    articles = []
    for element in root.iter("PubmedArticle"):
        article = Article(
            pmid=_text(element.findall("MedlineCitation/PMID")),
            title=_text(element.findall("MedlineCitation/Article/ArticleTitle")),
            abstract=_text(element.findall("MedlineCitation/Article/Abstract/AbstractText")),
        )
        if article.abstract:
            articles.append(article)
        else:
            logger.info("Article %s has no abstract", article.pmid)
    return articles


def _identify(email: str | None) -> None:
    Entrez.tool = "pubmed-query-by-example"
    Entrez.email = email
    if not email:
        # Biopython shows a long warning in every request
        warnings.filterwarnings("ignore", message=r"\s*Email address is not specified")


def _text(elements: Iterable[ET.Element]) -> str:
    """Join the text of the elements, including the one inside tags like <i> or <sup>."""
    return " ".join(" ".join("".join(element.itertext()).split()) for element in elements).strip()
