"""Command line interface."""

import argparse
import csv
import json
import logging
import os
import sys
from collections.abc import Sequence
from pathlib import Path

from .pubmed import PubMedError, fetch, search
from .similarity import DEFAULT_TOPICS, MIN_TOPICS, Ranking, RankingError, rank
from .text import DEFAULT_MIN_FREQUENCY

DEFAULT_RESULTS = 100
# Limit of the PubMed API
MAX_RESULTS = 10_000
OUTPUT_FORMATS = (".csv", ".json")


def main(argv: Sequence[str] | None = None) -> int:
    args = _parse_args(argv)
    logging.basicConfig(format="%(message)s")
    # Only the messages of this package, because the ones of gensim are too many
    logging.getLogger(__package__).setLevel(logging.INFO if args.verbose else logging.WARNING)
    if not args.email:
        print("NCBI asks for a contact email: use --email or NCBI_EMAIL", file=sys.stderr)
    try:
        example = args.file.read_text(encoding="utf-8")
        pmids = search(args.search, args.results, args.email)
        if not pmids:
            print(f"No articles found for '{args.search}'", file=sys.stderr)
            return 1
        articles = fetch(pmids, args.email)
        ranking = rank(
            articles,
            example,
            args.topics,
            use_coherence=args.coherence,
            min_frequency=args.min_frequency,
            processors=args.processors,
        )
        _print_ranking(ranking, args.top)
        print(f"\n{len(articles)} articles compared, {len(pmids) - len(articles)} without abstract")
        if args.output:
            _save_ranking(ranking, args.output)
            print(f"Results saved in {args.output}")
    except UnicodeDecodeError:
        print(f"Error: {args.file} is not a UTF-8 text file", file=sys.stderr)
        return 1
    except (OSError, PubMedError, RankingError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


def _parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="pubmed-qbe",
        description="Find the PubMed articles that are most similar to an example text.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-s", "--search", required=True, type=_search_term, help="PubMed search")
    parser.add_argument("-f", "--file", required=True, type=Path, help="text file with the example")
    parser.add_argument(
        "-n",
        "--results",
        type=_integer(2, MAX_RESULTS),
        default=DEFAULT_RESULTS,
        help="articles to download and compare",
    )
    parser.add_argument("--top", type=_integer(1), default=10, help="articles to show")
    parser.add_argument(
        "-o", "--output", type=_output_file, help="CSV or JSON file to save all the results"
    )
    parser.add_argument(
        "-t",
        "--topics",
        type=_integer(MIN_TOPICS),
        default=DEFAULT_TOPICS,
        help="topics of the model, or the maximum to try with --coherence",
    )
    parser.add_argument(
        "-c",
        "--coherence",
        action="store_true",
        help="choose the number of topics by their coherence (slower)",
    )
    parser.add_argument(
        "--min-frequency",
        type=_integer(1),
        default=DEFAULT_MIN_FREQUENCY,
        help="times that a word must appear in a text to be used",
    )
    parser.add_argument(
        "-p", "--processors", type=_integer(1), default=1, help="processes used by --coherence"
    )
    parser.add_argument(
        "--email",
        default=os.environ.get("NCBI_EMAIL"),
        help="contact email that NCBI asks for, also read from NCBI_EMAIL",
    )
    parser.add_argument("-v", "--verbose", action="store_true", help="show the progress")
    return parser.parse_args(argv)


def _search_term(value: str) -> str:
    if not value.strip():
        raise argparse.ArgumentTypeError("it can't be empty")
    return value.strip()


def _integer(minimum: int, maximum: int | None = None):
    def parse(value: str) -> int:
        try:
            number = int(value)
        except ValueError:
            raise argparse.ArgumentTypeError(f"'{value}' is not an integer") from None
        if number < minimum:
            raise argparse.ArgumentTypeError(f"it must be at least {minimum}")
        if maximum is not None and number > maximum:
            raise argparse.ArgumentTypeError(f"it must be at most {maximum}")
        return number

    return parse


def _output_file(value: str) -> Path:
    path = Path(value)
    if path.suffix.lower() not in OUTPUT_FORMATS:
        raise argparse.ArgumentTypeError(f"the extension must be {' or '.join(OUTPUT_FORMATS)}")
    return path


def _print_ranking(ranking: Ranking, top: int) -> None:
    if ranking.coherence is not None:
        print(f"Topics: {ranking.topics} (coherence {ranking.coherence:.4f})\n")
    for position, result in enumerate(ranking.results[:top], start=1):
        print(f"{position:>3}. {result.similarity:.3f}  {result.article.title}")
        print(f"            {result.article.url}")


def _save_ranking(ranking: Ranking, path: Path) -> None:
    rows = [
        {
            "position": position,
            "similarity": round(result.similarity, 6),
            "pmid": result.article.pmid,
            "title": result.article.title,
            "url": result.article.url,
        }
        for position, result in enumerate(ranking.results, start=1)
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix.lower() == ".json":
        path.write_text(json.dumps(rows, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        return
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
