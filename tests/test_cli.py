import csv
import json
import sys
from pathlib import Path

import pytest

from pubmed_query_by_example import PubMedError, cli

sys.path.append(str(Path(__file__).parents[1] / "evaluation"))
from evaluate import load_articles  # noqa: E402


@pytest.fixture
def example(tmp_path):
    file = tmp_path / "example.txt"
    file.write_text("Engine and piston. The piston engine.", encoding="utf-8")
    return file


@pytest.fixture(autouse=True)
def pubmed(monkeypatch):
    articles = load_articles()
    monkeypatch.setattr(cli, "search", lambda *_: [article.pmid for article in articles] + ["99"])
    monkeypatch.setattr(cli, "fetch", lambda *_: articles)


def test_show_results(example, capsys):
    assert cli.main(["-s", "engine", "-f", str(example), "--top", "3"]) == 0

    output = capsys.readouterr().out
    assert output.count("https://pubmed.ncbi.nlm.nih.gov/") == 3
    assert "  1. " in output
    assert "Mechanics" in output
    assert "20 articles compared, 1 without abstract" in output


def test_show_coherence(example, capsys):
    assert cli.main(["-s", "engine", "-f", str(example), "-c", "-t", "3"]) == 0

    assert "coherence" in capsys.readouterr().out


def test_save_csv_in_new_folder(example, tmp_path):
    output = tmp_path / "new" / "results.csv"

    assert cli.main(["-s", "engine", "-f", str(example), "-o", str(output)]) == 0

    with output.open(encoding="utf-8", newline="") as file:
        rows = list(csv.DictReader(file))
    assert len(rows) == 20
    assert rows[0]["position"] == "1"
    assert rows[0]["title"] == "Mechanics"


def test_save_json(example, tmp_path):
    output = tmp_path / "results.json"

    assert cli.main(["-s", "engine", "-f", str(example), "-o", str(output)]) == 0

    assert json.loads(output.read_text(encoding="utf-8"))[0]["title"] == "Mechanics"


@pytest.mark.parametrize(
    "option",
    [["-n", "1"], ["-n", "10abc"], ["-n", "10001"], ["-t", "1"], ["-p", "0"], ["-o", "file.txt"]],
)
def test_invalid_options(example, option):
    with pytest.raises(SystemExit) as error:
        cli.main(["-s", "engine", "-f", str(example), *option])

    assert error.value.code == 2


def test_missing_example_file(tmp_path, capsys):
    assert cli.main(["-s", "engine", "-f", str(tmp_path / "missing.txt")]) == 1

    assert "missing.txt" in capsys.readouterr().err


def test_example_file_with_other_encoding(example, capsys):
    example.write_bytes("Raña".encode("latin-1"))

    assert cli.main(["-s", "engine", "-f", str(example)]) == 1
    assert "UTF-8" in capsys.readouterr().err


def test_search_without_results(example, capsys, monkeypatch):
    monkeypatch.setattr(cli, "search", lambda *_: [])

    assert cli.main(["-s", "engine", "-f", str(example)]) == 1
    assert "No articles found" in capsys.readouterr().err


def test_pubmed_error(example, capsys, monkeypatch):
    def fail(*_):
        raise PubMedError("no connection")

    monkeypatch.setattr(cli, "search", fail)

    assert cli.main(["-s", "engine", "-f", str(example)]) == 1
    assert "Error: no connection" in capsys.readouterr().err
