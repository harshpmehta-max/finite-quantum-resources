"""Integration tests for fqr.verifiers and fqr.cli."""
import json

from fqr.cli import main as cli_main
from fqr.verifiers import verify_paper_1, verify_paper_2, verify_paper_3


def test_verify_paper_1_all_pass():
    results = verify_paper_1()
    assert len(results) == 1
    assert all(r.passed for r in results)


def test_verify_paper_2_all_pass():
    results = verify_paper_2()
    assert len(results) == 4
    assert all(r.passed for r in results), [(r.name, r.summary) for r in results if not r.passed]


def test_verify_paper_3_all_pass():
    results = verify_paper_3()
    assert len(results) == 2
    assert all(r.passed for r in results), [(r.name, r.summary) for r in results if not r.passed]


def test_cli_calc_subcommands(capsys):
    assert cli_main(["calc", "beta-swap", "--z", "1/2", "--s", "7"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["exact_error"] == "1/127"

    assert cli_main(["calc", "loss-ranks", "--q", "128"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["ranks"]["independent_erasure"] == 16642

    assert cli_main(["calc", "thermal-floor", "--x", "1"]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["exact_floor"] == "1/1764"


def test_cli_verify_paper_1_json(capsys):
    assert cli_main(["verify", "--paper", "1", "--json"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert len(data) == 1 and data[0]["passed"] is True
