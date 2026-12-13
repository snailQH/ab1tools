"""The top-level help and --version of the command line."""
import sys

import pytest

import ab1tools
from ab1tools.cli import main


def run(monkeypatch, capsys, *argv):
    monkeypatch.setattr(sys, "argv", ["ab1tools", *argv])
    with pytest.raises(SystemExit) as stop:
        main()
    out = capsys.readouterr()
    return stop.value.code, out.out + out.err


@pytest.mark.parametrize("flag", ["--version", "-V"])
def test_version_flag_prints_the_installed_version(monkeypatch, capsys, flag):
    code, text = run(monkeypatch, capsys, flag)
    assert code == 0
    assert text.strip() == f"ab1tools {ab1tools.__version__}"


@pytest.mark.parametrize("argv", [(), ("--help",)])
def test_help_shows_version_web_app_and_credits(monkeypatch, capsys, argv):
    code, text = run(monkeypatch, capsys, *argv)
    assert code == (0 if argv else 1)
    assert f"ab1tools {ab1tools.__version__}" in text
    assert "https://snailqh.github.io/ab1tools/app/" in text
    assert "Mirror for China and the rest of Asia: https://nextseq.cn/en/tools/ab1tools" in text
    assert "developed by Qinghui Li and colleagues at AmpSeq LLC" in text
    assert "MIT licence" in text
    assert "https://github.com/snailQH/ab1tools" in text


def test_help_lines_are_not_rewrapped(monkeypatch, capsys):
    """Each address stays whole on its own line, whatever the terminal width."""
    monkeypatch.setenv("COLUMNS", "60")
    _, text = run(monkeypatch, capsys, "--help")
    lines = [line.strip() for line in text.splitlines()]
    assert "Open it: https://snailqh.github.io/ab1tools/app/" in lines
