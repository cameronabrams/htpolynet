"""Every htpolynet command line in the shipped Claude skill parses with the real CLI."""
import re
import shlex
from importlib import resources

import pytest

from htpolynet import cli


def _commands():
    text = resources.files('htpolynet.resources.claude').joinpath('SKILL.md').read_text()
    fenced = False
    for line in text.splitlines():
        if line.lstrip().startswith('```'):
            fenced = not fenced
            continue
        line = line.split('#')[0].strip()
        if line.startswith('$ '):
            line = line[2:]
        if fenced and line.startswith('htpolynet '):
            yield line
    # inline `htpolynet ...` spans outside fences too
    for span in re.findall(r'`(htpolynet [^`]+)`', text):
        if '<' not in span and '...' not in span:
            yield span


@pytest.mark.parametrize('line', list(_commands()))
def test_skill_command_parses(line, monkeypatch):
    cli._build_parser().parse_args(shlex.split(line)[1:])


def test_the_skill_has_commands_to_check():
    assert len(list(_commands())) >= 5
