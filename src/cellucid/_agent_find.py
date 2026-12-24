"""
Finding a tool by what it does, for an agent app that loads every tool it is
told of: ``cellucid mcp`` gives it the everyday tools and this search
(``cellucid_find_tools``). An app that searches itself (Claude Code) is given
the whole list.

A word of the request counts by how few tools have it, and by where: in the
tool's name, its title or its description. cellucid-r's ``R/mcp.R`` ranks the
same way, and so does the web app's chat bar (``agent/bridge/find-tools.js``);
the shared ``tests/fixtures/find_tools.json`` holds all three to it.
"""

from __future__ import annotations

import math
import re
from collections.abc import Sequence
from typing import Any

#: How many tools a search answers with, whole: their definitions are what an agent reads before it calls one.
BEST = 5
#: How many more it names, with their titles: a person's word for a thing is often not the tool's ("close" a view that
#: is removed), so the tool that fits stands below the best, and an agent that does not see it says that there is none.
MORE = 15
#: How many a name there is not is answered with: those its own words fit best.
NEAR = 3


def _words(text: str) -> list[str]:
    """The words of a text, in lower case, a plural as its singular."""
    return [word[:-1] if len(word) > 3 and word.endswith("s") else word for word in re.findall(r"[a-z0-9]+", text.lower())]


def _holds(words: set[str], word: str) -> bool:
    """Whether ``word`` is among ``words``, or begins one of them (``normal`` of ``normalize``)."""
    return word in words or (len(word) > 3 and any(each.startswith(word) for each in words))


def find_tools(tools: Sequence[dict[str, Any]], request: str, most: int = BEST) -> list[dict[str, Any]]:
    """The tools that fit ``request`` best, the best first."""
    told = [(set(_words(tool["name"])), set(_words(tool["title"])), set(_words(tool["description"]))) for tool in tools]
    scores = [0.0] * len(tools)
    for word in dict.fromkeys(_words(request)):
        found = [4 if _holds(name, word) else 2 if _holds(title, word) else 1 if _holds(description, word) else 0 for name, title, description in told]
        rarity = math.log((1 + len(tools)) / (1 + sum(points > 0 for points in found)))
        scores = [score + points * rarity for score, points in zip(scores, found, strict=True)]
    # Rounded, so that two languages' sums rank alike; the list's order between equals.
    ranked = sorted(range(len(tools)), key=lambda place: (-round(scores[place], 6), place))
    return [tools[place] for place in ranked[:most] if scores[place] > 0]


def named_tools(tools: Sequence[dict[str, Any]], names: Sequence[str]) -> tuple[list[dict[str, Any]], dict[str, list[str]]]:
    """The tools of these names; for each name there is not, the names nearest
    to it: an agent that guesses a name is a word away from the tool."""
    known = {tool["name"]: tool for tool in tools}
    near = {name: [tool["name"] for tool in find_tools(tools, name, NEAR)] for name in names if name not in known}
    return [known[name] for name in names if name in known], near
