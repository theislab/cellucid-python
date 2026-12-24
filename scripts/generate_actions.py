"""Write ``src/cellucid/jupyter/_actions_generated.py`` from the action catalog.

The catalog (``src/cellucid/action_catalog.json``) is the web app's
``catalogDocument`` of every action, byte for byte (its home is the web
repository's ``tests/fixtures/action-catalog.json``, written by
``scripts/generate-action-catalog.mjs``; ``tests/test_action_catalog.py``
compares the two files). Every action becomes one method of the
viewer (:class:`cellucid.jupyter.AnnDataViewer`, and so of the notebook
widget): its tool name (``color.by`` -> ``color_by``), its parameters as
typed keyword arguments, the one it is about by position too
(:func:`subject_of`), and a docstring made of its title, summary and the
description of each parameter. Each method calls ``self.act(type, ...)``,
which checks and converts the parameters by the catalog and sends one
``action`` command: nothing is written by hand per action.

    python scripts/generate_actions.py           # write the module
    python scripts/generate_actions.py --check   # exit 1 when it is stale

``tests/test_action_catalog.py`` fails while the committed module differs
from what this writes.
"""

from __future__ import annotations

import json
import keyword
import re
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
CATALOG_PATH = ROOT / "src" / "cellucid" / "action_catalog.json"
MODULE_PATH = ROOT / "src" / "cellucid" / "jupyter" / "_actions_generated.py"

#: What an action of each effect does, in its docstring.
_EFFECT_TEXT = {
    "state": "It changes the data's meaning (fields, labels, filters, highlights, results)",
    "view": "It changes how the cells are shown",
    "layout": "It changes the viewer's layout",
}


def python_name(name: str) -> str:
    """A parameter's keyword in Python: a keyword gets an underscore (``in_``)."""
    return f"{name}_" if keyword.iskeyword(name) or keyword.issoftkeyword(name) else name


def _types_of(schema: dict[str, Any]) -> list[str]:
    declared = schema.get("type")
    if declared is None:
        return []
    return list(declared) if isinstance(declared, list) else [declared]


def _annotated(schema: dict[str, Any], key: str) -> bool:
    return schema.get(key) is True or any(_annotated(sub, key) for sub in schema.get("oneOf", []))


def _literal(values: list[Any]) -> str:
    plain = [value for value in values if value is not None]
    parts = [f"Literal[{', '.join(repr(value) for value in plain)}]"] if plain else []
    if len(plain) != len(values):
        parts.append("None")
    return " | ".join(parts)


def _names_field(schema: dict[str, Any]) -> bool:
    """Whether a schema is a field's name (``_actions._names_field``)."""
    return set(schema.get("properties") or ()) == {"source", "key"}


def _sends_file(schema: dict[str, Any]) -> bool:
    """Whether a schema is a file by its content, as :func:`cellucid.library_file` makes one."""
    return any(sub.get("contentEncoding") == "base64" for sub in (schema.get("properties") or {}).values())


def _names_gene_set(schema: dict[str, Any]) -> bool:
    """Whether a schema is one named gene set (``_actions._names_gene_set``)."""
    return set(schema.get("properties") or ()) == {"name", "genes"}


#: One cell (``x-cell``) as a method takes it, in words: what it converts (``_actions._one_cell``).
_ONE_CELL_WORDS = "one cell: its 0-based row or its obs name"
#: A field (``{"source", "key"}``) as a method takes it, in words: what it converts (``_actions._named_in``).
_FIELD_WORDS = "an obs column's name (str) or a dict"
#: A file by its content (``_sends_file``) as a method takes it, in words: what makes it.
_FILE_WORDS = "a file of your own (cellucid.library_file())"
#: A gene set (``{"name", "genes"}``) as a method takes it, in words: what it converts (``_actions.action_params``).
_GENE_SET_WORDS = "a list of genes or a dict"


def annotation(schema: dict[str, Any]) -> str:
    """The Python type a parameter of this schema takes."""
    if schema.get("x-cell") is True:
        return "int | str | None" if "null" in _types_of(schema) else "int | str"
    if _annotated(schema, "x-cells"):
        nullable = "null" in _types_of(schema) or any("null" in _types_of(sub) for sub in schema.get("oneOf", []))
        return "CellsLike | None" if nullable else "CellsLike"
    if _annotated(schema, "x-values"):
        return "ValuesLike"
    if "const" in schema:
        return _literal([schema["const"]])
    if "enum" in schema:
        return _literal(list(schema["enum"]))
    if "oneOf" in schema:
        parts: list[str] = []
        for sub in schema["oneOf"]:
            for part in annotation(sub).split(" | "):
                if part not in parts:
                    parts.append(part)
        return " | ".join(parts)
    parts = []
    for kind in _types_of(schema):
        if kind == "string":
            parts.append("str")
        elif kind == "integer":
            parts.append("int")
        elif kind == "number":
            parts.append("float")
        elif kind == "boolean":
            parts.append("bool")
        elif kind == "null":
            parts.append("None")
        elif kind == "object":
            named = "str | " if _names_field(schema) else "Sequence[str] | " if _names_gene_set(schema) else ""
            parts.append(f"{named}Mapping[str, Any]")
        elif kind == "array":
            parts.append(f"Sequence[{annotation(schema['items'])}]")
    if not parts:
        return "Any"
    # None last, as Python writes optional types.
    return " | ".join([part for part in parts if part != "None"] + [part for part in parts if part == "None"])


_RST_SPECIAL = re.compile(r"([\\*`|])")
_RST_UNDERSCORE = re.compile(r"(\w)_(?=\W|$)")


def rst(text: str) -> str:
    """Catalog text as reStructuredText that reads as written."""
    return _RST_UNDERSCORE.sub(r"\1\\_", _RST_SPECIAL.sub(r"\\\1", text))


def _type_words(schema: dict[str, Any]) -> str:
    """A parameter's type, as the docstring says it."""
    if schema.get("x-cell") is True:
        return _ONE_CELL_WORDS + (" or None" if "null" in _types_of(schema) else "")
    if _annotated(schema, "x-cells"):
        return "cells (rows, a boolean mask or obs names)"
    if _annotated(schema, "x-values"):
        return "array of numbers"
    if "const" in schema:
        return json.dumps(schema["const"])
    if "enum" in schema:
        return "{" + ", ".join(json.dumps(value) for value in schema["enum"]) + "}"
    if "oneOf" in schema:
        return " or ".join(dict.fromkeys(_type_words(sub) for sub in schema["oneOf"]))
    if _sends_file(schema):
        return _FILE_WORDS
    words = {
        "string": "str", "integer": "int", "number": "float", "boolean": "bool",
        "null": "None", "array": "list",
        "object": _FIELD_WORDS if _names_field(schema) else _GENE_SET_WORDS if _names_gene_set(schema) else "dict",
    }
    return " or ".join(words[kind] for kind in _types_of(schema)) or "any"


def _object_forms(schema: dict[str, Any]) -> list[dict[str, Any]]:
    """The forms of a parameter that are objects with keys a person gives (a file is made whole): itself, or those of its ``oneOf``."""
    forms = [schema] if "object" in _types_of(schema) else [
        sub for sub in schema.get("oneOf", []) if "object" in _types_of(sub)
    ]
    return [form for form in forms if form.get("properties") and not _sends_file(form)]


def _keys_of(schema: dict[str, Any]) -> tuple[str, list[tuple[str, dict[str, Any], str]]]:
    """The keys of an object parameter.

    What to give first, where its forms are told apart by the keys they need;
    then each key with its schema and when it is given. A key that is one
    fixed value in each form (``mode``) tells the forms apart by itself: it is
    said once with all its values, and a key of one form alone goes with that
    value.
    """
    forms = _object_forms(schema)
    needs = [list(form.get("required", [])) for form in forms]
    named = list(dict.fromkeys(key for form in forms for key in form["properties"]))
    held = {key: [form["properties"][key] for form in forms if key in form["properties"]] for key in named}
    telling = next((
        key for key in named if len(forms) > 1 and len(held[key]) == len(forms) and all("const" in each for each in held[key])
    ), None)
    keys = []
    for key in named:
        words = [] if any(key in need for need in needs) else ["optional"]
        if telling is not None and len(held[key]) < len(forms):
            values = [json.dumps(form["properties"][telling]["const"]) for form in forms if key in form["properties"]]
            words.append(f"with ``{telling}`` {' or '.join(values)}")
        merged = {"enum": [each["const"] for each in held[key]]} if key == telling else held[key][0]
        keys.append((key, merged, ", ".join(words)))
    either = "" if len(forms) < 2 or telling is not None else (
        "Either " + ", or ".join(" and ".join(f"``{key}``" for key in need) for need in needs) + "."
    )
    return either, keys


def _keys_sentence(schema: dict[str, Any]) -> str:
    """The keys of an object parameter in a sentence: each with its type and when it is given."""
    either, keys = _keys_of(schema)
    if not keys:
        return ""
    said = ", ".join(f"``{key}`` ({'; '.join(filter(None, [rst(_type_words(sub)), when]))})" for key, sub, when in keys)
    return f" {either} Keys: {said}." if either else f" Keys: {said}."


def _keys_list(schema: dict[str, Any]) -> list[str] | None:
    """The keys of an object parameter as a list, an item each with what it means; None where none says."""
    _, keys = _keys_of(schema)
    if not any("description" in sub for _, sub, _ in keys):
        return None
    items = []
    for key, sub, when in keys:
        text = rst(sub.get("description", "")).strip()
        head = f"``{key}`` : {rst(_type_words(sub))}{f' ({when})' if when else ''}."
        nested = "" if _names_field(sub) or _names_gene_set(sub) else _keys_sentence(sub)
        items.append(f"{head} {text}{'' if not text or text.endswith('.') else '.'}{nested}".strip())
    return items


def _wrap(text: str, indent: str, width: int = 96) -> list[str]:
    words = text.split()
    lines: list[str] = []
    line = ""
    for word in words:
        if line and len(indent) + len(line) + 1 + len(word) > width:
            lines.append(indent + line)
            line = word
        else:
            line = f"{line} {word}" if line else word
    if line:
        lines.append(indent + line)
    return lines


_SCALARS = (bool, int, float, str, type(None))


def _default_of(schema: dict[str, Any]) -> str | None:
    """A parameter's Python default: its scalar schema default, else OMIT."""
    if "default" in schema and isinstance(schema["default"], _SCALARS):
        return repr(schema["default"])
    return None


def subject_of(schema: dict[str, Any]) -> str | None:
    """The parameter an action is about, which its method takes by position too: ``color_by("leiden")``.

    It is the first one the action requires (the catalog lists them in the
    order a person says them, which cellucid-r's functions take them in). A
    flag is not one: ``history_clear(True)`` says nothing of what is true.
    """
    required = schema.get("required", [])
    return None if not required or "boolean" in _types_of(schema["properties"][required[0]]) else str(required[0])


def is_picture(action: dict[str, Any]) -> bool:
    """Whether the outcome is a picture (as ``_actions.is_picture`` says it)."""
    return "png" in (action.get("result") or {}).get("properties", {})


def writes_file(action: dict[str, Any]) -> bool:
    """Whether the action takes ``save_to`` (as ``_actions.writes_file`` says it)."""
    return action.get("confirm") == "writes-file" or is_picture(action)


def _save_to_words(action: dict[str, Any]) -> str:
    """What ``save_to`` is, for an action that writes a file or draws a picture."""
    picture = is_picture(action)
    formats = action["params"].get("properties", {}).get("format", {}).get("enum")
    return (
        f"Where to write the {'picture, a PNG,' if picture else 'file'} on this computer: a file's path (a file there is "
        f"replaced, its folders are made{', and its ending chooses the ``format``' if formats else ''}), or a folder, for the file "
        "under its own name, numbered where that is taken. The outcome's ``saved`` is then its path"
        + (", in place of ``png``. Optional: left out, the outcome holds the picture." if picture
           else ". Optional: left out, the browser downloads the file.")
    )


def method_source(action: dict[str, Any]) -> str:
    """One generated method."""
    schema = action["params"]
    properties: dict[str, Any] = schema.get("properties", {})
    required = list(schema.get("required", []))
    optional = [name for name in properties if name not in required]
    subject = subject_of(schema)
    saves = writes_file(action)
    signature = ["self"]
    if len(properties) + saves > (0 if subject is None else 1):
        signature.append("*")
    for name in required:
        signature.insert(1 if name == subject else len(signature), f"{python_name(name)}: {annotation(properties[name])}")
    for name in optional:
        default = _default_of(properties[name])
        # The format left out is the one the path's ending says.
        if default is None or (saves and name == "format"):
            signature.append(f"{python_name(name)}: {annotation(properties[name])} | Omit = OMIT")
        else:
            signature.append(f"{python_name(name)}: {annotation(properties[name])} = {default}")
    if saves:
        if "save_to" in properties:
            raise ValueError(f"{action['type']}: its own save_to would hide where its file goes")
        signature.append("save_to: str | os.PathLike[str] | None = None")
    tool = action["tool"]
    if not tool.isidentifier() or keyword.iskeyword(tool):
        raise ValueError(f"{action['type']}: {tool!r} is not a method name")

    doc = [f"{rst(action['title'])}.", "", *_wrap(rst(action["summary"]), "")]
    doc.append("")
    if action["effect"] == "read":
        effect = (
            f"Action ``{action['type']}``. It reads only and changes nothing; "
            "``request.result()`` is what it reads."
        )
    elif action["effect"] == "control":
        effect = (
            f"Action ``{action['type']}``. It stops work under way in the viewer at once, also while "
            "the request that started it is still waiting; that work's own step records what it "
            "changed, so this records no step; ``request.result()`` is its outcome."
        )
    elif action["effect"] == "history":
        effect = (
            f"Action ``{action['type']}``. It moves the viewer's history, as the person's Undo, Redo "
            "or a click on a step does, and records no step; ``request.result()`` is its outcome."
        )
    elif action["effect"] == "dataset":
        effect = (
            f"Action ``{action['type']}``. It opens another dataset in place of the one the viewer "
            "shows, as an agent in the viewer does. A notebook's viewer shows the dataset its notebook "
            "serves, so the viewer refuses it from Python: show another dataset with "
            ":func:`cellucid.show_anndata` or :func:`cellucid.serve_anndata`."
        )
    elif action["effect"] == "outside":
        effect = (
            f"Action ``{action['type']}``. It acts outside the viewer's state and history, which Undo "
            "does not take back, and records no step; ``request.result()`` is its outcome."
        )
        if action.get("confirm") == "publishes":
            effect += (
                " It publishes for others to see, so the viewer asks the person first, from Python too, "
                "as when an agent runs it; ``request.result()`` waits for their answer (call it again if "
                "its timeout passes first)."
            )
    else:
        effect = (
            f"Action ``{action['type']}``. {_EFFECT_TEXT[action['effect']]}, as one step of the viewer's "
            "history, which the person can undo; ``request.result()`` is its outcome and "
            "``request.step`` the step."
        )
    doc.extend(_wrap(effect, ""))
    if properties or saves:
        doc.extend(["", "Parameters", "----------"])
        for name in [*required, *optional]:
            sub = properties[name]
            doc.append(f"{python_name(name)} : {rst(_type_words(sub))}")
            # A parameter every tool is told of once (``x-doc``) carries its words for people here.
            text = rst(sub.get("description") or sub.get("x-doc", "")).strip()
            if text and not text.endswith("."):
                text += "."
            items = _keys_list(sub)
            text += _keys_sentence(sub) if items is None else f" {_keys_of(sub)[0]}".rstrip()
            if name in optional:
                default = _default_of(sub)
                text += (
                    " Optional: left out, " + ("the ending of ``save_to``, else " if saves and name == "format" else "") + "the viewer decides."
                    if default is None
                    else f" Default: the ending of ``save_to``, else ``{default}``." if saves and name == "format"
                    else f" Default ``{default}``."
                )
            if items is not None:
                text += " Keys:"
            doc.extend(_wrap(text.strip() or "See the action's summary.", "    "))
            for item in items or []:
                first, *rest = _wrap(item, "      ")
                doc.extend([*([""] if item is items[0] else []), f"    - {first.lstrip()}", *rest])
    if saves:
        doc.append("save_to : str or os.PathLike")
        doc.extend(_wrap(_save_to_words(action), "    "))
    doc.extend([
        "",
        "Returns",
        "-------",
        "ActionRequest",
        *_wrap(
            "The request, sent at once (or as soon as the viewer connects). In a notebook widget "
            "its answer arrives once the cell has finished: collect it in a later cell.",
            "    ",
        ),
    ])
    body_doc = "\n".join(f"        {line}" if line else "" for line in doc)
    if '"""' in body_doc:
        raise ValueError(f"{action['type']}: its text holds a triple quote")
    args = ", ".join(f"{name}={python_name(name)}" if name.isidentifier() and not keyword.iskeyword(name)
                     else f"**{{{name!r}: {python_name(name)}}}" for name in [*required, *optional])
    if saves:
        args = f"{args}, save_to=save_to" if args else "save_to=save_to"
    call = f'self.act({action["type"]!r}{", " + args if args else ""})'
    lines = [f"    def {tool}("]
    lines.extend(f"        {part}," for part in signature)
    lines.append("    ) -> ActionRequest:")
    lines.append('        r"""' + body_doc.lstrip())
    lines.append('        """')
    lines.append(f"        return {call}")
    return "\n".join(lines)


HEADER = '''"""The viewer's methods, one per action of the catalog: generated, do not edit.

Written by ``scripts/generate_actions.py`` from ``cellucid/action_catalog.json``
(the web app's action catalog). Each method sends one
``action`` command through :meth:`AnnDataViewer.act`, which checks and converts
its parameters by the catalog, and returns its :class:`ActionRequest`.
"""

from __future__ import annotations

{imports}

if TYPE_CHECKING:
    from ._viewer import ActionRequest


class ViewerActions:
    """Every action of the catalog as a method (mixed into the viewer)."""

    __slots__ = ()

    if TYPE_CHECKING:

        def act(self, action: str, /, **params: Any) -> ActionRequest: ...
'''


def render(catalog_text: str) -> str:
    """The module's text for a catalog document."""
    document = json.loads(catalog_text)
    if document.get("schema") != 1:
        raise ValueError("The action catalog must be schema 1")
    methods = [method_source(action) for action in sorted(document["actions"], key=lambda entry: entry["tool"])]
    body = "\n\n".join(methods)

    def used(*names: str) -> list[str]:
        return [name for name in names if re.search(rf"\b{name}\b", body) is not None]

    groups = [
        ("collections.abc", used("Mapping", "Sequence")),
        ("typing", ["TYPE_CHECKING", "Any", *used("Literal")]),
    ]
    imports = ["import os"] if used("os") else []
    imports += [f"from {module} import {', '.join(names)}" for module, names in groups if names]
    local = used("OMIT", "CellsLike", "Omit", "ValuesLike")
    text = (
        HEADER.replace(
            "{imports}", "\n".join(imports) + ("\n\nfrom ._actions import " + ", ".join(local) if local else "")
        )
        + "\n"
        + body
        + "\n"
    )
    return text


def main(argv: list[str]) -> int:
    check = "--check" in argv
    unknown = [argument for argument in argv if argument != "--check"]
    if unknown:
        print(f"Unknown argument {unknown[0]}; the only one is --check", file=sys.stderr)
        return 2
    text = render(CATALOG_PATH.read_text(encoding="utf-8"))
    current = MODULE_PATH.read_text(encoding="utf-8") if MODULE_PATH.exists() else None
    if current == text:
        print(f"current {MODULE_PATH.relative_to(ROOT)}")
        return 0
    if check:
        print(f"stale   {MODULE_PATH.relative_to(ROOT)}: run python scripts/generate_actions.py")
        return 1
    MODULE_PATH.write_text(text, encoding="utf-8")
    print(f"wrote   {MODULE_PATH.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
