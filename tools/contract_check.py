#!/usr/bin/env python
"""Compare the live genomeblocks package with the class-reference specification.

The specification is a folder of Markdown pages (``01-intervals.md`` ...
``10-functions-motifs.md`` plus ``README.md``). Every public class member or
module function is one ``###`` entry whose fenced ``python`` block holds its
signature. This script parses every numbered page into entries, checks the
entry count of each page against the README table, resolves each entry in the
package of this worktree and classifies it:

    ok        exists; same parameter names, order, kinds and defaults
    differs   exists; each difference is listed
    missing   class, module or member not found (import errors included)
    skipped   unnamed entry (``### Container protocol`` ...), with the reason
    error     parsing or resolving this entry raised; exit code 1 even with --baseline

Public names a documented class or module defines but no entry or state table
names are reported separately ("undocumented"); they do not affect the exit code.

    python tools/contract_check.py                       # table; exit 1 on missing/differs
    python tools/contract_check.py --page 01 --page 04   # some pages only
    python tools/contract_check.py --baseline --json tools/contract_baseline.json

Annotations and return annotations are ignored. Defaults are compared by value
when both sides evaluate with ``ast.literal_eval``, else by normalised source text.
"""
from __future__ import annotations

import argparse
import ast
import dataclasses
import importlib
import inspect
import json
import os
import pkgutil
import re
import sys
import textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT_REFERENCE = str(ROOT.parent / "genomeblocks" / "reference")    # the checkout that holds the specification, next to this one
PACKAGE = "genomeblocks"

IDENT = r"[A-Za-z_]\w*"
DOTTED = re.compile(rf"{IDENT}(?:\.{IDENT})*")
GB_PATH = re.compile(rf"genomeblocks(?:\.{IDENT})*(?:\.\{{[^}}]*\}})?")
STATUS_RANK = {"ok": 0, "skipped": 1, "differs": 2, "missing": 3, "error": 4}


# --------------------------------------------------------------------------
# Markdown: pages, sections, entries
# --------------------------------------------------------------------------

def scan(text: str, i: int = 0):
    """Walk ``text`` from ``i`` outside string literals, tracking bracket depth.

    Yields ``(index, char, depth)`` for every character that is not inside a
    string; ``depth`` is the bracket depth after that character.
    """
    depth, quote = 0, ""
    n = len(text)
    while i < n:
        c = text[i]
        if quote:
            if c == "\\":
                i += 2
                continue
            if text.startswith(quote, i):
                i += len(quote)
                quote = ""
                continue
            i += 1
            continue
        if c in "\"'":
            quote = c * 3 if text.startswith(c * 3, i) else c
            i += len(quote)
            continue
        if c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
        yield i, c, depth
        i += 1


def split_comment(line: str) -> tuple[str, str]:
    for i, c, _ in scan(line):
        if c == "#":
            return line[:i], line[i + 1:].strip()
    return line, ""


def bracket_depth(text: str) -> int:
    depth = 0
    for _, _, depth in scan(text):
        pass
    return depth


def top_level_split(text: str, sep: str) -> list[str]:
    parts, last = [], 0
    for i, c, depth in scan(text):
        if depth == 0 and text.startswith(sep, i):
            parts.append(text[last:i])
            last = i + len(sep)
    parts.append(text[last:])
    return parts


def find_top_level(text: str, token: str) -> int:
    for i, c, depth in scan(text):
        if depth == 0 and text.startswith(token, i):
            return i
    return -1


@dataclasses.dataclass
class Section:
    title: str
    line: int
    kind: str              # "class", "module" or "other"
    target: str | None     # class name or module path
    paths: list            # genomeblocks.* paths named before the first entry
    state_names: set
    entries: list


def parse_heading(text: str):
    """``### `Loci.tile` / `Loci.tile_genome` (alias `x`)`` -> (tokens, aliases)."""
    aliases: list[str] = []

    def paren(m):
        aliases.extend(t for t in re.findall(r"`([^`]+)`", m.group(0)) if re.fullmatch(IDENT, t))
        return " "

    stripped = re.sub(r"\([^()]*\)", paren, text)
    tokens = [t for t in re.findall(r"`([^`]+)`", stripped) if DOTTED.fullmatch(t)]
    return tokens, aliases


def read_state_table(lines: list[str], start: int) -> set:
    """Names in the first column of the table that follows ``**State**``."""
    names: set = set()
    started = False
    for line in lines[start:]:
        s = line.strip()
        if s.startswith("|"):
            started = True
            cells = [c.strip() for c in s.strip("|").split("|")]
            if cells and not set(cells[0]) <= set("-: "):
                names.update(t for t in re.findall(r"`([^`]+)`", cells[0]) if re.fullmatch(IDENT, t))
        elif s and (started or not s.startswith("**State**")):
            break
    return names


def parse_page(path: Path):
    lines = path.read_text(encoding="utf-8").split("\n")
    sections: list[Section] = []
    entries: list[dict] = []
    in_fence = False
    sec: Section | None = None
    entry: dict | None = None
    pending_block: list | None = None   # code block being read for the current entry

    for i, line in enumerate(lines):
        lineno = i + 1
        if line.startswith("```"):
            if not in_fence:
                in_fence = True
                if entry is not None and entry["block"] is None:
                    pending_block = []
            else:
                in_fence = False
                if pending_block is not None:
                    entry["block"] = pending_block
                    pending_block = None
            continue
        if in_fence:
            if pending_block is not None:
                pending_block.append((lineno, line))
            continue
        if line.startswith("## "):
            title = line[3:].strip()
            m = re.fullmatch(r"`([^`]+)`", title)
            if m and m.group(1).startswith(PACKAGE + "."):
                kind, target = "module", m.group(1)
            elif m and re.fullmatch(IDENT, m.group(1)):
                kind, target = "class", m.group(1)
            else:
                kind, target = "other", None
            sec = Section(title, lineno, kind, target, [], set(), [])
            sections.append(sec)
            entry = None
            continue
        if line.startswith("### "):
            heading = line[4:].strip()
            tokens, aliases = parse_heading(heading)
            entry = {"line": lineno, "heading": heading, "tokens": tokens,
                     "aliases": aliases, "block": None, "section": sec}
            entries.append(entry)
            if sec is not None:
                sec.entries.append(entry)
            continue
        if sec is None:
            continue
        if entry is None:   # section intro, before the first entry
            sec.paths.extend(GB_PATH.findall(" ".join(re.findall(r"`([^`]+)`", line))))
            if line.startswith("**State**"):
                sec.state_names |= read_state_table(lines, i)
            sec.state_names.update(re.findall(r"Public attribute `(\w+)`", line))
    return sections, entries


def parse_readme(path: Path) -> dict:
    counts = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        m = re.match(r"\|\s*\[(\d\d)-[^\]]*\.md\]\([^)]*\)\s*\|.*\|\s*(\d+)\s*\|\s*$", line)
        if m:
            counts[m.group(1)] = int(m.group(2))
    return counts


# --------------------------------------------------------------------------
# Signatures
# --------------------------------------------------------------------------

def logical_lines(block: list) -> list[dict]:
    """Join continuation lines; split on top-level ``;``. Comments stay attached."""
    out, cur, comments, first, depth = [], "", [], 0, 0

    def flush():
        if cur.strip():
            for part in top_level_split(cur, ";"):
                if part.strip():
                    out.append({"line": first, "text": " ".join(part.split()),
                                "comment": " ".join(comments)})

    for lineno, raw in block:
        code, comment = split_comment(raw)
        if not code.strip():
            if comment and cur:
                comments.append(comment)
            continue
        if cur and depth <= 0 and not code.strip().startswith("->"):
            flush()
            cur, comments = "", []
        if not cur:
            first = lineno
        cur += " " + code.strip()
        if comment:
            comments.append(comment)
        depth = bracket_depth(cur)
    flush()
    return out


def params_from_ast(args: ast.arguments) -> list[dict]:
    res = []
    pos = args.posonlyargs + args.args
    defaults = [None] * (len(pos) - len(args.defaults)) + list(args.defaults)
    for k, (a, d) in enumerate(zip(pos, defaults)):
        kind = "positional-only" if k < len(args.posonlyargs) else "positional"
        res.append({"name": a.arg, "kind": kind, "default": None if d is None else ast.unparse(d)})
    if args.vararg:
        res.append({"name": args.vararg.arg, "kind": "var-positional", "default": None})
    for a, d in zip(args.kwonlyargs, args.kw_defaults):
        res.append({"name": a.arg, "kind": "keyword-only", "default": None if d is None else ast.unparse(d)})
    if args.kwarg:
        res.append({"name": args.kwarg.arg, "kind": "var-keyword", "default": None})
    return res


def parse_signature(text: str) -> dict:
    """One documented signature -> form, callee, parameters (or the parse error)."""
    sig = {"text": text, "form": None, "callee": None, "params": None, "error": None}
    arrow = find_top_level(text, "->")
    head = (text[:arrow] if arrow >= 0 else text).strip()
    m = re.match(rf"({DOTTED.pattern})\s*\(", head)
    if m and head.endswith(")") and bracket_depth(head[:m.end()]) == 1:
        close = None
        for i, c, depth in scan(head, m.end() - 1):
            if c == ")" and depth == 0:
                close = i
                break
        if close == len(head) - 1:
            sig["form"], sig["callee"] = "call", m.group(1)
            try:
                tree = ast.parse(f"def _f({head[m.end():close]}):\n    pass")
                sig["params"] = params_from_ast(tree.body[0].args)
            except SyntaxError as e:
                sig["form"], sig["error"] = "unparsable", f"SyntaxError: {e.msg}"
            return sig
    m = re.fullmatch(rf"({DOTTED.pattern})\s*=\s*(.+)", head)
    if m and not head.startswith("=") and "==" not in head:
        sig["form"], sig["callee"] = "setter", m.group(1)
        return sig
    if DOTTED.fullmatch(head):
        sig["form"], sig["callee"] = "attribute", head
        return sig
    try:
        node = ast.parse(head, mode="eval").body
    except SyntaxError as e:
        sig["form"], sig["error"] = "unparsable", f"SyntaxError: {e.msg}"
        return sig
    sig["form"] = "operator"
    sig["callee"] = type(getattr(node, "op", None) or node).__name__
    return sig


def doc_member_kind(sigs: list[dict], member: str, owner_kind: str) -> dict:
    comments = " ".join(s["comment"] for s in sigs).lower()
    if owner_kind == "module":
        kind = "function"
    elif member == "__init__":
        kind = "constructor"
    elif any(s["form"] in ("attribute", "setter") for s in sigs) or re.search(r"\b(property|getter)\b", comments):
        kind = "property"
    elif "classmethod" in comments:
        kind = "classmethod"
    elif "staticmethod" in comments:
        kind = "staticmethod"
    else:
        kind = "method"
    return {
        "kind": kind,
        "setter": any(s["form"] == "setter" for s in sigs) or "setter" in comments,
        "read_only": "read-only" in comments,
        "explicit_self": any(s["params"] and s["params"][0]["name"] in ("self", "cls") for s in sigs),
    }


def comment_aliases(comment: str, member: str) -> list[str]:
    found = [a.split(".")[-1] for a in re.findall(rf"alias:?\s+({DOTTED.pattern})", comment)]
    found += [lhs for lhs, rhs in re.findall(rf"\b({IDENT})\s*=\s*({IDENT})\b", comment)
              if rhs == member and lhs != member]
    return found


# --------------------------------------------------------------------------
# Live package
# --------------------------------------------------------------------------

class Missing(Exception):
    """A class, module or member that cannot be found or imported."""


_import_errors: dict = {}


def import_module(name: str):
    if name in _import_errors:
        raise Missing(_import_errors[name])
    try:
        return importlib.import_module(name)
    except ModuleNotFoundError as e:
        if e.name and (name == e.name or name.startswith(e.name + ".")):
            msg = f"module {name} not found"
        else:
            msg = f"importing {name}: {type(e).__name__}: {e}"
    except Exception as e:   # optional dependency absent, or a broken module
        msg = f"importing {name}: {type(e).__name__}: {e}"
    _import_errors[name] = msg
    raise Missing(msg)


def import_path(path: str):
    """``genomeblocks.loci.Loci`` -> the object; raises Missing."""
    parts = path.split(".")
    last = None
    for k in range(len(parts), 0, -1):
        modname = ".".join(parts[:k])
        try:
            obj = import_module(modname)
        except Missing as e:
            last = str(e)
            if str(e) == f"module {modname} not found":
                continue
            raise
        for attr in parts[k:]:
            if not hasattr(obj, attr):
                raise Missing(f"{path} not found ({modname} has no {attr})")
            obj = getattr(obj, attr)
        return obj
    raise Missing(last or f"{path} not found")


_submodules: list | None = None


def submodules() -> list:
    global _submodules
    if _submodules is None:
        pkg = import_module(PACKAGE)
        _submodules = [PACKAGE] + sorted(m.name for m in pkgutil.walk_packages(pkg.__path__, PACKAGE + "."))
    return _submodules


def resolve_class(name: str, paths: list) -> tuple[type, str, list]:
    """Class by documented path, else ``genomeblocks`` export, else submodule search."""
    notes, errors = [], []
    candidates = []
    for p in paths:
        if "{" in p:
            mod, inner = p.split(".{")
            if name in [x.strip() for x in inner.rstrip("}").split(",")] or name.startswith("_"):
                candidates.append(f"{mod}.{name}")
        elif p.split(".")[-1] == name:
            candidates.append(p)
    for p in dict.fromkeys(candidates):
        try:
            obj = import_path(p)
            if inspect.isclass(obj):
                return obj, p, notes
            errors.append(f"{p} is not a class")
        except Missing as e:
            errors.append(str(e))
    documented = candidates[0] if candidates else None
    try:
        obj = getattr(import_module(PACKAGE), name)
        if inspect.isclass(obj):
            where = f"{obj.__module__}.{obj.__qualname__}"
            if documented:
                notes.append(f"documented path {documented} not found; resolved as {PACKAGE}.{name} ({where})")
            return obj, where, notes
    except (AttributeError, Missing) as e:
        if isinstance(e, Missing):
            errors.append(str(e))
    for modname in submodules():
        try:
            mod = import_module(modname)
        except Missing as e:
            errors.append(str(e))
            continue
        obj = vars(mod).get(name)
        if inspect.isclass(obj) and obj.__module__ == modname:
            where = f"{modname}.{name}"
            where_from = f"documented path {documented} not found" if documented else "no import path on the page"
            notes.append(f"{where_from}; found by submodule search at {where}")
            return obj, where, notes
    msg = f"class {name} not found"
    if errors:
        msg += "; " + "; ".join(dict.fromkeys(errors))
    raise Missing(msg)


def kind_of(p: inspect.Parameter) -> str:
    return {
        p.POSITIONAL_ONLY: "positional-only",
        p.POSITIONAL_OR_KEYWORD: "positional",
        p.VAR_POSITIONAL: "var-positional",
        p.KEYWORD_ONLY: "keyword-only",
        p.VAR_KEYWORD: "var-keyword",
    }[p.kind]


def source_defaults(func) -> dict:
    """Default values of ``func`` as source text, from its ``def``."""
    try:
        f = inspect.unwrap(func)
        tree = ast.parse(textwrap.dedent(inspect.getsource(f)))
    except (OSError, TypeError, SyntaxError, IndentationError):
        return {}
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name == f.__name__:
            return {p["name"]: p["default"] for p in params_from_ast(node.args) if p["default"] is not None}
    return {}


def live_params(func, drop_first: bool) -> list[dict]:
    sig = inspect.signature(func)
    texts = source_defaults(func)
    params = []
    for p in sig.parameters.values():
        param = {"name": p.name, "kind": kind_of(p), "default": None}
        if p.default is not p.empty:
            param["default"] = texts.get(p.name, repr(p.default))
            if param["default"] != repr(p.default):
                param["value"] = repr(p.default)   # runtime value, for comparing by value
        params.append(param)
    if drop_first and params and params[0]["kind"] in ("positional", "positional-only"):
        params = params[1:]
    return params


_attr_cache: dict = {}


def instance_attributes(cls) -> set:
    """Public names set on ``self`` in the class body, slots, dataclass fields, annotations."""
    if cls in _attr_cache:
        return _attr_cache[cls]
    names = set()
    _attr_cache[cls] = names
    for s in ([cls.__slots__] if isinstance(vars(cls).get("__slots__"), str) else vars(cls).get("__slots__", ())):
        names.add(s)
    if dataclasses.is_dataclass(cls):
        names.update(f.name for f in dataclasses.fields(cls))
    names.update(vars(cls).get("__annotations__", {}))
    try:
        tree = ast.parse(textwrap.dedent(inspect.getsource(cls)))
    except (OSError, TypeError, SyntaxError, IndentationError):
        tree = None
    if tree is not None and tree.body and isinstance(tree.body[0], ast.ClassDef):
        for fn in tree.body[0].body:
            if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)) or not fn.args.args:
                continue
            me = fn.args.args[0].arg
            for node in ast.walk(fn):
                targets = node.targets if isinstance(node, ast.Assign) else \
                    [node.target] if isinstance(node, (ast.AnnAssign, ast.AugAssign)) else []
                for t in targets:
                    for el in (t.elts if isinstance(t, ast.Tuple) else [t]):
                        if isinstance(el, ast.Attribute) and isinstance(el.value, ast.Name) and el.value.id == me:
                            names.add(el.attr)
    return names


def gb_classes(cls) -> list:
    return [k for k in inspect.getmro(cls) if k.__module__.split(".")[0] == PACKAGE]


def find_static(cls, name: str):
    for k in inspect.getmro(cls):
        if name in vars(k):
            return vars(k)[name], k
    for k in gb_classes(cls):
        if name in instance_attributes(k):
            return dataclasses.MISSING, k
    return None, None


def live_member(owner, owner_kind: str, name: str) -> dict:
    """Describe the live member: kind and parameters (params None when not callable)."""
    if owner_kind == "module":
        try:
            obj = getattr(owner, name)
        except Exception as e:  # absent, or a lazy export whose import fails (optional library absent)
            if isinstance(e, AttributeError) and repr(name) in str(e):
                raise Missing(f"{owner.__name__}.{name} not found")
            raise Missing(f"{owner.__name__}.{name}: {type(e).__name__}: {e}")
        if inspect.isclass(obj):
            return {"kind": "class", "params": safe_params(obj, False), "where": qual(obj)}
        if callable(obj):
            return {"kind": "function", "params": safe_params(obj, False), "where": qual(obj)}
        return {"kind": "attribute", "params": None, "where": f"{owner.__name__}.{name}"}

    raw, defining = find_static(owner, name)
    if raw is None:
        raise Missing(f"{owner.__qualname__}.{name} not found")
    where = f"{defining.__module__}.{defining.__qualname__}.{name}"
    if raw is dataclasses.MISSING:
        return {"kind": "attribute", "params": None, "where": where, "settable": True}
    if isinstance(raw, property):
        return {"kind": "property", "params": None, "where": where, "settable": raw.fset is not None}
    if type(raw).__name__ == "cached_property":
        return {"kind": "property", "params": None, "where": where, "settable": True}
    if isinstance(raw, classmethod):
        return {"kind": "classmethod", "params": safe_params(raw.__func__, True), "where": where}
    if isinstance(raw, staticmethod):
        return {"kind": "staticmethod", "params": safe_params(raw.__func__, False), "where": where}
    if inspect.isfunction(raw) or inspect.ismethoddescriptor(raw) or inspect.isbuiltin(raw):
        kind = "constructor" if name == "__init__" else "method"
        if name == "__init__" and defining is object:
            return {"kind": kind, "params": safe_params(owner, False), "where": where}
        return {"kind": kind, "params": safe_params(raw, True), "where": where}
    if callable(raw):
        return {"kind": "method", "params": safe_params(raw, False), "where": where}
    return {"kind": "attribute", "params": None, "where": where, "settable": True}


def safe_params(func, drop_first: bool):
    try:
        return live_params(func, drop_first)
    except (TypeError, ValueError):
        return "unavailable"


def qual(obj) -> str:
    return f"{getattr(obj, '__module__', '?')}.{getattr(obj, '__qualname__', getattr(obj, '__name__', '?'))}"


# --------------------------------------------------------------------------
# Comparison
# --------------------------------------------------------------------------

_NO_VALUE = object()


def literal(text):
    if text is None:
        return _NO_VALUE
    try:
        return ast.literal_eval(text)
    except (ValueError, SyntaxError, TypeError, MemoryError, RecursionError):
        return _NO_VALUE


def same_default(doc: dict, live: dict) -> bool:
    """Defaults by value when both evaluate (the live runtime value counts), else by source text."""
    a, b = doc["default"], live["default"]
    if a is None or b is None:
        return a is None and b is None
    va = literal(a)
    if va is not _NO_VALUE:
        for text in (b, live.get("value")):
            vb = literal(text)
            if vb is not _NO_VALUE:
                return va == vb and isinstance(va, bool) == isinstance(vb, bool)
    return normalise(a) == normalise(b)


def normalise(text: str) -> str:
    try:
        return ast.unparse(ast.parse(text, mode="eval"))
    except SyntaxError:
        return " ".join(text.split())


def param_key(p: dict) -> str:
    # *args / **kw match whatever they are called: no caller can pass them by name
    return {"var-positional": "*", "var-keyword": "**"}.get(p["kind"], p["name"])


def label(p: dict) -> str:
    return {"var-positional": "*", "var-keyword": "**"}.get(p["kind"], "") + p["name"]


def compare_params(doc: list, live: list) -> list[dict]:
    diffs = []
    d = {param_key(p): p for p in doc}
    lv = {param_key(p): p for p in live}
    for k, p in d.items():
        if k not in lv:
            diffs.append({"type": "missing parameter", "name": label(p), "doc": p})
    for k, p in lv.items():
        if k not in d:
            diffs.append({"type": "extra parameter", "name": label(p), "live": p})
    common = [k for k in d if k in lv]
    for k in common:
        if d[k]["kind"] != lv[k]["kind"]:
            diffs.append({"type": "different kind", "name": label(d[k]),
                          "doc": d[k]["kind"], "live": lv[k]["kind"]})
        if not same_default(d[k], lv[k]):
            diffs.append({"type": "different default", "name": label(d[k]),
                          "doc": d[k]["default"], "live": lv[k]["default"]})
    live_order = [k for k in lv if k in d]
    if common != live_order:
        diffs.append({"type": "different order", "doc": common, "live": live_order})
    return diffs


def check_member(member: dict, owner, owner_kind: str) -> None:
    """Fill ``status``, ``differences``, ``notes`` and ``live`` of one documented member."""
    try:
        live = live_member(owner, owner_kind, member["name"])
    except Missing as e:
        member.update(status="missing", reason=str(e))
        return
    member["live"] = live
    diffs, notes = member["differences"], member["notes"]
    doc = member["doc_kind"]
    lk = live["kind"]
    if doc == "property":
        if lk in ("method", "classmethod", "staticmethod", "function", "constructor", "class"):
            diffs.append({"type": "method vs property", "doc": "property", "live": lk})
        elif lk == "attribute":
            diffs.append({"type": "attribute vs property", "doc": "property", "live": "plain attribute"})
        elif member["setter"] and not live.get("settable"):
            diffs.append({"type": "no setter", "doc": "settable property", "live": "read-only property"})
        elif member["read_only"] and live.get("settable"):
            diffs.append({"type": "has setter", "doc": "read-only property", "live": "settable property"})
    elif lk in ("property", "attribute"):
        diffs.append({"type": "method vs property", "doc": doc, "live": lk})
    else:
        if doc in ("classmethod", "staticmethod") and lk != doc:
            diffs.append({"type": "different binding", "doc": doc, "live": lk})
        elif doc == "method" and lk in ("classmethod", "staticmethod"):
            if member["explicit_self"]:
                diffs.append({"type": "different binding", "doc": "method (explicit self)", "live": lk})
            else:
                notes.append(f"live member is a {lk}; the page does not mark it (no '# {lk}' comment)")
        sigs = [s for s in member["signatures"] if s["form"] == "call"]
        if not sigs:
            forms = sorted({s["form"] for s in member["signatures"]}) or ["no signature block"]
            notes.append(f"parameters not compared: documented form is {', '.join(forms)}")
        elif live["params"] == "unavailable":
            notes.append("parameters not compared: live signature unavailable")
        else:
            doc_params = list(sigs[0]["params"])
            if doc_params and doc_params[0]["name"] in ("self", "cls") and doc != "function":
                doc_params = doc_params[1:]
            diffs.extend(compare_params(doc_params, live["params"]))
            if len(sigs) > 1:
                notes.append(f"{len(sigs)} signatures documented for this member; compared the first")
    if owner_kind == "class":
        for alias in member["aliases"]:
            if find_static(owner, alias)[0] is None:
                diffs.append({"type": "missing alias", "name": alias})
    member["status"] = "differs" if diffs else "ok"


# --------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------

class Resolver:
    def __init__(self):
        self.cache: dict = {}

    def module(self, path: str):
        key = ("module", path)
        if key not in self.cache:
            try:
                self.cache[key] = (import_module(path), path, [], None)
            except Missing as e:
                self.cache[key] = (None, path, [], str(e))
        return self.cache[key]

    def klass(self, name: str, paths: list):
        key = ("class", name, tuple(paths))
        if key not in self.cache:
            try:
                obj, where, notes = resolve_class(name, paths)
                self.cache[key] = (obj, where, notes, None)
            except Missing as e:
                self.cache[key] = (None, None, [], str(e))
        return self.cache[key]


def owner_of(token_owner: str | None, sec: Section, resolver: Resolver):
    """Resolve the owner named in a heading -> (kind, display, object, where, notes, error)."""
    if token_owner is None:
        return ("unknown", None, None, None, [],
                "no owner: the heading names a bare member outside a class or module section "
                "and its signature names no owner either")
    if token_owner == "gb" or token_owner == PACKAGE:
        obj, where, notes, err = resolver.module(PACKAGE)
        return "module", PACKAGE, obj, where, notes, err
    if token_owner.startswith(PACKAGE + "."):
        obj, where, notes, err = resolver.module(token_owner)
        return "module", token_owner, obj, where, notes, err
    if sec.kind == "module" and (sec.target == f"{PACKAGE}.{token_owner}" or sec.target.endswith("." + token_owner)):
        obj, where, notes, err = resolver.module(sec.target)
        return "module", sec.target, obj, where, notes, err
    paths = sec.paths if sec.kind != "module" else []
    obj, where, notes, err = resolver.klass(token_owner, paths)
    return "class", token_owner, obj, where, notes, err


def build_entry(page: str, fname: str, raw: dict, resolver: Resolver) -> dict:
    sec: Section = raw["section"]
    sigs = []
    for ll in logical_lines(raw["block"] or []):
        s = parse_signature(ll["text"])
        s.update(line=ll["line"], comment=ll["comment"])
        sigs.append(s)
    entry = {"page": page, "file": fname, "line": raw["line"], "heading": raw["heading"],
             "section": sec.title if sec else None, "owner": None, "owner_kind": None,
             "owner_path": None, "kind": None, "status": None, "reason": None,
             "members": [], "signatures": sigs, "notes": []}
    if not raw["tokens"]:
        entry.update(kind="other", status="skipped", reason="unnamed entry: the heading names no class member or function")
        return entry

    # heading tokens -> (owner token, member)
    pairs, current = [], None
    default_owner = sec.target.split(".")[-1] if sec and sec.target else None
    for t in raw["tokens"]:
        if "." in t:
            current, name = t.rsplit(".", 1)
        else:
            name = t
            current = current or default_owner
            if current is None:
                # a bare name outside a class/module section (``### `read_fasta```):
                # take the owner from its signature (``genomeblocks.read_fasta(...)``)
                current = next((s["callee"].rsplit(".", 1)[0] for s in sigs
                                if s["form"] in ("call", "attribute", "setter") and "." in s["callee"]
                                and s["callee"].rsplit(".", 1)[1] == name), None)
        pairs.append((current, name))

    owners = {}
    for tok, name in pairs:
        if tok not in owners:
            owners[tok] = owner_of(tok, sec, resolver)
        okind, odisp, obj, where, onotes, err = owners[tok]
        msigs = []
        for s in sigs:
            callee = s["callee"] or ""
            last = callee.split(".")[-1]
            if s["form"] in ("call", "attribute", "setter"):
                if (last == name) or (name == "__init__" and callee == tok):
                    msigs.append(s)
            elif s["form"] == "operator" and len(pairs) == 1:
                msigs.append(s)
        dk = doc_member_kind(msigs, name, okind)
        aliases = list(raw["aliases"]) if len(pairs) == 1 else []
        for s in msigs:
            aliases += comment_aliases(s["comment"], name)
        member = {"name": name, "owner": odisp, "owner_kind": okind, "doc_kind": dk["kind"],
                  "setter": dk["setter"], "read_only": dk["read_only"], "explicit_self": dk["explicit_self"],
                  "aliases": list(dict.fromkeys(aliases)), "signatures": msigs,
                  "status": None, "reason": None, "differences": [], "notes": list(onotes), "live": None}
        if obj is None:
            member.update(status="missing", reason=err)
        else:
            try:
                check_member(member, obj, okind)
            except Exception as e:   # one broken member never hides its siblings
                member.update(status="error", reason=f"{type(e).__name__}: {e}")
        entry["members"].append(member)
        entry["owner"], entry["owner_kind"], entry["owner_path"] = odisp, okind, where
    for s in sigs:
        if not any(s in m["signatures"] for m in entry["members"]):
            entry["notes"].append(f"signature at line {s['line']} matches no member of the heading: {s['text']}")
    entry["kind"] = "/".join(dict.fromkeys(m["doc_kind"] for m in entry["members"]))
    entry["status"] = max((m["status"] for m in entry["members"]), key=STATUS_RANK.__getitem__)
    entry["reason"] = "; ".join(dict.fromkeys(m["reason"] for m in entry["members"] if m["reason"])) or None
    return entry


def undocumented(pages: list, resolver: Resolver) -> list[dict]:
    """Public names of documented classes and modules that no entry or state table names."""
    doc_names: dict = {}      # class -> names documented for it
    class_page: dict = {}     # class -> (page, display name)
    module_names: dict = {}   # module path -> names
    module_page: dict = {}
    documented_objects: list = []   # live functions some module entry documents
    for page, fname, sections, entries in pages:
        for sec in sections:
            if sec.kind == "class":
                obj = resolver.klass(sec.target, sec.paths)[0]
                if obj is not None:
                    doc_names.setdefault(obj, set()).update(sec.state_names)
                    class_page.setdefault(obj, (page, sec.target))
            elif sec.kind == "module":
                module_names.setdefault(sec.target, set())
                module_page.setdefault(sec.target, page)
        for e in entries:
            for m in e["members"]:
                names = {m["name"], *m["aliases"]}
                if m["owner_kind"] == "module":
                    module_names.setdefault(m["owner"], set()).update(names)
                    mod = resolver.module(m["owner"])[0]
                    if mod is not None and m["status"] != "missing":
                        documented_objects.append(getattr(mod, m["name"], None))
                    continue
                if m["owner_kind"] != "class":
                    continue
                obj = resolver.klass(m["owner"], e.get("_paths", []))[0]
                if obj is not None:
                    doc_names.setdefault(obj, set()).update(names)
                    class_page.setdefault(obj, (page, m["owner"]))
    out = []
    for cls, (page, disp) in class_page.items():
        covered = set()
        for k in inspect.getmro(cls):
            covered |= doc_names.get(k, set())
        for k in gb_classes(cls):
            if k is not cls and k in class_page:
                continue   # reported under that documented class
            names = {n for n in vars(k) if not n.startswith("_")} | \
                    {n for n in instance_attributes(k) if not n.startswith("_")}
            for n in sorted(names - covered):
                out.append({"page": page, "owner": disp, "owner_kind": "class", "name": n,
                            "defined_in": f"{k.__module__}.{k.__qualname__}"})
    for path, names in module_names.items():
        if path == PACKAGE or path not in module_page:
            continue
        mod = resolver.module(path)[0]
        if mod is None:
            continue
        for n, obj in sorted(vars(mod).items()):
            if (not n.startswith("_") and inspect.isfunction(obj) and obj.__module__ == path
                    and n not in names and not any(obj is d for d in documented_objects)):
                out.append({"page": module_page[path], "owner": path, "owner_kind": "module",
                            "name": n, "defined_in": path})
    return out


def error_entry(page: str, fname: str, line: int, heading: str, exc: Exception) -> dict:
    """An entry whose parsing or resolution raised: recorded, never fatal."""
    return {"page": page, "file": fname, "line": line, "heading": heading, "section": None,
            "owner": None, "owner_kind": None, "owner_path": None, "kind": None, "status": "error",
            "reason": f"{type(exc).__name__}: {exc}", "members": [], "signatures": [], "notes": []}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--reference", default=os.environ.get("GB_REFERENCE", DEFAULT_REFERENCE),
                    help="specification folder (default: $GB_REFERENCE or %(default)s)")
    ap.add_argument("--page", action="append", default=[], metavar="NN",
                    help="check only this page number (repeatable)")
    ap.add_argument("--json", metavar="PATH", help="write the full report as JSON")
    ap.add_argument("--baseline", action="store_true",
                    help="exit 0 even when entries are missing or differ")
    args = ap.parse_args(argv)

    ref = Path(args.reference)
    files = sorted(ref.glob("[0-9][0-9]-*.md"))
    if not files:
        ap.error(f"no numbered pages in {ref}")
    wanted = {p.zfill(2) for p in args.page} or {f.name[:2] for f in files}
    if not wanted & {f.name[:2] for f in files}:
        ap.error(f"no page {sorted(wanted)} in {ref}")
    readme = parse_readme(ref / "README.md") if (ref / "README.md").exists() else {}

    sys.path.insert(0, str(ROOT))
    try:
        pkg = import_module(PACKAGE)
    except Missing as e:
        print(f"cannot import {PACKAGE} from {ROOT}: {e}", file=sys.stderr)
        return 2
    pkg_file = Path(pkg.__file__).resolve()
    if ROOT not in pkg_file.parents:
        print(f"{PACKAGE} imported from {pkg_file}, not from {ROOT}", file=sys.stderr)
        return 2

    # Every page is parsed and resolved, even with --page: a class inherits the
    # documentation of its base classes, which may live on another page.
    # An exception in one entry (or page) is recorded as status "error"; it never
    # stops the run.
    resolver = Resolver()
    pages, errors = [], []
    for f in files:
        page = f.name[:2]
        try:
            sections, raws = parse_page(f)
        except Exception as e:
            pages.append((page, f.name, [], [error_entry(page, f.name, 0, "(whole page)", e)]))
            continue
        entries = []
        for raw in raws:
            try:
                e = build_entry(page, f.name, raw, resolver)
            except Exception as exc:
                e = error_entry(page, f.name, raw["line"], raw["heading"], exc)
            e["_paths"] = raw["section"].paths if raw["section"] and raw["section"].kind != "module" else []
            entries.append(e)
        pages.append((page, f.name, sections, entries))
    try:
        undoc = [u for u in undocumented(pages, resolver) if u["page"] in wanted]
    except Exception as e:
        undoc = []
        errors.append(f"undocumented-name scan failed: {type(e).__name__}: {e}")
    pages = [p for p in pages if p[0] in wanted]
    all_entries = [e for p in pages for e in p[3]]
    for e in all_entries:
        e.pop("_paths", None)

    print(f"specification: {ref}")
    print(f"package:       {pkg_file.parent} (version {getattr(pkg, '__version__', '?')})")
    print()
    print('Self-check: parsed entries vs README "Entries" column')
    page_rows, mismatches = [], []
    for page, fname, sections, entries in pages:
        expected = readme.get(page)
        same = expected == len(entries)
        print(f"  {fname:<28} parsed {len(entries):>3}   README {expected if expected is not None else '-':>3}"
              f"   {'ok' if same else 'DIFFERENT'}")
        if not same:
            mismatches.append(page)
            for e in entries:
                print(f"      {e['line']:>5}: ### {e['heading']}")
        counts = {s: sum(e["status"] == s for e in entries) for s in STATUS_RANK}
        n_undoc = sum(u["page"] == page for u in undoc)
        page_rows.append({"page": page, "file": fname, "entries": len(entries), "readme_entries": expected,
                          **counts, "undocumented": n_undoc,
                          "headings": None if same else [f"{e['line']}: {e['heading']}" for e in entries]})
    print()
    cols = ["entries", "ok", "differs", "missing", "skipped", "error", "undocumented"]
    print(f"{'page':<28}" + "".join(f"{c:>13}" for c in cols))
    for r in page_rows:
        print(f"{r['file']:<28}" + "".join(f"{r[c]:>13}" for c in cols))
    totals = {c: sum(r[c] for r in page_rows) for c in cols}
    print(f"{'total':<28}" + "".join(f"{totals[c]:>13}" for c in cols))

    unparsable = [{"page": e["page"], "line": s["line"], "text": s["text"], "reason": s["error"]}
                  for e in all_entries for s in e["signatures"] if s["form"] == "unparsable"]
    print()
    print(f"unparsable signatures: {len(unparsable)}")
    for u in unparsable:
        print(f"  {u['page']}:{u['line']}  {u['text']}  ({u['reason']})")
    failed = [e for e in all_entries if e["status"] == "error"]
    for e in failed:
        errors.append(f"{e['page']}:{e['line']} ### {e['heading']}: {e['reason']}")
    print(f"errors: {len(errors)}")
    for msg in errors:
        print(f"  {msg}")

    if args.json:
        report = {
            "reference": str(ref), "package": str(pkg_file.parent),
            "package_version": getattr(pkg, "__version__", None),
            "pages": page_rows, "totals": totals, "count_mismatch_pages": mismatches,
            "entries": all_entries, "unparsable": unparsable, "undocumented": undoc, "errors": errors,
        }
        Path(args.json).write_text(json.dumps(report, indent=1, default=str) + "\n", encoding="utf-8")
        print(f"\nreport written to {args.json}")

    if errors:
        return 1   # a checker failure is never baselined
    failing = totals["differs"] + totals["missing"]
    return 0 if args.baseline or not failing else 1


if __name__ == "__main__":
    sys.exit(main())
