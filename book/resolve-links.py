#!/usr/bin/env python3
"""mdBook preprocessor: keep the relative links of an included document valid.

The chapters under book/src/ are `{{#include}}` stubs that render a file from
docs/. mdBook resolves a link inside an included file relative to the
*including* chapter, and rewrites every `.md` target to `.html` whether or not
that file is a chapter. A link that is right on GitHub (`roadmap.md`,
`../examples/pulsed.toml`, `../CONTRIBUTING.md`) would therefore 404 on the
published site.

This runs before mdBook's own `links` preprocessor and expands each
`{{#include <path>}}` itself, rewriting the relative links of every file from
where that file lives:

  - a target that a chapter renders (the chapter's own file, or the file a
    stub includes) becomes a link to that chapter, relative to the chapter
    being written;
  - any other target that exists in the repository becomes an absolute URL to
    it on GitHub (`blob/` for a file, `tree/` for a directory) on `main`, built
    from `git-repository-url` in book.toml;
  - a target that does not exist is left alone, so the site link check
    (scripts/check-site-links.py) reports it.

As in mdBook, nothing inside fenced code blocks or inline code is touched;
images, reference-style definitions and anchors pass through. An include of a
file that does not exist is an error, where mdBook only logs one.

mdBook calls this with `supports <renderer>` and expects status 0, or with no
arguments and a `[context, book]` JSON array on stdin, expecting the book back
on stdout.
"""

from __future__ import annotations

import json
import posixpath
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = "book/src"
REF = "main"
DIRECTIVE = r"\{\{#include\s+(?P<include>[^}\s:]+)\s*\}\}"
TOKEN = re.compile(
    rf"(?P<code>`+)[^`]*(?P=code)"
    rf"|{DIRECTIVE}"
    r'|(?<!!)\[(?P<text>[^\]\n]*)\]\((?P<target>[^)\s]+)(?:\s+"[^"]*")?\)'
)
FENCE = re.compile(r"^\s*(```|~~~)")
EXTERNAL = re.compile(r"^(?:[a-zA-Z][a-zA-Z0-9+.-]*:|//|/)")


def resolve(base_file: str, target: str) -> str:
    """Resolve `target`, relative to the repository file `base_file`."""
    return posixpath.normpath(posixpath.join(posixpath.dirname(base_file), target))


class Resolver:
    """`chapters` maps each file a chapter renders to that chapter's path."""

    def __init__(self, chapters: dict[str, str], base_url: str) -> None:
        self.chapters = chapters
        self.base_url = base_url.rstrip("/")

    def include(self, directive: str, base_file: str, chapter: str, stack: tuple[str, ...]) -> str:
        included = resolve(base_file, directive)
        if included in stack:
            raise SystemExit(f"resolve-links: circular include of {included}")
        if not (ROOT / included).is_file():
            raise SystemExit(
                f"resolve-links: {base_file} includes {included}, which is not a file"
            )
        inner = (ROOT / included).read_text(encoding="utf-8")
        text, _ = self.render(inner, included, chapter, stack + (included,), False)
        return text

    def link(self, text: str, target: str, base_file: str, chapter: str) -> str:
        path, _, fragment = target.partition("#")
        if not path or EXTERNAL.match(path):
            return f"[{text}]({target})"
        resolved = resolve(base_file, path)
        rendered = self.chapters.get(resolved)
        if rendered:
            new = posixpath.relpath(rendered, posixpath.dirname(chapter) or ".")
        elif (ROOT / resolved).exists():
            kind = "tree" if (ROOT / resolved).is_dir() else "blob"
            new = f"{self.base_url}/{kind}/{REF}/{resolved}"
        else:
            return f"[{text}]({target})"
        return f"[{text}]({new}{'#' + fragment if fragment else ''})"

    def render(
        self, text: str, base_file: str, chapter: str, stack: tuple[str, ...], fenced: bool
    ) -> tuple[str, bool]:
        """Expand the includes in `text` and rewrite its links, as the file
        `base_file`. Returns the text and whether it ends inside a fence."""

        def repl(m: re.Match[str]) -> str:
            if m.group("code"):
                return m.group(0)
            if m.group("include"):
                return self.include(m.group("include"), base_file, chapter, stack)
            return self.link(m.group("text"), m.group("target"), base_file, chapter)

        out = []
        for line in text.split("\n"):
            if FENCE.match(line):
                fenced = not fenced
            out.append(line if fenced else TOKEN.sub(repl, line))
        return "\n".join(out), fenced


def chapters(items: list):
    def walk(items: list):
        for item in items:
            if "Chapter" in item:
                yield item["Chapter"]
                yield from walk(item["Chapter"].get("sub_items", []))

    yield from walk(items)


def rendered_files(items: list) -> dict[str, str]:
    """Map every file a chapter renders to that chapter's path under src/."""
    rendered: dict[str, str] = {}
    for ch in chapters(items):
        if not ch.get("path"):
            continue
        base_file = posixpath.join(SRC, ch["path"])
        rendered[base_file] = ch["path"]
        for m in re.finditer(DIRECTIVE, ch["content"]):
            rendered.setdefault(resolve(base_file, m.group("include")), ch["path"])
    return rendered


def main() -> int:
    if len(sys.argv) > 1:
        return 0 if sys.argv[1] == "supports" else 1
    context, book = json.load(sys.stdin)
    html = context.get("config", {}).get("output", {}).get("html", {})
    base_url = html.get("git-repository-url")
    if not base_url:
        print(
            "resolve-links: [output.html] git-repository-url is not set in book.toml",
            file=sys.stderr,
        )
        return 1
    items = book.get("items") or book["sections"]
    resolver = Resolver(rendered_files(items), base_url)
    for ch in chapters(items):
        if ch.get("path"):
            base_file = posixpath.join(SRC, ch["path"])
            stack = (base_file,)
            ch["content"], _ = resolver.render(ch["content"], base_file, ch["path"], stack, False)
    json.dump(book, sys.stdout)
    return 0


if __name__ == "__main__":
    sys.exit(main())
