#!/usr/bin/env bash
# One spelling for an assumed parameter: fail when a tracked Rust file builds
# an assumed Parameter the long way instead of calling Parameter::assumed.
#
# Parameter::assumed(value, unit) (crates/frenkel/src/parameter.rs) is a
# delegation to Parameter::new(value, unit, Source::Assumed, None), so the long
# form stays compilable and attractive forever. `git grep 'Parameter::assumed('`
# finds every assumed parameter only while nobody writes the long form, and
# CLAUDE.md's "a block is designed once" rule depends on that grep. The long
# form has already regrown once after the short constructor landed, needing a
# second whole-tree migration. This check is the mechanical guard that reviewer
# attention alone did not provide.
#
# CAUGHT, in any tracked crates/**/*.rs outside the exempt file:
#   1. Parameter::new(_, _, Source::Assumed, None) -- exactly four arguments.
#   2. Parameter::try_new(_, _, Source::Assumed, None) immediately followed by
#      .unwrap() or .expect(..). That is behaviourally identical to
#      Parameter::assumed, so it would otherwise be a silent bypass.
#
# Both are found by a balanced-paren parse rather than a regex, so the
# multi-line and trailing-comma call shapes are caught, a comma inside a string
# literal such as "W/(m K)" does not split the argument list, and a nested call
# in the value argument does not break the depth tracking. The third and fourth
# arguments are matched as path suffixes, so a path-qualified spelling
# (frenkel::parameter::Parameter::new, ..., frenkel::parameter::Source::Assumed)
# is caught too. Comments are scanned rather than stripped, so a rustdoc example
# gets the one spelling as well.
#
# EXEMPT: crates/frenkel/src/parameter.rs, the whole file. It defines new,
# try_new and assumed, documents in its module example what new does, and
# unit-tests new directly. There is no other allowlist.
#
# NOT CAUGHT, deliberately:
#   - Parameter::try_new(_, _, Source::Assumed, None) propagated with `?` or
#     asserted on. Parameter::assumed panics and there is no try_assumed, so
#     these have no short spelling and must keep working.
#   - (Source::Assumed, Some(..)). Parameter::assumed forces uncertainty None,
#     so those sites cannot use it.
#   - A Source::Assumed value reached through a variable, a constant or a
#     helper's return value and passed in from there. Nothing textual can see
#     through that; CONTRIBUTING.md and review still govern it.
#   - The call shape written inside a string literal. Literal text is data, not
#     a call site, so it is blanked before the parse.
#   - Source::Citation / Source::Formula in any arity, and any other type's
#     constructors. This check is about one flag on one type.
set -euo pipefail

cd "$(git rev-parse --show-toplevel)"

guard=$(cat <<'PY'
"""Fail on long-form assumed-Parameter construction. Reads NUL-separated paths
on stdin, relative to the repository root; prints each offending path:line."""

import re
import sys

EXEMPT = "crates/frenkel/src/parameter.rs"

# `Parameter` may carry a module path in front of it, but must not be the tail
# of a longer identifier such as `MyParameter`.
CALL = re.compile(
    r"(?<![A-Za-z0-9_])Parameter\s*::\s*(try_new|new)(?![A-Za-z0-9_])\s*\("
)
# Path suffixes: `Source::Assumed` and `frenkel::parameter::Source::Assumed`
# name the same variant, and so do `None` and `Option::None`.
ASSUMED = re.compile(r"^(?:[A-Za-z_][A-Za-z0-9_]*::)*Source::Assumed$")
NONE = re.compile(r"^(?:[A-Za-z_][A-Za-z0-9_]*::)*None$")
# `.unwrap()` / `.expect(..)` applied directly to a try_new result.
UNWRAPPED = re.compile(r"\s*\.\s*(?:unwrap\s*\(\s*\)|expect\s*\()")

IDENT_RUN = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
STRING_PREFIX = frozenset(("b", "r", "br"))
WHITESPACE = re.compile(r"\s+")


def _raw_string_end(text, hashes_at):
    """End of the raw string whose run of `#` starts at hashes_at, else None."""
    j = hashes_at
    while j < len(text) and text[j] == "#":
        j += 1
    if j >= len(text) or text[j] != '"':
        return None
    close = '"' + "#" * (j - hashes_at)
    k = text.find(close, j + 1)
    return len(text) if k == -1 else k + len(close)


def _string_end(text, i, multiline):
    """End of the plain string literal opening at i (text[i] == '"')."""
    j, n = i + 1, len(text)
    while j < n:
        c = text[j]
        if c == "\\":
            j += 2
            continue
        if c == '"':
            return j + 1
        if c == "\n" and not multiline:
            # Prose, not a literal: the caller treats the quote as ordinary.
            return None
        j += 1
    return n if multiline else None


def _char_end(text, i):
    """End of the char literal opening at i, or None for a lifetime such as
    `'a` or an apostrophe in prose."""
    n = len(text)
    j = i + 1
    if j >= n:
        return None
    if text[j] == "\\":
        j += 1
        if j >= n:
            return None
        if text[j] == "u":
            k = text.find("}", j)
            if k == -1:
                return None
            j = k + 1
        elif text[j] == "x":
            j += 3
        else:
            j += 1
    else:
        j += 1
    return j + 1 if j < n and text[j] == "'" else None


def _block_comment_end(text, i):
    """End of the block comment opening at i. Rust nests these."""
    depth, j, n = 0, i, len(text)
    while j < n - 1:
        pair = text[j:j + 2]
        if pair == "/*":
            depth += 1
            j += 2
        elif pair == "*/":
            depth -= 1
            j += 2
            if depth == 0:
                return j
        else:
            j += 1
    return n


def literal_span(text, i, multiline=True):
    """(end, quoted_from, quoted_to) for the literal starting at i, else None.
    The quoted range is the literal's interior, between its delimiters."""
    c = text[i]
    if c == '"':
        end = _string_end(text, i, multiline)
        return None if end is None else (end, i + 1, end - 1)
    if c == "'":
        end = _char_end(text, i)
        return None if end is None else (end, i + 1, end - 1)
    m = IDENT_RUN.match(text, i)
    if m is None or m.group() not in STRING_PREFIX or m.end() >= len(text):
        return None
    j = m.end()
    if "r" in m.group() and text[j] in '#"':
        end = _raw_string_end(text, j)
        if end is not None:
            open_q = text.index('"', j) + 1
            return end, open_q, text.rindex('"', open_q, end)
    elif text[j] == '"':
        end = _string_end(text, j, multiline)
        if end is not None:
            return end, j + 1, end - 1
    return None


def _blank(chars, start, stop):
    """Blank a range, keeping newlines so line numbers stay true."""
    for k in range(start, stop):
        if chars[k] != "\n":
            chars[k] = " "


def views(text):
    """Split the file into a code view (comments blanked) and a comment view
    (code blanked, comment markers blanked, comment text kept). Scanning both
    is what makes the check comment-blind without letting prose in a comment
    corrupt the parse of the real code."""
    code = list(text)
    doc = [" " if ch != "\n" else "\n" for ch in text]
    i, n = 0, len(text)
    while i < n:
        if text[i] == "/" and i + 1 < n and text[i + 1] in "/*":
            if text[i + 1] == "/":
                end = text.find("\n", i)
                end = n if end == -1 else end
                body = i + 2
                while body < end and text[body] in "/!":  # `//`, `///`, `//!`
                    body += 1
                tail = end
            else:
                end = _block_comment_end(text, i)
                body = i + 2
                while body < end and text[body] in "*!":  # `/*`, `/**`, `/*!`
                    body += 1
                tail = max(body, end - 2)  # do not re-parse the closing `*/`
            _blank(code, i, end)
            doc[body:tail] = text[body:tail]
            i = end
            continue
        span = literal_span(text, i)
        if span is None:
            i += 1
            continue
        end, quoted_from, quoted_to = span
        _blank(code, quoted_from, quoted_to)  # literal text is data, not code
        i = end
    return "".join(code), "".join(doc)


def blank_literals(view, multiline):
    """Blank the interior of every literal in a view, so that a comma or a
    paren inside one cannot be mistaken for punctuation."""
    chars, i, n = list(view), 0, len(view)
    while i < n:
        span = literal_span(view, i, multiline)
        if span is None:
            i += 1
            continue
        end, quoted_from, quoted_to = span
        _blank(chars, quoted_from, quoted_to)
        i = end
    return "".join(chars)


def split_args(view, open_idx):
    """Arguments of the call whose '(' is at open_idx, and the index of its
    closing ')'. Splits only at paren depth 0 within the call, and drops a
    trailing empty argument so a multi-line call with a trailing comma reads as
    the arity it really has. Literal interiors are already blanked."""
    args, depth, start, i, n = [], 0, open_idx + 1, open_idx, len(view)
    while i < n:
        c = view[i]
        if c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
            if depth == 0:
                args.append(view[start:i])
                if not args[-1].strip():
                    args.pop()
                return args, i
        elif c == "," and depth == 1:
            args.append(view[start:i])
            start = i + 1
        i += 1
    return None, None


def hits(view, multiline_strings=True):
    """{line: shape} for every banned call in `view`."""
    view = blank_literals(view, multiline_strings)
    found = {}
    for m in CALL.finditer(view):
        args, close = split_args(view, m.end() - 1)
        if args is None or len(args) != 4:
            continue
        if not ASSUMED.match(WHITESPACE.sub("", args[2])):
            continue
        if not NONE.match(WHITESPACE.sub("", args[3])):
            continue
        if m.group(1) == "try_new":
            tail = UNWRAPPED.match(view, close + 1)
            if tail is None:
                continue
            call = "unwrap()" if "unwrap" in tail.group() else "expect(..)"
            shape = f"Parameter::try_new(_, _, Source::Assumed, None).{call}"
        else:
            shape = "Parameter::new(_, _, Source::Assumed, None)"
        found[view.count("\n", 0, m.start()) + 1] = shape
    return found


def main():
    offenders = []
    for path in sorted(p for p in sys.stdin.read().split("\0") if p.endswith(".rs")):
        if path == EXEMPT:
            continue
        try:
            with open(path, encoding="utf-8") as handle:
                text = handle.read()
        except (OSError, UnicodeDecodeError) as exc:
            print(f"assumed-one-spelling: cannot read {path}: {exc}", file=sys.stderr)
            return 2
        code, doc = views(text)
        found = hits(code)
        # Prose is not Rust, so an unterminated quote in a comment must not
        # swallow the rest of the file: strings stay within one line here.
        found.update(hits(doc, multiline_strings=False))
        offenders += [(path, line, found[line]) for line in sorted(found)]

    if offenders:
        print(
            "assumed-one-spelling: an assumed Parameter is built the long way in:",
            file=sys.stderr,
        )
        for path, line, shape in offenders:
            print(f"  {path}:{line}: {shape}", file=sys.stderr)
        print(
            "\nUse Parameter::assumed(value, unit) instead -- it is the one"
            "\nspelling, so `git grep 'Parameter::assumed('` keeps finding every"
            f"\nassumed parameter. Only {EXEMPT} may build them the long way. A"
            "\ntry_new propagated with `?` or asserted on is allowed; see the"
            "\nheader of .github/scripts/assumed-one-spelling.sh.",
            file=sys.stderr,
        )
        return 1

    print(f"assumed-one-spelling: no long-form assumed Parameter outside {EXEMPT}")
    return 0


sys.exit(main())
PY
)

git ls-files -z -- crates | python3 -I -c "$guard"
