# frenkel-py

Python bindings for frenkel:

- `frenkel.run(input, threads=None)` — one run; returns
  `{"summary": dict, "samples": {column: list}}`. With `growth.save_paths`
  above zero, `grown` holds the columns of `grown.csv` in the same format.
- `frenkel.sweep(spec=None, out_dir=..., threads=None, from_manifest=None)` —
  a grid of runs; returns `(table, manifest)`.
- `frenkel.validate(format="markdown", threads=None)` — the validation report
  at the same CI-sized budget as `frenkel-cli validate`; returns
  `{"text": str, "failed": int}`. `format` is `"markdown"` or `"json"`, and
  `text` is byte-identical to the report the command line writes for the same
  build. **A failing check is not an exception**: the command line writes the
  report to disk before it exits non-zero, and this function has nowhere to
  write it, so the verdict comes back in the report instead. Treat
  `failed > 0` as a failing run:

  ```python
  import frenkel
  r = frenkel.validate(format="json")
  if r["failed"]:
      raise SystemExit(r["text"])
  ```

See `docs/design/m6-cli.md`, "Python bindings". Build with `maturin develop` in
this directory (maturin enables the `extension-module` feature). Wheels and
publishing are a later slice.
