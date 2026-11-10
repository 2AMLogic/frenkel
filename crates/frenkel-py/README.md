# frenkel-py

Python bindings for frenkel: `frenkel.run(input, threads=None)` and
`frenkel.sweep(spec=None, out_dir=..., threads=None, from_manifest=None)`
(returns `(table, manifest)`); see
`docs/design/m6-cli.md`, "Python bindings". Build with `maturin develop` in
this directory (maturin enables the `extension-module` feature). Wheels and
publishing are a later slice.
