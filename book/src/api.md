# Rust API reference

The Rust API is documented by rustdoc, built from the same commit as this
manual with `cargo doc --workspace --no-deps`:

- [`frenkel`](api/frenkel/index.html): the library. All physics, numerics and
  data types live here, and the crate is `#![forbid(unsafe_code)]`.
- [`frenkel_cli`](api/frenkel_cli/index.html): the command-line front end.
  It parses input and calls the library; it holds no physics.
- [`frenkel_py`](api/frenkel_py/index.html): the Python bindings.
- [`frenkel_wasm`](api/frenkel_wasm/index.html): the WebAssembly front end of
  the library (`crates/frenkel-wasm`).

The same pages come out of a source checkout with `cargo doc --workspace
--no-deps --open`.
