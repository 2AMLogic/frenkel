# Introduction

frenkel is a clean-room, MIT-licensed Rust engine for simulating dielectric
breakdown: the electric field in an oxide stack, the defects a stress
generates in it, the conducting path that forms once enough of them connect,
the current through that path, and the heat the current produces. Every model
and constant in the tree is published physics and cites its source. The name
honours Yakov Frenkel, whose account of field-assisted emission from a trap
(the Poole–Frenkel effect, one of the conduction laws in
[the conduction note](design/m4-conduction.md)) underlies part of the
pre-breakdown current.

This manual is built from the documents in the repository rather than written
alongside them, so the two cannot drift apart. It has four parts.

- **[User guide](guide.md).** Building from source, the three subcommands of
  `frenkel-cli` (`run`, `sweep` and `validate`), the committed examples with
  the milestone each one demonstrates, and the Python bindings.
- **[Physics manual](architecture.md).** The architecture (which block is
  designed where, and the parallelism model that makes a run bit-identical at
  any thread count), one page per design note for a model, and the Weibull
  statistics behind the area and thickness scaling of time to breakdown.
- **[Validation and provenance](validation/percolation.md).** What the engine
  has been compared with, against which published reference and how far off it
  is, and the data provenance table, which gives the source and uncertainty of
  every number in the tree.
- **[Rust API reference](api.md).** The rustdoc pages of the workspace crates,
  built from the same commit as this manual.

A link in a page that leaves the manual, to an example input or a design
report for instance, goes to the file on GitHub: the source stays the place to
read and edit it.

## Clean room and provenance

The repository is public under the [MIT license](../../LICENSE). Everything in it
is either written here from published methods or ported from a permissively
licensed source with its notice kept. What may be ported, what may only be
read about in papers, and what may never enter the tree are the license tiers
of [`CONTRIBUTING.md`](../../CONTRIBUTING.md). Raw output of a closed or
copyleft simulator is never reference data. Every dataset, constant and
example parameter has a row in the [data provenance](data-provenance.md)
table, and a parameter that cannot be sourced is labelled `assumed`, never
"literature".

## Status

frenkel is pre-alpha and under active development: no interface is stable,
and there is no release artifact, so building from source is the only way to
install. The plan, with the open clause of each milestone, is
[`docs/roadmap.md`](../../docs/roadmap.md).
