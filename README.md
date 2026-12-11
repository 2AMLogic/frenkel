# frenkel

A clean-room Rust engine for simulating dielectric breakdown: electric-field
maps, percolation statistics of defect generation, pre- and post-breakdown
conduction, and electro-thermal damage.

**Status:** pre-alpha and under active development; no interface is stable.
The library covers milestones M0 to M11 of the plan in
[`docs/roadmap.md`](docs/roadmap.md) — M0 and M8 complete, the rest partly,
with the open clause of each named there. The rules for contributing, above
all the clean-room license tiers, are in [`CONTRIBUTING.md`](CONTRIBUTING.md).

## Using it

[`docs/usage.md`](docs/usage.md) is the user guide: building from source with
the pinned toolchain, the three `frenkel-cli` subcommands (`run`, `sweep` and
`validate`) with a runnable command each, a table of every input under
[`examples/`](examples) with the milestone it demonstrates, and the Python
bindings. There is no release artifact yet, so building from source is the only
way to install. The same guide, the design notes and the validation record are
published as a manual at <https://frenkel.2amlogic.com/manual/>.

Pinch the Gate runs a dielectric breakdown simulation in the browser using
the [`frenkel-wasm` bindings](crates/frenkel-wasm/).

## Scope

frenkel implements published physics of insulator wear-out and breakdown:

- **Percolation statistics:** an oxide generates defects until a conducting
  path connects the electrodes. This gives Weibull distributions of
  time-to-breakdown and charge-to-breakdown, and how they scale with
  thickness and area.
- **Defect-generation kinetics:** generation laws from the literature that
  depend on field, voltage, temperature and time, all behind one interface.
- **Field maps:** electrostatics of stacks and device geometries, including
  field enhancement at edges and corners and feedback from trapped charge.
- **Conduction:** tunnelling and trap-assisted leakage before breakdown, and
  conduction through the broken spot afterwards.
- **Electro-thermal damage:** Joule heating of the breakdown path, and its
  growth from soft to hard breakdown.

The name honours Yakov Frenkel. His work on field-assisted emission from traps
(the Poole–Frenkel effect) underlies one of the conduction mechanisms modelled
here.

## License

MIT; see [`LICENSE`](LICENSE).
