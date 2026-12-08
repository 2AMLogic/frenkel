# book

Source of the frenkel manual: the user guide, the physics manual, the
validation record and the data provenance table. It is published at
<https://frenkel.2amlogic.com/manual/> with every deploy of the site
(`scripts/deploy-site.sh`, which also puts the rustdoc pages of the workspace
under `manual/api/`).

Every chapter except the introduction and the API reference is a one-line
`{{#include}}` of a document under `docs/`: the manual is built from the
repository's documents, never a second copy of them. Edit the document, not the
stub. A link that leaves the manual goes to the file on GitHub. mdBook resolves
the links of an included file against the including chapter, so
`resolve-links.py`, an mdBook preprocessor, expands the includes and makes
those links.

Build it locally with [mdBook](https://rust-lang.github.io/mdBook/) 0.5.4 (the
release CI pins in `.github/actions/install-mdbook/action.yml`) and python3:

```sh
mdbook build book      # renders into book/book/
mdbook serve book      # live preview
```

The `api/` pages the API reference chapter links to exist only in the site
build, which adds the rustdoc output. CI runs that build
(`scripts/deploy-site.sh --build-only`) and then checks every internal link of
the result with `scripts/check-site-links.py`.
