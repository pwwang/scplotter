# Property tests for historical bug fixes

This directory documents the property-based regression suite under `tests/testthat/test-property-*.R`.
Each test encodes a general invariant (character output, weighted selection equivalence,
normalization bounds, factor/order preservation, option defaults, metadata propagation, etc.)
restored by historical fix commits, rather than replaying one reported example.

Run only the property suite from the repository root:

```sh
/home/pwwang/miniconda3/bin/Rscript --vanilla -e 'testthat::test_local("/home/pwwang/github/.r-opt-run/scplotter/prop", filter="property", reporter="summary", stop_on_failure=FALSE)'
```

Generators live in `tests/testthat/helper-property.R`; they are pure base-R functions that build
random synthetic clonal repertoires, table inputs, and enrichment data frames. Each test sets
`set.seed(20261216)` and loops over 10-50 deterministic cases. Tests are offline, need no network
or optional external services, use no new package dependencies, and avoid file I/O.

`mapping.json` maps every commit in `propdata/fixes.json` exactly once to a property test nodeid
or to a specific non-test reason (documentation, CI, metadata, or Seurat/Giotto integration).
