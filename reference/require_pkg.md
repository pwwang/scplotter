# Check that an optional package is installed

Check that an optional package is installed

## Usage

``` r
require_pkg(pkg, context = NULL, bioc = FALSE, extra = NULL)
```

## Arguments

- pkg:

  Package name.

- context:

  Optional description of why the package is needed.

- bioc:

  Logical; if `TRUE`, recommend `BiocManager::install()`.

- extra:

  Optional install command string overriding the default hint.

## Value

`TRUE` invisibly if the package is available; otherwise stops with an
actionable installation message.
