test_that("dataset names are resolved to qualified available names", {
    datasets <- c("scplotter::cellphonedb_res", "Seurat::cc.genes", "scRepertoire::contig_list")
    expect_identical(
        resolve_dataset_name("scplotter::cellphonedb_res", datasets),
        "scplotter::cellphonedb_res"
    )
    expect_identical(
        resolve_dataset_name(" cellphonedb_res ", datasets),
        "scplotter::cellphonedb_res"
    )
    expect_identical(
        resolve_dataset_name("\"cellphonedb_res\"", datasets),
        "scplotter::cellphonedb_res"
    )
    expect_identical(
        resolve_dataset_name("`scplotter::cellphonedb_res`", datasets),
        "scplotter::cellphonedb_res"
    )
    expect_null(resolve_dataset_name("None", datasets))
    expect_null(resolve_dataset_name(NULL, datasets))
})

test_that("ambiguous unqualified dataset names are not resolved", {
    datasets <- c("pkgA::foo", "pkgB::foo")
    expect_null(resolve_dataset_name("foo", datasets))
})

test_that("uniquely named datasets are found in prompts", {
    datasets <- c("scplotter::cellphonedb_res", "Seurat::cc.genes")
    expect_identical(
        find_dataset_in_prompt("Generate a plot for the cellphonedb_res data.", datasets),
        "scplotter::cellphonedb_res"
    )
    expect_null(find_dataset_in_prompt("Do a heatmap instead", datasets))
    expect_null(find_dataset_in_prompt("Compare cellphonedb_res and cc.genes", datasets))
})
