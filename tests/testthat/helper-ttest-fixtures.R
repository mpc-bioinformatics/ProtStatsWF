# Shared fixtures for ttest-related tests.
# testthat sources helper-*.R files automatically before running any test file.

file_proteins <- system.file("extdata", "proteins_HCC.csv", package = "ProtStatsWF")
file_clinical  <- system.file("extdata", "clinical_data.csv", package = "ProtStatsWF")

D_hcc <- prepareData(dataPath = file_proteins, intensityColumns = 6:43,
                       proteinNameColumn = "Protein", sampleInfoPath = file_clinical,
                       sampleNameColumn = "Sample", verbose = FALSE)

D_long <- ProtStatsWF:::.pivotLongerSE(SE = D_hcc, assayName = "intensity_norm")
D_long_nonorm <- ProtStatsWF:::.pivotLongerSE(SE = D_hcc, assayName = "intensity")

DATA_hcc  <- as.data.frame(SummarizedExperiment::assay(D_hcc, "intensity_norm"))
ID_hcc    <- as.data.frame(SummarizedExperiment::rowData(D_hcc))
group_hcc <- droplevels(factor(SummarizedExperiment::colData(D_hcc)[, "Group"]))

ttest_res <- ttest(SE = D_hcc, assay = "intensity_norm",
                  groupColumn = "Group", sampleColumn = "PatientID",
                  logBeforeTest = FALSE, delogForFC = TRUE, logBase = 2,
                  minObs = 3, paired = TRUE, verbose = FALSE)

fc_col <- paste0("FC_", levels(group_hcc)[[1]], "_divided_by_", levels(group_hcc)[[2]])
sig_cats   <- ProtStatsWF:::.calcSignCat_ttest(
  p = ttest_res$p, pAdj = ttest_res$p.fdr, fc = ttest_res[[fc_col]]
)
candidates <- which(as.character(sig_cats) == "significant after FDR correction")

