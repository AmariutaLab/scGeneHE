# Fit one simulated phenotype with a standardized sparse cis GRM.
# Usage: Rscript fit_sc.R cells.txt grm.mtx sampleIDs.txt out_dir n_boot seed
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6, nzchar(Sys.which("step1_fitNULLGLMM_qtl.R")))
cells <- fread(args[1], colClasses = list(character = c("iid", "cid")))
ids <- readLines(args[3])
out <- args[4]
nboot <- as.integer(args[5])
set.seed(as.integer(args[6]))
pcs <- paste0("PC", 1:6, collapse = ",")
stopifnot(file.exists(args[2]), !anyDuplicated(ids), all(cells$iid %in% ids),
          !anyDuplicated(cells$cid), nboot >= 0, dir.create(out, recursive = TRUE))

fit <- function(x, label) {
    prefix <- tempfile()
    pheno <- paste0(prefix, ".csv")
    fwrite(x, pheno)
    log <- file.path(out, paste0(label, ".log"))
    opts <- c("--useSparseGRMtoFitNULL=true", "--useGRMtoFitNULL=true",
              paste0("--sparseGRMFile=", args[2]), paste0("--sparseGRMSampleIDFile=", args[3]),
              paste0("--phenoFile=", pheno), "--phenoCol=sc", "--sampleIDColinphenoFile=iid",
              paste0("--covarColList=", pcs, ",percent.mt"), paste0("--sampleCovarColList=", pcs),
              "--traitType=count", "--isRemoveZerosinPheno=false", "--isCovariateOffset=true",
              "--isCovariateTransform=true", "--tauInit=1,0.1,0.1", "--tol=0.001",
              "--skipVarianceRatioEstimation=true", paste0("--outputPrefix=", prefix))
    status <- system2("step1_fitNULLGLMM_qtl.R", shQuote(opts), stdout = log, stderr = log)
    model <- paste0(prefix, ".rda")
    if (status != 0 || !file.exists(model) || file.size(model) == 0) {
        warning("No estimate for ", label, ". See ", log)
        return(data.frame(estimate = NA_real_, converged = NA))
    }
    env <- new.env()
    load(model, envir = env)
    tau <- env$modglmm$theta[2:3]
    stopifnot(length(tau) == 2)
    h2 <- if (all(is.finite(tau)) && sum(tau) > 0) tau[1] / sum(tau) else NA_real_
    data.frame(estimate = h2, converged = isTRUE(env$modglmm$converged))
}

point <- fit(cells, "point")
se <- NA_real_
if (is.finite(point$estimate) && nboot > 0) {
    boots <- rbindlist(lapply(seq_len(nboot), function(i) {
        # The simulation workflow keeps each sampled cell ID once per refit.
        draws <- sample.int(nrow(cells), nrow(cells), replace = TRUE)
        fit(cells[unique(draws)], paste0("boot", i))
    }))
    fwrite(boots, file.path(out, "bootstraps.csv"))
    se <- sd(boots$estimate, na.rm = TRUE)
}
p <- if (is.finite(se) && se > 0) pnorm(point$estimate / se, lower.tail = FALSE) else NA_real_
fwrite(data.frame(point, se = se, p_one_sided = p), file.path(out, "result.csv"))
if (!is.finite(point$estimate)) message("Point estimate undefined. See point.log.")
