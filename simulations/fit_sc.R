# Fit one gene with a standardized sparse cis GRM.
# Usage: Rscript fit_sc.R [--real] cells.txt grm.mtx sampleIDs.txt out_dir n_boot seed
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
real <- identical(args[1], "--real")
if (real) args <- args[-1]
stopifnot(length(args) == 6, nzchar(Sys.which("step1_fitNULLGLMM_qtl.R")))
cells <- fread(args[1], colClasses = list(character = c("iid", "cid")))
ids <- readLines(args[3])
out <- args[4]
nboot <- as.integer(args[5])
seed <- as.integer(args[6])
set.seed(seed)
pcs <- paste0("PC", 1:6, collapse = ",")
phenotype <- if (real) "expr" else "sc"
donor_cov <- if (real) paste0("pool,sex,age,", pcs) else pcs
cell_cov <- if (real) "UMI_total,ge_PC1,ge_PC2,percent.mt" else "percent.mt"
required <- c("iid", "cid", phenotype, strsplit(paste(donor_cov, cell_cov, sep = ","), ",")[[1]])
stopifnot(all(required %in% names(cells)), !anyNA(cells[, ..required]))
stopifnot(file.exists(args[2]), !anyDuplicated(ids), all(cells$iid %in% ids),
          !anyDuplicated(cells$cid), nboot >= 0, dir.create(out, recursive = TRUE, mode = "0700"))

fit <- function(x, label) {
    prefix <- tempfile()
    pheno <- paste0(prefix, ".csv")
    fwrite(x, pheno)
    log <- file.path(out, paste0(label, ".log"))
    cov <- if (real && label == "point") paste0("sex,age,pool,", pcs) else donor_cov
    opts <- c("--useSparseGRMtoFitNULL=true", "--useGRMtoFitNULL=true",
              paste0("--sparseGRMFile=", args[2]), paste0("--sparseGRMSampleIDFile=", args[3]),
              paste0("--phenoFile=", pheno), paste0("--phenoCol=", phenotype), "--sampleIDColinphenoFile=iid",
              paste0("--covarColList=", cov, ",", cell_cov), paste0("--sampleCovarColList=", donor_cov),
              "--traitType=count", "--isRemoveZerosinPheno=false", "--isCovariateOffset=true",
              "--isCovariateTransform=true", "--tauInit=1,0.1,0.1",
              if (real) c("--tol=0.01", "--relatednessCutoff=0", "--nThreads=1", "--isStoreSigma=false")
              else "--tol=0.001",
              "--skipVarianceRatioEstimation=true", paste0("--outputPrefix=", prefix))
    status <- system2("step1_fitNULLGLMM_qtl.R", shQuote(opts), stdout = log, stderr = log)
    model <- paste0(prefix, ".rda")
    if (status != 0 || !file.exists(model) || file.size(model) == 0) {
        warning("No estimate for ", label, ". See ", log)
        return(data.frame(estimate = NA_real_, converged = NA, tau2 = NA_real_))
    }
    env <- new.env()
    load(model, envir = env)
    if (real) {
        # Confirm that refits used the same donor assignment and the sampled expression.
        used <- as.character(env$modglmm$sampleID)
        stopifnot(identical(unique(used), ids[ids %in% x$iid]),
                  identical(sort(paste(used, as.numeric(env$modglmm$y))),
                            sort(paste(x$iid, x$expr))))
    }
    tau <- env$modglmm$theta[2:3]
    stopifnot(length(tau) == 2)
    h2 <- if (all(is.finite(tau)) && sum(tau) > 0) tau[1] / sum(tau) else NA_real_
    data.frame(estimate = h2, converged = isTRUE(env$modglmm$converged), tau2 = tau[2])
}

point <- fit(cells, "point")
se <- NA_real_
if (is.finite(point$estimate) && (!real || point$tau2 > 0) && nboot > 0) {
    boots <- rbindlist(lapply(seq_len(nboot), function(i) {
        if (real) set.seed(seed + i - 1L)
        # Draw from all cells, then retain each sampled cell ID once.
        draws <- sample.int(nrow(cells), nrow(cells), replace = TRUE)
        fit(cells[unique(draws)], paste0("boot", i))
    }))
    fwrite(boots, file.path(out, "bootstraps.csv"))
    se <- sd(boots$estimate, na.rm = TRUE)
}
p <- if (is.finite(se) && se > 0) pnorm(point$estimate / se, lower.tail = FALSE) else NA_real_
fwrite(data.frame(point, se = se, p_one_sided = p), file.path(out, "result.csv"))
if (!is.finite(point$estimate)) message("Point estimate undefined. See point.log.")
