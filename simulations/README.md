# Simulations and donor permutation

- **Simulated expression (Figure 2).** We shuffle expression values across cells and keep each cell's donor ID fixed.
- **Measured expression (OneK1K).** We [shuffle which genotype each donor is assigned](#donor-permutation-for-measured-expression). Each donor keeps their own cells, expression values and covariates.

Run the examples from the repository root with Python, NumPy and pandas
([`envs/pythn.yaml`](../envs/pythn.yaml)).

## One simulated gene

```sh
python simulations/simulate.py ../demo --seed 9
python -m unittest discover -s simulations
```

The first command simulates genotypes for 100 donors and writes the cell expression
values and standardized donor sums for the causal and shuffled genes.
Change `--seed` to simulate another gene on the same genotype panel.

For each replicate, we standardize each variable SNP across donors using
the sample standard deviation. We draw five causal SNPs without replacement
and sample independent effects from a normal distribution with mean zero
and variance `h2 / 5`. Each donor's genetic value is the sum of the standardized
dosages multiplied by these effects. For each of K groups of cells per donor,
we draw one normal environmental effect with mean zero and variance
`var(genetic) * (1 - h2) / h2`. We exponentiate the sum of genetic and
environmental effects, then set a random fraction of cells per donor to zero.

**Causal and shuffled genes.** We shuffle the final expression values once
across all cells. Cell IDs, donor IDs and covariates stay fixed. Both methods
use the same shuffled expression vector. For GCTA we sum the values within
each donor, subtract the mean of the donor sums and divide by their sample
standard deviation. Each arm is standardized separately.

Figure 2 used 1,000 donors, 50 cells per donor, K = 1, five causal variants,
80% sparsity and 100 replicates at each input heritability (0.01, 0.025,
0.035, 0.05 and 0.10). Set `--cells`, `--groups`, `--causal`, `--sparsity`
and `--h2` to vary these parameters. The example uses synthetic genotypes,
so the estimates will differ from those in Figure 2.

## Fit both methods on one genotype panel

This example uses the 1000 Genomes panel in `example/`, PLINK 1.9
and a GCTA executable that supports compressed
text GRMs and unconstrained REML. Set `GCTA` to your executable if needed.

```sh
set -eu
panel=example/HM_chr1_1MB_100_indiv
work=../simulation_example
GCTA=${GCTA:-gcta64}
mkdir "$work"
plink --bfile "$panel" --recode A --out "$work/panel"
plink --bfile "$panel" --pca 6 --out "$work/panel"
"$GCTA" --bfile "$panel" --make-grm-gz --out "$work/cis"
run="$work/rep0"
python simulations/simulate.py "$run" --seed 9 --h2 0.10 \
    --raw "$work/panel.raw" --pcs "$work/panel.eigenvec"
for arm in causal shuffled; do
    if ! python simulations/gcta.py "$run/$arm/gcta" --gcta "$GCTA" \
        --grm "$work/cis" --pheno "$run/$arm/pb.phen" --qcovar "$run/pcs.qcovar"
    then
        grep -q 'failed:' "$run/$arm/gcta/result.csv" || exit 1
        echo "No estimate for $arm. See $run/$arm/gcta/stdout.log" >&2
    fi
done
```

The PC file has no header and contains FID, IID and six PCs. We match
donors by ID before expanding their covariates to cells. The example
computes PCs on the small panel for convenience. Use the study's genotype
PCs when working with a study panel. Missing SNP dosages are mean-imputed
after excluding invariant variants.

**Pseudobulk GCTA.** `gcta.py` fits one observation per donor with
`--reml --reml-no-constrain`. It reads the signed `V(G)/Vp` estimate
and its analytical standard error from the .hsq file. The one-sided
p-value is the upper standard normal tail at estimate / SE. The GCTA
likelihood-ratio p-value is a separate statistic. A failed fit leaves
a row with empty estimates in `result.csv` and exits with an error.
The loop continues after a recorded fit failure. Check `stdout.log` for the cause.

**scGeneHE.** Follow the [installation instructions](../README.md) for
SAIGE, SAIGE-QTL and R. Use the same standardized sparse GRM for both arms.
The example uses 245 markers for the bundled panel. Adjust this number
for other panels. Run the R script in the SAIGE-QTL environment.

```sh
printf 'region\n' > "$work/region.txt"
bash scGeneHE/generate_grm.sh "$work/region.txt" "$panel" 245 "$work/grm"
prefix="$work/grm/region/region"
suffix=relatednessCutoff_0.125_245_randomMarkersUsed.sparseGRM.mtx
conda activate saigeqtl
for arm in causal shuffled; do
    Rscript simulations/fit_sc.R "$run/$arm/${arm}_cells.txt" \
        "${prefix}_standard_${suffix}" "${prefix}_${suffix}.sampleIDs.txt" \
        "$run/$arm/sc" 100 17
done
```

The final arguments are the number of bootstrap refits and the seed.
The simulated cell model includes six donor PCs and a cell covariate
drawn uniformly between zero and one. For each bootstrap, we sample
cells with replacement and retain each sampled cell ID once. The standard
error is the sample SD of defined bootstrap estimates. The script records
convergence separately and skips the downstream marker variance-ratio step.

## Summarize a simulation setting

Use one CSV per method and setting with columns `replicate,arm,estimate,se`.
Include every attempted replicate (0 through 99) once per arm (`causal`,
`shuffled`). Leave unavailable values blank. Run
`python simulations/metrics.py results.csv --attempts 100`.

- The mean uses all returned estimates. A returned estimate can precede convergence.
- Power and type I error are the fractions of all attempts in their respective
  arms with one-sided p < 0.05.
- For AUROC we rank by signed estimate / SE. When both are zero we assign
  a score of zero, leaving the p-value undefined. The main calculation omits
  genes with missing values or nonzero estimates and zero SE. The supplementary
  calculation (`AUROC_all`) ties these genes below every scored gene.
  Each tied causal–shuffled pair contributes 0.5.

## Donor permutation for measured expression

For each gene, we shuffle the donor IDs associated with the genetic
relationship matrix (GRM), leaving the expression data unchanged.
We use the same permutation for scGeneHE and pseudobulk GCTA. The script
matches donors by ID because the two GRMs can list them in different orders.

### Generate or reuse a donor permutation

Use a different `--seed` for each gene to generate a new permutation.

```sh
python simulations/permute_donors.py ../null_gene --seed 271 \
    --grm gene --sample-ids gene.sampleIDs.txt
```

To reuse a previous assignment, replace `--seed 271` with
`--mapping gene.mapping.tsv`. Each line gives the original family ID
(FID) and individual ID (IID), followed by the reassigned FID and IID.
Omit the header. Each donor must occur once on each side.

In the OneK1K analysis, we used each gene's saved permutation for both
methods for 99 of the 100 genes. For the remaining gene, the original
permutation was unavailable, so we generated a new one for scGeneHE alone.

The inputs are the original scGeneHE donor IDs (one IID per line) and
the GCTA files `gene.grm.id` and `gene.grm.gz`. Omit `--grm gene` to run
scGeneHE alone. The output files still contain the original donor IDs
in a different order. The OneK1K inputs and permutations are not included
in this folder.

### Fit the permuted gene

The scGeneHE point fit and every bootstrap refit use the original matrix
and the same permuted ID file. The last two arguments specify the number
of bootstrap samples and the seed for the first sample.

```sh
Rscript simulations/fit_sc.R --real gene.cells.csv gene.mtx \
    ../null_gene/null.sampleIDs.txt ../null_gene/sc 100 17
```

For the OneK1K model, `gene.cells.csv` has one row per cell with donor ID
`iid`, unique cell ID `cid`, expression `expr`, donor covariates `sex`,
`age`, `pool`, `PC1` through `PC6`, and cell covariates `UMI_total`,
`ge_PC1`, `ge_PC2` and `percent.mt`. We bootstrap genes with a defined
estimate and a positive second variance component. For each refit, we
sample cells with replacement across all donors and keep each sampled
cell once. The standard error is the sample standard deviation of the
bootstrap estimates, excluding missing values.

For pseudobulk GCTA, use the same donor permutation and the original
covariate-adjusted phenotype (FID, IID and expression residual, no header).

```sh
python simulations/gcta.py ../null_gene/gcta --grm ../null_gene/null \
    --pheno gene_residuals.phen --gcta "${GCTA:-gcta64}"
```
