

#  Fast blocked Gibbs sampling
The fast blocked Gibbs sampling for Bayesian linear mixed model is proposed in below paper: 
> Breen, E.J., MacLeod, I.M., Ho, P.N. et al. BayesR3 enables fast MCMC blocked processing for largescale multi-trait genomic prediction and QTN mapping analysis. Commun Biol 5, 661 (2022). https://doi.org/10.1038/s42003-022-03624-1

> "We introduce a form of blocked Gibbs sampling for estimating SNP effects from Markov chains that greatly reduces computational time by sampling each SNP effect iteratively _n_-times from conditional block posteriors. Subsequent iteration over all blocks _m_-times produces chains of length _m_ × _n_."

# JWAS
The fast block mode can be activated via the `fast_block` argument in the `runMCMC()` function. The `fast_block` argument can be assigned the number of SNPs in each block (i.e., block size). For example, for 50k SNP, when `chain_length=1000` and `fast_block=100`, there will be 500 blocks, each containing 100 SNPs (i.e., block size=100 SNPs). If `fast_block=true`, then block size is the square root of the number of individuals. Note that when the fast_block mode is enabled, the number of SNPs in each block will be displayed in JWAS printouts, e.g., "BLOCK SIZE: 100".

**JWAS code to determine block size**:
```{julia}
if fast_blocks == true
    block_size = Int(floor(sqrt(mme.M[1].nObs)))
elseif typeof(fast_blocks) <: Number
    block_size = Int(floor(fast_blocks))
end
```
**JWAS structure for outer and inner iterations**:

#total iterations = #outer iterations $*$ #inner iterations

```{julia}
#MCMC iteration start
for k in 1:outer_niter
    for i in 1:blocks
        nreps = block_size #nreps=block_size, outer_niter=niter/block_size
        for reps = 1:nreps
            for j=1:block_size
                #sample marker effects
	    end
	end
    end 
end
#MCMC iteration end
```

*  for example: 50k SNPs, block size = 100 SNPs (thus 500 blocks), 2000 total iterations
* 2000 total iterations = 20  outer iterations  * 100 inner iterations
* in each outer iteration:  collect 100 MCMC samples for 100 SNPs in block1,......, collect 100 MCMC samples for 100 SNPs in block500 --> in total, we collect 100 MCMC samples for 50k SNPs.
* in each outer iteration, we have 100 MCMC samples for all SNPs. --> Thus, for all 20 outer iterations, we will have 2000 MCMC samples for all SNPs.


# JWAS examples
Note that `fast_block` now only works for one class of genotype, so `fast_block` cannot be used for [Multi-class Bayesian Analysis](https://github.com/reworkhow/JWAS.jl/wiki/Multiclass-Bayesian-analysis).

## Univariate Linear Mixed Model (`fast_block`)
```{julia}
# Step 1: Load packages
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets, Random
Random.seed!(123)

# Step 2: Read data
phenofile = dataset("phenotypes.csv")
pedfile = dataset("pedigree.csv")
genofile = dataset("genotypes.csv")
phenotypes = CSV.read(phenofile,DataFrame,delim = ',',header=true,missingstrings=["NA"])
pedigree = get_pedigree(pedfile,separator=",",header=true);
genotypes = get_genotypes(genofile,separator=',',method="BayesC");
first(phenotypes,5)

# Step 3: Build Model Equations
model_equation ="y1 = intercept + x1 + x2 + x2*x3 + ID + dam + genotypes";
model = build_model(model_equation);

# Step 4: Set Factors or Covariates
set_covariate(model,"x1");

# Step 5: Set Random or Fixed Effects
set_random(model,"x2");
set_random(model,"ID dam",pedigree);

# Step 6: Run Analysis
out=runMCMC(model,phenotypes,chain_length = 1000, fast_blocks = 100);

# Step 7: Check Accuracy
results    = innerjoin(out["EBV_y1"], phenotypes, on = :ID) 
accuracy  = cor(results[!,:EBV],results[!,:bv1])
```

## Single-trait Single-step Analysis (`fast_block`)
```{julia}
# Step 1: Load packages
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets, Random
Random.seed!(123)

# Step 2: Read data
phenofile = dataset("phenotypes.csv")
pedfile = dataset("pedigree.csv")
genofile = dataset("genotypes.csv")
phenotypes = CSV.read(phenofile,DataFrame,delim = ',',header=true,missingstrings=["NA"])
pedigree = get_pedigree(pedfile,separator=",",header=true);
genotypes = get_genotypes(genofile,separator=',',method="BayesC");
first(phenotypes,5)

# Step 3: Build Model Equations
model_equation ="y1 = intercept + x1 + x2 + x2*x3 + ID + dam + genotypes";
model = build_model(model_equation);

# Step 4: Set Factors or Covariates
set_covariate(model,"x1");

# Step 5: Set Random or Fixed Effects
set_random(model,"x2");
set_random(model,"ID dam",pedigree);

# Step 6: Run Analysis
out=runMCMC(model,phenotypes,single_step_analysis=true,pedigree=pedigree,chain_length = 1000, fast_blocks = 100);

# Step 7: Check Accuracy
results    = innerjoin(out["EBV_y1"], phenotypes, on = :ID) 
accuracy  = cor(results[!,:EBV],results[!,:bv1])
```

## Multivariate Linear Mixed Model (`fast_block`)
```{julia}
# Step 1: Load packages
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets, Random
Random.seed!(123)

# Step 2: Read data
phenofile =  dataset("phenotypes.csv")
pedfile =  dataset("pedigree.csv")
genofile =  dataset("genotypes.csv")
phenotypes = CSV.read(phenofile,DataFrame,delim =  ',',header=true,missingstrings=["NA"])
pedigree =  get_pedigree(pedfile,separator=",",header=true);
genotypes =  get_genotypes(genofile,separator=',',method="BayesC");
first(phenotypes,5)

# Step 3: Build Model Equations
model_equation ="y1 = intercept + x1 + x2 + x2*x3 + ID + dam + genotypes
                 y2 = intercept + x1 + x2 + ID + genotypes
                 y3 = intercept + x1 + ID + genotypes";
model =  build_model(model_equation);

# Step 4: Set Factors or Covariates
set_covariate(model,"x1");

# Step 5: Set Random or Fixed Effects
set_random(model,"x2");
set_random(model,"ID dam",pedigree);

# Step 6: Run Analysis
out=runMCMC(model,phenotypes,chain_length =  1000, fast_blocks =  100);

# Step 7: Check Accuruacy
results =  innerjoin(out["EBV_y3"], phenotypes, on = :ID)
accuruacy =  cor(results[!,:EBV],results[!,:bv3])
```