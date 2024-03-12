The fast block mode can be activated via the `fast_block` argument in the `runMCMC()` function. The `fast_block` argument can be assigned the number of SNPs in each block (i.e., block size). For instance, when `chain_length=1000` and `fast_block=100`, there will be 10 blocks, each containing 100 SNPs (i.e., block size=100). If `fast_block=true`, then block size is determined by the square root of the number of individuals. 

Note that when the fast_block mode is enabled, the block size will be displayed in JWAS printouts, e.g., "BLOCK SIZE: 100".


Relevant JWAS code:
```{julia}
if fast_blocks == true
    block_size = Int(floor(sqrt(mme.M[1].nObs)))
elseif typeof(fast_blocks) <: Number
    block_size = Int(floor(fast_blocks))
end
```
More details of the algorithm can be found in below paper: 

> Breen, E.J., MacLeod, I.M., Ho, P.N. et al. BayesR3 enables fast MCMC blocked processing for largescale multi-trait genomic prediction and QTN mapping analysis. Commun Biol 5, 661 (2022). https://doi.org/10.1038/s42003-022-03624-1


## Univariate Linear Mixed Model (`fast_block` mode)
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

## Single-trait Single-step Analysis (`fast_block` mode)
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

