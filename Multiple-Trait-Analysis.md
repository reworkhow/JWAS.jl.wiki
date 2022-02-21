# Multi-trait analysis
  * [Multivariate Linear Mixed Model (Genomic data)](#mt_g)
  * [Multivariate Linear Additive Genetic Model](#mt)

## Multivariate Linear Mixed Model (Genomic data)
<div id="mt_g" />

```julia
# Step 1: Load packages
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets

# Step 2: Read data 
phenofile  = dataset("phenotypes.csv")
pedfile    = dataset("pedigree.csv")
genofile   = dataset("genotypes.csv")
phenotypes = CSV.read(phenofile,DataFrame,delim = ',',header=true,missingstrings=["NA"])
pedigree   = get_pedigree(pedfile,separator=",",header=true);
genotypes  = get_genotypes(genofile,separator=',',method="BayesC");
first(phenotypes,5)

# Step 3: Build Model Equations

model_equation  ="y1 = intercept + x1 + x2 + x2*x3 + ID + dam + genotypes
                  y2 = intercept + x1 + x2 + ID + genotypes
                  y3 = intercept + x1 + ID + genotypes";
model = build_model(model_equation);

# Step 4: Set Factors or Covariates
set_covariate(model,"x1");

# Step 5: Set Random or Fixed Effects
set_random(model,"x2");
set_random(model,"ID dam",pedigree);

# Step 6: Run Analysis
out=runMCMC(model,phenotypes);

# Step 7: Check Accuruacy
results    = innerjoin(out["EBV_y3"], phenotypes, on = :ID) 
accuruacy  = cor(results[!,:EBV],results[!,:bv3])
```

Note, user-defined inclusion probability can be set in the `Pi` argument in `get_genotypes()`. Below is an example for the restrictive model assuming any particular locus affects all three traits or none of them:
```julia
myPi=Dict([1.0; 1.0; 1.0]=>0.3,[0.0; 0.0; 0.0]=>0.7)
genotypes  = get_genotypes(genofile,separator=',',method="BayesB",Pi=myPi, estimatePi = true);
```


## Multivariate Linear Additive Genetic Model
<div id="mt" />

To run analysis without genomic data, just remove "genotypes" in the model_equation from the script above.