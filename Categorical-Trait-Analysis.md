# Categorical Trait Analysis
  * [Data Simulation](#sim)
  * [Univariate Linear Mixed Model (Genomic data)](#ct_g)


## Data Simulation
<div id="sim" />

> Categorical Traits are allowed if the argument `categorical_trait`=true in runMCMC(). 

> Categorical phenotypes should be coded as 1,2,3...

Below we will convert a continuous trait "y1" to a categorical trait by setting phenotypic values below -1.7 as category "1", values between -1.7 and 0.0 as category "2", and values larger than 0.0 as category "3". This is used to demonstrate categorical trait analysis using JWAS.

```julia
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets

phenofile  = dataset("phenotypes.csv")
phenotypes = CSV.read(phenofile,DataFrame,delim = ',',header=true,missingstrings=["NA"])
category1_sel = phenotypes[!,:y1] .< -1.7
category2_sel = -1.7 .< phenotypes[!,:y1] .< 0.0
category3_sel = phenotypes[!,:y1] .> 0.0
phenotypes[category1_sel, :y1] .= 1
phenotypes[category2_sel, :y1] .= 2
phenotypes[category3_sel, :y1] .= 3
```

## Univariate Linear Mixed Model (Genomic data)
<div id="ct_g" />

```julia
# Step 1: Load packages
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets

# Step 2: Read data 
pedfile    = dataset("pedigree.csv")
genofile   = dataset("genotypes.csv")
pedigree   = get_pedigree(pedfile,separator=",",header=true);
genotypes  = get_genotypes(genofile,separator=',',method="BayesC");
first(phenotypes,5)

# Step 3: Build Model Equations

model_equation  ="y1 = intercept + x1 + x2 + x2*x3 + ID + dam + genotypes"
model = build_model(model_equation);

# Step 4: Set Factors or Covariates
set_covariate(model,"x1");

# Step 5: Set Random or Fixed Effects
set_random(model,"x2");
set_random(model,"ID dam",pedigree);

# Step 6: Run Analysis
out=runMCMC(model,phenotypes,categorical_trait=true);

# Step 7: Check Accuruacy
results    = innerjoin(out["EBV_y1"], phenotypes, on = :ID) 
accuruacy  = cor(results[!,:EBV],results[!,:bv1])
```

## Univariate Linear Additive Genetic Model
<div id="st_g" />

To run analysis without genomic data, just remove "genotypes" in the model_equation from the script above.