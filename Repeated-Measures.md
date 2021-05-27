# Repeated Measures (single-trait and multi-trait)
  * [Repeated Measures (Genomic data)](#st_g)
  * [Repeated Measures](#st)

## Repeated Measures (Genomic data)
<div id="st_g" />


### Data Description

I will simulate a dataset with repeated measures below in a naive way to demonstrate the use of JWAS for repeated measures. I simply duplicate the whole dataset at first and then duplicate a subset of 50 observations again. Now we have 2 observations on 50 individuals and 3 observations on the remaining 50 individuals. Then I add some noise to the phenotypes. Note that the simulation here is not realistic and I just use it to demonstrate the data format to fit repeatability models in JWAS. I make a column "pe", which is same as the "ID" column, for permanent environmental effects in our model.  

```julia
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets,StatsBase
phenofile  = dataset("phenotypes.csv")
phenotypes = CSV.read(phenofile,DataFrame,delim = ',',header=true,missingstrings=["NA"])
phenotypes = sort([phenotypes; phenotypes; phenotypes[sample(1:size(phenotypes,1),50,replace=false),:]])
phenotypes[!,:y1]=phenotypes[!,:y1]+randn(size(phenotypes,1))
phenotypes[!,:y2]=phenotypes[!,:y2]+randn(size(phenotypes,1))
phenotypes[!,:y3]=phenotypes[!,:y3]+randn(size(phenotypes,1))
phenotypes[!,:pe]=phenotypes[!,:ID]
show(phenotypes, allcols=true)
```

### JWAS Analysis

```julia
# Step 1: Load packages
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets,StatsBase

# Step 2: Read data 
pedfile    = dataset("pedigree.csv")
genofile   = dataset("genotypes.csv")
pedigree   = get_pedigree(pedfile,separator=",",header=true);
genotypes  = get_genotypes(genofile,separator=',',method="BayesC");
first(phenotypes,5)
```

```julia
# Step 3: Build Model Equations
model_equation  ="y1 = intercept + x1 + ID + pe + genotypes"
model = build_model(model_equation);

# Step 4: Set Factors or Covariates
set_covariate(model,"x1");

# Step 5: Set Random or Fixed Effects
set_random(model,"ID",pedigree); #polygenic effects
set_random(model,"pe"); #i.i.d. permanent environmental effects to account for the covariance between observations from the same individual

# Step 6: Run Analysis
out=runMCMC(model,phenotypes);

# Step 7: Check Accuruacy
results    = innerjoin(out["EBV_y1"], phenotypes, on = :ID) 
accuruacy  = cor(results[!,:EBV],results[!,:bv1])
```

## Repeated Measures
<div id="st_g" />

To run analysis without genomic data, just remove "genotypes" in the model_equation from the script above.