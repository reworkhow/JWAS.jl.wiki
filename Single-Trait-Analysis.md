# Sinlge-trait analysis
  * [Univariate Linear Additive Genetic Model](#st)
  * [Univariate Linear Mixed Model (Genomic data)](#st_g)

## Univariate Linear Additive Genetic Model
<div id="st" />

## Step 1: Load packages
```julia
using JWAS,DataFrames,CSV, Statistics
```

## Step 2: Read data 

```julia
phenofile  = "phenotypes.csv"
pedfile    = "pedigree.csv"
genofile   = "genotypes.csv"

phenotypes = CSV.read(phenofile,DataFrame,delim = ',',header=true,missingstrings=["NA"])
pedigree   = get_pedigree(pedfile,separator=",",header=true);
genotypes  = get_genotypes(genofile,separator=',',method="BayesC");
first(phenotypes,5)
```

### Step 3: Build Model Equations

```julia
model_equation  ="y1 = intercept + x1 + x2 + x2*x3 + ID + dam + genotypes
                  y2 = intercept + x1 + x2 + ID + genotypes
                  y3 = intercept + x1 + ID + genotypes";

model = build_model(model_equation);
```

### Step 4: Set Factors or Covariates

```julia
set_covariate(model,"x1");
```

### Step 5: Set Random or Fixed Effects

```julia
set_random(model,"x2");
set_random(model,"ID dam",pedigree);
```

### Step 6: Run Analysis

```julia
out2=runMCMC(model2,phenotypes);
```

### Step 7: Check Accuruacy
```julia
results    = innerjoin(out["EBV_y3"], phenotypes, on = :ID) 
accuruacy  = cor(results[:EBV],results[:bv3])
```