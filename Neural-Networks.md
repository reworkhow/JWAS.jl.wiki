# Bayesian Neural Networks

## Single-trait Bayesian Neural Networks (Genomic data)
<div id="st_g" />

### example(a): fully-connected neural networks (using t-trait Bayesian Alphabet with t = number of hidden nodes)
- activation function: tanh (other supported activation functions: "sigmoid", "relu", "leakyrelu", "linear")
- sampler: Hamiltonian Monte Carlo (to sample hidden nodes)
- number of hidden nodes: 3
- bayesian model: multi-trait BayesC (to sample marker effects)

```julia
# Step 1: Load packages
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets

# Step 2: Read data 
phenofile  = dataset("phenotypes.csv")
genofile   = dataset("genotypes.csv")
phenotypes = CSV.read(phenofile,DataFrame,delim = ',',header=true,missingstrings=["NA"])
genotypes  = get_genotypes(genofile,separator=',',method="BayesC");

# Step 3: Build Model Equations
model_equation  ="y1 = intercept + genotypes"
model = build_model(model_equation,num_latent_traits=3,nonlinear_function="Neural Network",activation_function="tanh");

# Step 6: Run Analysis
out=runMCMC(model,phenotypes); 

# Step 7: Check Accuruacy
results    = innerjoin(out["EBV_NonLinear"], phenotypes, on = :ID) 
accuruacy  = cor(results[!,:EBV],results[!,:bv1])
```


### example(b): fully-connected neural networks (using independent single-trait Bayesian Alphabet for each hidden node)
example(a) vs example(b), in example(b):
- set `mega_trait=true` in `runMCMC()` function to perform multiple independent single-trait Bayesian Alphabet.
- bayesian model: multiple independent single-trait BayesC (to sample marker effects)

```julia
# Step 1: Load packages
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets

# Step 2: Read data 
phenofile  = dataset("phenotypes.csv")
genofile   = dataset("genotypes.csv")
phenotypes = CSV.read(phenofile,DataFrame,delim = ',',header=true,missingstrings=["NA"])
genotypes  = get_genotypes(genofile,separator=',',method="BayesC");

# Step 3: Build Model Equations
model_equation  ="y1 = intercept + genotypes"
model = build_model(model_equation,num_latent_traits=3,nonlinear_function="Neural Network",activation_function="tanh");

# Step 6: Run Analysis
out=runMCMC(model,phenotypes,mega_trait=true); 

# Step 7: Check Accuruacy
results    = innerjoin(out["EBV_NonLinear"], phenotypes, on = :ID) 
accuruacy  = cor(results[!,:EBV],results[!,:bv1])
```


