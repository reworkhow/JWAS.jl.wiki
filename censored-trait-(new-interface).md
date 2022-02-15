# Single trait

```julia
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets

######################################################
# y1 - censored trait
######################################################
phenofile  = dataset("phenotypes.csv")
phenotypes = CSV.read(phenofile,DataFrame,delim = ',',header=true,missingstrings=["NA"])

phenotypes[!, :lower_bound] .= round.(phenotypes[!, :y1],digits=2);
phenotypes[!, :upper_bound] .= round.(phenotypes[!, :y1],digits=2);
phenotypes[0.0 .< phenotypes[!, :y1] .< 1.0, :upper_bound] .= phenotypes[0.0 .< phenotypes[!, :y1] .< 1.0, :y1] .+ 0.5;
phenotypes[0.0 .< phenotypes[!, :y1] .< 1.0, :lower_bound] .= phenotypes[0.0 .< phenotypes[!, :y1] .< 1.0, :y1] .- 0.5;
phenotypes[phenotypes[!, :y1] .> 2.0,:upper_bound] .= Inf;
phenotypes[phenotypes[!, :y1] .> 2.0,:lower_bound] .= 2.0;
phenotypes[phenotypes[!, :y1] .< -3.0,:upper_bound].= -3.0;
phenotypes[phenotypes[!, :y1] .< -3.0,:lower_bound].= -Inf;

phenotypes[!,[:lower_bound,:upper_bound]]
```

```julia
#Step 1: rename the lower bound as "traitname_l", and upper bound as "traitname_u"
rename!(phenotypes, :lower_bound => :y1_l, :upper_bound => :y1_u)
phenotypes=phenotypes[:,[:ID,:y1_l,:y1_u,:bv1]]

# Step 2: Read data
genofile   = dataset("genotypes.csv")
genotypes  = get_genotypes(genofile,separator=',',method="BayesC");

# Step 3: Build Model Equations
model_equation  ="y1 = intercept + genotypes"
model_st = build_model(model_equation,censored_trait=["y1"])

# Step 6: Run Analysis
out=runMCMC(model_st,phenotypes,double_precision=true,chain_length=5000);

# Step 7: Check Accuruacy
results    = innerjoin(out["EBV_y1_l"], phenotypes, on = :ID)
accuruacy  = cor(results[!,:EBV],results[!,:bv1])
```

# Multi-trait
```julia
using JWAS,DataFrames,CSV,Statistics,JWAS.Datasets,Random
Random.seed!(1)

phenofile  = dataset("phenotypes.csv")
phenotypes = CSV.read(phenofile,DataFrame,delim = ',',header=true,missingstrings=["NA"])

#make lb,ub for y1 - censored trait
phenotypes[!, :lower_bound1] .= round.(phenotypes[!, :y1],digits=2);
phenotypes[!, :upper_bound1] .= round.(phenotypes[!, :y1],digits=2);
phenotypes[0.0 .< phenotypes[!, :y1] .< 1.0, :upper_bound1] .= phenotypes[0.0 .< phenotypes[!, :y1] .< 1.0, :y1] .+ 0.5;
phenotypes[0.0 .< phenotypes[!, :y1] .< 1.0, :lower_bound1] .= phenotypes[0.0 .< phenotypes[!, :y1] .< 1.0, :y1] .- 0.5;
phenotypes[phenotypes[!, :y1] .> 2.0,:upper_bound1] .= Inf;
phenotypes[phenotypes[!, :y1] .> 2.0,:lower_bound1] .= 2.0;
phenotypes[phenotypes[!, :y1] .< -3.0,:upper_bound1].= -3.0;
phenotypes[phenotypes[!, :y1] .< -3.0,:lower_bound1].= -Inf;

#make lb,ub for y2 -  censored trait
phenotypes[!, :lower_bound2] .= round.(phenotypes[!, :y2],digits=2);
phenotypes[!, :upper_bound2] .= round.(phenotypes[!, :y2],digits=2);
phenotypes[0.0 .< phenotypes[!, :y2] .< 1.0, :upper_bound2] .= phenotypes[0.0 .< phenotypes[!, :y2] .< 1.0, :y2] .+ 0.5;
phenotypes[0.0 .< phenotypes[!, :y2] .< 1.0, :lower_bound2] .= phenotypes[0.0 .< phenotypes[!, :y2] .< 1.0, :y2] .- 0.5;
phenotypes[phenotypes[!, :y2] .> 2.0,:upper_bound2] .= Inf;
phenotypes[phenotypes[!, :y2] .> 2.0,:lower_bound2] .= 2.0;
phenotypes[phenotypes[!, :y2] .< -3.0,:upper_bound2].= -3.0;
phenotypes[phenotypes[!, :y2] .< -3.0,:lower_bound2].= -Inf;

#y3 -  continuous trait
```

```julia
# Step 1: rename
rename!(phenotypes, :lower_bound1 => :y1_l, :upper_bound1 => :y1_u)
rename!(phenotypes, :lower_bound2 => :y2_l, :upper_bound2 => :y2_u)
phenotypes=phenotypes[:,[:ID,:y1_l,:y1_u,:y2_l,:y2_u,:y3,:bv1,:bv2,:bv3]]

# Step 2: Read data
genofile   = dataset("genotypes.csv")
genotypes  = get_genotypes(genofile,separator=',',method="BayesC");

# Step 3: Build Model Equations
model_equation  ="y1 = intercept + genotypes
                  y2 = intercept + genotypes
                  y3 = intercept + genotypes"
model = build_model(model_equation,censored_trait=["y1","y2"],continuous_trait=["y3"]);

# Step 6: Run Analysis
out=runMCMC(model,phenotypes,double_precision=true,chain_length=5000);

# Step 7: Check Accuracy
results    = innerjoin(out["EBV_y1_l"], phenotypes, on = :ID)
accuruacy  = cor(results[!,:EBV],results[!,:bv1])

results    = innerjoin(out["EBV_y2_l"], phenotypes, on = :ID)
accuruacy  = cor(results[!,:EBV],results[!,:bv2])

results    = innerjoin(out["EBV_y3"], phenotypes, on = :ID)
accuruacy  = cor(results[!,:EBV],results[!,:bv3])
```