#### Examples
  * [multi-trait BayesC using pine data](#MTBayesC)
  * [heritability and genetic correlation](#h2)
  * [test the effect of degree of freedom](#df)
  * [timing](#)

### multi-trait BayesC using pine data
<div id="MTBayesC" />

```julia
using JWAS,DataFrames

M=convert(Array{Float64,2},readtable("data.csv")[:,4:end]);
data=readtable("phenotype.csv");


srand(314)

R=[0.001 0;0 0.001]
model_equations = "gall = intercept;
                rustbin = intercept";
model = build_model(model_equations,R);

G=[0.001 0;0 0.001]
add_markers(model,M,G,header=false,G_is_marker_variance=true);

π1=0.5
Pi=Dict([1.0; 1.0]=>(1-π1)^2,[1.0; 0.0]=>(1-π1)*π1,[0.0; 1.0]=>(1-π1)*π1,[0.0; 0.0]=>π1*π1)
@time out=runMCMC(model,data,Pi=Pi,estimatePi=true,chain_length=50000,methods="BayesC",printout_frequency=10000,
output_samples_frequency=500);

##save variables
using JLD
save("pine_2t_BayesCC_noCV.jld", "out", out)
```

### heritability and genetic correlation
<div id="h2" />


```julia
using DataFrames, JWAS
using JWAS: misc
using JLD

BayesC=load("pine_2t_noCV/pine_2t_noCV.jld")
BayesCC=load("pine_2t_BayesCC_noCV/pine_2t_noCV.jld")
GBLUP=load("pine_2t_GBLUP_noCV/pine_2t_GBLUP_noCV.jld");

M=convert(Array{Float64,2},readtable("data.csv")[:,4:end]);

PATH="pine_2t_GBLUP_noCV/"
file1=PATH*"MCMC_samples_for_marker_effects_gall_1.txt"
file2=PATH*"MCMC_samples_for_marker_effects_rustbin_1.txt";

samples4G=get_additive_genetic_variances(M,file1,file2,header=false);
samples4R=GBLUP["out"]["MCMC samples for residual covariance matrix"];

## genetic correlation
G=get_correlations(reformat(samples4G));
mean(G)

## heritability
h2=get_heritability(reformat(samples4G),reformat(samples4R));
mean(h2)
```

### test the effect of degree of freedom
<div id="df" />

```julia
using JWAS,DataFrames

M=convert(Array{Float64,2},readtable("data.csv")[:,4:end]);
data=readtable("phenotype.csv");

srand(314)

R=[0.001 0;0 0.001]
model_equations = "gall = intercept;
                rustbin = intercept";
model = build_model(model_equations,R);

G=[0.001 0;0 0.001]
add_markers(model,M,G,header=false,G_is_marker_variance=true,df=6);

π1=0.5
Pi=Dict([1.0; 1.0]=>(1-π1)^2,[1.0; 0.0]=>(1-π1)*π1,[0.0; 1.0]=>(1-π1)*π1,[0.0; 0.0]=>π1*π1)
@time out=runMCMC(model,data,Pi=Pi,estimatePi=true,chain_length=50000,methods="BayesC",
output_samples_frequency=500);
```

#### computing time is linear in the number of traits
```julia
tic()
out=runMCMC(chain_length,mme,data,Pi2,outFreq=5000,thin=5000);
toc()
```