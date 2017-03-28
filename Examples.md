### multi-trait BayesC using pine data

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