Censored traits are allowed if the upper bounds are provided in `censored_trait` as an array, and lower bounds are provided as phenotypes. 


```julia
using DataFrames,JWAS
phenotypes = DataFrame( id          = [1:1:36;], 
                        herd        = repeat(["ABCD","DFGH","HFRN"], inner=12),
                        lower_bound = repeat([200,205,210,215,300,305,310,315,400,405,410,415].-30, outer=3),
                        upper_bound = repeat([200,205,210,215,300,305,310,315,400,405,410,415], outer=3))
first(phenotypes,5)

model_equation = "lower_bound = herd + id"
R   = 100

model = build_model(model_equation,R);

out1=runMCMC(model,phenotypes,chain_length=100,output_samples_frequency=10,censored_trait=phenotypes[:upper_bound]);
```

If you have observations without upper or lower bounds, you can have it in your phenotype file as
```
lower_bound, upper_bound
120,Inf
-Inf,130
```
