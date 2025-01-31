# Example of Random regression model with mixture prior

paper: 
> * Qu, Jiayi, Gota Morota, and Hao Cheng. "A Bayesian random regression method using mixture priors for genome‐enabled analysis of time‐series high‐throughput phenotyping data." The Plant Genome 15, no. 3 (2022): e20228; https://doi.org/10.1002/tpg2.20228.

```julia
# Load packages
using JWAS, DataFrames, CSV, DelimitedFiles, LinearAlgebra, Statistics, Random;
using GSL,Kronecker;
using Plots;

# read data from github
function dataset_big(file_name::AbstractString; dataset_url::AbstractString="https://raw.githubusercontent.com/zhaotianjing/bio_protocol/refs/heads/main/data/")

    rdaname = joinpath(dataset_url, string(file_name))
    http_obj = HTTP.get(rdaname)
    df = CSV.File(IOBuffer(http_obj.body)) |> DataFrame
    #df = CSV.File(IOBuffer(http_obj.body); delim = ',', missingstring="NA", types=Dict(:ID => String)) |> DataFrame 
    return df
end

phenotypes = dataset_big("RR_PSA_rep1.csv")
genotypes = dataset_big("Genotype2_first5k.csv")
# simulated true QTL
trueQTLs = dataset_big("QTLpos_rep1.csv")
```

In this code, we assume that **Legendre polynomials** are used to model the standardized time points. The **order of the polynomials** is determined by the parameter `ncoef`, which specifies the number of polynomial coefficients to be estimated. The function `generatefullPhi(timevec, ncoeff)` constructs the **Legendre polynomial matrix (Φ)** for a given set of time points. Each row of the matrix represents a time point, while each column corresponds to a Legendre polynomial of increasing order.
 
```julia
ncoef = 2
### Generate Lengendre Polynomial Covariates
function generatefullPhi(timevec, ncoeff=3)
    # timevec: a vector of time points for all observations
    # ncoeff : the number of polynomial coefficients to be estimated
    times = sort(unique(timevec)) # vector of whole timepoints sorted
    tmin = minimum(times)
    tmax = maximum(times)
    # standardized time points
    qi = 2 * (times .- tmin) ./ (tmax .- tmin) .- 1
    Φ = Matrix{Float64}(undef, length(times), ncoeff) # Phi of size ntimes x ncoeff
    for i = 1:ncoeff
        n = i - 1
        ## Given the normalized function from L. R. Schaeffer
        Φ[:, i] = sqrt((2 * n + 1) / 2) * sf_legendre_Pl.(n, qi) # construct the matrix
    end
    return Φ
end
# the Ledengre polynomial matrix 
myPhi = generatefullPhi(pheno[!, :time], ncoef)
```
This part of the code splits the dataset into training and testing subsets for genomic prediction.

```julia
# number of testing individual = 119 (1/3)
IDs = unique(phenotypes[!, :ID])
nind = size(IDs, 1)
nt = 119
testingInd = shuffle(IDs)[1:nt]
trainingInd = filter!(x -> x ∉ testingInd, IDs);
pheno_training = filter(row -> row.ID in trainingInd, copy(phenotypes))
pheno_testing = filter(row -> row.ID in testingInd, copy(phenotypes));

# Add corresponding Phi1 and Phi2 columns to pheno_training
wholePhi = myPhi[pheno_training[!, :time], :]

for i in 1:ncoef
    pheno_training[!, Symbol("Phi$i")] = wholePhi[:, i]
end

# Add Day$i columns to pheno_training to account for heterogeneous residual variance
tp = length(unique(pheno_training[!, :time]))

for i in 1:tp
    colname = Symbol("Day$i")
    colvalue = Vector{Union{Missing,Int}}(missing, size(pheno_training, 1))  # Allows missing + int
    index = findall(pheno_training[!, :time] .== i)
    colvalue[index] .= 1:length(index)  # Assign sequential values
    pheno_training[!, colname] = colvalue
end

# Add a column to pheno_training to represent permanent environmental effects
pheno_training[!, :pe] = pheno_training[!, :ID]
```

## Fit the RR-BayesC model

```julia
# get_genotypes
geno = get_genotypes(geno_file, header=true, separator=',',method="BayesC")

#model equation 
fixed_effect = join(" + Phi" .* string.(collect(2:ncoef)))

# add permanent environmental effects 
pe = join(" + Phi" .* string.(collect(1:(2))) .* "*pe")

#add heterogeneous variance 
hetero_residual = join(" + Day" .* string.(collect(1:tp)))

model_equation = "PSA = Phi1" * fixed_effect * pe * hetero_residual * "+ geno"

model = build_model(model_equation);
```

