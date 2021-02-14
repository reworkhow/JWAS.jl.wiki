```julia
using JWAS, CSV, DataFrames, DelimitedFiles, Random, Statistics, Distributions

phenotypes   = CSV.read("phenotype.csv",DataFrame,delim = ',',header=true,missingstrings=["NA"]);
nind         = size(phenotypes,1)

nfold         = 5
shuffle_index = shuffle(1:nind)
foldsize      = floor(Int,nind/nfold )

for i in 1:nfold
    foldstart = (i-1)*foldsize+1
    if i == nfold
        foldend = nind
    else
        foldend = foldstart + foldsize-1
    end
    test   = shuffle_index[foldstart:foldend]
    train  = shuffle_index[Not(foldstart:foldend)]

    genotype  = get_genotypes("genotypes.csv", method="BayesC")
    model     = build_model("y = intercept + genotype")
    out       = runMCMC(model,phenotypes[train, :]);

    results    = innerjoin(out["EBV_y"], phenotypes, on = :ID) 
    accuruacy  = cor(results[test,:EBV],results[test,:y])
    println("Accuruacy: ",accuruacy)
end
```