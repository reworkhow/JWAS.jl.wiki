```julia
using JWAS,JWAS.Datasets,CSV,DataFrames,DelimitedFiles,Random,Statistics,Distributions

phenofile  = dataset("phenotypes.csv")
pedfile    = dataset("pedigree.csv")
genofile   = dataset("genotypes0.csv")

phenotypes   = CSV.read(phenofile,DataFrame,delim = ',',header=true,missingstrings=["NA"]);
nind         = size(phenotypes,1)

nfold         = 5
shuffle_index = shuffle(1:nind)
foldsize      = floor(Int,nind/nfold )
accuruacy      = zeros(nfold)
for i in 1:nfold
    foldstart = (i-1)*foldsize+1
    if i == nfold
        foldend = nind
    else
        foldend = foldstart + foldsize-1
    end
    test   = shuffle_index[foldstart:foldend]
    train  = shuffle_index[Not(foldstart:foldend)]

    pedigree  = get_pedigree(pedfile,separator=",",header=true); 
    global genotypes  = get_genotypes(genofile, method="BayesC")

    model_equation  ="y1 = intercept + x1 + x2 + x2*x3 + ID + dam + genotypes"
    model = build_model(model_equation);
    set_covariate(model,"x1");
    set_random(model,"x2");
    set_random(model,"ID dam",pedigree);
    out    = runMCMC(model,phenotypes[train, :]);

    results    = innerjoin(phenotypes[test,:], out["EBV_y1"], on = :ID) 
    accuruacy[i]  = cor(results[!,:EBV],results[!,:bv1])
    println("Accuruacy: ",accuruacy[i])
end
accuruacy
```