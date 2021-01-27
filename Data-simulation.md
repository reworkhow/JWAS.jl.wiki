A dataset of phenotype, genotype, and pedigree is simulated below. This dataset is used in the following examples. Genotype and pedigree data are simulated using XSim. Phenotypic data is simulated below based on 

```
y1 = intercept + x1 + x2 + x2*x3 + ID + dam + geno
y2 = intercept + x1 + x2 + ID + geno
y3 = intercept + x1 + ID + geno

covariate:x1
random: x2 (i.i.d), "ID","dam" (pedigree)
```

