The following functions will use `openblas` in julia to enable parallel computing:

1. matrix * matrix  (`*`)

2. matrix * vector  (`*`)

3. dot (`dot()`)

* The maximum number of cores `openblas` allows is #.
* distributed for loop

Progress:

1. change `.` to `@.`, speed almost same. 
2. using BLAS for matrix*vector (1. Xa*[mu;α])

###
Remind:

The vector version is in: 1.ODA IIBLMM.jl