The following functions will use `openblas` in julia to enable parallel computing:

1. matrix * matrix  (`*`)

2. matrix * vector  (`*`)

3. dot (`dot()`)

* The maximum number of cores `openblas` allows is #.
* distributed for loop

Progress:

1. change `.` to `@.`, speed almost same. 
2. test:

   Xa*[mu;α]:        when Xa is UpperTriangular Array.

   BLAS.(Xa*[mu;α]): when Xa is Array.        # <---win!
3. test:
4. speed up cholesky decomposition by BLAS:
       
    LAPACK.potrf!('U', BB)
 
    Xa = UpperTriangular(BB)

5. speed up deriving max eigenvalue by BLAS:
   
   tmp = muX'muX

   LAPACK.syev!('N', 'U', tmp)[end]


Ideas on paper:

1. Xa is UpperTriangular matrix. So we can use BLAS function to achieve super fast speed.

2. Correct typo in paper.

3. Use BLAS function to get max eigenvalue and do cholesky decomposition.


###
Remind:

The vector version is in: 1.ODA IIBLMM.jl