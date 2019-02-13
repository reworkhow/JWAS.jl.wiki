1. `BLAS` has pre-check system: if the input is zero matrix/vector, then `BLAS` will return zero matrix/vector directly without calculating. Thus, the speed is **faster**.

    Example:

    ```{Julia}
    BLAS.axpy!(oldAlpha-α[j],x,yCorr)
    ```

    If `oldAlpha-α[j]` is a zero vector, `BLAS` will return zero vector directly. If `oldAlpha-α[j]` and `x` are not zero vectors, `BLAS` will continue to calculate.   

    In conclusion: **when testing speed, please check whether there exists zero vector/matrix**.