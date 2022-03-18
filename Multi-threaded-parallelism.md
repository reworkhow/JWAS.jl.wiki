The number of execution threads is controlled by using the -t/--threads command-line argument (requires at least Julia 1.5). But if you're using Juno via IDE, the Juno will load all threads automatically.

For example, to start Julia with 8 **julia threads**:
```
julia --threads 8
```

You can check the number of julia threads by `Threads.nthreads()`


The number of **BLAS threads** `LinearAlgebra.BLAS.get_num_threads()` will be equal to the number of julia threads. So users don't need to set BLAS threads once you start Julia with multiple Julia threads. 

In [this post](https://discourse.julialang.org/t/regarding-the-multithreaded-performance-of-openblas/75450), setting BLAS threads as 1 may slightly improve the speed, and 1 BLAS thread is a little bit special. Users can set by `LinearAlgebra.BLAS.set_num_threads(1)` in your Julia code.