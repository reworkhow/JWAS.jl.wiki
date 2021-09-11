For NN-Bayes, multiple single-trait models can be trained in parallel via multi-threading. Usually, the speed will be 2-3 times faster than the single thread (default).

The number of execution threads is controlled by using the -t/--threads command line argument (requires at least Julia 1.5). But if you're using Juno via IDE, the Juno will load all threads by default.

For example, to start Julia with 4 threads:
```
julia --threads 4
```

You can check the number of threads by `Threads.nthreads()`

To activate multi-thread in JWAS, you only need to add the argument `multithread=true` in function `runMCMC()`. e.g.,

```
runMCMC(model,phenotypes, chain_length=1000, multithread=true)
```


