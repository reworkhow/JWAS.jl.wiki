For NN-Bayes, multiple single-trait models can be trained in parallel via multi-threading, which is used by default. Usually, the speed will be about 3 times faster than the single thread.

The number of execution threads is controlled by using the -t/--threads command line argument (requires at least Julia 1.5). But if you're using Juno via IDE, the Juno will load all threads autmatically.

For example, to start Julia with 4 threads:
```
julia --threads 4
```

You can check the number of threads by `Threads.nthreads()`


