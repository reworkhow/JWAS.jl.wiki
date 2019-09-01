* About Julia
  * How do I save variables in Julia and load those again for another analysis (similar to  .RData files in R to store objects)?
    * JLD.jl is flexible to save arbitrary Julia variables. 
      * using JLD; save("/tmp/myfile.jld", "model", model, "ped", pedigree)
    * Feather
      * R
* About Bayesian Methods
  * Does thinning matter?
    * [Thinning to reduce autocorrelation: Rarely useful!](http://doingbayesiandataanalysis.blogspot.com/2011/11/thinning-to-reduce-autocorrelation.html)
    * The default value for output_samples_frequency (thinning) is `chain_length/1000` to save MCMC samples every **output_samples_frequency** iterations to files **output_samples_file** and use these samples to compute posterior mean and variance. This value is used mainly for computational reason since saving MCMC samples too frequently slows down the computation.