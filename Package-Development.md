Registrator is a GitHub app to automate official release of new version of julia packages
 * [via the Gibhub App](https://github.com/JuliaRegistries/Registrator.jl)

Track Traffic to Github repository
* https://repotraffic.com

Modify source code and use the changes without restarting Julia
* Revise.jl

FAQ
* What exactly does “restricted to versions 1.0.0 by an explicit requirement” mean?
  * > The explanation ([as I understand it](https://discourse.julialang.org/t/cant-install-gadfly-unsatisfiable-requirements-detected/22205/12)) is that if you have a package B (e.g. StatsBase) installed independently in your (REPL) environment that package A (e.g. Gadfly) depends on, then package B in your (REPL) environment needs to match package A’s Project.toml
  * run `using Pkg; Pkg.update()` to solve this problem