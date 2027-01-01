# API reference

Every exported name, and the public ones, written with `VibratoMonteCarlo.` in front. The models, the contracts and `pricer` are in [FinancialMonteCarlo.jl](https://rcalxrc08.github.io/FinancialMonteCarlo.jl/).

```@index
```

## Methods

```@docs
Vibrato
VibratoSaltando
PureLRM
VibratoMonteCarlo.Conditional
VibratoMonteCarlo.ConditionalSaltando
```

## Inner integrations

```@docs
VibratoMonteCarloGaussLegendre
VibratoMonteCarloAnalytic
VibratoMonteCarloStandard
VibratoMonteCarlo.VibratoMonteCarloGaussHermite
VibratoMonteCarlo.VibratoMonteCarloStratified
```

## Error estimates

Methods of the functions of FinancialMonteCarlo.jl.

```@docs
FinancialMonteCarlo.variance(::FinancialMonteCarlo.BaseProcess, ::FinancialMonteCarlo.AbstractUnderlying, ::FinancialMonteCarlo.AbstractZeroRateCurve, ::VibratoMonteCarlo.AbstractVibratoMethod, ::Union{FinancialMonteCarlo.AbstractPayoff, FinancialMonteCarlo.AbstractSmile})
FinancialMonteCarlo.confinter(::FinancialMonteCarlo.BaseProcess, ::FinancialMonteCarlo.AbstractUnderlying, ::FinancialMonteCarlo.AbstractZeroRateCurve, ::VibratoMonteCarlo.AbstractVibratoMethod, ::Union{FinancialMonteCarlo.AbstractPayoff, FinancialMonteCarlo.AbstractSmile}, ::Real)
```
