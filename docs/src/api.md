```@raw html
<div class="fc-page-head">
<p class="fc-kicker"><span>Reference</span> Every exported name</p>
```

# API reference


```@raw html
<nav class="fc-toc">
<a href="#Methods"><b>01</b>Methods</a>
<a href="#Inner-integrations"><b>02</b>Inner integrations</a>
<a href="#Error-estimates"><b>03</b>Error estimates</a>
<a href="#Index"><b>04</b>Index</a>
</nav>
</div>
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

## Index

```@index
```
