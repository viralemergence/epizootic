# Simulate a SIR Outbreak in the Breeding Season

Simulate a disease outbreak day-by-day during the breeding season in a
population with two life stages (juvenile and adult). Uses an SIR model
(Susceptible-Infected-Recovered), in which recovery confers permanent
immunity, and includes demographic stochasticity in fecundity,
mortality, and infection. Only adults reproduce.

## Usage

``` r
sir_model_summer(inputs)
```

## Arguments

- inputs:

  A nested list with named elements:

  `replicates`

  :   Number of replicate simulation runs.

  `time_steps`

  :   Number of simulation time steps.

  `populations`

  :   Number of populations.

  `stages`

  :   Number of life cycle stages. Must be 2 (juvenile, adult).

  `compartments`

  :   Number of disease compartments. Must be 3 (susceptible, infected,
      recovered).

  `abundance_threshold`

  :   A quasi-extinction threshold at which a population becomes
      extinct.

  `mortality`

  :   A vector of mortality rates, one for each combination of stages
      and compartments.

  `mortality_unit`

  :   A vector indicating whether mortality rates are daily or seasonal.
      1 indicates seasonal, 0 indicates daily.

  `fecundity`

  :   A vector of fecundity rates, one for each combination of stages
      and compartments for which fecundity applies.

  `fecundity_unit`

  :   A vector indicating whether fecundity rates are daily or seasonal.
      1 indicates seasonal, 0 indicates daily.

  `fecundity_mask`

  :   A vector indicating which stages and compartments reproduce.

  `transmission`

  :   A vector of transmission rates, one for each combination of stages
      and compartment for which transmission applies (see
      `transmission_mask` below.

  `transmission_unit`

  :   A vector indicating whether transmission rates are daily or
      seasonal. 1 indicates seasonal, 0 indicates daily.

  `transmission_mask`

  :   A vector indicating which stages and compartments are subject to
      transmission (i.e., classes susceptible to infection.)

  `recovery`

  :   A vector of recovery rates, one for each combination of stages and
      compartment for which recovery applies (see `recovery_mask`
      below.)

  `recovery_unit`

  :   A vector indicating whether recovery rates are daily or seasonal.
      1 indicates seasonal, 0 indicates daily.

  `recovery_mask`

  :   A vector indicating which compartments are subject to recovery
      (i.e., infected classes that can recover.)

  `r`

  :   Simulation replicate.

  `tm`

  :   Simulation time step.

  `carrying_capacity`

  :   Array of carrying capacity values for each population at time
      step.

  `breeding_season_length`

  :   Array of breeding season lengths in days for each population at
      time step.

  `segment_abundance`

  :   Matrix of (current) abundance for each stage-compartment combo
      (rows) and population (columns) at time step.

  `occupied_indices`

  :   Array of indices for populations occupied at (current) time step.

  `simulator`

  :   [`poems::SimulatorReference`](https://globalecologylab.github.io/poems/reference/SimulatorReference.html)
      object with dynamically accessible *attached* and *results* lists.

  `additional attributes`

  :   Additional attributes when the transformation is optionally nested
      in a list.

## Value

An abundance matrix with `populations` columns and `stages*compartments`
rows, updated from the `segment_abundance` input in `inputs` according
to demography and disease dynamics.

## Details

This is the default season function for the most common modeling
scenario in `epizootic`: two life stages, three disease compartments,
and adult fecundity in the breeding season. Segments are ordered
compartment by stage, i.e. susceptible juvenile, susceptible adult,
infected juvenile, infected adult, recovered juvenile, recovered adult.

The function can also handle the case in which there are no infected
individuals. The principal difference between this function and
[`sir_model_winter()`](https://viralemergence.github.io/epizootic/reference/sir_model_winter.md)
is that this one includes fecundity.

## See also

[`sir_model_winter()`](https://viralemergence.github.io/epizootic/reference/sir_model_winter.md),
[`aspatial_sir()`](https://viralemergence.github.io/epizootic/reference/aspatial_sir.md)
