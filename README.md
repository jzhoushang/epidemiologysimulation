# Stochastic Epidemiology Simulation

A probability-based epidemiological simulation of unimpeded disease spread in the US using real-world data as a basis.

## Data

This project uses the following datasets:

- [United States population density data from WorldPop](https://hub.worldpop.org/geodata/summary?id=44771)
- [United States airport data from OurAirports.com](https://ourairports.com/countries/US/airports.csv)

Other datasets that are similarly structured can also be used. For population density data, it might be necessary to adjust the `cell_size` parameter in the `SimulationParams` struct passed to `load_population_data()`.

## Running

Download the above datasets into a new folder called `data/`. Adjust the names in [scripts/main.jl](/scripts/main.jl) if necessary.

```sh
> mkdir -b plots/
> julia --project=. scripts/main.jl
Loading population data...
```

## Simulation

The simulation uses **S**usceptible, **E**xposed, **I**nfected, **R**ecovered, and **D**ead (SEIRD) categories.