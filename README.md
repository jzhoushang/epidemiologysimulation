# Stochastic Epidemiology Simulation

A probability-based epidemiological simulation of unimpeded disease spread in the US using real-world data as a basis.

The simulation uses compartments in a 2D lattice, where each cell keeps track of the number of susceptible, exposed, infected, recovered, and deceased individuals (SEIRD). Cells have a random number of contacts with their local neighborhood, weighted by distance and population density, where each contact has a chance of transmitting the disease. Cells near airports additionally have a chance of making contact with other airports.

## Data

This project uses the following datasets:

- [United States population density data from WorldPop](https://hub.worldpop.org/geodata/summary?id=44771)
- [United States airport data from OurAirports.com](https://ourairports.com/countries/US/airports.csv)

Other datasets that are similarly structured can also be used. For geographic data, it might be necessary to adjust the `cell_size` parameter in the `SimulationParams` struct passed to `load_population_data()`.

## Running

Download the above datasets into a new folder called `data/`. Adjust the names in [scripts/record_sim.jl](/scripts/record_sim.jl) if necessary.

```sh
> mkdir -b plots/
> julia --project=. scripts/record_sim.jl
Loading population data...
```