using EpidemiologySimulation
using Profile
using ProfileView

pre_run = SimulationParams(; disease_params = COVIDLIKE_PARAMS, max_days = 1)
sim_params = SimulationParams(; disease_params = COVIDLIKE_PARAMS, max_days = 100)

println("Loading population data...")
population_raster = load_population_data("data/usa_pd_2020_1km.tif", pre_run)
println("Loaded $(sum(skipmissing(population_raster))) people")

println("Loading airport data...")
airports = load_airports("data/large-airports.csv", population_raster)
println("Loaded $(length(airports)) airports")

compartments = create_compartments(pre_run, population_raster)
record_simulation!(pre_run, compartments, airports, "plots/covid_profiling.mp4"; framerate=30)

Profile.clear()
@profile record_simulation!(sim_params, compartments, airports, "plots/covid_profiling.mp4"; framerate=30)

Profile.print(format=:flat, sortedby=:count)
ProfileView.view()