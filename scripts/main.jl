using EpidemiologySimulation

sim_params = SimulationParams(; disease_params = COVIDLIKE_PARAMS, max_days = 10)

println("Loading population data...")
living_raster = load_population_data("data/usa_pd_2020_1km.tif", sim_params)
println("Loaded $(sum(skipmissing(living_raster))) people")

println("Loading airport data...")
airports = load_airports("data/large-airports.csv", living_raster)
println("Loaded $(length(airports)) airports")

record_simulation!(sim_params, living_raster, airports, "plots/covid_50_slow_airports.mp4")