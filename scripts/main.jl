using EpidemiologySimulation

sim_params = SimulationParams(; disease_params = COVIDLIKE_PARAMS, max_days = 100)

println("Loading population data...")
population_raster = load_population_data("data/usa_pd_2020_1km.tif", sim_params)
println("Loaded $(sum(skipmissing(population_raster))) people")

println("Loading airport data...")
airports = load_airports("data/large-airports.csv", population_raster)
println("Loaded $(length(airports)) airports")

compartments = create_compartments(sim_params, population_raster)
record_simulation!(sim_params, compartments, airports, "plots/covid_scale_with_population.mp4"; framerate=30)