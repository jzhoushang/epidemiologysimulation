using EpidemiologySimulation

COVID_NYC = DiseaseParams( ;
    death_rate = 0.01,
    recovery_rate = 0.99,
    spread_rate = 0.01,

    incubation_spread_rate = 0.03,
    expected_incubation_duration = 5,

    p0_longitude = -74.0,
    p0_latitude = 40.7,
    p0_count = 5
)
sim_params = SimulationParams(; disease_params = COVIDLIKE_PARAMS, max_days = 10*365)

println("Loading population data...")
population_raster = load_population_data("data/usa_pd_2020_1km.tif", sim_params)
println("Loaded $(sum(skipmissing(population_raster))) people")
compartments = create_compartments(sim_params, population_raster)

println("Loading airport data...")
airports = load_airports("data/medium-large-airports.csv", population_raster)
# airports = CartesianIndex{2}[]
println("Loaded $(length(airports)) airports")

println("Computing airport weights...")
airport_weights = compute_airport_weights(sim_params, compartments, airports)

record_simulation!(sim_params, compartments, airports, airport_weights, "plots/covid_test25.mp4"; framerate=60)
# run_simulation!(sim_params, compartments, airports)