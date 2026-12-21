using EpidemiologySimulation

function main()
    sim_params = SimulationParams(; disease_params = COVIDLIKE_PARAMS, max_days = 10 * 365)

    println("Loading population data...")
    population_raster = load_population_data("data/usa_pd_2020_1km.tif", sim_params)
    println("Loaded $(sum(skipmissing(population_raster))) people")
    compartments = create_compartments(sim_params, population_raster)

    println("Loading airport data...")
    airports = load_airports("data/large-airports.csv", population_raster)
    println("Loaded $(length(airports)) airports")

    println("Computing airport weights...")
    airport_weights = compute_airport_weights(sim_params, compartments, airports)

    # record_simulation!(sim_params, compartments, airports, "plots/covid_full2.mp4"; framerate=60)
    for i in 1:100
        copy_raster = copy(population_raster)
        compartments = create_compartments(sim_params, copy_raster)
        run_simulation!(sim_params, compartments, airports, airport_weights)
        println(stderr, "$(i) finished")
        flush(stdout)
    end
end

main()