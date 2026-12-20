module EpidemiologySimulation

using ArchGDAL
using Colors
using CSV
using DataFrames
using DataStructures
using DimensionalData
using Distributions
using GLMakie
using Rasters
using Random
using Statistics
using StatsBase

using Base.Threads

export DiseaseParams, COVIDLIKE_PARAMS, SimulationParams, load_population_data, load_airports, record_simulation!, run_simulation!, create_compartments

function square_distance_in_circle(i::Int, j::Int, radius::Int)::Float64
    i^2 + j^2 <= radius^2 && return 1
    return -1
end

function colorscale(x)::Float64
    return log10(x + 1.0)
end

function colorscale_high(x)::Float64
    ismissing(x) && return missing
    return x > 0 ? 1.0 : 0.0
end

Base.@kwdef struct DiseaseParams
    death_rate::Float64
    recovery_rate::Float64
    spread_rate::Float64

    incubation_spread_rate::Float64
    expected_incubation_duration::Int

    p0_longitude::Float64
    p0_latitude::Float64
    p0_count::Int = 1

    expected_disease_duration::Int = 14
end

function mean_missing_aware(itr)
    total = 0
    acc = zero(nonmissingtype(eltype(itr)))
    for item in itr
        ismissing(item) && continue
        acc += item
        total += 1
    end
    if total == 0
        return missing
    end
    return acc / total
end


const COVIDLIKE_PARAMS = DiseaseParams( ;
    death_rate = 0.01, # Death rate
    recovery_rate = 0.99, # Recovery rate
    spread_rate = 0.01, # Secondary attack rate

    incubation_spread_rate = 0.03,
    expected_incubation_duration = 5,

    p0_longitude = -122.3, # Patient zero longitude (SEA)
    p0_latitude = 47.4 # Patient zero latitude (SEA)
)

Base.@kwdef struct SimulationParams
    cell_size::Float64 = 1/120
    step_size::Int = 6
    max_days::Int = 10000
    disease_params::DiseaseParams

    airport_contact_proportion::Float64 = 0.0007
    airport_airplane_chance::Float64 = 1/14
    
    spread_radius::Int = 5
    major_spread_radius::Int = 20
    saturated_contacts::Int = 3
    scaling_exponent::Float64 = 0.000005
    
    spread_width::Int = 2 * spread_radius + 1
    spread_center_x::Int = spread_radius + 1
    spread_center::CartesianIndex{2} = CartesianIndex(spread_center_x, spread_center_x)
    distance_table::Matrix{Float64} = [
        square_distance_in_circle(
            i - spread_center_x,
            j - spread_center_x,
            spread_radius
        ) for i in 1:spread_width, j in 1:spread_width
    ]

    death_rate::Float64 = 1 - (1 - disease_params.death_rate) ^ (1 / disease_params.expected_disease_duration)
    recovery_rate::Float64 = 1 - (1 - disease_params.recovery_rate) ^ (1 / disease_params.expected_disease_duration)
    adjusted_recovery_rate::Float64 = recovery_rate / (1 - death_rate)
    spread_rate::Float64 = disease_params.spread_rate

    incubation_spread_rate::Float64 = disease_params.incubation_spread_rate
    expected_incubation_duration::Int = disease_params.expected_incubation_duration
    incubation_development_rate::Float64 = 1 / expected_incubation_duration

    p0_longitude::Float64 = disease_params.p0_longitude
    p0_latitude::Float64 = disease_params.p0_latitude
    p0_count::Int = disease_params.p0_count
end

Base.@kwdef struct SimulationCompartments
    susceptible_matrix::Matrix{Int}
    valid_matrix::Matrix{Bool}

    exposed_matrix::Matrix{Int} = zero.(susceptible_matrix)
    infected_matrix::Matrix{Int} = zero.(susceptible_matrix)
    recovered_matrix::Matrix{Int} = zero.(susceptible_matrix)
    dead_matrix::Matrix{Int} = zero.(susceptible_matrix)
    new_exposed_matrix::Matrix{Float64} = float.(zero.(infected_matrix))
    new_infected_matrix::Matrix{Float64} = float.(zero.(infected_matrix))
end

function create_compartments(sim_params::SimulationParams, raster::Raster{<:Union{Missing, Int}, 2})::SimulationCompartments
    valid_raster = .!ismissing.(raster)
    
    compartments = SimulationCompartments(; susceptible_matrix = parent(coalesce.(raster, 0)), valid_matrix = parent(valid_raster))

    p0_idx = CartesianIndex(Dimensions.dims2indices(raster, (X(Near(sim_params.p0_longitude)), Y(Near(sim_params.p0_latitude)))))
    compartments.exposed_matrix[p0_idx] += sim_params.p0_count

    return compartments
end

struct CompartmentVisualizationComponents
    raster_heatmap::Makie.Heatmap
    historic_buffer::Vector{Int}
    historic_line::Makie.Lines
end

function create_components!(
    raster::Matrix{Int},
    ax::Makie.Axis,
    ax2::Makie.Axis,
    colorrange::Vector{Int},
    color::Colors.Colorant,
    historic_day_buffer::Vector{Int}
)::CompartmentVisualizationComponents
    raster_heatmap = GLMakie.heatmap!(ax, raster; colormap=[RGBA(color, 0.0), color], colorrange=colorrange, colorscale=colorscale)
    historic_buffer = Vector{Int}()
    historic_line = GLMakie.lines!(ax2, historic_day_buffer, historic_buffer; color=color)

    return CompartmentVisualizationComponents(raster_heatmap, historic_buffer, historic_line)
end

function update_components!(
    raster::Matrix{Int},
    cvc::CompartmentVisualizationComponents,
    historic_day_buffer::Vector{Int}
)
    push!(cvc.historic_buffer, sum(skipmissing(raster)))
    Makie.update!(cvc.historic_line; arg1 = historic_day_buffer, arg2 = cvc.historic_buffer)
    Makie.update!(cvc.raster_heatmap; arg1 = raster)
end

const WATER = colorant"#3C3744"
const RED = colorant"#E63462"
const ORANGE = colorant"#EAC435"
const PURPLE = colorant"#9B7EDE"
const GREEN = colorant"#89B6A5"
const GREY = colorant"#989788"
const WHITE = colorant"#F4FAFF"

function load_population_data(population_filename::String, sim_params::SimulationParams)::Raster{<:Union{Missing, Int}, 2}
    raster_data = Raster(population_filename, lazy=true)
    data = raster_data[X(-126 .. -66), Y(24 .. 50)] # continental US

    sub = Rasters.aggregate(mean_missing_aware, data, sim_params.step_size)
    d_rad = Float64(deg2rad(sim_params.cell_size * sim_params.step_size))
    r2 = Float64(6371.0^2) # radius of the Earth

    pop_values = [
        ismissing(val) ? missing :
        ceil(Int, r2 * (sin(deg2rad(y) + d_rad) - sin(deg2rad(y))) * d_rad * val)
        for ((_, y), val) in zip(DimPoints(sub), sub)
    ]

    pop_matrix = Raster(pop_values, dims(sub))
    return pop_matrix
end

function load_airports(airports_list_filename::String, raster::Raster{<:Union{Missing, Int}, 2})::Vector{CartesianIndex{2}}
    df = CSV.read(airports_list_filename, DataFrame)
    airports = [CartesianIndex(
        Dimensions.dims2indices(
            raster, 
            (X(Near(row.longitude_deg)), Y(Near(row.latitude_deg)))
        )) for row in eachrow(df)]
    return airports
end

const LOG_VALUES = [log(Float32(k)) for k in 1:255]

function rand_occupancy_with_replacement(N::Int, K::Int)::Int
    (N == 0 || K == 0) && return 0
    (N == 1 || K == 1) && return 1
    (K > N * 8) && return N # K >> N
    (N > K * 8) && return K # N >> K

    if K > 256 # normal approximation
        λ = N/K
        exponential = exp(-λ)
        μ = K * (1-exponential)
        σ = K * (exponential - (1 + λ)*exponential*exponential)
        return clamp(round(Int, μ + σ * randn()), 0, min(N, K))
    end

    if K <= 64
        mask = UInt64(0)
        for _ in 1:N
            mask |= UInt64(1) << (rand(UInt64) % K)
        end
        return count_ones(mask)
    end

    logK = @inbounds LOG_VALUES[K]
    occupied = 1
    draws = 1
    buf = Vector{Float32}(undef, K)
    randexp!(buf)
    @inbounds while occupied < K
        denom = logK - LOG_VALUES[occupied]
        draws += unsafe_trunc(Int, buf[occupied] / denom) + 1
        draws > N && break
        occupied += 1
    end

    return occupied
end

function simulate_day!(
    sim_params::SimulationParams,
    airports::Vector{CartesianIndex{2}},
    compartments::SimulationCompartments
)
    # Infected deaths and recoveries
    @inbounds @threads for I in CartesianIndices(compartments.susceptible_matrix)
        compartments.valid_matrix[I] || continue
        infected = compartments.infected_matrix[I]
        infected == 0 && continue
        compartments.new_infected_matrix[I] = 0.0
        
        deaths = rand(Binomial(infected, sim_params.death_rate))
        recoveries = rand(Binomial(infected - deaths, sim_params.adjusted_recovery_rate))

        compartments.dead_matrix[I] += deaths
        compartments.recovered_matrix[I] += recoveries
        compartments.infected_matrix[I] -= deaths + recoveries
    end

    # Exposed developments
    @inbounds @threads for I in CartesianIndices(compartments.susceptible_matrix)
        compartments.valid_matrix[I] || continue
        exposed = compartments.exposed_matrix[I]
        exposed == 0 && continue
        compartments.new_exposed_matrix[I] = 0.0


        developments = rand(Binomial(exposed, sim_params.incubation_development_rate))

        compartments.infected_matrix[I] += developments
        compartments.exposed_matrix[I] -= developments
    end

    # Collect local interactions
    @inbounds @threads for I in CartesianIndices(compartments.susceptible_matrix)
        compartments.valid_matrix[I] || continue

        susceptible = compartments.susceptible_matrix[I]
        susceptible == 0 && continue

        P = compartments.susceptible_matrix[I] +
            compartments.exposed_matrix[I] +
            compartments.infected_matrix[I] +
            compartments.recovered_matrix[I]
        
        infected_contacts = 0.0
        exposed_contacts = 0.0
        
        rng = Random.default_rng()
        for idx in CartesianIndices(sim_params.distance_table)
            sim_params.distance_table[idx] < 0.0 && continue
            dI = I + idx - sim_params.spread_center
            
            checkbounds(Bool, compartments.infected_matrix, dI) || continue
            compartments.valid_matrix[I] || continue
            
            infected = compartments.infected_matrix[dI]
            exposed = compartments.exposed_matrix[dI]
            
            P_eff = P * sim_params.distance_table[idx]
            contacts = sim_params.saturated_contacts * (1 - exp(-sim_params.scaling_exponent * P_eff))

            expected_infected_contacts = infected * contacts
            expected_exposed_contacts = exposed * contacts
            normal_infected_contacts = clamp(
                expected_infected_contacts + sqrt(expected_infected_contacts) * randn(rng),
                0, 2*expected_infected_contacts
            )
            normal_exposed_contacts = clamp(
                expected_exposed_contacts + sqrt(expected_exposed_contacts) * randn(rng),
                0, 2*expected_exposed_contacts
            )

            infected_contacts += 
                rand_occupancy_with_replacement(
                    unsafe_trunc(Int, normal_infected_contacts), P
                )
            exposed_contacts += 
                rand_occupancy_with_replacement(
                    unsafe_trunc(Int, normal_exposed_contacts), P
                )
        end

        compartments.new_infected_matrix[I] += infected_contacts
        compartments.new_exposed_matrix[I] += exposed_contacts
    end

    # Collect airport interactions
    @inbounds @threads for I in airports
        susceptible_contacts = sim_params.airport_contact_proportion * sum(
            compartments.susceptible_matrix[(I - sim_params.spread_center):(I + sim_params.spread_center)]
        )
        exposed_contacts = sim_params.airport_contact_proportion * sum(
            compartments.exposed_matrix[(I - sim_params.spread_center):(I + sim_params.spread_center)]
        )
        infected_contacts = sim_params.airport_contact_proportion * sum(
            compartments.infected_matrix[(I - sim_params.spread_center):(I + sim_params.spread_center)]
        )
        recovered_contacts = sim_params.airport_contact_proportion * sum(
            compartments.recovered_matrix[(I - sim_params.spread_center):(I + sim_params.spread_center)]
        )

        (infected_contacts == 0 && exposed_contacts == 0) && continue

        total_contacts = susceptible_contacts + exposed_contacts + infected_contacts + recovered_contacts

        rng = Random.default_rng()

        passengers = rand(rng, Poisson(sim_params.airport_contact_proportion * total_contacts))

        for dI in airports
            rand(rng) > sim_params.airport_airplane_chance && continue
            dI == I && continue
            for idx in CartesianIndices(sim_params.distance_table)
                ddI = dI + idx - sim_params.spread_center
                
                sim_params.distance_table[idx] < 0.0 && continue
                checkbounds(Bool, compartments.infected_matrix, ddI) || continue
                compartments.valid_matrix[ddI] || continue
                susceptible = compartments.susceptible_matrix[ddI]
                susceptible == 0 && continue

                compartments.new_infected_matrix[ddI] += 
                    rand(rng, Binomial(passengers, infected_contacts / total_contacts))
                compartments.new_exposed_matrix[ddI] += 
                    rand(rng, Binomial(passengers, exposed_contacts / total_contacts))
            end
        end
    end

    @inbounds @threads for I in CartesianIndices(compartments.susceptible_matrix)
        compartments.valid_matrix[I] || continue

        susceptible = compartments.susceptible_matrix[I]
        susceptible == 0 && continue

        total = compartments.susceptible_matrix[I] +
                compartments.exposed_matrix[I] +
                compartments.infected_matrix[I] +
                compartments.recovered_matrix[I]

        expected_infected = rand(Binomial(
            round(Int, compartments.new_infected_matrix[I]),
            compartments.susceptible_matrix[I] / total
        ))
        expected_exposed = rand(Binomial(
            round(Int, compartments.new_exposed_matrix[I]),
            compartments.susceptible_matrix[I] / total
        ))

        change = min(
            susceptible,
            rand(Binomial(expected_infected, sim_params.spread_rate))
            + rand(Binomial(expected_exposed, sim_params.incubation_spread_rate))
        )
        compartments.exposed_matrix[I] += change
        compartments.susceptible_matrix[I] -= change
    end
end

function record_simulation!(
    sim_params::SimulationParams,
    compartments::SimulationCompartments,
    airports::Vector{CartesianIndex{2}},
    output_filename::String;
    framerate::Int
)
    colorrange = [0, maximum(compartments.susceptible_matrix)]

    fig = Figure(size=(1280,720))
    ax = Axis(fig[1, 1], aspect=DataAspect(), title="0 days", backgroundcolor=WHITE, height=480, yreversed=true)
    ax2 = Axis(fig[2, 1])
    hidedecorations!(ax)
    hidespines!(ax)

    ocean_matrix = ifelse.(compartments.valid_matrix, missing, 1)
    GLMakie.heatmap!(ax, ocean_matrix; colormap=[WATER, WATER])
    historic_day_buffer = Vector{Int}()

    susceptible_cvc = create_components!(compartments.susceptible_matrix, ax, ax2, colorrange, GREEN, historic_day_buffer)
    exposed_cvc = create_components!(compartments.exposed_matrix, ax, ax2, colorrange, ORANGE, historic_day_buffer)
    infected_cvc = create_components!(compartments.infected_matrix, ax, ax2, colorrange, RED, historic_day_buffer)
    recovered_cvc = create_components!(compartments.recovered_matrix, ax, ax2, colorrange, PURPLE, historic_day_buffer)
    dead_cvc = create_components!(compartments.dead_matrix, ax, ax2, colorrange, GREY, historic_day_buffer)

    autolimits!(ax)
    autolimits!(ax2)

    frame = 1
    t0 = time()

    record(fig, output_filename; framerate = framerate) do io
        while frame <= sim_params.max_days && 
            (sum(compartments.infected_matrix) != 0 || sum(compartments.exposed_matrix) != 0)
            frame_t0 = time()
            simulate_day!(sim_params, airports, compartments)

            push!(historic_day_buffer, frame)

            update_components!(compartments.susceptible_matrix, susceptible_cvc, historic_day_buffer)
            update_components!(compartments.exposed_matrix, exposed_cvc, historic_day_buffer)
            update_components!(compartments.infected_matrix, infected_cvc, historic_day_buffer)
            update_components!(compartments.recovered_matrix, recovered_cvc, historic_day_buffer)
            update_components!(compartments.dead_matrix, dead_cvc, historic_day_buffer)

            autolimits!(ax2)

            ax.title = "$(frame) days"
            frame += 1

            # for _ in 1:frames_per_iteration(frame)
                recordframe!(io)
            # end
            frame_tf = time()
            println("Frame $(frame - 1) took $(round(frame_tf-frame_t0; digits=3)) s ($(sum(compartments.infected_matrix)) infected, $(sum(compartments.exposed_matrix)) exposed)")
        end
        tf = time()
        lifes = sum(compartments.susceptible_matrix) + sum(compartments.recovered_matrix)
        deaths = sum(compartments.dead_matrix)

        println("$(lifes) alive, $(deaths) dead ($(round(deaths / (lifes + deaths) * 100; digits=3))% death rate) [sim took $(round(tf-t0; digits=3)) s]")
    end
end

function run_simulation!(
    sim_params::SimulationParams,
    compartments::SimulationCompartments,
    airports::Vector{CartesianIndex{2}}
)
    frame = 1
    t0 = time()
    while frame <= sim_params.max_days && (sum(compartments.infected_matrix) != 0 || sum(compartments.exposed_matrix) != 0)
        simulate_day!(sim_params, airports, compartments)
        frame += 1
    end
    tf = time()

    lifes = sum(compartments.susceptible_matrix) + sum(compartments.recovered_matrix)
    deaths = sum(compartments.dead_matrix)

    println("$(lifes) alive, $(deaths) dead ($(round(deaths / (lifes + deaths) * 100; digits=3))% death rate) [sim took $(round(tf-t0; digits=3)) s]")
end

end