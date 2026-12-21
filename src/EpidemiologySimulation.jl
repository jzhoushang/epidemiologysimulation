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

export DiseaseParams, COVIDLIKE_PARAMS, SimulationParams, load_population_data, load_airports, record_simulation!, run_simulation!, create_compartments, compute_airport_weights

function default_distance_function(i::Int, j::Int, radius::Int)::Float64
    i^2 + j^2 <= radius^2 && return exp(-(i^2 + j^2) / (2 * radius))
    return 0.0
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

const COVIDLIKE_PARAMS = DiseaseParams( ;
    death_rate = 0.01,
    recovery_rate = 0.99,
    spread_rate = 0.01,

    incubation_spread_rate = 0.03,
    expected_incubation_duration = 5,

    p0_longitude = -122.3,
    p0_latitude = 47.4,
    p0_count = 5
)

Base.@kwdef struct SpreadMechanism
    radius::Int
    distance_function = default_distance_function

    width::Int = 2 * radius + 1
    center_x::Int = radius + 1
    center::CartesianIndex{2} = CartesianIndex(center_x, center_x)
    distance_table::Matrix{Float64} = begin
        raw = [distance_function(
            i - center_x,
            j - center_x,
            radius
        ) for i in 1:width, j in 1:width]
        raw ./ sum(raw)
    end
end

Base.@kwdef struct SimulationParams
    cell_size::Float64 = 1/120
    step_size::Int = 6
    max_days::Int = 10000
    disease_params::DiseaseParams

    airport_contact_proportion::Float64 = 0.005
    tempering_exponent::Float64 = 5
    
    spread_radius::Int = 4
    saturated_contacts::Int = 25
    min_contacts::Int = 8
    scaling_exponent::Float64 = 1e-5
    gravity_exponent::Float64 = 0.7
    
    spread_mechanism::SpreadMechanism = SpreadMechanism(; radius=spread_radius)

    exit_rate::Float64 = 1 / disease_params.expected_disease_duration
    death_rate::Float64 = disease_params.death_rate * exit_rate
    recovery_rate::Float64 = disease_params.recovery_rate * exit_rate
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
    gravity_weights::Matrix{Float64}

    exposed_matrix::Matrix{Int} = zero(susceptible_matrix)
    infected_matrix::Matrix{Int} = zero(susceptible_matrix)
    recovered_matrix::Matrix{Int} = zero(susceptible_matrix)
    dead_matrix::Matrix{Int} = zero(susceptible_matrix)
    new_exposed_matrix::Matrix{Float64} = zeros(Float64, size(infected_matrix))
    new_infected_matrix::Matrix{Float64} = zeros(Float64, size(infected_matrix))
end

function compute_gravity_norm(
    sim_params::SimulationParams,
    pop::Matrix{Int},
    valid_matrix::Matrix{Bool}
)::Matrix{Float64}
    weights = zeros(Float64, size(pop))

    @inbounds @threads for dI in CartesianIndices(pop)
        valid_matrix[dI] || continue
        sm = sim_params.spread_mechanism
        acc = 0.0
        for idx in CartesianIndices(sm.distance_table)
            w = sm.distance_table[idx]
            w == 0.0 && continue
            k = dI + idx - sm.center
            checkbounds(Bool, pop, k) || continue
            valid_matrix[k] || continue
            acc += (pop[k] ^ sim_params.gravity_exponent) * w
        end
        weights[dI] = max(acc, 1e-12)
    end
    return weights
end

function create_compartments(sim_params::SimulationParams, raster::Raster{<:Union{Missing, Int}, 2})::SimulationCompartments
    valid_raster = .!ismissing.(raster)
    valid_matrix = Matrix(parent(parent(valid_raster)))
    pop = parent(parent(coalesce.(raster, 0)))
    weights = compute_gravity_norm(sim_params, pop, valid_matrix)
    
    compartments = SimulationCompartments(; susceptible_matrix = pop, valid_matrix = valid_matrix, gravity_weights = weights)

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

function compute_airport_weights(
    sim_params::SimulationParams,
    compartments::SimulationCompartments,
    airports::Vector{CartesianIndex{2}}
)::Weights{Float64}
    r = sim_params.spread_mechanism.center
    weights = Float64[]
    for I in airports
        if !compartments.valid_matrix[I]
            push!(weights, 0.0)
            continue
        end

        pop = 0
        for idx in CartesianIndices(sim_params.spread_mechanism.distance_table)
            sim_params.spread_mechanism.distance_table[idx] == 0.0 && continue
            dI = I + idx - r
            checkbounds(Bool, compartments.susceptible_matrix, dI) || continue
            pop += compartments.susceptible_matrix[dI]
        end
        push!(weights, max(pop ^ sim_params.tempering_exponent, 1))
    end
    return Weights(weights)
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
    compartments::SimulationCompartments,
    airports::Vector{CartesianIndex{2}},
    airport_weights::Weights{Float64}
)
    fill!(compartments.new_infected_matrix, 0.0)
    fill!(compartments.new_exposed_matrix, 0.0)

    # Infected deaths and recoveries
    @inbounds @threads for I in CartesianIndices(compartments.susceptible_matrix)
        compartments.valid_matrix[I] || continue
        infected = compartments.infected_matrix[I]
        infected == 0 && continue
        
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
        P_attr = P ^ sim_params.gravity_exponent
        
        infected_contacts = 0
        exposed_contacts = 0
        
        # sm = P > sim_params.major_cell_threshold ? sim_params.major_spread_mechanism : sim_params.spread_mechanism
        sm = sim_params.spread_mechanism
        rng = Random.default_rng()
        for idx in CartesianIndices(sm.distance_table)
            w = sm.distance_table[idx]
            w == 0.0 && continue
            dI = I + idx - sm.center
            
            checkbounds(Bool, compartments.infected_matrix, dI) || continue
            compartments.valid_matrix[dI] || continue
            
            infected = compartments.infected_matrix[dI]
            exposed = compartments.exposed_matrix[dI]

            w_gravity = P_attr * w / compartments.gravity_weights[dI]
            
            contacts = (sim_params.min_contacts + (sim_params.saturated_contacts - sim_params.min_contacts)
                * (1 - exp(-sim_params.scaling_exponent * P))) * w_gravity

            expected_infected_contacts = rand(rng, Poisson(infected * contacts))
            expected_exposed_contacts = rand(rng, Poisson(exposed * contacts))

            if expected_infected_contacts > 0
                infected_contacts += rand_occupancy_with_replacement(expected_infected_contacts, P)
            end
            if expected_exposed_contacts > 0
                exposed_contacts += rand_occupancy_with_replacement(expected_exposed_contacts, P)
            end
        end

        compartments.new_infected_matrix[I] += infected_contacts
        compartments.new_exposed_matrix[I] += exposed_contacts
    end

    # Collect airport interactions
    rng = Random.default_rng()
    r = sim_params.spread_mechanism.center
    for I in airports
        local_exposed = 0
        local_infected = 0
        for idx in CartesianIndices(sim_params.spread_mechanism.distance_table)
            sim_params.spread_mechanism.distance_table[idx] == 0.0 && continue
            dI = I + idx - r
            checkbounds(Bool, compartments.infected_matrix, dI) || continue
            local_exposed += compartments.exposed_matrix[dI]
            local_infected += compartments.infected_matrix[dI]
        end

        (local_exposed == 0 && local_infected == 0) && continue

        exposed_travelers = rand(rng, Binomial(local_exposed, sim_params.airport_contact_proportion))
        infected_travelers = rand(rng, Binomial(local_infected, sim_params.airport_contact_proportion))

        for _ in 1:exposed_travelers
            dI = sample(rng, airports, airport_weights)
            dI == I && continue
            compartments.valid_matrix[dI] || continue
            compartments.new_exposed_matrix[dI] += sim_params.saturated_contacts
        end

        for _ in 1:infected_travelers
            dI = sample(rng, airports, airport_weights)
            dI == I && continue
            compartments.valid_matrix[dI] || continue
            compartments.new_infected_matrix[dI] += sim_params.saturated_contacts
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
    airport_weights::Weights{Float64},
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
            simulate_day!(sim_params, compartments, airports, airport_weights)

            push!(historic_day_buffer, frame)

            update_components!(compartments.susceptible_matrix, susceptible_cvc, historic_day_buffer)
            update_components!(compartments.exposed_matrix, exposed_cvc, historic_day_buffer)
            update_components!(compartments.infected_matrix, infected_cvc, historic_day_buffer)
            update_components!(compartments.recovered_matrix, recovered_cvc, historic_day_buffer)
            update_components!(compartments.dead_matrix, dead_cvc, historic_day_buffer)

            autolimits!(ax2)

            ax.title = "$(frame) days"
            frame += 1

            recordframe!(io)
            frame_tf = time()
            println("Frame $(frame - 1) took $(round(frame_tf-frame_t0; digits=3)) s ($(sum(compartments.infected_matrix)) infected, $(sum(compartments.exposed_matrix)) exposed)")
        end
        tf = time()
        susceptible = sum(compartments.susceptible_matrix)
        recovered = sum(compartments.recovered_matrix)
        deaths = sum(compartments.dead_matrix)

        println("$(susceptible) untouched, $(recovered) survived, $(deaths) dead ($(round(deaths / (susceptible + recovered + deaths) * 100; digits=3))% death rate) [sim took $(round(tf-t0; digits=3)) s]")
    end
end

function run_simulation!(
    sim_params::SimulationParams,
    compartments::SimulationCompartments,
    airports::Vector{CartesianIndex{2}},
    airport_weights::Weights{Float64}
)
    frame = 1
    t0 = time()
    while frame <= sim_params.max_days && (sum(compartments.infected_matrix) != 0 || sum(compartments.exposed_matrix) != 0)
        simulate_day!(sim_params, compartments, airports, airport_weights)
        frame += 1
    end
    tf = time()
    susceptible = sum(compartments.susceptible_matrix)
    recovered = sum(compartments.recovered_matrix)
    deaths = sum(compartments.dead_matrix)

    println("$(susceptible) untouched, $(recovered) survived, $(deaths) dead ($(round(deaths / (susceptible + recovered + deaths) * 100; digits=3))% death rate) [sim took $(round(tf-t0; digits=3)) s]")
end

end