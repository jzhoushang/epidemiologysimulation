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
using Statistics

using Base.Threads

export DiseaseParams, COVIDLIKE_PARAMS, SimulationParams, load_population_data, load_airports, record_simulation!

function contacts_distribution_function(i::Int, j::Int, framerate::Int, spread_width::Int)::Float64
    return 0.25 * 1/framerate * exp(-(i^2 + j^2)/(spread_width))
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
    death_rate = 0.05, # Death rate
    recovery_rate = 0.95, # Recovery rate
    spread_rate = 0.1, # Secondary attack rate
    p0_longitude = -122.3, # Patient zero longitude (SEA)
    p0_latitude = 47.4 # Patient zero latitude (SEA)
)

Base.@kwdef struct SimulationParams
    framerate::Int = 24
    spread_radius::Int = 10
    population_saturation_point::Int = 5000
    airport_contact_proportion::Float64 = 0.0001
    cell_size::Float64 = 1/120
    step_size::Int = 5
    max_days::Int = 10000
    disease_params::DiseaseParams

    spread_width::Int = 2 * spread_radius + 1
    spread_center_x::Int = spread_radius + 1
    spread_center::CartesianIndex{2} = CartesianIndex(spread_center_x, spread_center_x)
    max_contacts_distribution::Matrix{Float64} = [
        contacts_distribution_function(
            i - spread_center_x,
            j - spread_center_x,
            framerate,
            spread_width
        ) for i in 1:spread_width, j in 1:spread_width
    ]
    death_rate::Float64 = 1 - (1 - disease_params.death_rate) ^ (1 / (framerate * disease_params.expected_disease_duration))
    recovery_rate::Float64 = 1 - (1 - disease_params.recovery_rate) ^ (1 / (framerate * disease_params.expected_disease_duration))
    adjusted_recovery_rate::Float64 = recovery_rate / (1 - death_rate)
    spread_rate::Float64 = disease_params.spread_rate
    p0_longitude::Float64 = disease_params.p0_longitude
    p0_latitude::Float64 = disease_params.p0_latitude
    p0_count::Int = disease_params.p0_count
end

const WATER = colorant"#3C3744"
const RED = colorant"#E63462"
const PURPLE = colorant"#9B7EDE"
const GREEN = colorant"#89B6A5"
const GREY = colorant"#989788"
const WHITE = colorant"#F4FAFF"

function load_population_data(population_filename::String, sim_params::SimulationParams)::Raster{Union{Missing, Int64}, 2}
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

    pop_raster = Raster(pop_values, dims(sub))
    return pop_raster
end

function load_airports(airports_list_filename::String, raster::Raster{Union{Missing, Int64}, 2})::Vector{CartesianIndex{2}}
    df = CSV.read(airports_list_filename, DataFrame)
    airports = [CartesianIndex(
        Dimensions.dims2indices(
            raster, 
            (X(Near(row.longitude_deg)), Y(Near(row.latitude_deg)))
        )) for row in eachrow(df)]
    return airports
end

function simulate_day!(
    sim_params::SimulationParams,
    airports::AbstractVector{CartesianIndex{2}},
    living_raster::AbstractRaster{<:Union{Missing, Int64}, 2},
    dead_raster::AbstractRaster{<:Union{Missing, Int64}, 2},
    infected_raster::AbstractRaster{<:Union{Missing, Int64}, 2},
    immune_raster::AbstractRaster{<:Union{Missing, Int64}, 2},
    new_infected::AbstractRaster{<:Union{Missing, Float64}, 2}
)
    @threads for I in CartesianIndices(infected_raster)
        infected = infected_raster[I]
        (ismissing(infected) || infected == 0) && continue
        
        deaths = rand(Binomial(infected, sim_params.death_rate))
        recoveries = rand(Binomial(infected - deaths, sim_params.adjusted_recovery_rate))

        dead_raster[I] += deaths
        immune_raster[I] += recoveries
        infected_raster[I] -= deaths + recoveries
        new_infected[I] = 0.0
    end
    @threads for I in CartesianIndices(living_raster)
        susceptible = living_raster[I]
        (ismissing(susceptible) || susceptible == 0) && continue
        
        infected_contacts = 0.0
        for idx in CartesianIndices(sim_params.max_contacts_distribution)
            dI = I + idx - sim_params.spread_center
            
            !checkbounds(Bool, infected_raster, dI) && continue

            infected = infected_raster[dI]
            (ismissing(infected) || infected == 0) && continue

            infected_contacts += infected * sim_params.max_contacts_distribution[idx]
        end

        expected = susceptible > sim_params.population_saturation_point ? 
            infected_contacts * 5 : 
            infected_contacts * 5 * susceptible/sim_params.population_saturation_point

        new_infected[I] += expected
    end
    @threads for I in airports
        contacts = sim_params.airport_contact_proportion * sum(skipmissing(
            infected_raster[(I - sim_params.spread_center):(I + sim_params.spread_center)]
        ))
        for dI in airports
            dI == I && continue
            distance = (I - dI).I.:1 ^ 2 + (I - dI).I.:2 ^ 2
            new_infected[(dI - sim_params.spread_center):(dI + sim_params.spread_center)] .+= 1/distance * contacts
        end
    end
    @threads for I in CartesianIndices(living_raster)
        susceptible = living_raster[I]
        (ismissing(susceptible) || susceptible == 0) && continue
        expected = new_infected[I]
        (ismissing(expected) || expected == 0) && continue

        change = min(
            susceptible,
            rand(Binomial(rand(Poisson(round(Int64, expected))), sim_params.spread_rate))
        )
        infected_raster[I] += change
        living_raster[I] -= change
    end
end

function record_simulation!(
    sim_params::SimulationParams,
    living_raster::AbstractRaster{<:Union{Missing, Int64}, 2},
    airports::AbstractVector{CartesianIndex{2}},
    output_filename::String
)
    dead_raster::AbstractRaster{<:Union{Missing, Int64}, 2} = zero.(living_raster)
    infected_raster::AbstractRaster{<:Union{Missing, Int64}, 2} = zero.(living_raster)
    immune_raster::AbstractRaster{<:Union{Missing, Int64}, 2} = zero.(living_raster)
    infected_raster[X(Near(sim_params.p0_longitude)), Y(Near(sim_params.p0_latitude))] += sim_params.p0_count
    new_infected::AbstractRaster{<:Union{Missing, Float64}, 2} = float.(zero.(infected_raster))

    colorrange = [0, maximum(skipmissing(living_raster))]

    fig = Figure(size=(1280,720))
    ax = Axis(fig[1, 1], aspect=DataAspect(), limits=(-126, -66, 24, 50), title="0 days", backgroundcolor=WHITE, height=480)
    ax2 = Axis(fig[2, 1])
    hidedecorations!(ax)
    hidespines!(ax)

    ocean_raster = ifelse.(ismissing.(living_raster), 1.0, missing)
    GLMakie.heatmap!(ax, ocean_raster; colormap=[WATER, WATER])

    living_heatmap = GLMakie.heatmap!(ax, living_raster; colormap=[RGBA(GREEN, 0.0), GREEN], colorrange=colorrange, colorscale=colorscale_high)
    infected_heatmap = GLMakie.heatmap!(ax, infected_raster; colormap=[RGBA(RED, 0.0), RED], colorrange=colorrange, colorscale=colorscale)
    immune_heatmap = GLMakie.heatmap!(ax, immune_raster; colormap=[RGBA(PURPLE, 0.0), PURPLE], colorrange=colorrange, colorscale=colorscale)
    dead_heatmap = GLMakie.heatmap!(ax, dead_raster; colormap=[RGBA(GREY, 0.0), GREY], colorrange=colorrange, colorscale=colorscale)

    day_historic = CircularBuffer{Int}(60 * sim_params.framerate)
    living_historic = CircularBuffer{Int}(60 * sim_params.framerate)
    infected_historic = CircularBuffer{Int}(60 * sim_params.framerate)
    dead_historic = CircularBuffer{Int}(60 * sim_params.framerate)
    immune_historic = CircularBuffer{Int}(60 * sim_params.framerate)

    living_line = lines!(ax2, day_historic, living_historic; color=GREEN)
    infected_line = lines!(ax2, day_historic, infected_historic; color=RED)
    dead_line = lines!(ax2, day_historic, dead_historic; color=GREY)
    immune_line = lines!(ax2, day_historic, immune_historic; color=PURPLE)

    frame = 1
    t0 = time()

    record(fig, output_filename; framerate = sim_params.framerate) do io
        while frame <= (sim_params.max_days*sim_params.framerate) && sum(skipmissing(infected_raster)) != 0
            frame_t0 = time()
            simulate_day!(sim_params, airports, living_raster, dead_raster, infected_raster, immune_raster, new_infected)

            push!(day_historic, frame)
            push!(living_historic, sum(skipmissing(living_raster)))
            push!(infected_historic, sum(skipmissing(infected_raster)))
            push!(dead_historic, sum(skipmissing(dead_raster)))
            push!(immune_historic, sum(skipmissing(immune_raster)))
            autolimits!(ax2)

            Makie.update!(living_line; arg1 = day_historic, arg2 = living_historic)
            Makie.update!(infected_line; arg1 = day_historic, arg2 = infected_historic)
            Makie.update!(dead_line; arg1 = day_historic, arg2 = dead_historic)
            Makie.update!(immune_line; arg1 = day_historic, arg2 = immune_historic)

            Makie.update!(living_heatmap; arg1 = living_raster)
            Makie.update!(dead_heatmap; arg1 = dead_raster)
            Makie.update!(infected_heatmap; arg1 = infected_raster)
            Makie.update!(immune_heatmap; arg1 = immune_raster)
            ax.title = "$(fld(frame, sim_params.framerate)) days"
            frame += 1
            recordframe!(io)
            frame_tf = time()
            println("Frame $(frame - 1) took $(round(frame_tf-frame_t0; digits=3)) s ($(sum(skipmissing(infected_raster))) infected)")
        end
        tf = time()
        lifes = sum(skipmissing(living_raster)) + sum(skipmissing(immune_raster))
        deaths = sum(skipmissing(dead_raster))

        println("$(lifes) alive, $(deaths) dead ($(round(deaths / (lifes + deaths) * 100; digits=3))% death rate) [sim took $(round(tf-t0; digits=3)) s]")
    end
end

function run_simulation!(
    sim_params::SimulationParams,
    living_raster::AbstractRaster{<:Union{Missing, Int64}, 2},
    airports::AbstractVector{CartesianIndex{2}}
)
    dead_raster::AbstractRaster{<:Union{Missing, Int64}, 2} = zero.(living_raster)
    infected_raster::AbstractRaster{<:Union{Missing, Int64}, 2} = zero.(living_raster)
    immune_raster::AbstractRaster{<:Union{Missing, Int64}, 2} = zero.(living_raster)
    infected_raster[X(Near(sim_params.p0_longitude)), Y(Near(sim_params.p0_latitude))] += sim_params.p0_count
    new_infected::AbstractRaster{<:Union{Missing, Float64}, 2} = float.(zero.(infected_raster))

    frame = 1
    t0 = time()
    while frame <= (sim_params.max_days*sim_params.framerate) && sum(skipmissing(infected_raster)) != 0
        simulate_day!(sim_params, airports, living_raster, dead_raster, infected_raster, immune_raster, new_infected)
    end
    tf = time()

    lifes = sum(skipmissing(living_raster)) + sum(skipmissing(immune_raster))
    deaths = sum(skipmissing(dead_raster))

    println("$(lifes) alive, $(deaths) dead ($(round(deaths / (lifes + deaths) * 100; digits=3))% death rate) [sim took $(round(tf-t0; digits=3)) s]")
end

end