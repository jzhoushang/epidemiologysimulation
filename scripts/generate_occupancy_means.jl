using Random
using Statistics
using CSV, DataFrames

const TRIALS = 1000

function rand_occupancy_with_replacement(N::Int, K::Int)::Int
    (N == 0 || K == 0) && return 0
    K == 1 && return 1

    logK = log(K)
    occupied = 0
    draws = 0
    while occupied < K
        denom = logK - log(Float32(occupied))
        draws += unsafe_trunc(Int, randexp() / denom) + 1
        draws > N && break
        occupied += 1
    end

    return occupied
end

function trials(N::Int, K::Int, num::Int)
    data = [rand_occupancy_with_replacement(N, K) for _ in 1:num]
    return [mean(data), std(data)]
end

normal_data = [trials(2^x, 2^y, 1000) for y in 1:20 for x in 1:20]
normal_matrix = stack(normal_data)

df = DataFrame(
    x = [2^x for y in 1:20 for x in 1:20],
    y = [2^y for y in 1:20 for x in 1:20],
)

df.mean = normal_matrix[1, :]
df.std = normal_matrix[2, :]

CSV.write("output.csv", df)