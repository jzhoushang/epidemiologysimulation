using Random
using DelimitedFiles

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

function test(N::Int, K::Int)::Float64
    acc = 0
    for _ in 1:TRIALS
        acc += rand_occupancy_with_replacement(N, K)
    end
    return acc / TRIALS
end

matrix = [test(2^x, 2^y) for x in 1:20, y in 1:20]
writedlm("matrix.csv", matrix, ',')
