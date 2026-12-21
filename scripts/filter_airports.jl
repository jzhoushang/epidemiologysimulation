using CSV, DataFrames

df = CSV.read("data/us-airports.csv", DataFrame)

filter!(:type => t -> t == "medium_airport" || t == "large_airport", df)

CSV.write("data/medium-large-airports.csv", select(df, [:ident,:latitude_deg,:longitude_deg]))
