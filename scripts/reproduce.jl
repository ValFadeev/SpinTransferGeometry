# julia --project=. scripts/reproduce.jl [output_directory]
const ROOT = dirname(@__DIR__)
const EXAMPLES = (
    "spin_valve_angle.jl",
    "spin_mixing_example.jl",
    "interface_applications.jl",
    "orbital_conversion.jl",
    "spin_orbital_bilayer.jl",
)

function main(args)
    length(args) <= 1 || error("Usage: julia --project=. scripts/reproduce.jl [output_directory]")
    output = isempty(args) ? joinpath(ROOT, "figures", "data") : abspath(only(args))
    for name in EXAMPLES
        println("Running ", name)
        script = joinpath(@__DIR__, name)
        run(`$(Base.julia_cmd()) --startup-file=no --project=$ROOT $script $output`)
    end
    println("Wrote the model tables to ", output)
end

main(ARGS)
