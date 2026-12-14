const CLI_USAGE = """
Buckler.jl — Buckle flat lipid bilayer GRO files onto a sine wave.

Usage:
  buckler <input.gro> <output.gro> <fraction>
  buckler -h | --help
  buckler -v | --version

Arguments:
  input.gro   Path to input flat lipid bilayer GRO file
  output.gro  Path to output buckled GRO file
  fraction    Target X box compression fraction in (0, 1] (e.g. 0.9)
"""

function _package_version()::String
    v = pkgversion(Buckler)
    return v === nothing ? "0.1.0" : string(v)
end

"""
    parse_cli_args(args::AbstractVector{<:AbstractString})

Parse command-line arguments for the `buckler` CLI. Returns a `NamedTuple` with an
`:action` field (`:help`, `:version`, `:run`, or `:error`).
"""
function parse_cli_args(args::AbstractVector{<:AbstractString})
    if isempty(args)
        return (action = :error, message = "Missing required arguments.\n\n" * CLI_USAGE)
    end

    if any(a -> a == "-h" || a == "--help", args)
        return (action = :help,)
    end

    if any(a -> a == "-v" || a == "--version", args)
        return (action = :version,)
    end

    if length(args) != 3
        return (
            action = :error,
            message = "Expected 3 positional arguments (<input.gro> <output.gro> <fraction>), got $(length(args)).\n\n" *
                      CLI_USAGE,
        )
    end

    input_path = String(args[1])
    output_path = String(args[2])
    fraction = tryparse(Float64, args[3])
    if fraction === nothing || !isfinite(fraction)
        return (
            action = :error,
            message = "Invalid fraction '$(args[3])': expected a finite number in (0, 1].",
        )
    end
    if !(0.0 < fraction <= 1.0)
        return (
            action = :error,
            message = "Invalid fraction $fraction: compression fraction must be in (0, 1].",
        )
    end

    return (action = :run, input = input_path, output = output_path, fraction = fraction)
end

"""
    cli_main(args::AbstractVector{<:AbstractString}=ARGS; io::IO=stdout, err_io::IO=stderr) -> Cint

Entry point for the `buckler` command-line interface. Returns `Cint(0)` on success and
`Cint(1)` on error.
"""
function cli_main(
    args::AbstractVector{<:AbstractString} = ARGS;
    io::IO = stdout,
    err_io::IO = stderr,
)::Cint
    parsed = parse_cli_args(args)

    if parsed.action === :help
        print(io, CLI_USAGE)
        return Cint(0)
    elseif parsed.action === :version
        println(io, "Buckler.jl v$(_package_version())")
        return Cint(0)
    elseif parsed.action === :error
        println(err_io, "Error: ", parsed.message)
        return Cint(1)
    end

    if !isfile(parsed.input)
        println(err_io, "Error: Input file not found: ", parsed.input)
        return Cint(1)
    end

    try
        frame = read_gro(parsed.input)
        buckled = buckle_frame(frame, parsed.fraction)
        amplitude = solve_amplitude(frame.box[1], parsed.fraction)
        write_gro(parsed.output, buckled)

        println(io, "Buckled ", parsed.input, " -> ", parsed.output)
        @printf(io, "  Atoms:     %d\n", length(buckled.atoms))
        @printf(io, "  Fraction:  %.4g (amplitude A = %.3f nm)\n", parsed.fraction, amplitude)
        @printf(
            io,
            "  Box (nm):  %.3f x %.3f x %.3f -> %.3f x %.3f x %.3f\n",
            frame.box[1],
            frame.box[2],
            frame.box[3],
            buckled.box[1],
            buckled.box[2],
            buckled.box[3],
        )
        return Cint(0)
    catch err
        println(err_io, "Error: ", sprint(showerror, err))
        return Cint(1)
    end
end
