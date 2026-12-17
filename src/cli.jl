const CLI_USAGE = """
Buckler.jl — Buckle flat lipid bilayers and measure membrane curvature at an amphipathic helix.

Usage:
  buckler buckle <input.gro> <output.gro> <fraction>
  buckler curvature <topology.pdb> <traj1.xtc> [traj2.xtc ...] -o <output.txt> [options]
  buckler <input.gro> <output.gro> <fraction>   (legacy alias for `buckler buckle`)
  buckler -h | --help
  buckler -v | --version

Run `buckler buckle --help` or `buckler curvature --help` for subcommand options.
"""

const BUCKLE_USAGE = """
Usage:
  buckler buckle <input.gro> <output.gro> <fraction>

Arguments:
  input.gro   Path to input flat lipid bilayer GRO file
  output.gro  Path to output buckled GRO file
  fraction    Target X box compression fraction in (0, 1] (e.g. 0.9)
"""

const CURVATURE_USAGE = """
Usage:
  buckler curvature <topology.pdb> <traj1.xtc> [traj2.xtc ...] -o <output.txt> [options]

Arguments:
  topology.pdb            Path to PDB topology file (Martini or all-atom)
  traj1.xtc [traj2.xtc]   One or more GROMACS XTC trajectory files

Required option:
  -o, --output <path>     Output text file (one curvature value in nm^-1 per line)

Options:
  -n, --nbins <N>         Number of X slices (default: closest integer to Lx in nm)
      --max-mode <K>      Maximum Fourier harmonic mode (default: 3)
      --backbone <name>   Override peptide backbone atom name (default: auto `BB` or `CA`)
      --tail-atoms <csv>  Comma-separated lipid tail atom names override
      --lipid-resnames <csv> Comma-separated lipid residue names override
      --chain <id>        Restrict peptide selection to a specific PDB chain ID
      --segid <id>        Restrict peptide selection to a specific PDB segment ID
  -h, --help              Show this help message
"""

function _package_version()::String
    v = pkgversion(Buckler)
    return v === nothing ? "0.1.0" : string(v)
end

function _parse_buckle_args(args::AbstractVector{<:AbstractString})
    if any(a -> a == "-h" || a == "--help", args)
        return (action = :help, usage = BUCKLE_USAGE)
    end

    if length(args) != 3
        return (
            action = :error,
            message = "Expected 3 positional arguments (<input.gro> <output.gro> <fraction>), got $(length(args)).\n\n" *
                      BUCKLE_USAGE,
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

function _split_csv_option(val::AbstractString)::Vector{String}
    parts = [String(strip(p)) for p in split(val, ',') if !isempty(strip(p))]
    return parts
end

function _parse_curvature_args(args::AbstractVector{<:AbstractString})
    if isempty(args)
        return (action = :error, message = "Missing arguments for `curvature`.\n\n" * CURVATURE_USAGE)
    end

    if any(a -> a == "-h" || a == "--help", args)
        return (action = :help, usage = CURVATURE_USAGE)
    end

    positionals = String[]
    output_path::Union{Nothing, String} = nothing
    nbins::Union{Nothing, Int} = nothing
    max_mode::Int = 3
    backbone_atom::Union{Nothing, String} = nothing
    tail_atoms::Union{Nothing, Vector{String}} = nothing
    lipid_resnames::Union{Nothing, Vector{String}} = nothing
    chain::Union{Nothing, String} = nothing
    segid::Union{Nothing, String} = nothing

    i = 1
    n = length(args)
    while i <= n
        arg = String(args[i])

        # Support --flag=value syntax cleanly
        flag = arg
        inline_val::Union{Nothing, String} = nothing
        if startswith(arg, "--") && occursin('=', arg)
            eq_idx = findfirst('=', arg)
            flag = arg[1:(eq_idx - 1)]
            inline_val = arg[(eq_idx + 1):end]
        end

        function next_val(opt_name::String)
            if inline_val !== nothing
                return inline_val
            elseif i + 1 <= n
                i += 1
                return String(args[i])
            else
                return nothing
            end
        end

        if flag == "-o" || flag == "--output"
            v = next_val(flag)
            v === nothing && return (action = :error, message = "Option '$flag' requires a file path.")
            output_path = v
        elseif flag == "-n" || flag == "--nbins"
            v = next_val(flag)
            v === nothing && return (action = :error, message = "Option '$flag' requires an integer.")
            parsed_n = tryparse(Int, v)
            (parsed_n === nothing || parsed_n < 1) && return (
                action = :error,
                message = "Invalid value '$v' for $flag: expected a positive integer.",
            )
            nbins = parsed_n
        elseif flag == "--max-mode"
            v = next_val(flag)
            v === nothing && return (action = :error, message = "Option '$flag' requires an integer.")
            parsed_k = tryparse(Int, v)
            (parsed_k === nothing || parsed_k < 1) && return (
                action = :error,
                message = "Invalid value '$v' for $flag: expected an integer >= 1.",
            )
            max_mode = parsed_k
        elseif flag == "--backbone"
            v = next_val(flag)
            (v === nothing || isempty(strip(v))) && return (action = :error, message = "Option '$flag' requires an atom name.")
            backbone_atom = String(strip(v))
        elseif flag == "--tail-atoms"
            v = next_val(flag)
            v === nothing && return (action = :error, message = "Option '$flag' requires a comma-separated list of atom names.")
            parsed_list = _split_csv_option(v)
            isempty(parsed_list) && return (action = :error, message = "Option '$flag' must specify at least one atom name.")
            tail_atoms = parsed_list
        elseif flag == "--lipid-resnames"
            v = next_val(flag)
            v === nothing && return (action = :error, message = "Option '$flag' requires a comma-separated list of residue names.")
            parsed_list = _split_csv_option(v)
            isempty(parsed_list) && return (action = :error, message = "Option '$flag' must specify at least one residue name.")
            lipid_resnames = parsed_list
        elseif flag == "--chain"
            v = next_val(flag)
            v === nothing && return (action = :error, message = "Option '$flag' requires a chain ID.")
            chain = String(strip(v))
        elseif flag == "--segid"
            v = next_val(flag)
            v === nothing && return (action = :error, message = "Option '$flag' requires a segment ID.")
            segid = String(strip(v))
        elseif startswith(arg, "-")
            return (action = :error, message = "Unknown option '$arg' for `curvature`.\n\n" * CURVATURE_USAGE)
        else
            push!(positionals, arg)
        end
        i += 1
    end

    if length(positionals) < 2
        return (
            action = :error,
            message = "Expected <topology.pdb> and at least one <traj.xtc> file.\n\n" * CURVATURE_USAGE,
        )
    end
    if output_path === nothing
        return (
            action = :error,
            message = "Missing required output file option `-o <output.txt>`.\n\n" * CURVATURE_USAGE,
        )
    end

    return (
        action = :curvature,
        pdb = positionals[1],
        xtcs = positionals[2:end],
        output = output_path,
        nbins = nbins,
        max_mode = max_mode,
        backbone_atom = backbone_atom,
        tail_atoms = tail_atoms,
        lipid_resnames = lipid_resnames,
        chain = chain,
        segid = segid,
    )
end

"""
    parse_cli_args(args::AbstractVector{<:AbstractString})

Parse command-line arguments for the `buckler` CLI. Supports:
- `buckler buckle <input.gro> <output.gro> <fraction>`
- `buckler curvature <topology.pdb> <traj1.xtc> [traj2.xtc ...] -o <output.txt> [options]`
- Legacy `buckler <input.gro> <output.gro> <fraction>`

Returns a `NamedTuple` with an `:action` field (`:help`, `:version`, `:run`, `:curvature`,
or `:error`).
"""
function parse_cli_args(args::AbstractVector{<:AbstractString})
    if isempty(args)
        return (action = :error, message = "Missing required arguments.\n\n" * CLI_USAGE)
    end

    first_arg = args[1]
    if first_arg == "-h" || first_arg == "--help"
        return (action = :help, usage = CLI_USAGE)
    elseif first_arg == "-v" || first_arg == "--version"
        return (action = :version,)
    elseif first_arg == "buckle"
        return _parse_buckle_args(@view args[2:end])
    elseif first_arg == "curvature"
        return _parse_curvature_args(@view args[2:end])
    end

    # Top-level flags anywhere in legacy mode
    if any(a -> a == "-h" || a == "--help", args)
        return (action = :help, usage = CLI_USAGE)
    end
    if any(a -> a == "-v" || a == "--version", args)
        return (action = :version,)
    end

    # Legacy 3-argument buckle invocation: buckler <input.gro> <output.gro> <fraction>
    return _parse_buckle_args(args)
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
        print(io, hasproperty(parsed, :usage) ? parsed.usage : CLI_USAGE)
        return Cint(0)
    elseif parsed.action === :version
        println(io, "Buckler.jl v$(_package_version())")
        return Cint(0)
    elseif parsed.action === :error
        println(err_io, "Error: ", parsed.message)
        return Cint(1)
    elseif parsed.action === :run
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
    elseif parsed.action === :curvature
        if !isfile(parsed.pdb)
            println(err_io, "Error: PDB file not found: ", parsed.pdb)
            return Cint(1)
        end
        for xtc in parsed.xtcs
            if !isfile(xtc)
                println(err_io, "Error: XTC file not found: ", xtc)
                return Cint(1)
            end
        end

        try
            curvatures = analyze_curvature(
                parsed.pdb,
                parsed.xtcs,
                parsed.output;
                nbins = parsed.nbins,
                max_mode = parsed.max_mode,
                backbone_atom = parsed.backbone_atom,
                tail_atoms = parsed.tail_atoms,
                lipid_resnames = parsed.lipid_resnames,
                chain = parsed.chain,
                segid = parsed.segid,
            )

            println(io, "Wrote ", length(curvatures), " curvature values -> ", parsed.output)
            println(io, "  Topology:     ", parsed.pdb)
            println(io, "  Trajectories: ", length(parsed.xtcs))
            println(io, "  Fourier K:    ", parsed.max_mode)
            if !isempty(curvatures)
                mean_k = sum(curvatures) / length(curvatures)
                @printf(
                    io,
                    "  Curvature:    mean = %.5f nm^-1 (min = %.5f, max = %.5f)\n",
                    mean_k,
                    minimum(curvatures),
                    maximum(curvatures),
                )
            end
            return Cint(0)
        catch err
            println(err_io, "Error: ", sprint(showerror, err))
            return Cint(1)
        end
    end

    return Cint(1)
end
