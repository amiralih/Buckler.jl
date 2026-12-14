module Buckler

using LinearAlgebra
using Printf
using QuadGK
using Roots
using StaticArrays

export Atom, GroFrame, read_gro, write_gro
export Lipid, center_bilayer_z, group_lipids, unwrap_lipid, extract_lipids
export SineBuckle, solve_amplitude, arc_length, buckle_height, buckle_slope, surface_normal, map_to_buckle
export rotation_matrix_y, transform_lipid, center_and_fit_z, wrap_xy, buckle_frame, buckle
export parse_cli_args, cli_main

include("gro.jl")
include("bilayer.jl")
include("buckle_curve.jl")
include("transform.jl")
include("cli.jl")

@static if VERSION >= v"1.11"
    function (@main)(args)
        return cli_main(args)
    end
end

end # module Buckler
