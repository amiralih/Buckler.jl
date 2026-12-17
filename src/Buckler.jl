module Buckler

import Chemfiles
using LinearAlgebra
using Printf
using QuadGK
using Roots
using StaticArrays

export Atom, GroFrame, read_gro, write_gro
export PdbAtom, PdbStructure, read_pdb, is_default_tail_atom, select_tail_indices, select_helix_middle_indices
export TrajectoryFrame, foreach_xtc_frame, read_xtc
export BinnedProfile, default_nbins, bin_tail_profile, helix_middle_xz
export FourierProfileCurve, fit_fourier_curve, curve_height, curve_derivatives, curve_curvature, closest_curve_x
export frame_curvature, trajectory_curvatures, write_curvatures, analyze_curvature
export Lipid, center_bilayer_z, group_lipids, unwrap_lipid, extract_lipids
export SineBuckle, solve_amplitude, arc_length, buckle_height, buckle_slope, surface_normal, map_to_buckle
export rotation_matrix_y, transform_lipid, center_and_fit_z, wrap_xy, buckle_frame, buckle
export parse_cli_args, cli_main

include("gro.jl")
include("pdb.jl")
include("xtc.jl")
include("bilayer.jl")
include("buckle_curve.jl")
include("transform.jl")
include("curvature.jl")
include("cli.jl")

@static if VERSION >= v"1.11"
    function (@main)(args)
        return cli_main(args)
    end
end

end # module Buckler
