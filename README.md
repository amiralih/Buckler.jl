# Buckler.jl

A Julia package and CLI tool for:
1. **Buckling** a flat lipid bilayer `.gro` file onto a periodic sine wave along X.
2. **Measuring membrane curvature** at an amphipathic helix across one or more buckled-membrane `.xtc` trajectories (Martini coarse-grained or all-atom).

## Installation

From the Julia Pkg REPL (`]`):

```julia
pkg> add https://github.com/amiralih/Buckler.jl
```

### Command-Line Tool (`buckler`)

**Option 1 — Julia 1.12+ Pkg App (recommended):**

```julia
pkg> app add https://github.com/amiralih/Buckler.jl
```

This installs `buckler` at `~/.julia/bin/buckler` (ensure `~/.julia/bin` is on your `PATH`).

**Option 2 — Direct script from a cloned repo (Julia 1.10+):**

```bash
/path/to/Buckler.jl/bin/buckler --help
```

## Usage

### 1. Buckle a Flat Bilayer

**CLI:**

```bash
buckler buckle flat.gro buckled.gro 0.9
# Legacy shorthand also works:
buckler flat.gro buckled.gro 0.9
```

**Julia API:**

```julia
using Buckler

buckle("flat.gro", "buckled.gro", 0.9)

# Or in memory:
frame = read_gro("flat.gro")
buckled = buckle_frame(frame, 0.9)
write_gro("buckled.gro", buckled)
```

Input `.gro` files should contain only lipids in a rectangular box (velocities are ignored).

### 2. Measure Curvature at an Amphipathic Helix

**CLI:**

```bash
# Single trajectory
buckler curvature topology.pdb traj.xtc -o curvatures.txt

# Multiple trajectories combined into one output file
buckler curvature topology.pdb run1.xtc run2.xtc run3.xtc -o curvatures.txt

# Optional bin count and Fourier mode limit
buckler curvature topology.pdb traj.xtc -o curvatures.txt --nbins 36 --max-mode 3
```

Run `buckler curvature --help` for optional topology overrides (`--backbone`, `--tail-atoms`, `--lipid-resnames`, `--chain`, `--segid`).

**Julia API:**

```julia
using Buckler

# Single or multiple trajectories -> plain-text file (one curvature value in nm^-1 per line)
ks = analyze_curvature("topology.pdb", "traj.xtc", "curvatures.txt")
ks = analyze_curvature("topology.pdb", ["run1.xtc", "run2.xtc"], "curvatures.txt"; nbins = 36)
```

## Methods

### Bilayer Buckling

Given box lengths $(L_x, L_y, L_z)$ and compression fraction $f \in (0, 1]$ ($L_x' = f L_x$):

1. Centers the bilayer in Z (circular mean), unwraps each lipid across PBC, and projects its center of geometry onto $z_{\text{mid}}$.
2. Solves for the amplitude $A$ of $z(x') = z_{\text{mid}} - A \cos(2\pi x' / L_x')$ whose arc length equals $L_x$, and maps each lipid onto the curve by arc length.
3. Rigidly rotates each lipid by $\theta = \arctan(dz/dx')$ to align with its leaflet normal and translates it onto the buckle.
4. Centers the buckled membrane at $L_z/2$ (expanding $L_z$ with a warning if needed) and wraps X/Y into periodic boundaries.

### Helix Curvature Analysis

Supports both Martini (`BB` backbone + acyl-chain beads) and all-atom (`CA` backbone + lipid acyl-chain carbons) `.pdb` topologies. For each frame across all input `.xtc` trajectories:

1. Slices the box along X into $N$ bins (default: closest integer to $L_x$ in nm) and computes the Z-PBC-unwrapped average Z of all lipid acyl-chain beads/atoms at each bin center.
2. Fits a periodic truncated Fourier series (default $K = 3$ harmonics) to the binned profile:
   $$z(x) = a_0 + \sum_{k=1}^{K} \left(a_k \cos\frac{2\pi k x}{L_x} + b_k \sin\frac{2\pi k x}{L_x}\right)$$
3. Locates the peptide midpoint $(x_h, z_h)$ from the middle residue's backbone atom (odd residue count) or periodic midpoint of the two middle residues' backbone atoms (even residue count), and finds the closest point $(x^*, z(x^*))$ on the fitted curve in direct X–Z plane distance.
4. Evaluates the upper-leaflet signed curvature in $\text{nm}^{-1}$ (crest $> 0$, trough $< 0$):
   $$\kappa(x^*) = \frac{-z''(x^*)}{\left(1 + z'(x^*)^2\right)^{3/2}}$$
   and writes one value per line to the output file.

## Testing

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

## License

MIT License — see [LICENSE](LICENSE).
