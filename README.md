# Buckler.jl

A Julia package and command-line tool for geometrically buckling a flat lipid bilayer GROMACS `.gro` structure onto a periodic sinusoidal wave compressed along the X axis.

## Features

- Reads and writes standard fixed-width GROMACS `.gro` files (rectangular boxes, arbitrary atom/residue counts).
- Handles periodic boundary conditions automatically:
  - Circular-mean Z-centering eliminates periodic boundary splits before computing the bilayer midplane height.
  - Each lipid molecule is unwrapped across X/Y/Z periodic boundaries before computing its center of geometry.
- Conserves the flat bilayer arc length along X on a centered single-period sine wave with its peak at $x' = L_x' / 2$ and zero slope at both the peak and periodic boundaries.
- Rigidly rotates and translates each lipid to align with the local surface normal (preserving upper/lower leaflet orientation and all internal bond lengths and angles).
- Centers the buckled membrane's mean Z at the midpoint of the output box, automatically expanding $L_z$ (with a warning) if the buckle exceeds the original box height, and wraps all output atoms inside the new periodic box.

## Installation

### As a Julia Package

From the Julia Pkg REPL (`]`):

```julia
pkg> add https://github.com/amiralih/Buckler.jl
```

Or for local development from a cloned repository:

```julia
pkg> dev /path/to/Buckler.jl
```

### As a Command-Line Tool (`buckler`)

**Option 1 — Julia 1.12+ Pkg App (recommended):**

```julia
pkg> app add https://github.com/amiralih/Buckler.jl
```

Make sure `~/.julia/bin` is on your `PATH`, then run `buckler` from anywhere.

**Option 2 — Direct executable script (Julia 1.10+):**

Run the wrapper script directly from the cloned repository (or symlink it into `~/.local/bin`):

```bash
./Buckler.jl/bin/buckler flat_popc.gro buckled_popc_90.gro 0.9
```

## Usage

### Command-Line Interface

```bash
buckler <input.gro> <output.gro> <fraction>
buckler -h | --help
buckler -v | --version
```

Example (compress X box length to 90%):

```bash
buckler flat_popc.gro buckled_popc_90.gro 0.9
```

Output:

```text
Buckled flat_popc.gro -> buckled_popc_90.gro
  Atoms:     10800
  Fraction:  0.9 (amplitude A = 3.477 nm)
  Box (nm):  35.000 x 8.000 x 20.000 -> 31.500 x 8.000 x 20.000
```

### Julia Library

```julia
using Buckler

# File-to-file convenience function
buckled = buckle("flat_popc.gro", "buckled_popc_90.gro", 0.9)

# Or work in memory on GroFrame objects
frame = read_gro("flat_popc.gro")
buckled_frame = buckle_frame(frame, 0.9)
write_gro("buckled_popc_90.gro", buckled_frame)
```

> **Note:** Input `.gro` files should contain only lipid molecules in a rectangular (orthorhombic) simulation box. Velocities in input `.gro` files are ignored and omitted from the output, as buckled structures should be energy-minimized and re-equilibrated before production MD.

## How It Works

Given a flat lipid bilayer in a rectangular box $(L_x, L_y, L_z)$ and a target compression fraction $f \in (0, 1]$ ($L_x' = f L_x$):

1. **Midplane & Lipid Extraction:** The bilayer is centered along Z via the circular mean so there is no periodic discontinuity, yielding the midplane height $z_{\text{mid}}$. Each lipid residue is unwrapped across periodic boundaries to compute its center of geometry $\mathbf{c} = (x_c, y_c, z_c)$, its midplane projection $\mathbf{p} = (x_c, y_c, z_{\text{mid}})$, and its leaflet (`:upper` if $z_c \ge z_{\text{mid}}$, `:lower` otherwise).
2. **Sine Buckle Curve:** The buckled midplane follows one full periodic wave with its peak centered at $x' = L_x' / 2$:
   $$z(x') = z_{\text{mid}} - A \cos\!\left(\frac{2\pi x'}{L_x'}\right).$$
   The unique amplitude $A \ge 0$ is solved numerically (`QuadGK` + `Roots`) so that the total arc length over $[0, L_x']$ equals $L_x$. Each lipid's $x_c$ is mapped to $x'$ by inverting the arc-length integral $s(x') = x_c$, giving the new projection point $\mathbf{p}' = (x', y_c, z(x'))$.
3. **Rigid Rotation & Placement:** Each lipid is rotated around $\mathbf{p}$ by $R_y(-\theta)$, where $\theta = \operatorname{atan}(dz/dx')$, aligning $\mathbf{c} - \mathbf{p}$ with the local upward normal (upper leaflet) or downward normal (lower leaflet), and translated to $\mathbf{p}'$.
4. **Final Centering & Wrapping:** All buckled atoms are centered in Z around $L_z^{\text{out}} / 2$ (expanding $L_z^{\text{out}}$ with a warning if needed to fit every atom) and wrapped into the new periodic X and Y boundaries $[0, L_x') \times [0, L_y)$.

## Running Tests

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

## License

MIT License — see [LICENSE](LICENSE).
