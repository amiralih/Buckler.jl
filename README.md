# Buckler.jl

A Julia package and CLI tool for buckling a flat lipid bilayer GROMACS `.gro` file onto a periodic sine wave compressed along the X axis.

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

This installs the `buckler` binary at `~/.julia/bin/buckler`. Add `~/.julia/bin` to your `PATH` (for example, `export PATH="$HOME/.julia/bin:$PATH"` in `~/.bashrc` or `~/.zshrc`) to run `buckler` from anywhere.

**Option 2 — Direct script from a cloned repo (Julia 1.10+):**

The executable wrapper script is located at `bin/buckler` inside the repository. Run it directly:

```bash
/path/to/Buckler.jl/bin/buckler flat.gro buckled.gro 0.9
```

Or symlink it onto your `PATH` (e.g. `~/.local/bin`):

```bash
ln -s /path/to/Buckler.jl/bin/buckler ~/.local/bin/buckler
```

## Usage

### CLI

```bash
buckler <input.gro> <output.gro> <fraction>
```

For example, to compress the X box length to 90%:

```bash
buckler flat.gro buckled.gro 0.9
```

Run `buckler --help` or `buckler --version` for usage details.

### Julia Library

```julia
using Buckler

# File-to-file
buckle("flat.gro", "buckled.gro", 0.9)

# Or in memory
frame = read_gro("flat.gro")
buckled = buckle_frame(frame, 0.9)
write_gro("buckled.gro", buckled)
```

Input `.gro` files should contain only lipids in a rectangular simulation box. Any input velocities are ignored and omitted from the output.

## Method

Given box lengths $(L_x, L_y, L_z)$ and compression fraction $f \in (0, 1]$ ($L_x' = f L_x$):

1. Centers the bilayer in Z using the circular mean to avoid periodic boundary breaks, unwraps each lipid across PBC, and projects each lipid's center of geometry onto the midplane $z_{\text{mid}}$.
2. Solves for the amplitude $A$ of the centered sine buckle $z(x') = z_{\text{mid}} - A \cos(2\pi x' / L_x')$ (peak at $x' = L_x'/2$) whose arc length equals $L_x$, and maps each lipid's X projection onto the curve by arc length.
3. Rigidly rotates each lipid about its projection point by $\theta = \arctan(dz/dx')$ to align with its local leaflet normal (upper or lower) and translates it onto the buckle.
4. Centers the buckled membrane's average Z at $L_z/2$ (expanding $L_z$ with a warning if needed to fit all atoms) and wraps all atoms into the new X/Y periodic boundaries.

## Testing

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

## License

MIT License — see [LICENSE](LICENSE).
