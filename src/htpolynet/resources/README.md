## Bundled resources for htpolynet

This package holds the read-only resources htpolynet ships with:

* `example_depot/` -- the example run configurations that `htpolynet fetch-example` copies out.
* `mdp/` -- GROMACS parameter files for each MD stage (minimization, NVT, NPT, drag, relax, single-molecule).
* `molecules/inputs/` -- bundled monomer input structures.
* `tcl/` -- VMD helper scripts for reading `.grx` attributes and bonds into a loaded system, and rendering.
* `claude/` -- the Claude Code skill that `htpolynet setup-claude` installs.

Access goes through `core/projectfilesystem.py`, which searches three libraries:

* `SystemLibrary` -- this package, read through `importlib.resources`; never written to.
* `UserCache` -- `~/.htpolynet`, or `$HTPOLYNET_CACHE`, where parameterizations are checked in so the same molecule is not parameterized twice.
* `UserLibrary` -- the run's local `lib/` (`-lib`), holding `molecules/inputs/` and `molecules/parameterized/`.

Each library offers `exists()` and `checkout()` (copy into the working directory); `UserCache` also offers `checkin()`.
