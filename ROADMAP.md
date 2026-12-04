# Roadmap

Ideas worth doing that we haven't done yet. This is a living list, not a
commitment or a schedule. When something here gets done, it moves to
`CHANGELOG.md` and comes off this page.

Rough ordering within each section is by value, not by effort.

## Container and deployment

- **The container's Gromacs is generic `AVX2_256`, on both tags.** The
  `:cuda` image fixes the GPU half of this problem and not the SIMD half:
  conda-forge builds for a portable baseline, so on an AVX-512 host both
  images leave single-core throughput on the table relative to a natively
  built or module-provided Gromacs. This is inherent to installing Gromacs
  from conda-forge and cannot be fixed by choosing a different build string
  -- it would take building Gromacs in the image, which trades the weekly
  rebuild's freshness for a long build and a host-specific artifact.

  Confirmed on hardware 2026-08-25: the `:cuda` image on Picotte's gpu001
  reports `SIMD instructions: AVX2_256` on a node whose CPUs support
  AVX-512, and Gromacs itself prints the hint that "AVX_512 ...
  instructions will perform best on this hardware". Still unquantified, and
  that is what would decide whether it matters: nobody has run the same
  system against Picotte's own `abramsGrp-gromacs/2021.2/cpu-gpu` module on
  the same node. Note Gromacs also observes that AVX2 is often the better
  choice for runs that offload to a GPU anyway, so the penalty may be small
  for exactly the case the `:cuda` image serves.

- **Releases before v2.6.1 have no version tag in the registry.** From
  v2.6.1 on, `docker.yml` pushes `:v<version>` and `:<version>` (and the
  `cuda-` variants) alongside the commit sha, but the earlier releases were
  pushed as `:latest` and a sha only. So `pull ...:v2.5.0` returns `manifest
  unknown`, which reads like a failed build rather than a differently-named
  tag. The docs now say how to resolve an old release to its sha, which is
  the cheap half. Retagging the existing images would be better and is a
  registry operation, not a code change: `docker buildx imagetools create -t
  ghcr.io/cameronabrams/htpolynet:v2.5.0 ghcr.io/cameronabrams/htpolynet:<sha>`
  for each past release, which needs a token with `write:packages`. Worth
  doing if anyone reports hitting it a second time.

- **The image's Gromacs and AmberTools are unpinned, so two images with
  identical htpolynet code can compute different numbers.** `docker/Dockerfile`
  installs `ambertools`, `gromacs`, `parmed` and `rdkit` from conda-forge with
  no version constraints, and the weekly rebuild exists precisely to pick up
  whatever is newest. So the commit stamp now tells you which htpolynet
  produced a build, and still does not tell you which force-field tool chain
  did. Observed live: the image built 2026-08-25 carries AmberTools 26.0 and
  Gromacs 2026.3, while panacea's native environment is on Gromacs
  2025.4 -- a different major version against the same htpolynet.

  Unpinning is deliberate and mostly right: pinning would freeze the image on
  old Gromacs and defeat the point of a weekly rebuild. The gap is that
  nothing *records* what a given image resolved to, so the versions are
  discoverable only by running `htpolynet info` inside it and writing the
  answer down by hand. The better of two candidates is an image
  **label** carrying a `conda list` export, written at build time: `docker
  inspect` then answers the question without running the image, so the record
  survives reaching someone who cannot run the container at all -- a reviewer,
  an archive, a future reader holding only the digest. The alternative, making
  `htpolynet info` machine-readable so a build can capture it, requires the
  image to still be runnable, which is the weaker guarantee. This is the same
  requirement as the build manifest below, one layer further down -- what
  produced this build, all the way to the compilers.

  Raised by the calibration study, which found the 2025.4/2026.3 split only
  because it went looking after an unrelated prompt.

- **Retire `ghcr.io/abramsgroup/htpolynet`.** Superseded by the
  `cameronabrams` package; still public and still serving a June image to
  anyone with an old link.

## Testing and CI

Coverage as of the last measurement: **38.8%** overall.

- **The repair driver's one untested step is the template splice.**
  `test_triazine_to_cyanate_cap.py` now runs `triazine_to_cyanate_cap` end to end on a
  real `TopoCoord` with triazines at k=0,1,2,3 and checks atom conservation, the
  residue census, H removal, cap geometry, statistics, reindexing and per-molecule
  neutrality.  It stubs `topology_surgery.add_bonds_with_template`, because the real
  splice needs a parameterized `BPA~O1-C1~CYN` template and so AmberTools.  A test that
  ships a small pre-parameterized cap template as a fixture would close that, and would
  belong with the other tool-chain tests that skip without antechamber.
- **An end-to-end example in CI.** A deliberately tiny build (a
  20-molecule, few-ps variant of example 0) run inside the container
  would cover `core/runtime.py` and `cure/curecontroller.py` — 1,056
  statements, both at 0% — in the only way that is honest, since faking
  the whole AmberTools/Gromacs tool chain to unit-test the orchestration
  is a large effort for less confidence.
- **Remaining zero-coverage modules**: `cli.py` (165),
  `analysis/analyze.py` (137), `utils/vmd_viz.py` (75),
  `utils/checkpoint.py` (54).  `analysis/postsim.py` came off this list in
  2.13.0: the mdp construction for `deform` and `shear` is covered, as are
  `compute_E` and `compute_tg`, which produce the two numbers postsim exists
  to produce.  What is still untested there is the parts that run Gromacs.
- **No deformation run htpolynet produces resolves an elastic region.**  Measured on
  both a real uniaxial trace and the first real shear trace, fitting over increasing
  upper strain limits:

        E, furan epoxy, 1001 frames    5.13 -> 4.74 -> 3.90 -> 2.72 GPa as the window
                                       grows from 0.02 to 0.10; no plateau
        G, BADCy ring cure, 301 frames -0.63 (SE 1.79) at 0.02, no power at all below
                                       0.03; 1.3 +/- 0.2 over 0.08-0.10

  The shear run has both problems; an earlier version of this entry said it had only the
  first.  It has too few **frames per unit strain** --- 1003 against the uniaxial trace's
  7526 --- so the low-strain fit has no statistical power, which a slower ramp cures, or
  more cheaply a higher `nstenergy` at the same rate.  And its fitted modulus also falls
  with the window, the same way the uniaxial one does:

        window      0.04   0.05   0.06   0.08   0.10
        E (GPa)     4.74   4.32   3.90   3.31   2.72     falls 43%, still falling
        G (GPa)     2.08   1.58   1.37   1.38   1.31     falls 37%, last three within
                                                          0.07 of each other

  So neither is a zero-strain tangent, and `compute_E` and `compute_G` both return one
  window's slope as though it were.

  **Sampling harder does not fix it, and that has now been tested.**  Repeating the shear
  run at ten times the energy output --- 10,003 frames per unit strain against 1003 ---
  cut the standard error by sqrt(10), confirming the frames were already near-independent
  and that denser output buys real information cheaply.  htpolynet now asks for it: both
  stages set `nstenergy` and `nstcalcenergy` to 50 rather than inheriting the packaged
  1 ps.  But the slide survived: *G* over the same windows went 1.41, 1.30, 1.22 GPa at
  standard errors of 0.11, 0.07, 0.05, so the fall is larger than the error bars and is
  **physical, not statistical**.  An apparent plateau in the sparser data was the error
  bars, not the material.

- **The shear stage's *G* is 29% above a less constrained variant, and nobody knows
  why.**
  `reject`-free shear by `deform` needs the barostat switched off for the Cartesian
  component the shear moves, or Gromacs refuses the run: *"an off-diagonal box element
  has deform set while compressibility > 0 for the same component of another box
  vector"*.  Confirmed here and independently by htpolynet-study.  But the clamp is not
  free:

        clamped  (n=8)   G = 1.51 +/- 0.05   E/G 2.01   implied nu +0.00
        free-x   (n=3)   G = 1.17 +/- 0.02   E/G 2.59   implied nu +0.29
        nu straight off the box dimensions               nu +0.35 +/- 0.01

  The difference is 0.34 +/- 0.05 GPa, 6.3 sigma, and only the unclamped number is
  consistent with the network's own Poisson ratio or with *E* = 3.03 +/- 0.21 measured on
  the same system.  So htpolynet ships a shear stage whose *G* disagrees with its own
  *E*, by a quarter.

  **"The clamp inflates it" is the obvious explanation and it does not survive.**
  Constant-volume shear fixes *all three* box dimensions, so it is more constrained than
  the clamped stage, which fixes only one --- yet its mean sits *below* clamped:

        clamped  (n=8)   1.51 +/- 0.05   sd 0.15
        free-x   (n=3)   1.17 +/- 0.02   sd 0.04
        NVT      (n=3)   1.41 +/- 0.25   sd 0.43

  If constraint simply raised *G*, NVT would be highest.  At n=3 it is also consistent
  with both of the others, so it decides nothing yet; separating 1.17 from 1.51 at two
  sigma needs about thirteen replicates.  What the NVT arm does show is that its
  trajectory scatter is ten times free-x's and three times clamped's, which is worth
  understanding in itself.

  **There is a third option neither of us had tried, and it is clean.**  Measured here
  with `gmx grompp`:

        pcoupl = no                    ACCEPTED, zero warnings, no clamp needed
        C-rescale + clamped            ERROR: "C-rescale does not support pressure
                                       coupling type Anisotropic yet"
        Berendsen anisotropic, free    WARNING: off-diagonal/compressibility conflict

  Constant-volume shear sidesteps the conflict entirely, because with no barostat there
  is no compressibility to conflict with.  Simple shear preserves volume to first order,
  so it is a defensible protocol rather than a workaround --- but it is a different
  ensemble from the one the stage now uses, and nobody has measured *G* that way here.

  **Settled at n=12, and the answer is that there is no single answer.**

        clamped   1.51 +/- 0.05  (n=8)    E/G 2.01   implied nu +0.00
        NVT       1.35 +/- 0.07  (n=12)   E/G 2.25   implied nu +0.12
        free-x    1.17 +/- 0.02  (n=3)    E/G 2.59   implied nu +0.29
        nu straight off the box dimensions                     +0.35

  Three defensible protocols spanning 29%, wider than the trajectory scatter of any of
  them, so **replication cannot fix it**.  NVT lands between the other two, confirming
  neither story: it constrains all three box dimensions yet sits below the singly
  clamped run, so constraint does not simply raise *G*.

  The Poisson ratio is the only independent arbiter available and it ranks free-x best,
  NVT second, the shipped default last --- but that is one cross-check on a chord at 3%
  strain, which is not enough to change a default on.  So the coupling became a
  documented option (`clamped`, `isochoric`) with the default unchanged and the choice
  logged, rather than a silent switch.

  **Not the through-origin fit that 2.15.0 removed.**  htpolynet-study refit its raw
  traces on 2026-10-05: the E = 3.03 and G = 1.51 above reproduce exactly with a free
  intercept and do not through the origin (2.47 and 1.76), so they were fitted with an
  intercept all along.  The same audit found the stress at zero strain has *opposite*
  signs in the two stages of one network (shear +0.8 to +95.5 bar, tension -0.3 to
  -151 bar), so a through-origin fit pushes G high and E low together; on these traces
  it would have turned nu -0.01 into -0.30.  An E/G from pre-2.15.0 numbers is wrong by
  about the sum of the two errors.

  **What would settle it: a modulus that does not come from a ramp at all.**  Every
  number in the table above is a non-equilibrium measurement --- impose a strain rate,
  read the stress --- so they share the assumptions being argued about.  Two standard
  routes avoid that, and both are available in the Gromacs here; the enabling mdp for
  each was checked with `grompp`.

  *Strain fluctuations, at equilibrium.*  Let the box fluctuate freely in shape and read
  the elastic compliance off the fluctuations: `S = V <de de> / kT`, inverted for the
  stiffness tensor and hence *E*, *G* and nu together.  No strain rate and no clamping
  decision exists to make.  Needs `pcoupl = Parrinello-Rahman` with
  `pcoupltype = anisotropic` and all six compressibility components non-zero, which is
  **ACCEPTED with zero warnings** --- note that `pcoupltype = triclinic` is no longer a
  valid enum, and that C-rescale cannot do anisotropic at all, so this is another reason
  the barostat migration points at Parrinello-Rahman.  The data required is only the box
  trajectory, which is already in the `edr` as `Box-X/Y/Z` and `Box-YX/ZX/ZY`.  The cost
  is convergence: strain fluctuations are slow, and this wants nanoseconds rather than
  the hundreds of picoseconds a ramp needs.

  *Athermal elastic constants, statically.*  Minimize, apply a small affine strain to the
  box and coordinates (0.1 to 0.5%), re-minimize at fixed box, read the stress; repeat
  for each independent strain component.  That gives the full 0 K stiffness tensor, so
  *E*, *G* and nu come from one calculation and are guaranteed mutually consistent.  It
  involves no thermostat, no barostat and no rate, so it is independent of everything
  currently in dispute, and it is cheap --- a dozen short minimizations.  The limitation
  is that 0 K moduli are systematically stiffer than 300 K ones, so it arbitrates the
  *ratio* `E/G` and nu cleanly while saying less about the absolute values.

  Since what is actually in dispute is which coupling gives a *G* consistent with the
  network's *E* and nu, the athermal route answers the question asked at a fraction of
  the cost, and the fluctuation route answers the more general one later.

  Note also, for the barostat entry above: **C-rescale cannot replace Berendsen in the
  anisotropic stages** --- it does not support that coupling type --- so moving off
  Berendsen is not a one-line substitution wherever `pcoupltype = anisotropic` is used.

- **RESOLVED for shear, 2026-09-28: G = 1.51 +/- 0.05 GPa** over gamma <= 0.03, from
  eight independent ramps at `edot = 1e-4` on one BADCy network.  Averaged over
  replicates the modulus *does* flatten, which no single trajectory could show:

        window    G (GPa)   sd across 8 ramps
        0.0075     2.71          1.88
        0.0100     2.21          0.94
        0.0150     1.68          0.27
        0.0200     1.60          0.20
        0.0300     1.51          0.15

  1.68 to 1.51 is 0.17 +/- 0.11, about 1.5 sigma --- a plateau, not a slide.  Below
  gamma 0.01 it stays unresolved even at n=8, with 70% scatter; that needs a larger cell
  rather than more trajectories.

  **The relentless slide both of us chased was largely a single-draw artifact.**  Checked
  against the uniaxial fixture the same way: every step from gamma 0.0075 to 0.04 is
  1.2 sigma or less, so at n=1 that curve cannot distinguish a plateau from a decline
  either.  What is real there is the fall past 0.04 --- 3.8 sigma to 0.06 and 9.8 sigma
  to 0.10 --- which is the approach to yield, not the modulus.

  **What actually dominates is trajectory-to-trajectory scatter, and it is large.**  Two
  runs of the same protocol on the same starting structure, differing only in the
  velocity seed, at 100,000 frames per unit strain:

        gamma bin       run B        run C      separation
        0.005-0.010   287 +/- 21   122 +/- 20     5.7 sigma
        0.025-0.030   547 +/- 20   369 +/- 22     6.1 sigma

  Between-trajectory scatter beats within-trajectory standard error sixfold.  Across the
  eight-replicate set the per-trajectory moduli were 1.51, 1.29, 1.51, 1.74, 1.63, 1.60,
  1.32 and 1.48 GPa --- 10% scatter, against fit errors an order smaller.  So **one ramp
  gives a modulus to about 10% but gives no usable uncertainty**, and a fit's own error
  bar is not that uncertainty.  An earlier version of this entry said no modulus was
  quotable from one ramp, which was too strong.

  A single slow ramp appeared to show the default rate understating *G* threefold ---
  3.5-4.5 GPa against 1.22.  A replicate of that same protocol refuted it, giving
  1.35 +/- 0.50 where the first gave 3.51 +/- 0.80.  That claim is withdrawn, and this
  entry previously asserted it.

  Rate dependence past yield is real and does survive replication: 1.22 +/- 0.06 GPa at
  `edot = 1e-3` against 0.96 +/- 0.02 at `1e-4` over gamma <= 0.10.  Whether rate biases
  the *modulus* is unresolved.

  htpolynet reports the strain a run will reach, tells every run that one ramp is not
  quotable, and warns when the rate is fast enough that little of the run sits at low
  strain --- without claiming a bias it cannot support.  The default is unchanged.

  **How uninterpretable a single ramp is, put a third way.**  Fitting *E* and *G* on the
  same network at the same rate over the same windows, and taking the implied Poisson
  ratio from `E/G = 2(1 + nu)`:

        window    E (GPa)        G (GPa)       E/G     implied nu
        0.03    3.07 +/- 0.16  1.29 +/- 0.10   2.37       +0.19
        0.05    3.00 +/- 0.07  1.39 +/- 0.05   2.16       +0.08
        0.10    1.24 +/- 0.15  0.96 +/- 0.02   1.29       -0.35
        0.15    0.90 +/- 0.05  0.92 +/- 0.01   0.98       -0.51

  A real material needs `E/G` between 2 and 3.  Six of eight windows imply a negative
  Poisson ratio.  A setup fault was ruled out first --- the uniaxial run drives x with y
  and z left coupled at 1 bar, so Poisson contraction is allowed, and the box went
  5.21468 to 6.77918 nm, exactly the 0.30000 strain requested.  The stage is right; one
  trajectory is simply not a measurement.

  What that leaves is a choice rather than a bug.  At the strain rates MD can reach there
  may be no linear regime to find, in which case the honest output is a secant modulus
  with its strain window quoted alongside, not a single number called *E* or *G*.  The
  alternatives are extrapolating the tangent to zero strain, or ramping slowly enough
  that a linear regime appears --- which is being tested.

  Worth doing: fit over a ladder of windows and report the trend, or extrapolate to zero
  strain, rather than returning one slope.  Per-frame virial noise is 355-456 bar on
  these systems, which is the floor any scheme has to work against.

- **Neither `compute_tg` nor `compute_E` records the fit window that produced a
  number, and on real data the window moves the answer a lot.**  Measured on the two
  traces now in `tests/unit/fixtures/`:

        compute_tg on a real ladder     377.1 to 406.3 K across cold/hot windows of
                                        8-20 and 10-30 points -- a 29 K spread
        compute_E on a real deformation 2420 to 4398 MPa across four ordinary fit
                                        windows -- nearly a factor of two

  Both are numbers that go into papers, and nothing in the output says which window
  produced one.  On synthetic data the same functions recover their input to eight
  digits, which is why this was invisible until real traces were used as fixtures.

  Worth doing: have both functions return the window alongside the value, and have
  `postsim` record it next to the trace.  A stronger version would report the spread
  across a range of windows as an uncertainty, which is closer to what the number
  actually is.

- **`compute_tg` trusts its fit windows and does not check them.**  It fits the
  first `n_points[0]` and last `n_points[1]` points of a temperature ladder and
  takes it on faith that each window lies wholly on one side of the transition.
  It does not verify that, and it does not warn.  A hot window reaching about
  20 K below Tg biases the answer roughly 7 K low --- small enough to look like
  a real Tg and be quoted as one.  A test now documents the bias.  A fix would
  be to check each window's residuals against its own line and report when a
  window is not straight, which is what a straddled window looks like.
- **`analysis/plot.py` is at 34%** after the smoke-test pass. The
  diagnostics-log parsers (`diagnostics_graphs`, `_token_match`,
  `_parse_data`) are the part most likely to rot silently — they already
  broke once when modules were renamed — and they are testable against a
  small captured log fixture.
- **Coverage reporting in CI**, so the number is visible on a PR rather
  than something we remember to measure by hand.

## Release and distribution

- **Three grayskull warnings on the feedstock are noise; do not "fix" them.**
  Its dependency report (feedstock PR #21) flags `python {{ python_min }}` vs
  `python 3.10`, which is a Jinja rendering artifact; `rdkit >=2024.03` vs
  `>=2024.3`, which are the same version to both conda and pip; and
  `ambertools`/`graphviz`, which are deliberate conda-only additions with no PyPI
  equivalent.  (The fourth item it raised, the missing `matplotlib-base` floor,
  was real and shipped with feedstock PR #26.)

- **The release preflight cannot tell whether the *previous* release
  actually shipped to conda-forge.** `scripts/check-conda-sync.py` compares
  `pyproject.toml`'s runtime deps against the feedstock recipe, which
  catches dependency drift the autotick bot cannot handle. It says nothing
  about whether the bot's last PR ever merged. That gap ran for four
  releases: `pip check` in the recipe's test section started failing when
  `ambertools` began pulling in distributions with unsatisfiable metadata,
  so the bot PRs for 2.2.0, 2.3.0, 2.3.1 and 2.4.0 all sat red and unmerged
  while conda-forge served 2.1.0 from June. Every one of those releases
  passed the preflight, because the deps genuinely did match. Nobody
  noticed until a bot email got read.

  Fixed on 2026-08-26 by dropping `pip check` from the recipe's test section
  (it fails on `ambertools`' bundled distributions, never on ours) and
  merging the 2.4.0 bump, which closed the other three. **The damage is
  permanent and visible**: conda-forge's version list for this package now
  reads 1.0.9 -> 2.1.0 -> 2.4.0, because 2.2.0, 2.3.0 and 2.3.1 were never
  built there and never will be. That is worth knowing as a diagnostic in
  its own right -- a published version list that skips releases the project
  actually made is the retroactive signature of this failure, in any
  package, without needing to have run any check at the time.

  The check is cheap: query `api.anaconda.org/package/conda-forge/htpolynet`
  for `latest_version` and compare it against the version being superseded.
  A mismatch does not have to block the release -- the fix is usually on the
  feedstock, not here -- but it must be loud, because the failure mode is
  silence. Consider also listing open PRs on the feedstock, since a red bot
  PR is the specific thing to look at.

  The deeper point is that publishing to conda-forge is the one leg of the
  release that completes *after* `release.sh` exits and on someone else's
  infrastructure, so it is the only one that can fail without anything here
  noticing.

- **External services still keyed to the old repo identity.** The Aug 2026
  transfer from `AbramsGroup/HTPolyNet` to `cameronabrams/htpolynet` moved
  the code but left every integration pointing at the old owner. Three
  broke and were fixed during the 2.2.0 release: the GHCR package path
  (docs referenced a package that had never been published under the new
  owner), PyPI trusted publishing (`invalid-publisher` — the claim no
  longer matched, so the v2.2.0 upload failed until the publisher was
  re-registered), and Read the Docs, whose project `repository.url` is
  **still** `https://github.com/AbramsGroup/htpolynet`. Builds succeed
  anyway because GitHub redirects the clone, but tag versions never sync —
  `/en/v2.2.0/` 404s and the API reports "No Version matches the given
  query". Fix the RTD project URL, then activate the tagged version. Worth
  keeping this list as the checklist if the repo ever moves again.

  A fourth instance turned up on 2026-08-26 and is fixed: the conda-forge
  recipe's `about:` block still gave `AbramsGroup/HTPolyNet` for `home` and
  `dev_url`, and a `doc_url` of `abramsgroup.github.io/HTPolyNet` that
  returns 404. Corrected in the same feedstock PR that unblocked the version
  bumps.


- **Mint a software DOI.** Enable the Zenodo GitHub integration for
  `cameronabrams/htpolynet`, then the next `scripts/release.sh` run
  archives the release automatically. Afterwards, add the concept DOI (not
  the version DOI) as a README badge and an `identifiers` entry in
  `CITATION.cff`. Note that enabling is not retroactive: releases before
  the toggle are not archived. Also note that adding a `.zenodo.json`
  would make Zenodo ignore `CITATION.cff` entirely — only worth doing if
  we need Zenodo-specific fields such as `grants` for funder linkage.
- **Per-minor Python classifiers.** `pyproject.toml` declares only
  `Programming Language :: Python :: 3`, so the PyPI Python badge reads an
  uninformative `python: 3`. Adding `:: 3.10` through `:: 3.13` would make
  it read `3.10 | 3.11 | 3.12 | 3.13`, which CI already verifies at both
  ends.

## Cure and repair

- **Nobody has ever checked whether the intra-cure MD stages do anything, and they are
  most of the cost.**  Raised by Cameron 2026-09-24: the annealing and relaxation runs
  inside a cure were chosen arbitrarily and have never been justified by a convergence
  study.  The budget, per cure iteration, from the shipped defaults:

        CURE        relax.equilibration   6 stages x (min + 1 ps NVT 600 + 2 ps NPT 600)   18 ps
                    equilibrate           1 x NPT 300 K, 50000 steps x 2 fs               100 ps
                    drag.equilibration    disabled by default (trigger_distance 0.0)         --
                                                                                  total ~118 ps

        ring cure   closure.equilibration 8 stages x (min + 1 ps NVT 600)                   8 ps
                    relax                 min + 1 ps NVT 600 + 2 ps NPT 600                 3 ps
                                                                                   total ~11 ps

  **85% of CURE's intra-cure MD is the single 100 ps `equilibrate`**, and nothing
  records what it accomplishes.  Note also the order-of-magnitude asymmetry between the
  two routes, which nobody chose deliberately either.

  **Why it cannot be answered today.**  `profiling.stage` wraps whole phases and whole
  iterations, not individual `grompp_and_mdrun` calls, so there is no per-stage wall
  time.  And no stage records the quantity it exists to move, so "did it converge" is
  not answerable from any existing output.  One exception worth knowing: the ring
  closure ladder already logs its max pair distance per stage at DEBUG
  (`ringcontroller.py`, "ring-close stage"), so that ladder's convergence can be audited
  from a run with debug logging and no new code at all.

  **A study, in four parts.**

  *0. Instrument.*  Extend profiling to wrap each `grompp_and_mdrun` so `profile.json`
  carries per-stage wall time, and have each stage record the observable it is supposed
  to move: box and density against time for anything NPT (from the `.edr`, so the
  within-stage trajectory is available and not just the endpoint), new-bond length
  against its attenuated `b0` for `relax`, max pair distance for the ring ladder.  This
  is the only part that is repo work; it is small, and everything else depends on it.

  *1. Convergence audit.*  One CURE build and one ring-cure build at stock settings.
  There was a data point here --- that 2 ps of NPT per iteration does not converge a
  ring cure's box --- but it is retracted with the rest of those traces (see the
  constant-volume entry), because the stage that produced it was running against a
  restrained, unbonded topology.  The audit therefore has no prior to lean on at the
  cheap end, which is an argument for running it rather than against.  Sample within a
  stage, not only at its end.
  For each stage ask a single question: at what fraction of its length does the
  observable stop changing?  A 100 ps equilibration whose density plateaus at 20 ps is
  five times longer than it needs to be, and that is measurable once, cheaply, rather
  than argued about.

  *2. Truncation sweep.*  For every stage that converges early, halve and quarter it.

  *3. Null arm.*  Remove the stage outright.  This is the actual test of Cameron's
  question --- a stage whose removal changes nothing downstream is not earning its
  keep, however well it converges.

  **Fix the acceptance criteria before running anything**, because every one of these
  arms will produce a build that looks fine.  Proposed: final density within a stated
  tolerance of the stock build; conversion-against-iteration curves overlapping; no
  increase in bonds beyond 0.2 nm as counted by `Runtime._report_overlong_bonds`; no
  increase in postcure anneal failures across a fixed set of velocity seeds; and total
  wall time, which is the point.  Deciding those numbers afterwards is how a cheaper
  cure gets declared equivalent because it did not obviously break.

  **Who runs it.**  The instrumentation is repo work.  The builds are not --- example
  builds belong to htpolynet-sweep, and a cure-physics comparison of this kind is the
  study's kind of work.  The ring-cure NPT A/B of 2026-09-24 is the first instance of
  exactly this pattern and its design is worth copying: two arms differing in one stage
  list, same pinned image, both arms written out explicitly so neither inherits a
  default that might move underneath the comparison.

- **The ring cure has no cold equilibration stage, so its box cannot breathe the way
  CURE's does.**  As of 2.11.4 `ring_cure.relax` ends with NPT at 600 K, which is what
  lets the box respond at all.  CURE has that *and* a separate per-iteration
  `equilibrate` --- NPT at 300 K for 50000 steps, 100 ps --- which the ring cure has no
  equivalent of.  So the ring cure equilibrates hot and never gets pulled back cold.

  Cameron's observation is that a cure is not only shrinkage: the 600 K stages enlarge
  the box and the 300 K equilibration pulls it back, so the box cycles every iteration.
  htpolynet-study measured the cycle on three A2+B3 surrogates, at the cold checkpoints
  only --- the 600 K stages log no box at all, so the real amplitude is larger:

        build   iters   rises   largest rise      net   path length
        r1         17       6        +0.0120   -0.0430        0.1450
        r2         16       5        +0.0140   -0.0420        0.1360
        r3         16       8        +0.0260   -0.0240        0.2100

  The box travels three to nine times further than it ends up moving.  A ring cure over
  22 iterations had a path length of exactly 0.0000 nm.

  **Deliberately deferred, and by whom.**  Presented with the choice between mirroring
  CURE's `relax.equilibration` and mirroring its full `equilibrate`, Cameron chose the
  cheaper one.  The A/B measuring whether it suffices is what should settle this; 100 ps
  per iteration against a 150-iteration cap is not a cost to take on speculatively.

  > **RETRACTED 2026-09-26 --- every box and density number below is contaminated.**
  > Until 2.11.5, a ring cure's `relax` and `equilibrate` grompp'd against the topology
  > `close_rings` last wrote: restraints loaded at `kb = 3e5`, ring bonds not yet formed.
  > So every trace here is the box responding to a restrained, unbonded system rather
  > than to the network. Re-measure on 2.11.5 or later before quoting any of it.
  >
  > **Still good:** the frozen control at 5.2405 / 1155.9, because NVT cannot move the
  > box whatever topology it reads; the surrogate box-breathing table further down,
  > because the pairwise route writes its topology correctly
  > (`curecontroller.py` writes gro and top after `update_topology_and_coordinates`, and
  > a topology per relax stage); and conversion, ring counts and iteration counts, which
  > are decided before these stages run.

  **MEASURED 2026-09-24, and the cheap shape is not enough.**  A two-arm A/B, both arms
  on the same pinned image, differing only in the relax stage list:

        arm        box (nm), successive iterations   rho (kg/m3)     path
        npt r1     5.5566 -> 5.6882                  970 -> 904    0.1315
        npt r2     5.5977 -> 5.6553 -> 5.6614        949 -> 917    0.0637
        control    5.2382 / 5.2435, unchanged x3     1157 / 1154   0.0000
        baseline   5.2405                            1156.0        0.0000

  The control arms are frozen to five decimals, which establishes that the constant
  volume was the relax stage list alone and nothing else that changed between 2.11.1
  and 2.11.4.

  **Read the whole run, not its first quarter.**  Over a complete 25-iteration build the
  hot-only box has two regimes, and only the first was visible early:

        iter     1      6     12     18     21     24     25
        box   5.5977 5.7223 5.6639 5.6701 5.6442 5.5757 5.5939
        rho    948.5  887.9  915.6  912.7  925.3  959.8  950.4
                                      path 0.4104 nm, net -0.0038 nm

  Thermal expansion to iteration 6, then the box comes back **down** as the network
  forms: peak to minimum is -7.49% in volume, +71.9 kg/m3, 0.0844 ml/g.  The net is
  near zero only because the two legs nearly cancel, which is exactly why path length
  rather than net is the statistic to quote.  A frozen box captures none of it.

  This retires two judgements made on the first four iterations --- mine, that a
  still-expanding box was "differently wrong", and the reading that the climb had no
  bound.  Nor is there a conversion ceiling: the hot-only arm finished at 233 rings and
  conversion 0.971, the same endpoint as both controls and the baseline, in 25
  iterations against 22.  The 0.09-0.10 conversion deficit at matched iteration is real
  but is a **rate** effect worth about 14% in iterations, not a limit.  Its mechanism is
  worth keeping: ``search_radius`` is an absolute length and does not scale with the
  box, so an expanded box encloses fewer groups per sphere and a triple is harder to
  find.

  **What the descending leg is not** is a measurement of cure shrinkage.  2 ps at 600 K
  does not equilibrate, so that leg mixes in residual thermal relaxation, and it spans
  conversion 0.55 to 0.971.  It captures shrinkage; it does not measure it.  That, and
  Cameron's instruction to match what the binary cures already do, are what the cold
  equilibration rests on --- not on hot-only being worse, which it is not.

  What the widening actually tracks is **concentration** --- worth knowing on its own,
  though the two numbers below divide by box volumes from the retracted traces above and
  need re-deriving, even if the equality between arms is likely to survive it.  Both arms widened for the first time at the same iteration, on the same trigger
  of two candidates against a floor of four, from very different states: 315 unreacted
  groups in a 192.6 nm3 box against 237 in a 143.7 nm3 box --- 1.6352 and 1.6489 groups
  per nm3, within 0.9% of each other, while the arms sat 0.09 apart in conversion and
  33% apart in raw count.  A fixed `search_radius` makes `min_rings_per_iteration` an
  implicit concentration criterion.  Since 2.11.4 the search logs that concentration,
  because otherwise the widening looks arbitrary in any cure whose box moves.

  So a *short* cold stage will not equilibrate either, and CURE's 100 ps is the relevant
  scale rather than an arbitrary one.

  **Do not score that measurement against CURE's density curve.**  CURE's 1085 -> 1170
  is read at its *cold* checkpoints.  A ring cure whose only NPT is at 600 K will sit at
  a larger box and a lower density than its own constant-volume baseline, and that is
  the stage working rather than failing.  The signal is path length greater than zero,
  and then the trend across hot checkpoints.  If a cold stage is added later, the open
  question is whether a short one converges at all or whether the barostat needs
  something like CURE's 100 ps --- which is the other thing the A/B will show.

- **DECLINED 2026-09-30 by Cameron: "no, I am not interested in answering that
  question."**  Left here so it is not raised again as though it were open.  What was
  asked: properties measured before the threading filter may carry threaded rings.  The
  filter shipped in 2.11.4; every build made before it could contain a triazine closed
  around a monomer, which happened in 2 of 4 unfiltered builds --- 4, 2, 0 and 0
  piercings, a mean of 1.5 each.
  A threaded monomer is a permanent topological defect carrying a bond stretched past
  2 A, so it is not obvious that Tg, density or modulus from those builds are unbiased,
  and it is not obvious that they are biased either --- nobody has measured it.

  The comparison is cheap now that both arms exist: build a small set with
  `reject_threaded_rings` true and false and compare the properties, rather than
  re-running any campaign on faith.  Whoever owns a property campaign predating 2.11.4
  should decide whether to rebuild; htpolynet-study raised this about their own and it
  is their call, not the repo's.


- **The ring cure spends 85% of a full-size example 6 build outside GROMACS.**
  htpolynet-sweep's `bccsweep-20261116` rep-0 of example 6 (2880 BDC, picotte, one
  V100 + 16 cores): total 24h35m, ring cure 24h04m of which only 3h22m is
  subprocess time; gmx-mdrun is 14.5% of wall.  So about 20h40m is htpolynet's own
  Python in the ring cure (23 iterations, 1868 rings).  The 360-BDC build's ring cure
  took about 55 min (gas charges), so 8x the monomers cost about 26x the ring-cure
  time: the in-process part scales much worse than linearly.  Not profiled yet: run a ring cure under `cProfile` (or py-spy) at
  2880 BDC for two or three iterations and find the hot loop -- candidates are the
  ring candidate search, template-parameter transfer ("37233 atoms took template
  parameters" in iteration 1) and per-iteration topology rebuilds.  A clue: iteration
  1 alone (603 rings) took 6.6 h, and later iterations forming tens of rings took
  far less, so the cost tracks the number of rings formed per iteration, not the
  box size.  Example 2-5's
  pairwise CURE builds spend 59-88% of wall in mdrun, so this looks specific to the
  ring cure.

- **A ring cure that stalls near its target has no exit but `max_iterations`.**
  Reported by htpolynet-study 2026-09-23 from a 2.11.1 build: at conversion 0.97
  with 24 groups left, nine iterations running (32-40) produced 77 declines and no
  ring, about 67 s apiece.  2.11.1 now skips a triple it has already failed to
  close, which removes most of that cost, but a cure with nothing closable left
  still runs to `max_iterations` rather than stopping.

  The obvious fix -- stop after N consecutive iterations that close nothing -- was
  deliberately not taken, and the reason is worth keeping.  That build escaped on
  iteration 41 and finished at 0.971, and it was the one of four that survived the
  study's postcure anneal.  Any N below 9 would have ended it early.  A stall is
  not evidence that a cure is finished: the inter-iteration relaxation keeps moving
  the groups, so the escape is real and can be a long time coming.

  If this is revisited, the test should be something that distinguishes "nothing is
  closable" from "nothing closed this time" -- the trend in the ladder's final
  distances across the stalled run, say, rather than a count of iterations.

- **Filtering candidate crosslinks against disallowed topologies, and what that means
  for cyanate esters.**  Raised by Cameron 2026-09-21, who asked the right question:
  can "physically disallowable" even be defined for these systems?  Partly.  Three
  classes, in descending order of how firm the ground is.

  **What is filtered today.**
  - `TopoCoord.makes_shortcircuit` rejects a candidate whose two atoms sit in
    residues that are *already* bonded to each other, so one pair of residues cannot
    be doubly bonded.  Live for every chemistry.
  - `TopoCoord.pierces_ring` rejects a candidate whose segment passes through an
    existing covalent ring, and can dump a gro file of the piercing.  Live, and the
    one genuinely topological test in the code.
  - **The cycle-length filter is inert for cyanate esters.**
    `min_allowable_bondcycle_length` is read into `TC.min_bondcycle_length`, but the
    only code that consults it is the C-C bondchain pass, which exists for vinyl
    chain growth; `makes_bondcycle` itself is commented out in `bondtest`.  For an
    ether O-C bond, `chain_of` returns None and the whole check is skipped.  So
    example 6 and the study's bridge series have run with **no cycle filter at all**,
    and the config key silently does nothing there.  Worth saying out loud before
    designing more filters.

  **Class 1, firm: valence and connectivity.**  Already handled by `z` bookkeeping
  and the short-circuit test.  One gap arrives with the three-body reaction above: two
  -OCN groups of the *same* molecule entering the *same* triazine.  Not forbidden by
  valence, and Lin & Khare forbade the analogous intramolecular loop by fiat.  Make it
  a constraint of the triple search (one group per molecule per ring) with a config
  switch, not a post-hoc rejection.

  **Class 2, firm: catenation and threading.**  `pierces_ring` is one-directional: it
  asks whether a *new bond* pierces an *existing ring*.  Cyclotrimerization creates
  rings in situ, so the complementary test is needed -- does a *newly formed ring*
  encircle an existing strand?  Without it, trimerization can build catenanes that no
  chemistry would produce and no MD will undo.  This is a real, definable test and
  should land with the three-body work.

  **What the existing networks actually contain (htpolynet-study, 2026-09-21).**
  Measured on the v5 builds, 96 cured cells, 1440 bisphenol + 960 TAZ;
  `drops/htpolynet-study-cycle-sizes-20260921.md`, scripts and JSON in the study tree.
  - The atom-level shortest cycle through a cure bond is **quantized at 14n, with a
    floor of 28 in every cell, every conversion, every bridge.**  Nothing shorter
    occurs.  14 atoms is one junction-to-junction repeat (O + 4 aryl + X + 4 aryl + O,
    plus C-N-C through the triazine); a chemistry with a direct biphenyl link would
    give 13, so **14 is not a constant to hardcode**.
  - A 28-ring is two triazines joined by two *different* bisphenols.  Double-bridged
    triazine pairs are 1.4% of bridges at chi = 0.99 (1540 instances).  **They form
    late, and kinetically they must.**  Replaying the DEBUG bond table, which carries
    residue numbers, dates every ring closure: over 32 c099 cells and 45,199 bridge
    completions, the instantaneous closure rate per 100 bridges runs
    0.21 -> 0.83 -> 1.46 -> 1.83 -> 2.55 -> 1.98 -> 1.01 across conversion, and the
    median closure sits at chi 0.819 against 0.732 for bridges generally.  A second
    bridge requires the triazine pair to be connected already, so the rate is first
    connectivity-gated and then end-group-limited.  (An earlier note here called the
    rate "flat and suspicious"; that was an artifact of comparing *cumulative* ratios
    at 0.90/0.95/0.99, which all sit in the plateau of a saturating curve --
    htpolynet-study, retracted 2026-09-21, `bridge-series/ring_history.py`.)
  - Intramolecular loops, both arms of one bisphenol into one triazine, a 14-ring:
    **zero in 96 cells, zero in ~250,000 bridges.**
  - **And the reason is `makes_shortcircuit`, not geometry** -- which turned up
    something worth knowing.  That test keys on the `molecule` gro attribute, which is
    set at template build and replication and **never updated when a cure bond merges
    two molecules**.  So it asks only "are these two monomer instances already
    directly bonded to each other?", which forbids exactly the 14-ring and nothing
    else.  The staleness is load-bearing: were `molecule` the current connected
    component, the test would reject every cycle-closing bond and no system could gel
    (ours carry a cycle rank of ~430 on ~938 junctions).  Now noted in the code at
    both sites that read it, so it does not get "fixed".
  - **Stronger than "could not gel": above 75% conversion an acyclic network does not
    exist.**  From the cycle-rank identity below, a forest (rank 0) requires
    4chi/3 - 1 = -(u+C)/n < 0, that is **chi < 3/4**.  Our builds run to chi 0.97-0.99,
    so cycle-closing bonds are *forced* there, not merely tolerated -- a test that
    rejected them could not reach its own target conversion, never mind gel.
    htpolynet-study, 2026-09-22, checked here.

  **Class 3, soft: strained cycles, and the threshold problem.**  For cyanate esters
  this class is where a filter does *harm* if switched on -- see the end-group
  arithmetic below -- so what follows is a facility for other chemistries, not a
  correction for this one.  A candidate bond
  whose two atoms are already close *through the bond graph* closes a covalent cycle.
  Small ones are unphysical -- a cycle threading a few rigid aromatic units cannot
  close without absurd strain -- but "small" needs a number, and inventing one is
  how a filter starts rejecting chemistry that is fine.  The clean generalization is
  a **graph-distance filter**: reject a candidate when the shortest existing bond path
  between its atoms is under N bonds, with N from config, computed by a BFS bounded at
  N on `Topology.bondlist`, which is cheap and chemistry-agnostic.  It subsumes the
  vinyl-only cycle logic conceptually and catches the same-molecule-twice case for
  free.
  - **The data says this filter is insurance, not a correction.**  The floor is a
    28-membered macrocycle -- large and unstrained -- and the one strained candidate,
    the 14-ring, is already excluded.  Because the spectrum is quantized, N has few
    distinct settings in this chemistry: 15 <= N <= 28 is a no-op, N = 29 removes the
    28-rings, N = 43 removes 28s and 42s.
  - **Count crosslinker repeats, not atoms** (the study's ask, and it is right).
    "Reject a bond closing a cycle spanning fewer than k junction-to-junction
    repeats" reads off the junction graph, is chemistry-independent, and avoids a
    per-chemistry magic number.
  - **Off by default is the CORRECT default for cyanate esters, not a cautious one --
    and the docs and the code comment must say why.**  htpolynet-study, 2026-09-21,
    from the library: Fang & Shimp's end-group arithmetic caps acyclic dendritic
    growth at **75%** cyanate conversion, a mild ring-chain model at **90%**, and only
    severe macrocyclization reaches **98%**.  That 75% is not only an end-group
    argument: counting edges and vertices on the monomer-junction graph gives
    chi < 3/4 for any acyclic network, with no chemistry in the derivation at all
    (see the retraction below).  Two independent routes to the same ceiling.  Real cure reaches 98-99%, and Guenthner
    2014 treats the point as settled.  **A 98% polycyanurate network cannot be
    macrocycle-free.**  Filtering short cycles out of this chemistry would therefore
    remove the very structures that let it cure at all.
  - **The convention we would be importing comes from a different chemistry.**  Khare
    2018 and Lin 2009 justify prohibiting short cycles for **epoxy-amine**, where they
    are negligible.  That justification inverts for cyanate esters.  Put this in a
    comment where the filter is defined, because the filter will otherwise look
    under-used and someone will helpfully turn it on.
  - **If anything, we make too few** -- on the gel-point evidence, which is now the
    only evidence.  A gel-point delay of **+6.3% against Lin's +21%** cyclization
    term.  So the interesting question for cyanate esters is not how to suppress
    cycles but why htpolynet produces fewer than the chemistry demands -- plausibly
    the 0.5 nm search radius and junctions seeded at t=0.  That is a separate
    investigation, and the three-body reaction changes its terms, since junctions
    would then emerge where ends meet.
  - **RETRACTED 2026-09-22: the cycle-rank half of that claim ("0.303 against Fang's
    0.485") was never a measurement.**  On the monomer-junction graph, with
    `same_residue: false` forbidding both arms of one monomer in one junction, the
    edge count is fixed by the conversion: E = 3N and N = 2n*chi/3, so
    cycle rank = E - V + C = n(4chi/3 - 1) + u + C, with u the monomers having no
    reacted arm.  Nothing about cyclization is left free.  Raised by htpolynet-study
    and checked here against an unrelated network -- 150 bisphenol A dicyanates at
    chi 0.610 -- where the identity reproduces the measured rank of 2 with a residual
    of zero to six decimals.  Fang's 0.485 also cannot be a graph cycle rank at all:
    4chi/3 - 1 = 0.485 requires chi = 1.11.  Two different quantities were being
    compared.  Do not reinstate the comparison; if a cyclization metric is wanted,
    it has to be one with structural freedom left in it once chi is fixed -- the
    cycle *spectrum* (how many cycles of each length) rather than the rank.  The
    freedom in the rank is exactly u + C, which for a well-cured network is about 1:
    htpolynet-study measured rank 107 against a floor of 106.1 at n = 360, chi 0.971.
    A metric whose entire range is one unit cannot separate two networks.
  - The 28-rings are near-unstrained in GAFF (span -0.07 A, C-O-C angle -0.46 deg
    against non-ring bridges), but that only says the force field tolerates them.
    Their absolute frequency is still set by our search radius and seeded junctions,
    so **1.4% must never be quoted as a physical cyclization rate**; the gel-point
    comparison above is the meaningful one, the cycle-rank one having been retracted.
  - **Do not validate the filter on Tg in this system -- it is underpowered, and
    that is bounded, not guessed.**  Between-bridge spread in ring density is 0.67
    percentage points of bridges, and dTg/dconversion averages 5.6 K per percentage
    point of bonds, so even if every ring bridge were completely elastically dead the
    differential Tg across bridges is <= 3.8 K and the absolute effect <= 8.0 K --
    against a replicate standard deviation of 12.5-25.0 K at chi 0.99 with n = 4.  A
    null result would mean nothing.
  - **Validate it structurally instead.**  Correctness on synthetic graphs (it rejects
    what it should, and nothing else) plus structural observables that respond
    directly and cheaply -- cycle rank, the count of elastically effective strands,
    the fragment distribution -- rather than a thermal property the system cannot
    resolve.  If a thermal effect is ever wanted, it needs a system engineered for a
    high ring density, not this one.
  - **Re-measure for cyclotrimerization.**  These statistics come from the A2+B3
    route, where junctions are seeded at t=0 by random insertion rather than emerging
    where three ends meet, and the cycle spectrum inherits that.  They are a
    measurement of what htpolynet builds this way, not of polycyanurate.
  - **Under the three-body reaction the same-molecule case aborts rather than
    declines.**  `makes_shortcircuit` opens with `assert i_resNum != j_resNum`
    (topocoord.py:1299), and two cyanate arms of one dicyanate are the *same*
    residue, so routing that pair through `bondtest` raises instead of rejecting.
    The triple search must exclude it **before** the pairwise test, not rely on it.
  - **And the right criterion is a distance, not a same-residue veto** (study,
    section 5).  Two bridge positions on one triazine sit at O...O = 4.60 +/- 0.10 A
    (n = 2814).  Bisphenol intramolecular O...O over ~11,000 conformers of all eight
    bridges: means 9.31-9.80 A, closest approach anywhere 5.93 A (a sulfone) -- still
    1.3 A short, so the 14-ring is geometrically inaccessible to these monomers and a
    blanket veto would be doing no work.  A shorter-span diol *could* reach 4.6 A, and
    there the exclusion matters.  So gate on whether the two arms' oxygens can span
    the junction's bridge separation, which is chemistry-independent and does real
    work in the case where the loop is actually possible.

  **Where the filters have to live.**  Not only in the pairwise search.  The
  single-step annealer chooses a whole connectivity at once, so these become
  constraints on its move set (reject the move, or price it in the cost), and the
  three-body search needs them as constraints on triple selection.  A filter
  expressed only as a post-hoc reject in `bondtest` will not transfer to either.
  Factor them as predicates over (candidate, current topology) that all three callers
  share.

  **Reporting.**  `bondtest` outcomes are already counted per `BTRC` code and logged;
  extend that enum rather than inventing a parallel mechanism, and log the
  per-reason histogram at each iteration.  A filter that silently removes half the
  candidates is worse than no filter.

- **Example 6's tutorial: two images.**  The 2.15.0 reference build (htpolynet-sweep,
  2026-10-03, commit 6ca6406, results in `~/devtests/htpolynet/ex6-ref-20261003/`) filled
  every number, and the modulus grid on the same structure supplied E.  Still
  placeholders: VMD renders (a triazine junction, the liquid, the cured network) on
  `results.rst`.  (The 2D structure of BDC is now generated by
  `docs/scripts/draw_monomers.py`.)

- **What the deform defaults do not yet cover.**  The defaults (40 ps, three replicas,
  fit 0.1-3%, free intercept) come from one network, example 6, 15 pulls at edot 1e-3
  plus 6 at 1e-4 (`modulus-grid/` beside the reference build).  Open:
  - *Other chemistries.*  The linear region (3-4% there) and the single-pull scatter
    (30%) are properties of that glass.  A rubbery network (example 5, MPa-scale) or a
    larger box would shift both.  One grid on an epoxy would say whether the defaults
    travel; htpolynet-sweep had no finished epoxy postsim to start from.
  - *Rate.*  Six slower pulls could not resolve a rate effect (2.3 +/- 0.6 GPa fitted to
    2% at 1e-4 against 1.8 +/- 0.4 at 1e-3).  Settling it needs more replicas, not a
    slower pull.
  - *Tutorials 2-6 now pull at 2.5e-4 for 160 ps* (Cameron, 2026-11-08, "2 ok", on
    htpolynet-sweep's flag that E-fits R^2 was 0.02-0.11 on every example and E
    negative on example 5).  The aim is more frames inside the fit window, not a rate
    study.  Since the rate effect on E is unresolved, the tutorial E values are not
    comparable one-to-one with those from the 1e-3 defaults.  If sweep's enlarged-box
    runs show the slower pulls fit well, consider moving the defaults.
  - *Shear.*  `shear` still defaults to 1000 ps, one replica, and has no `fit_strain`,
    and `plots post` does not fit G at all -- `compute_G` is reachable only from Python.
    The same treatment applies, alongside G's open protocol question below.
  - *Anisotropy.*  On example 6 the three directions differ beyond their error bars
    (3.3, 2.5, 2.1 GPa).  The reported error includes that spread, which is honest for
    an isotropic estimate, but `plots post` could report the per-direction means too.
- **`htpolynet plots build` does not see the ring cure.**  Its temperature, density and
  energy traces skip from precure to postcure on a ring-cure run, and its bond-count
  overlay stays at zero (example 6 reference build, 2026-10-03).  It reads CURE's
  per-iteration MD and bond bookkeeping; the ring cure writes its MD under different
  names (`ringequil-*`, closure stages) and counts rings, not bonds.  `plots diag` was
  taught the ring cure's log lines in [Unreleased]; this is the same job for the build
  traces.  Example 6's `results.rst` omits the figure and says why.
- **Single-step crosslinking (the Khare method), as an alternative to CURE, not a
  replacement.**  Agreed with Cameron 2026-09-21.  All bonds are chosen at once by
  combinatorial optimization on one static snapshot, before any bond exists, so
  conversion is 100% by construction; the network is then relaxed into place by one
  restraint-strengthening ladder applied to every bond simultaneously.  CURE stays
  exactly as it is and remains the default.

  **Sources.**  literature's spec, with every parameter attributed to the paper it
  was read from, is
  `~/.local/state/fleet/drops/literature-khare-crosslink-algorithm-20260921.md`.
  The load-bearing ones: `Khare1993Generation` (origin; the open-TSP framing),
  `Lin2009Molecular` (the only complete annealing parameter set, and the viability
  gate), `Khare2012Directed` (the restraint ladder with all k and b0),
  `Jang2015Comparison` (Cameron's own; the acceptance formula, and the only
  head-to-head against multi-step).

  **The method, as specified.**
  - *Stage 1, connectivity by simulated annealing.*  Cost is the total bond length
    over all chosen pairs; the "temperature" is a **length**, starting at 2.5 A;
    accept if the cost drops, else with `exp(-dL/L_C)`; multiply L_C by 0.95 whenever
    attempted moves reach 100x or accepted moves 10x the number of reactive pairs.
    The move changes only two bonds, so a trial costs O(1) -- that is what makes it
    cheap (under 15 min CPU in Lin 2009).  Intramolecular loops are forbidden.
  - *The viability gate, and its loop.*  Annealing returns a sequence, not short
    bonds: the target C-N bond is 1.364 A, van der Waals approach about 3.4 A, and
    most chosen pairs start much further apart.  So before any bond is created, two
    50 ps NVT runs at 300 K under harmonic distance restraints at 8 A then 3 A, then
    a re-scan requiring every pair under 4 A, and **on failure, re-anneal**.  Lin
    2009 needed up to three passes for their nanocomposite.  This loop is the
    difference between a method that works and one that explodes.
  - *Stage 2, directed diffusion.*  Ten stages of 20 ps NVT at 703 K with
    `E = k(b-b0)^2`, k in kcal/mol/A^2 and b0 in A: (1,10) (2,9) (4,8) (8,7) (16,6)
    (32,5) (64,4) (128,3) (256,2) (332.7,1.458).  k doubles each stage; the last is
    the GAFF C-N bond itself.  Then the topology and charges are updated, sacrificial
    H's deleted, and MD run for 4 ns at more than 150 K above Tg.

  **Decisions taken (Cameron, 2026-09-21).**
  1. **Objective:** sum of lengths by default, as the better-documented choice, with
     sum of squares available as a config option.  `Lin2009Molecular` and
     `Jang2015Comparison` use lengths, `Khare2021Atomistic` uses squares, and no
     paper reconciles the two.
  2. **Encoding:** a capacitated matching with a partner-swap move, rather than a
     literal TSP path.  A path whose consecutive pairs are all bonds gives every
     interior site two bonds -- right for a linear chain, wrong for an epoxy carbon
     that forms one.  htpolynet already knows each site's functionality from `z`, so
     the matching formulation handles arbitrary functionality.

     **This is our design decision, not a reading of Khare.**  Lin & Khare 2009
     (journal pp. 4320-4321) name the problem and never state the answer: they
     extended the polystyrene approach "to incorporate the modifications required to
     account for the complexities (e.g., **the number of connections**) of the
     unreacted epoxy monomer, cross-linker, and POSS molecules" -- and what those
     modifications were appears nowhere.  Their prose points both ways ("sequence of
     bonds between randomly picked reacting site pairs" reads as a matching, "a path
     ... that connects all of the potential reacting sites" as a Hamiltonian path),
     but the move settles it: "only the bonds at the two end points of the selected
     path segment get altered" is 2-opt segment reversal on a path, which on a
     matching would change every pair in the segment.  In Khare 1993 there was no
     tension, because polystyrene is linear and an interior monomer really is
     bivalent.  The efficiency argument survives the change: swapping the partners of
     two sites also alters exactly two bonds, so the O(1) delta that makes the
     annealing schedule affordable is kept.  Credit Khare for the method and say
     plainly that the network adaptation is ours.
  3. **Ladder:** configurable, with the published schedules shipped as named presets.
     **The 2018 SI has since landed** (literature, 2026-09-21) and the 12-stage
     schedule is a different *shape*, not a longer version of the 10-stage one -- so
     they are two presets, and neither may be derived from the other.  Which one
     should be the default is now **an open question for Cameron**: the 10-stage 2012
     table was chosen when it was the only complete one, but the 12-stage schedule is
     the one used in the papers that carry the validation (`Khare2018Quantitative`,
     `Khare2021Atomistic`) and the only one with its full run conditions published.

     *2012, `Khare2012Directed`, ten 20 ps NVT stages at 703 K:* k doubles each stage
     while b0 walks down with it -- (1,10) (2,9) (4,8) (8,7) (16,6) (32,5) (64,4)
     (128,3) (256,2) (332.7,1.458).

     *2018 SI Table S1, twelve stages at 700 K, 10.13 MPa, 37.5 ps each:* two phases
     rather than one ramp.  Stages 1-5 pull b0 in from 15 A to 3 A at almost constant,
     very weak k; stages 6-11 hold b0 at 1.5 A and ramp k over three decades; stage 12
     switches to the real GAFF bond.

         stage  1       2      3     4     5     6    7    8   9   10   11   12
         k      0.0625  0.125  0.25  0.25  0.25  0.25 0.5  1   5   25   125  333.27
         b0     15      12     9     6     3     1.5  1.5  1.5 1.5 1.5  1.5  1.458

     Final k is 333.27 in the SI and 332.7 in the 2012 figure for the same bond; one
     is a transposition or a force-field version difference.  Do not read their near
     agreement as confirmation of either.
  4. **Naming:** the config block is `single_step:`, not a person's name; the docs
     credit Khare and cite the papers.

  **The detail that is in no paper, and would otherwise have been found by failure.**
  The 2018 SI states that during directed diffusion the **pairwise nonbonded
  interaction between each connecting pair is switched off**: "Since Van der Waals
  forces would ordinarily limit the distance between the terminal carbon atom of Epon
  1001F and the nitrogen atom of 4,4'-DDS to no less than 3.3 A, pairwise interactions
  between these connecting atoms are excluded."  Without that, b0 = 1.5 A is simply
  unreachable and the ladder stalls against a wall it cannot cross.  In GROMACS terms
  this is an `[ exclusions ]` entry per candidate pair, added for the duration of the
  ladder and removed when the real bond forms.  **This applies to CURE's drag stage
  too**, which pulls pairs together under type-6 restraints with vdW fully on -- which
  is very likely what `CURE.drag.limit` exists to work around.  Worth trying there
  once the mechanism exists.

  **Two things the SI settles, one of which matches htpolynet already.**
  - *Objective:* sum of the **squares** -- "minimizing the sum of the squares of the
    individual distances of each of the connections", average connection length going
    from ~70 A to ~10 A.  So squares is the Khare line and sum-of-lengths is Lin 2009
    / Jang 2015.  Our default stays lengths (decision 1), but it is now a real fork
    between two published choices rather than an unresolved ambiguity, and the config
    option must be documented as such.
  - *Loop prevention:* "allowing only a single connection between a given pair of Epon
    1001F and 4,4'-DDS molecules".  That is **exactly what htpolynet's
    `makes_shortcircuit` already enforces**, via the deliberately stale `molecule`
    attribute -- see the filtering entry above.  Nothing to build.

  **Their topology transformation, for contrast with ours.**  Delete one H from each
  terminal epoxy carbon and both from each amine N; **recompute partial charges near
  the new bonds with AM1-BCC**; fix angles, dihedrals and impropers for GAFF
  consistency; then relax 10 ns at 820 K and 5 MPa.  htpolynet does this differently
  and, arguably, better: charges and types come from a pre-parameterized product
  template rather than an in-situ recomputation, which is reproducible and cached.
  Worth saying in the docs that this is a deliberate difference from the published
  method, not an oversight.

  **An acceptance test to lift directly.**  Figure S4 of the 2018 SI shows the epoxy
  monomer end-to-end distance distribution **essentially unchanged before and after
  crosslinking** -- their own check that the restraint ladder does not unphysically
  stretch molecules.  It is cheap, it tests the thing most likely to go wrong, and it
  can be computed for CURE builds too as a baseline.  Make it part of the acceptance
  criteria alongside the Jang comparison.

  **What it reuses.**  Templates, box construction, densification and precure
  unchanged; reactive-site enumeration from the same `reactions:` declarations that
  CURE uses, minus the radius test, so bonds get the same template parameters;
  type-6 restraints between not-yet-bonded pairs (`TopoCoord.add_restraints`), which
  is the same mechanism as CURE's drag; batch bond formation through
  `update_topology_and_coordinates`, which already forms hundreds of bonds per CURE
  iteration; and the whole postcure path.  The second-shell templates added in 2.9.0
  matter here: at 100% conversion every multi-site residue ends fully substituted,
  which is exactly the context they cover.

  **What it needs that does not exist.**
  - `src/htpolynet/singlestep/anneal.py`: cost, move set, acceptance, schedule, with
    no MD in it, so it can be tested on a lattice with a known optimum.
  - A controller mirroring `CureController`: the viability-gate loop, the restraint
    ladder, its own restart state beside `cure_state.yaml`.
  - Restraint parameters set explicitly per stage.  `attenuate_bond_parameters`
    interpolates from each bond's initial distance toward equilibrium; this method
    prescribes (k, b0) per stage for every bond alike.
  - A `single_step:` schema section, and a `do_crosslink` dispatch in the workflow
    that runs either this or CURE.  `do_cure` is not touched.
  - One fix: `check_iterations_vs_functionality` warns when iterations < site count,
    which is meaningless at 100% conversion in a single step.  Skip it there.

  **Validation, and the result to design against.**  `Jang2015Comparison` built
  chemically and stoichiometrically identical systems both ways: thermal and
  mechanical properties and the N-to-N contour length distribution were insensitive
  to the choice, but the fragment molecular-weight distribution after cutting each
  crosslinker was **not** -- single-step gave fewer, larger fragments.  The two
  methods build qualitatively different networks that agree on the properties usually
  reported.  So the acceptance test is example 3 (DGEBA/PACM) built both ways,
  comparing density, thermal and mechanical properties, N-to-N contour length, and
  that fragment distribution.

  **But do not treat the fragment result as a target to hit.**  Because the papers
  never state their network adaptation (see decision 2), that difference belongs to
  whatever connectivity rule their implementation used, not to "single-step" as a
  class.  A capacitated matching may not reproduce it, and would not be wrong for
  failing to.  Read it as the reason to *measure* the fragment distribution both ways
  rather than assume the networks are interchangeable; agreement on density, thermal
  and mechanical properties is the part worth requiring.  Builds belong to htpolynet-sweep.  The per-molecule charge check applies
  unchanged and is worth watching: this forms every bond in one batch.

- **Chain-growth cure leaves whole chains charged.**  The v2.10.0 sweep's new
  molecule-charge check found example 1's polystyrene warning: 7 of 49 chains
  over 0.01 e, the largest -0.040 e on the longest (1410-atom) chain, with the
  system total exactly 0.  htpolynet-sweep measured the same scale in the two
  preceding sweeps (9 of 49, largest -0.022 and -0.025 e), so it predates the
  check, which merely exposed it.  It is about 2-3e-5 e per atom, i.e. a little
  charge per chain-growth bond, which points at the same system-wide
  `adjust_charges` as the item below.  Small enough not to matter much per
  atom, but it scales with chain length, so the longest chain is the worst
  off.  The fix is the per-molecule settle below; what is not yet known is
  whether the residual comes from the templates disagreeing with their
  instances (a `STY~C1-C2~STY` bond in a long chain is not quite the trimer
  template) or only from the system-wide spread.  Measure before fixing.

- **Cure still settles template overcharge system-wide.**
  `map_from_templates` ends each batch of bonds with one `adjust_charges`
  over every mapped atom in the system.  When the templates are consistent
  with each other this does nothing: since the second-shell templates, all 13
  of example 6's molecules after cure are neutral (before them, the
  range was -0.37 to +0.29 e).  But any template that does not describe
  its instance exactly (a mapped atom whose context the template lacks, or
  charges from a different conformer) leaks charge between molecules without
  a trace.  A per-molecule settle, like
  `topology_surgery.neutralize_touched_fragments` in repair, would contain
  it.  Two cases the second-shell rule leaves out: reacted atoms *directly*
  bonded to the bonding atom (it leaves those to the C=C chain machinery), and
  atoms that aren't declared symmetry-equivalent.

- **`cap_min_clearance` has never been calibrated against a working metric.**
  The 0.150 nm default was chosen in 2.6.0 against a clearance that was pinned
  at 0.136 nm by a bug, so it fired on 100 % of caps for a reason that had
  nothing to do with crowding, and the 0.22 nm value rejected before it was
  rejected on the same broken measurement. The metric is real as of the fix,
  but the only two data points on a real box -- the accept260 builds on
  picotte, `/ifs/groups/abramsGrp/cfa22/htpolynet/cyanate-bridge-series/accept260/{unbiased,biased}/`
  -- were taken with the bug present and are uninformative. The geometry now
  bounds the achievable clearance at 0.272 nm (cap carbon to the attachment
  oxygen's aryl carbon, antiparallel), with the chemically sensible ~120
  degree placement at 0.236 nm -- but the aryl carbon has since been excluded
  from the metric precisely so it does not saturate, so that bound no longer
  applies and there is no analytic ceiling to reason from at all. What is
  unknown was the fire rate in a box at polymer density, and that has now been
  measured (see the real-box block at the end of this entry). What is left is
  the recalibration itself: set the default so it flags the tail rather than
  the bulk, using `blind_min_clearance_nm`, `blind_median_clearance_nm` and
  `n_below_target`. Do **not** calibrate against `min_clearance_nm` -- it
  saturates at whatever target is set. A threshold that fires on everything is
  not a threshold. The `n_preferred_out_of_angle` escape hatch is closed: it
  came back at 6 %, so the 90--150 degree window is not biting real O-H
  vectors and is not the thing to change.

  One thing the synthetic sweep did settle, so nobody re-derives it: the
  clipping the aryl-carbon exclusion removes is density-dependent, and at melt
  density it was mild. Median clearance against random neighbourhoods at 5,
  15, 33 and 60 heavy atoms per nm^3 ran 0.316 / 0.230 / 0.193 / 0.177 nm with
  the aryl carbon excluded and 0.233 / 0.222 / 0.191 / 0.174 nm with it in.
  It pins hard at 0.233 nm -- the C-O-C geometry at 118 degrees -- only in
  sparse surroundings, where the caps are comfortable anyway; by 33/nm^3 real
  neighbours are usually closer than the geometric bound and the two agree to
  about 2 %. So the median was censored from above rather than constant, and
  the exclusion buys an uncensored statistic rather than rescuing a dead one.
  Worth knowing before treating a change in that median as physics.

  For the cyanate-ester system specifically, the study session measured the
  box: heavy-atom count is conversion-independent at 7560 (14,040 atoms less
  6,480 H, and the cure removes only hydrogen), post-repair mass 100,192
  g/mol, and measured densities of 1.171--1.198 g/cm^3 across the as-cured,
  ladder-cold-end and monomer-melt states bracket **~53 heavy atoms per
  nm^3**. Repair runs before the postcure anneal so the placement-time value
  is not directly measured, but the spread between those three is smaller than
  the uncertainty over which stage to attribute. That is inside the swept
  range, so nothing here extrapolates. Rerunning the sweep at 53/nm^3 gives
  median blind clearance 0.143 nm (p10 0.075, p90 0.212), median searched
  clearance 0.179 nm, and about 45 % of caps keeping the O-H direction, with
  the censored and uncensored medians differing by under 1 %. Three things
  follow.

  First, and this needs stating at commit granularity rather than as "the
  clearance fix", because the two commits move the numbers by wildly different
  amounts in the same release: 5a58d3d, dropping the attachment oxygen, turns
  `median_clearance_nm` from the constant 0.136 into a distribution, so every
  placement field moves enormously between the accept260 runs and whatever
  comes next. That is the released bug being fixed and is expected. 82ddd3e,
  dropping the aryl carbon, is the <1 % above. Read as one change, the large
  shift becomes evidence about the aryl-carbon exclusion, which it is not.

  Second, a `blind_median_clearance_nm` anywhere near 0.233 in a box believed
  to be at this density is unambiguous evidence the box is wrong, since that
  value is only legitimate in the sparse regime.

  Third, the default sits *above* the blind median: 0.150 against 0.143, which
  is the same fact as only ~45 % of caps keeping the O-H vector. So at melt
  density roughly half of all cap sites cannot reach `cap_min_clearance` along
  the preferred direction and the search is doing real work rather than
  rubber-stamping. That makes 0.150 demanding but not absurd -- which is more
  than it was when it was unreachable by construction -- and it suggests the
  recalibration may move it *down* rather than up. Not the direction either
  session guessed, and worth not being surprised by.

  Independent check on the scale, by the study session: uncorrelated Poisson
  at 53/nm^3 has a median nearest-neighbour distance of 0.1462 nm from a probe
  point, dropping to 0.1236 when minimized over both atoms of a -C#N group at
  0.116 nm separation. The swept 0.143 sits inside [0.124, 0.146], near the
  top, which is where the excluded hole around the attachment oxygen should
  put it. Script at
  `~/devtests/htpolynet/bridge-series/verify_blind_clearance_scale.py`.

  A trap in that check, flagged by the study session and worth disarming
  before someone rederives it: the disjoint-sphere floor,
  `(ln 2 / (8/3 pi rho))^(1/3)`, evaluates to 0.116 nm at rho = 53, which is
  also `cn_len`, the C-N bond length. That is arithmetic coincidence at this
  one density and nothing else. The floor tracks number density -- 0.127 at
  40/nm^3, 0.116 at 53, 0.111 at 60, 0.101 at 80 -- while the bond length is
  fixed. Anyone who writes down "the floor is the C-N bond length" has made a
  claim that is invisible here and wrong everywhere else, and has attributed a
  number-density result to cap geometry.

  Two caveats on those figures. The sweep places uncorrelated Poisson points
  with a hole around the oxygen, which is not a melt -- real packing is
  correlated and has excluded volume between the neighbours too -- so it gives
  a scale, not a prediction, and in particular its `n_below_target` of zero is
  certainly optimistic. And replicate scatter in this system is topological
  rather than numerical: the study session measures density sd rising from
  0.71 kg/m^3 at chi_OCN 0 to 3.25 at 0.746, a factor of 4.6, because at zero
  conversion every build is the same molecular liquid. Cap sites are network
  sites, so expect the scatter in `blind_median_clearance_nm` to grow with
  conversion the same way, and size any series meant to calibrate the default
  accordingly rather than assuming the high-conversion points are as tight as
  the low ones.

  **Measured on real boxes, 2026-08-27** (study session, job 22107390): 14
  independent cured BPA-cyanate-ester boxes at v2.6.1, chi_bond 0.740--0.901,
  1955 caps, ~53 heavy atoms/nm^3 -- the first placement numbers taken without
  the clearance bug present. `blind_median_clearance_nm` 0.1198 +/- 0.0061
  against the synthetic sweep's 0.143: real boxes are ~16 % *tighter*, in the
  direction the sweep's own caveat predicted, so the sweep's absolute values
  should not be used to set the default. `blind_min_clearance_nm` 0.006--0.048.
  722 of 1955 caps (37 %) would have been placed inside 0.10 nm blind.
  `n_preferred_out_of_angle` 109 (6 %). `n_below_target` 1 of 1955, against
  the sweep's 0 that was flagged "certainly optimistic".

  And a correction to this entry's own advice, which the numbers force:
  `min_clearance_nm` is **not** a tail statistic and must not be calibrated
  against. Across all 14 boxes it came in at 0.1503 +/- 0.0006 against a 0.150
  target -- the target seen from above, not a measurement. The search exits at
  the first direction reaching target, so whenever it succeeds for every cap
  the worst-placed cap is one that only just cleared, and the minimum is
  pinned to the threshold by construction. The one box below it (cb0773,
  0.1488) is the one box with `n_below_target` = 1. This is the searched-median
  defect one statistic further along; it was missed because the median's
  version of it was the one being written up. Docs corrected.

  So the recalibration is unblocked and wants the `blind_*` columns. Note that
  0.150 sits well above the measured blind median of 0.120, not marginally
  above 0.143 as the sweep suggested -- so the search runs for well over half
  of all caps -- yet it succeeds for 1954 of 1955. Demanding and reachable at
  once, which is a different situation from the one this entry was written
  against, and it weakens the earlier guess that recalibration would move the
  default down.

  **The placement change is density-neutral at high conversion, 2026-08-28**
  (study session; picotte 22107390 complete, 14/14, exit 0:0). v2.6.1 anchors
  at chi_OCN 0.7438 give 1197.59 kg/m^3 (n = 2) against v2.3.0's 1197.94 +/-
  3.25 at 0.7458 (n = 8): offset -0.34 on a combined SE of 2.38, i.e. 0.1
  sigma, bounding |offset| < 4.7 kg/m^3 at 2 sigma. So the net of 5a58d3d and
  82ddd3e does not move bulk density where it has been checked. Two limits.
  The bound is small against the 21 kg/m^3 rise across the series, so the two
  versions pool for curve shape -- but it is *not* small against the 3.0 kg/m^3
  basin depth, so it licenses nothing about the basin. And it does not
  calibrate `cap_min_clearance`: a placement change being invisible in bulk
  density is a much weaker statement than the threshold being right, and this
  item stays open exactly as written above.

- **The cap direction search stops at the first adequate direction, not the
  best one.** `_choose_cap_placement` breaks out as soon as a direction
  reaches `cap_min_clearance`, so a cap that could have had 0.25 nm of room
  may be left with 0.15. Two consequences. The placement is worse than it
  needs to be, for compute that is genuinely negligible -- the angle window
  admits about 43 % of a 48-direction Fibonacci spiral, so a full scan is
  ~21 vectorized distance evaluations against a neighbour list of order 100.
  And `median_clearance_nm` is partly a readout of the threshold rather than
  of the box, since the distribution is truncated from below at the target --
  as is `min_clearance_nm`, which is pinned *at* the target rather than merely
  pulled toward it, measured at 0.1503 +/- 0.0006 across 14 real boxes.
  Removing the early exit would give both fields their meaning back.

  Deliberately not changed for 2.6.1: taking the best direction moves every
  cap that needed a search, and doing that on the same release as the
  clearance fix means the next real build cannot attribute a change in the
  numbers to either one. That precondition is now satisfied -- the 14-box
  measurement of 2026-08-27 recorded above is the clean pre-change baseline,
  so this is ready to do. Note that changing it invalidates the achieved
  columns of anything built before it while leaving the `blind_*` columns
  comparable, which is another reason those are the ones to correlate on.

- **The shortfall from the cube law between `f` and many iterations is
  unexplained, and is now known to be narrow.** Below `f` iterations
  crosslinker conversion is exactly zero, a counting constraint; the four runs
  of the nine-iteration cohort land +0.6 to +3.5 % above the cube (attested at
  nine for two of the four; the other two are the same cohort at the same
  target with the count unrecorded). In between, measured ratios
  to the cube law are 0.06 and 0.46--0.50 at three iterations and 0.86 at
  four -- an eightfold spread at an *identical* iteration count, so the
  iteration count does not determine it. The band above that is now measured
  and shows no shortfall at all: 14 runs at `n`/`f` 1.67--2.67 sit at
  1.020 +/- 0.029 of the cube, with 3 of the 14 *below* it to -3.7 % against
  replicate scatter of 0.8--1.8 %. So the unexplained region is only
  `f` to about 1.7`f`, and across 1.7--2.7`f` the cube is a two-sided estimate
  rather than the floor the docs used to call it -- corrected there.

  What that does **not** settle is 3`f`, and the temptation to settle it by
  arithmetic should be resisted: applying the 1.7--2.7`f` scatter to the
  nine-iteration cohort gives P(below cube) = 0.245 and makes four-of-four
  above a one-in-three outcome, but that presupposes the deviation is
  regime-independent, which is the claim in question. The cohort on its own is
  +2.64 % sd 1.39 % (n = 4), giving P = 0.03 -- an order of magnitude apart --
  and at n = 4 the sd's 95 % CI is [0.79, 5.18], so the two cannot be
  distinguished. 3`f` is untested, not disproved. Settling it wants more runs
  at 3`f`, not a wider distribution borrowed from a lower one. Whatever
  mechanism explains the shortfall has to switch off within a factor of two
  of `f`.

  The one-bond-per-residue-per-iteration rule was simulated against this and
  moves the n=3 prediction only from 30.0 to 25.9 against 15 observed: a fifth
  of the gap. The leading untested guess is spatial anti-correlation --
  bonds forming preferentially on crosslinkers that already have room, leaving
  the rest to compete. This matters because it is the regime where a user's
  reported conversion is most wrong, and because a warning better than the
  current `iterations < f` one needs a mechanism to threshold on. Widening
  that warning to `n < 2f` was considered and rejected: no threshold on `n`
  alone can work.

  That conclusion survives a correction to its own evidence, and comes out
  stronger. The 8x pair was **confounded**: conv40 r3 and conv50 r1 are both
  n = 3 but sit at chi_bond 0.40 and 0.50, so they never isolated `n` either.
  The new low-conversion builds split it -- at fixed chi_bond the residual
  spread is 1.36x, not 8x, and the chi_bond 0.40 ratio-to-cube reproduces to
  three digits across v2.3.0 and v2.6.1 five months apart. So at fixed `n` the
  ratio moves 7--10x purely with chi_bond, which is a sharper refutation of an
  `n` threshold than the confounded pair was. What does *not* survive is the
  explanation: the "product of per-iteration bond fractions" account is
  superseded by plain chi_bond, which is simpler and reproduces across
  versions. Docs corrected.

  **Reinstated 2026-08-29**, and worth recording because it was withdrawn and
  reinstated inside two days. The "product of per-iteration bond fractions"
  account was not superseded -- it was under-evidenced, and the iteration logs
  now make it the best-evidenced thing in this entry. Bonds per iteration decay
  steeply (bpa-fl0500: 156, 145, 59; bpa-cb0900: 162, 148, 128, 92, 46, 29, 17,
  26), so `720 x chi_bond / n` is an average no build actually realises. What
  matters is the LAST iteration, the one that has to supply a triazine's third
  bond: bpa-fl0400 spent 9 bonds there against an average of 96 and came in at
  ratio 0.064, and conv40 r3 -- same conversion, v2.3.0, five months earlier --
  spent 10 on its own last iteration and also came in at 0.064.

  So chi_bond is a **proxy for the distribution, not a replacement for it**.
  The algebra above still holds for *average* bonds-per-iteration, which is
  exactly collinear with chi_bond at fixed n (r = 1.0000). The *last-iteration*
  count is a third variable at r = 0.980 with chi_bond -- separable in
  principle, not on four points. The withdrawal on 08-28 was made on the
  strength of a correlation, which is the move this entry already warns about
  one paragraph earlier.

  **Measured below the band, 2026-08-28** (study session; picotte 22132281,
  12 BPA builds at v2.6.1, cures final, ladders still running): at bond
  conversions of 0.40--0.73 the deviation from the cube is one-sided and
  large -- 11 of 12 below, mean -19.9 %, worsening monotonically as bond
  conversion falls, -93.6 % at 0.40. The single build inside the documented
  band (0.7306, +1.5 %) agrees with it, so nothing here disturbs the
  1.7--2.7`f` scoping.

  The open question this creates is which variable is doing the work. The
  documented band is *both* 1.7--2.7`f` and bond conversion 0.74--0.90; this
  array varies bond conversion and its iteration counts are not yet in hand
  (they live in `diagnostics.log`, returned only when a task ends -- expected
  early 2026-08-29). So the docs state the degradation against bond
  conversion, which is what was measured, and do not attribute it to `n`/`f`.
  **Resolved 2026-08-29**, counts returned with the array. Four builds sit at
  exactly n = 3 spanning 15x in ratio-to-cube (0.064 / 0.633 / 0.795 / 0.937 at
  chi_bond 0.40 / 0.50 / 0.55 / 0.58), monotone in chi_bond. So "iteration
  count does not determine the shortfall" is established directly, on four
  same-n runs, rather than inferred from the confounded pair. Over all 26
  builds r(ratio, chi_bond) = +0.813 against r(ratio, n/f) = +0.567, with
  r(chi_bond, n/f) = +0.905; counts run 3 to 8, n/f 1.00 to 2.67. Docs cite
  the four-run evidence now.

  **The deviation changes sign, 2026-09-03** (study session, 54 builds
  audited at v2.6.2): near `chi_bond` 0.900 the observed crosslinker count
  runs *above* the cube -- 180.60 against 175.39 predicted over 30 builds,
  +2.17 pp at t = +10.8 against a replicate sd of 2.63 triazines -- while at
  `chi_bond` <= 0.64 it runs below, 32.17 against 41.28 over 6 builds, -3.80
  pp. The compact way to say it is that the effective exponent
  `ln(chi_OCN)/ln(chi_bond)` is not 3 and is not constant: ~3.5 near
  `chi_bond` 0.55, ~3.0 near 0.73, ~2.6--2.7 near 0.90. No single power law
  fits, so the cube is a local estimate around 0.9 and nothing more. This is
  consistent with the 1.020 +/- 0.029 above, and puts a significance on it.

- **A config-time version of that warning, before any compute is spent.**
  Largely superseded by the completed-crosslinker check that shipped -- nothing
  needs a proxy for a quantity that is exactly known by the time the cure
  ends -- and worth keeping only for
  what the post-hoc check cannot do: warn *before* a multi-hour build rather
  than after it. That is a weaker claim on much worse evidence, so it is a
  separate feature and not a substitute. The reasoning that motivated it:
  chi_bond predicts the ratio-to-cube to within 1.36x, and unlike a bond
  distribution -- which does not exist until the cure runs -- it is knowable
  before the cure starts. So
  htpolynet could warn at config time that a run will yield far less
  crosslinker conversion than the cube law implies, which is the number a user
  is actually reasoning with. The existing `iterations < f` warning fires only
  after the fact and only in the exactly zero regime.

  **Do not key it on `desired_conversion`, and do not key it on chi_bond
  either.** chi_bond is a config-time proxy, not the governing quantity, and
  the collinearity is not an accident of sampling that more builds would fix.
  Within a fixed iteration count `bonds = 720 x chi_bond` for this system, so
  bonds-per-iteration `= 720 x chi_bond / n` is *exactly* proportional to
  chi_bond. No dataset at fixed `n` can separate them, however large. Breaking
  the proportionality needs `max_conversion_per_iteration` or
  `min_bonds_per_iteration` varied AT FIXED `desired_conversion` -- which is
  a deliberate experiment nobody has run, not something a wider sweep of
  conversions will deliver.

  There is a further reason to keep it qualitative: the quantity that appears
  to govern the shortfall is the number of bonds formed in the *last*
  iteration, and that is not knowable at config time at all -- it is an
  outcome of the cure, not a setting. Any config-time warning is necessarily
  keyed on a proxy for it.

  Those same two directives are also why `desired_conversion` is the wrong
  key in ordinary use: they set bonds-per-iteration independently of it, which
  is exactly what the warning at `cure/curecontroller.py:674` already tells a
  user to do to spend more iterations at the same conversion, and what this
  project plans in order to reach 9+ iterations. A threshold keyed on
  `desired_conversion` alone would misfire on precisely the runs that took
  htpolynet's own advice.

  So keep it qualitative until something separates the two. A warning saying
  "below about 0.7 the cube law overstates badly, and worsens as you go lower"
  needs no attribution and could ship soon. One that quotes a number needs both
  the separation and a sense of how much of the curve is BADCy-specific -- it
  is one chemistry, one force field, one cure protocol, n = 1 per target apart
  from a single duplicate.

- **`completion_bias` biases the `B` side only, and that is a convention,
  not a law.** The new `CURE.controls.completion_bias` ranks bond candidates
  by how many bonds their `B`-side residue already carries, because
  htpolynet's A2+B3 idiom puts the multifunctional crosslinker in the `B`
  position -- as example 6 does. A user who declares the crosslinker as `A`
  gets the bias pointed at their *bridges* instead: not a no-op, a different
  claim about which partly-reacted species is a reactive intermediate. That
  case is now warned about at the first cure iteration, by comparing the
  initial functionality of the two sides, so it is visible rather than silent
  -- but it is still not *served*. The generalization is small (rank on the
  `A` side, or on the sum of both) and each variant is a different physical
  claim, none of them run. Do it when someone has a chemistry that needs it,
  and make them say which side rather than inferring it from functionality:
  the warning's heuristic is good enough to flag a probable mistake and not
  good enough to silently redirect the ranking on.

- **Nobody has run example 6 with `completion_bias` on.** The ranking is
  unit-tested -- ordering, tie-breaks, missing residues, the fallback when a
  `.grx` predates the `nreactions` attribute -- but the acceptance criteria
  that matter are system-scale and need gmx and a multi-hour build:
  incomplete triazines should collapse from tens to ~1 at
  `desired_conversion: 0.90`, crosslinker conversion should rise from ~0.76
  to ~0.90, `TAZ + CYN/3` must still equal the initial triazine count
  exactly, and atom conservation must still be exact. If the incomplete
  count does *not* collapse, the sort key is not surviving as far as the
  truncation and that is where to look. Until someone runs it, the directive
  is documented as untested at scale.

- **Cap placement is greedy and never backtracks.** Transferred `-C#N`
  fragments are now placed against the local neighbourhood rather than blindly
  along the old O-H vector, which removes the catastrophic overlaps: in a
  synthetic box at polymer density, blind placement put 91 of 158 caps within
  0.10 nm of a neighbour and the worst at 0.008 nm, while the neighbourhood
  search puts none below 0.128 nm. What it does not do is relax. Each cap is
  placed once, in the clearest direction available *at that moment*, and later
  caps must work around it; in a genuinely over-packed box a residue of
  sub-target placements remains (17 of 158, 33 of 378 in the same synthetic
  test) and is reported rather than fixed. The next lever is minimizing
  incrementally as caps land, or placing in order of how constrained each site
  is rather than in match order. Do it if the reported clearance warnings turn
  out to correlate with builds that still die -- the instrumentation to decide
  that now exists, and did not before. One thing the instrumentation still
  does not report is how far a transferred cap actually travelled:
  `_greedy_match` can reach the globally nearest free oxygen after ten radius
  doublings, and one audited build transferred 72 of 177 caps, but
  `repair-summary.yaml` carries clearance statistics only, so an external
  audit could not bound the transfer distance. Report it alongside the
  clearances.

- **`bdf.loc[:abs_max]` takes one bond more than the limit.** In
  `curecontroller.py::_searchbonds`, the truncation that applies
  `max_conversion_per_iteration` uses `.loc` with a slice, which is
  inclusive of its endpoint, so an iteration limited to `n` bonds forms
  `n + 1`. Harmless in practice -- the limit is a throttle, not a
  correctness bound -- but it is off by one, and fixing it changes the
  trajectory of every existing config by one bond per throttled iteration.
  Worth doing at a version boundary where a small reproducibility break is
  already expected, not before.

- **An algebraic self-check that no build currently runs.** For an A2 monomer
  of `A` atoms in the 360-bisphenol/240-triazine example, the total atom count
  is `360*A + 2160 - 1440` regardless of conversion -- verified at 12600
  (bpa, A = 33), 9720 (bpo, A = 25) and 14760 (tmb, A = 39). It is
  conversion-independent and closed-form, so any atom dropped or duplicated
  anywhere in cure or repair breaks it. Cheap to assert at the end of repair.

- **`_distance_attenuation` runs an open-loop stage ladder.** In
  `cure/curecontroller.py:606`, `this_nstages = int(maxL/d['increment'])` is
  computed once from the initial maximum bond length, and the loop then runs
  that many stages whatever happens. `maxL` *is* recomputed inside the loop,
  but only to log it -- it never extends, shortens or aborts the ladder -- and
  `restore_bond_parameters(saveT)` runs each stage whether or not the bonds
  actually closed. So a stage schedule that fails to bring a bond in has no
  way to say so. Robustness only; it was ruled out as the cause of the
  halogen failure below (quadrupling the stage count made that *worse*).
  The densification entry below is the same shape of problem -- a number
  computed once and trusted thereafter.

- **Decided against: gating and extending `CURE.relax` on density
  convergence.** Raised by Cameron 2026-09-05 from the observation that
  pestifer has a gate system htpolynet does not; recommended by the study
  session, twice revised, then withdrawn 2026-09-07 once the experiment that
  tested it had run. Recorded here so it is not re-proposed from the same
  premises. **The verdict is "not now, on these grounds", not "never"** --
  both legs of it have stated limits, recorded below with the evidence.

  **The experiment.** Arm R16 raised `CURE.relax` NPT `nsteps` 2000 ->
  32000, i.e. above-`Tg` relaxation during cure from ~120 ps to ~1.9 ns, on
  two chemistries at matched conversion, n = 4:

      bpa   1187.52 -> 1192.19 kg/m3   +4.67 +/- 2.61   (+1.8 sigma)
      bpf   1257.65 -> 1255.44         -2.21 +/- 2.15   (-1.0 sigma)

  Sixteen times the relaxation closes **17 % of the density deficit, and not
  significantly**; bpf, the control that should not move, did not. The
  premise -- that the fixed relaxation window generates the deficit and a
  gate would recover it -- survives only as a minor contributor.

  **R16 is underpowered for the effect it found, and must not be recorded as
  settled beyond its power.** Resolving +4.7 kg/m3 at 3 sigma needs n ~ 11 at
  the observed scatter; this is n = 4. "17 % of the deficit at +1.8 sigma" is
  a point estimate, not a tight upper bound, and better statistics could move
  it. What it does rule out is a *large* effect of relaxation duration --
  which is what the gate would have had to deliver to be worth its cost.

  **The stronger reason, which does not depend on that result.** R16 ran a
  fixed multiple, never to convergence, so ask what convergence would cost.
  Restoring the start-of-cure crossing fraction needs ~4.4x the displacement
  of unreacted species, which under `sqrt(t)` is ~19x the time: ~37 ns of
  relax per build against a 39.2 ns production ladder, roughly doubling
  build cost. **And `sqrt(t)` does not hold.** Past the gel point the
  unreacted species are bonded into the network -- topologically
  constrained, not merely slow -- and no amount of NPT time restores a
  capture-radius displacement to a covalently tethered fragment. So an
  honestly implemented gate would hit its ceiling on every late-cure
  iteration and report "may not have settled", correctly, with nothing to be
  done about it. It detects a condition it cannot cure.

  **That limit is now closed, and the conclusion is stronger than it was.**
  The argument used to lean partly on gelation physics rather than
  measurement. 32 cure-only builds at the production window (study session,
  2026-09-08) measure the effective diffusion exponent directly:
  displacement ~ t^alpha, with alpha **0.32** at the start of cure -- already
  sub-Fickian, which is 0.50 -- falling to **0.14** at the end. At alpha 0.14,
  restoring the displacement a gate would need takes **3.6e4 times** the
  relaxation time. That is not expensive, it is impossible, and it does not
  depend on the earlier n = 4 result at all.

  **And the shipped window never satisfies Varshney's criterion, not even at
  the start.** Mean crossing fraction is **0.61 at iteration 1** and **0.036
  at the last** -- so the window is outside the criterion it was sized against
  for the whole cure, not merely late in it. This is the calibration for the
  mobility report that shipped in v2.7.0: its 25 % warning threshold sits
  between those two numbers, so a default build stays quiet early and warns
  through the second half. Whether 25 % is the right line is not yet
  established -- nothing measures what crossing fraction a *trustworthy* build
  needs, only what the current one delivers -- so the threshold is a placeholder
  chosen to be quiet at iteration 1, and should be revisited against a build
  whose bonds are known to be well sampled.

  **And a structural mismatch.** Pestifer uses `density_equilibrate` as a
  terminal, one-shot replacement for a hand-written NPT ladder at the end of
  a build -- somewhere you can afford to run until converged. The proposal
  put the same machinery in an inner loop that executes ~10 times per build.
  The economics are entirely different.

  What does *not* change is the mechanism the proposal was built to explain,
  which is still unexplained. If the box is under-relaxed while bonds are
  forming, bonds form between whichever atoms happen to be adjacent in a
  too-open configuration, and **the topology is then permanent** -- a later
  remelt relaxes coordinates but cannot rewire bonds. That still ties
  together three otherwise-awkward results from the study's 64-build series:
  post-cure annealing is refuted as a cause of the density deficit (the
  ladder opens 2 ns at `Tg`+112 K, erasing pre-ladder history), the uncured
  monomer melt matches experimental dilatometry to 0.19 % while the cured
  network is 2.25 % low, and cure shrinkage is strongly bridge-dependent
  (+0.033 to -0.004 ml/g) and anti-correlates with monomer van der Waals
  volume. R16 says more relax time is not the fix; it does not say the
  mechanism is wrong.

  **The production ladder does not need a gate either.** Two structures with
  opposite histories held 5 ns at 480 K converge from opposite sides and
  stall 4.25 kg/m3 apart with the ladder's own hold inside that bracket;
  within-hold drift on the glassy branch is -0.35 to +0.53 kg/m3 per 667 ps
  across four replicates; and replicate scatter is topological rather than
  equilibrative (sd 3.2 kg/m3 at high conversion against 0.7 at `chi_OCN` 0).

  **Reference values for the instrumentation that did ship in v2.7.0.** The
  relax and mobility numbers a user now sees in their own log mean nothing
  without something to compare them against, and these are the only measured
  ones we have. Window size: the default relax sequence ends in an NPT
  segment of 2000 steps and `relax-npt.mdp` runs `dt = 0.001`, so 2 ps per
  stage; at the default `nstages: 6` over ~10 iterations that is roughly
  **120 ps of above-`Tg` constant-pressure time across an entire cure**,
  against a 39.2 ns production ladder. Density at cure termination is still
  climbing, bpa +1.29 +/- 0.62 and bpf +1.48 +/- 0.28 kg/m3 per iteration
  over the second half of cure (2.1 and 5.3 sigma, n = 4 per chemistry) --
  though a rising density is *partly* expected, since crosslinking genuinely
  densifies, and that slope cannot separate real densification from
  incomplete relaxation. Reactive-species mobility over cure: bpa 18.1 ->
  3.7 A with crossing fraction 97 % -> 13 %, bpf 17.4 -> 4.4 A and
  97 % -> 22 %. All measured by the study session.

- **Published gating designs we have not evaluated.** Audited by the study
  session 2026-09-05. These gate *bond acceptance*, not density, so R16's
  refutation of the density gate leaves them untouched.

  - **Rejection on relaxation failure -- Moore et al. 2021**
    (*Macromolecules* 54:6275), on di(cyanate ester)s, which is *our*
    chemistry. Verbatim: "If a failure occurred during relaxation following
    bond formation, the bond was removed and the crosslink cycle was
    repeated with different bonds selected for crosslinking." That is bond
    *acceptance* conditioned on a measured relaxation outcome. The same
    paper caps bonds at **1 % of total per iteration** and terminates on
    **stall** -- no new bonds in 20 iterations -- rather than on a step
    count. Both are directly comparable to knobs we have:
    `max_conversion_per_iteration` defaults to 1.0, i.e. no cap at all, and
    we terminate on conversion or `max_iterations`.
  - **Arrhenius kinetics gating -- Schichtel & Chattopadhyay 2020**
    (*Comput. Mater. Sci.*): bonding probability from cure temperature,
    cutoff distance and an activation energy. Their sec 2.4 *demonstrates*
    the failure mode rather than merely flagging it -- a density trajectory
    they call "not physical", ending in a metastable configuration, from
    "accelerated reaction kinetics caused by the usage of higher
    probabilities."

  Rejection catches a bond that will not relax at all; Arrhenius sets the
  rate. Neither sees gradual under-relaxation, but neither costs what the
  density gate would have, and both act where R16 says the leverage is not
  -- on which bonds form, rather than on how long the box is given
  afterwards.

  **A calibration number worth having before anyone panics about our
  deficit.** Moore uses a fixed 40 ps NPT relaxation window at 800 K -- the
  same number Varshney chose in 2008, with the same stated rationale, to let
  unreacted species diffuse between reactions -- and reports a **4.77 %**
  density deficit in BADCy after 100 ns of post-cure equilibration at 293 K.
  Ours is 2.25 %. So the fixed-window architecture is universal from 2008 to
  a 2021 GPU workflow, the resulting deficit does not equilibrate away, and
  htpolynet is not an outlier. That makes this a field-wide design question
  rather than a bug, which raises the value of getting it right and lowers
  the urgency.

  Nobody here has read either paper; the quotations above are the study
  session's, and both citations should be checked against the originals
  before being repeated anywhere public. The same applies to Varshney 2008,
  which the v2.7.0 docs now name as the origin of the 40 ps relaxation
  window and its mobility criterion -- that attribution is the study
  session's too, and it is the one of the three that has already been
  published in our documentation. Verify it first if any of them.

## Configuration

- **AM1-BCC: the default since 2.20.0, and what is left of the switch.**  Cameron, 2026-11-16: "yes, all
  examples move to am1-bcc, which will need a new sweep". The default itself was not
  decided. Earlier, Cameron, 2026-11-13 (relayed by
  htpolynet-sweep): "we should update the example docs to reflect this so users
  know". The docs now say it (tutorials index note, `ambertools` reference),
  with AM1-BCC's measured cost for example 6: 17m53s on 16 CPU cores for its two
  molecules (picotte job 26759506, 2026-11-13). htpolynet-study saw 28-47 min per
  template on TMB triples, so larger template sets cost much more. The effect, from
  htpolynet-sweep's one `bcc` build of example 6 against its five `gas` builds
  (2026-11-14, cure extent matched; drop `htpolynet-sweep-bcc-result-20261114.md`):
  density at 300 K +13.2 kg/m3 (+1.1%, 8.8 sd), onto the Snow & Armistead value;
  modulus 2979 vs 2493 MPa (+19.5%, 5.1 sigma); crossing Tg +17.4 K (0.79 sd), i.e.
  no shift; neither charge model gives a rubbery plateau by 800 K. The `bcc` heating
  hyperbola's Tg (800 K) is a fit railing at the edge of the data; do not quote it.
  The docs now state the density and modulus effect. Still open:

  - *The default is now `bcc`* everywhere (2.20.0; Cameron, 2026-12-02, choosing
    it over keeping `gas`).  Configs that omitted the key now get AM1-BCC charges
    and re-parameterize; the CHANGELOG says so.
  - *Re-record tutorials 0-6 from the AM1-BCC sweep*, with the size re-recording
    below, and remove the "still from the Gasteiger builds" note on the tutorials
    index once the figures are replaced too.  Run-page logs, counts and timings for
    2-6 are done (2026-12-03, from `bccsweep-20261116` rep-0); 0 and 1 await fresh
    runs on main. Parameterization times for examples 2-6 are measured (htpolynet-sweep,
    job 26774043, 2026-11-16) and in the docs; example 1's and 0's are not, but
    each is one or a few styrene-sized molecules.
  - *GAFF2.* The docs say only to pick a charge model fitted for GAFF2. ABCG2 (He
    et al., J. Chem. Phys. 2020) is the literature candidate, but htpolynet-sweep
    found no Amber statement making it a recommended default, so it is not named
    in the docs yet.

- **Three config sections have no user documentation**: `ncpu`, `ring_cure` and
  `postcure_repair`.  `docs/source/user-guide/configs/configs-for-run.rst` opens by
  saying a run config has "at most ten distinct sections"; the schema has fourteen.  A
  user can write any of the three and get no guidance at all, and `ring_cure` is the
  worst of them --- about fifteen settings, several added during 2.11.x, including two
  threading filters that change which rings form.

  `tests/unit/test_config_docs_coverage.py` now fails if a *new* section is added
  undocumented, and carries these three in a named `UNDOCUMENTED` list so the existing
  debt does not block the suite while a new lapse does.  The test also fails if one of
  them is documented and left on the list, so the list cannot outlive the debt.

  Writing `ring_cure` up properly is worth doing once its settings stop moving; doing it
  now would document a moving target.  `postcure_repair` and `ncpu` are small and could
  go at any time.

- **Generate the configuration reference from `schema/base.yaml`.**  The move
  onto ycleptic (approved by Cameron 2026-09-08) shipped: since 2.8.0 every config
  is validated against base.yaml and gets its defaults from it, every section but
  `gromacs.mdrun_options` is described, and since 2026-10-07 ycleptic is on
  conda-forge, so the conda package carries it (feedstock #26).  The step left is
  the one that motivated it: the configuration reference is still ~940 lines of
  hand-written RST, which is how six documented defaults drifted from the code and
  how the `CURE.drag`/`CURE.relax` mismatch below arose.  Generating those tables
  from base.yaml makes that class of error impossible.

- **`required: true` on a list attribute is silently ineffective in ycleptic
  2.4.0.** An absent required list is filled with `[]` and no error is raised
  (`walkers.py:389-397`); scalars raise, and dicts raise via their required
  children. Verified with a minimal spec, and it is the exact class of
  do-nothing declaration `speccheck` exists to catch, which does not catch
  this one. In base.yaml it means `reactions[].bonds`, `bonds[].atoms` and the
  repair spec's `ring_carbon_atoms`, `ring_nitrogen_atoms` and
  `reactive_oxygen_atoms` are declared required and are not enforced: omitting
  one validates, then fails deeper in htpolynet. The declarations are kept
  because they state the intent correctly and will start working when ycleptic
  fixes it. Reported to the ycleptic session; not worked around here.

- **Documented `CURE.drag`/`CURE.relax` defaults do not match the code, and
  several keys are undocumented.** The tables give `drag.increment` 0.08 and
  `drag.limit` 0.3 where `curedict_defaults` has 0.0 for both -- sentinels
  that disable dragging via the `:316` guard, so the documented defaults would
  turn on a stage ladder the code turns off. (`relax.increment` was the same
  kind of mismatch and is now fixed in the code's favor: it defaults to the
  documented 0.08.) Since the 2026-12-02 audit the schema text is correct for
  these keys: `nstages` sets the stage count when `increment` is 0, `drag.kb`
  is used, and both `cutoff_pad`s are documented as unused and warn when set
  (2.19.x; they no longer have a schema default). The user-guide tables still need the pass below.
  Undocumented entirely:
  `drag.trigger_distance`, `drag.kb`, `drag.nstages`, `drag.cutoff_pad`,
  `relax.nstages`, `relax.cutoff_pad`, the whole `CURE.output` block,
  `densification.scale`, `densification.aspect_ratio` and
  `densification.initial_boxsize`. Generating the reference from base.yaml is
  what makes this class of error impossible; until then the tables need a pass.

- **`resolve_type_discrepancies` is accepted in two places and documented in
  one.** `core/runtime.py:326` falls back from
  `cfg.gaff.get('resolve_type_discrepancies',[])` to
  `cfg.resolve_type_discrepancies`, so both a top-level key and a
  `GAFF`-scoped one work, with GAFF winning. The
  docs describe only the GAFF-scoped form. base.yaml declares both, marking the
  top-level spelling deprecated; pick one before the schema goes live.

- **A parameterized molecule built from a symmetry-sibling reactant would
  hand antechamber an incomplete bond table.**  Found while fixing the
  bondless-MOL2 writes reported by the 2026-09-13 example sweep. Symmetry
  siblings are loaded from the parent's top+gro and carry no `mol2_bonds`.
  When topologies merge (`Topology.merge` via `_myconcat(... 'mol2_bonds')`),
  a reactant without that table contributes nothing to the product's, so the
  product's `{name}.mol2`, which `Molecule.parameterize` gives to antechamber
  for atom typing, would silently lack that reactant's internal bonds.
  `TopoCoord.write_mol2` now falls back to topology bonds only when the table
  is absent entirely, which does not cover this partial case. Not exercised by
  any shipped example: the fresh-cache 2026-09-13 sweep had zero bondless
  writes outside diagnostic `-prebonding` files, and every sibling product
  copied its parent's topology rather than being parameterized. The fix, if
  a case ever appears, is for `merge` to synthesize `mol2_bonds` from `bonds`
  for any operand that lacks the table, rather than concatenating a partial
  table. Bond orders would then need the same single-bond assumption.

  **It has appeared (2026-09-17).** Example 2's stereoisomer copies `GMAS-*`
  have 78 bonds in their topology but only 24 in their `.mol2`, in the
  2026-09-14 sweep's files too. It shows up only when a cache is *reused*:
  `bond_source_check` then logs "Gromacs/Mol2 bond inconsistency detected"
  once per copy. Sweeps always start from an empty cache, so they never see
  it. `generate_stereoisomers` deep-copies the parent's TopoCoord and writes
  only a `.gro`; where the 24-bond `.mol2` comes from is not yet traced. What
  a reused cache does with the wrong table (ring detection, system `.mol2`
  output) is also unknown. No cyanate-ester molecule has stereoisomer copies.

- **Two gaps left after the percolation check moved to cure sites
  (2026-09-15).**  First, a system that crosslinks through a *multi-residue*
  molecule -- example 2's GMA (two methacrylate HIE units), example 5's
  three-armed THT -- is reported as "not assessed". A real assessment needs a
  molecule-level count: sum cure sites per molecule and ask how many molecules
  reacted at all of them. Second, `CureController._completion_bias_counts`
  still ranks candidates by `residue_reaction_counts` over *all* atoms, so a
  bond made while building a molecule (HIE's C4) counts as progress toward
  completion. That only matters with `completion_bias` on, which no shipped
  example uses. It was left alone because fixing it changes which bonds a
  biased cure forms, not just a diagnostic; `cure_site_mask` is the tool when
  that is wanted.

## Simulation defaults

- **`ffv.dat` carries three wrong lines, and the tutorials tell readers to look
  at it.**  Found by htpolynet-sweep running examples 0 and 1 on main
  (2026-12-03).  `analyze`'s `freevolume` command writes `gmx freevolume`'s output
  verbatim: (1) `Density rho: 973.20 +/- 30.70 nm^3` -- the unit is GROMACS's own
  format string and is wrong, the number is kg/m^3; (2) `Number of molecules 1`
  for a box of 1000 styrenes, because htpolynet's topology is one moleculetype,
  so (3) `Average molar mass` and `Molecular volume Vm` are whole-box values
  labeled per molecule.  The fractional free volume is a ratio and is right, and
  the tutorials quote only it.  Fix options: post-process `ffv.dat` into a
  corrected file (or annotate it), or document which lines to trust.  The molecule
  count needs either a `-sel` per molecule or a count from the bond graph (the
  union-find htpolynet-sweep used for the census tables).

- **The example 1 Tg ladder is too short for its heating fit to settle.**  With
  the tutorial's `Thi: 700`, `htpolynet plots post` warns that the heating
  whole-curve Tg (390.2 K) moves +15.4 K when the top 50 K is removed; cooling
  gives 396.8 K and both are marked quotable (htpolynet-sweep, 2026-12-03, run on
  main).  The tutorial says the warning is expected.  Deciding whether to raise
  the shipped ladder's top (a longer, slower postsim) is part of the open question
  of what the tutorials claim about Tg.


- **The density-convergence tolerance may be tight for example 6.**  In the
  v2.10.0 sweep, example 6 failed the gate for the first time in four sweeps:
  "sem 1.070 exceeds tolerance 1.000" after 6 extensions, with the last window
  at 1112.0 kg/m^3 against 1110.5 and 1111.6 in the two sweeps that converged
  with no extension at all.  Monomer charges were byte-identical to the
  previous sweep, so this is run-to-run noise rather than a change -- but the
  build went on into the cure from a box the gate had just called unsettled,
  and said so only in a warning.  Worth deciding whether the tolerance should
  scale with system size or window length, and whether failing it should be
  more than a warning.
  **Second instance, v2.15.0 sweep (2026-10-15):** example 5 failed it after 6
  extensions (sem 1.415, last window 678.1 kg/m^3) and example 6 passed --
  the reverse of v2.10.0.  Three of six sweeps have now hit the gate on some
  example, never the same one twice, which is what noise against a tight
  tolerance looks like.

- **Tg ladders: 300-600 K was too narrow; the tutorials now ship wider ones.**
  History: htpolynet-sweep's five-build replicate run on 2.16.0 (2026-10-20) found
  the two-line Tg reproducible only for polystyrene.  The whole-curve estimator
  (`fit_tg_hyperbola`, `pooled_tg`, Patrone 2016) then showed why: on 300-600 K
  ladders most transitions do not fit inside the ladder at 90 % slope convergence.
  Cameron approved wider ladders (plan B for example 5, then plan C for all, sweep
  job 26566470, 2026-10-25), and with 100-700/800 K ladders 10 of 12
  example/direction cells now pool to a Tg, with heating above cooling by 14-30 K in
  all four chemistries where both pass -- the sign and size rate hysteresis should
  have.  Spot-checked here from sweep's data (example 1: 436.4 heating, 422.6
  cooling; example 6 cooling 478.1 K, heating refused).  Every narrow-ladder value
  that had passed moved by 12-61 K, so none of them should be quoted.

  Settled by sweep's tutorial-ladder test (job 26724992, 2026-11-06, reproduced
  here from its CSVs):
  - **The cooling-first jump is harmless.**  On example 1, against the same five
    builds cooled from a hot structure, heating moved -4.4 +/- 4.8 K and cooling
    +6.9 +/- 5.8 K, neither significant (four builds in job 26724992, the fifth
    in job 26725677).
  - **Example 2 heating is kept at 850 K**, at 464.1 +/- 16.1 K with 4 of 5 builds
    kept.  Its transition ends near 751 K.
  - **Example 6 has no reproducible Tg**, and the cooling 478.1 K above does not
    hold.  Re-run on 800 K ladders, the same five structures refuse the pool at
    every ceiling from 650 to 800 K.  Plan C's value pooled three builds spanning
    390-543 K.  Tutorial 6 now says so.  A wider ladder will not help.

  Still open:
  - **Example 3 and example 4 do not converge by a 1000 K ceiling.**  Cameron,
    2026-11-06: "run 3 and 4 above 800".  Sweep ran 100-1000 K ladders on the same
    builds (job 26725677; reproduced here from its CSVs).  Pooled Tg as the top is
    cut back:

    | top (K)     | 1000  | 950   | 900   | 850   | 800   | 750   |
    |-------------|-------|-------|-------|-------|-------|-------|
    | ex3 heating | 441.3 | 446.7 | 453.1 | 459.8 | 471.0 | 486.8 |
    | ex3 cooling | 413.6 | 418.5 | 421.9 | 426.9 | 432.2 | 443.5 |
    | ex4 heating | 393.9 | 397.1 | 399.8 | 402.7 | 406.1 | 410.8 |
    | ex4 cooling | 370.8 | 373.0 | 374.7 | 375.6 | 377.4 | 378.1 |

    Paired per build, 800 K top minus 1000 K: ex3 heating +30.3 +/- 1.6 K, ex4
    heating +12.1 +/- 1.1 K.  The 1000 K-run-cut-to-800 agrees with real 800 K
    runs (ex4) and with plan C's ex3 474.4, so cutting reads the ceiling, not the
    history.  The force field holds to 1000 K (bonded energies linear in T and
    the same on heating and cooling, no LINCS warnings), but 4 of 10 runs on
    1000 K ladders died on GPU faults or a box blowup, against 1 of 21 at 800 K.
    The manuscript table's ex3 heating 474.4 K is about 30 K above its own
    1000 K value and still an upper bound.  Ex3 and ex4 heating have 3 builds
    each.  Whether to go above 1000 K, or to report these as ceiling-limited, is
    Cameron's call.  Tutorials 3 and 4 stay at 800 K and say their Tg is an
    upper bound.
  - **Much of the drift is the estimator's (htpolynet-repo, 2026-11-07, on sweep's
    CSVs; corrected by htpolynet-sweep the same day).**  Above about 600 K the expansivity -(1/rho) drho/dT is
    constant (ex3 heating 5.6-6.1e-4/K from 650 to 950 K), so density curves and
    a straight rubbery asymptote rotates shallower with every rung added on top.
    The same ex3 heating data give 441 K fitted in density, 472 K in ln density
    and 508 K in specific volume.  Two replacements were tested, in scratch code only:
    an expansivity-step fit (ln rho fitted with glassy alpha linear in T, rubbery
    alpha constant, logistic switch; Tg = the switch's midpoint) and a hyperbola
    in ln rho refitted on a window Tg +/- W.  Expansivity step: steady to 2-5 K as
    the top is cut 150 K for ex1 heating (467-469), ex3 heating (515-517), ex4 heating
    (420-421) and ex4 cooling (397), and it agrees between 800 and 1000 K ladders (ex3
    heating 518 vs 515).  It reads 30-75 K above the density hyperbola, close to
    the specific-volume one.  It is floor-sensitive on ex3 (+19/+34 K with the
    floor raised to 200 K) and does not rescue ex2, ex5 or ex6 (bootstrap s.d.
    27-104 K).  Windowed: refused on ex3 for any W under 300 K, and moves 5-12 K
    with W on ex4.  Re-running the same three ex4 builds at 800 K moved the
    expansivity-step value 20 K, so realistic error bars are 10-15 K.
    Sweep's check (htpolynet-sweep-estimator-check-20261107.md, reproduced here):
    ln rho is straight on the rubbery branch (F-test, 650-950 K, all six builds),
    yet the hyperbola in ln rho still drifts +22.6 +/- 2.4 K from 1000 to 800 K on
    ex3 heating, against +30.3 +/- 1.6 in rho, so straightening the rubbery side
    removes only a quarter of the drift; the rest comes from a transition hundreds
    of K wide whose glassy side is not straight either (1/rho: +7.7 +/- 0.9, on two
    builds).  And on the one comparison whose true answer is zero, the same three
    ex4 builds run twice, the expansivity step differs by -20.0 (heating) and -23.0 K
    (cooling) where the hyperbola differs by +4.8 and +7.1.  The step fit holds steady
    as the top moves but not between runs, and the hyperbola is the reverse;
    neither measures these Tgs to better than about 20 K.  **Decided** by Cameron,
    2026-11-16: "for Tg, crossing, not hyperbole".  `plots post` now reports the
    two-line crossing with its per-build spread and calls the hyperbola a
    diagnostic; the step fit is not shipping.  Tutorial Tg values that came from
    the hyperbola are replaced when the tutorials are re-recorded.
  - **Tutorial 2 runs to 850 K** with GAFF unchecked there for its chemistry;
    the page says to look at the top rungs.  Examples 3 and 4 were checked to
    1000 K (above) and hold.
  - **The drift warning's threshold**, the larger of the error bar and one rung,
    was accepted by Cameron on 2026-11-06 ("ok").  On sweep's new ladders it flags
    example 1 cooling (+6.7 K at a 750 K top) and, barely, example 4 heating
    (+5.6 K).
  - **Example 5's** heating Tg, 219.9 K, sits on a ladder that starts at 100 K where
    one of five builds' transitions runs below it.  The tutorial's ladder now
    starts at 50 K, but heating from 50 K has not been run.

- **Re-record tutorials 2-6 at the new size.**  Cameron, 2026-11-07 (relayed by
  htpolynet-sweep, then confirmed to me directly to grow the shipped configs):
  "Let's double the side-length of the boxes for the network-polymer examples ...
  and then sweep them and do baseline Tg and E measurements", corrected to "make
  ex5 5x larger, not 8x, then go".  The configs are enlarged.  The pages' recorded
  output, timings, atom tables (ex4 and ex5 results.rst), Tg and E values and
  "box of 360 monomers" remarks (ex6 postsim) are still from the small builds,
  flagged by a note on each index page.  Replace them from sweep's runs at the new size,
  then remove the notes.  Status 2026-12-03: the text (logs, counts, iteration and
  profile tables, timings) is replaced for 2-6 from `bccsweep-20261116` rep-0; the
  index notes now say only the figures, the residue census (ex4, ex5) and the ex6
  network table remain from the small builds.  htpolynet-sweep is regenerating trace
  figures, final-network renders and census tables from that sweep's
  `final-results/`.  The `plots build` figures (network graph, cluster sizes) cannot
  be regenerated without a project directory, which the sweep did not keep.  Check too whether 150 cure iterations and the cure
  timings still hold at 8x.

- **Postsim ladders blow up near 800 K on example 2, and nothing tried fixes it.**
  Within about 35 K of an 800 K ceiling, LINCS errors appear, coordinates
  explode, and mdrun dies either with `Box={-nan,-nan,inf}`, "Can not fix pbc"
  and SIGSEGV, or with CUDA error #700 (illegal address), which is the same event
  seen downstream. It is chemistry-specific: example 2 lost 3 of 5 postsims in the
  765-785 K band of the AM1-BCC sweep (job 26795870, replicas 0, 2 and 4, postsim
  rc=1; checked here from the task logs). Example 4 lost 2 of 5 once and none
  since, and examples 3 and 5 essentially never fail.
  `lincs-iter = 2` is **not** a fix (htpolynet-sweep, 2026-11-19, retracting its
  2026-11-10 conclusion). That conclusion rested on two retried cells that passed
  with it, while plain retries were passing at about the same rate. The AM1-BCC
  campaign then ran `lincs-iter 2` in all 24 tasks and still lost those three.
  `-update cpu` is a separate, real fix for a different crash
  (UpdateConstrainGpu) and is not in question. Telling a fix from luck here needs
  about 10 cells per arm, a stability study rather than a measurement. Until
  someone does one, the practical answer is to retry, or to cap example 2's
  ladder lower. Tutorial 2 runs to 850 K because its heating fit needed that top,
  and that is the band where it fails.
  **The timestep is the leading candidate** (htpolynet-sweep, Tg campaign, reported
  2026-12-02, not reproduced here): with `constraints = h-bonds` at `dt = 0.002`,
  H-C-H bending stops being resolved above about 860 K, and `dt = 0.001` gave 10 of
  10 clean ladders to 1000 K. If that holds on example 2's 765-785 K band, the fix is
  a halved `dt` for ladders whose top passes some threshold, at twice the cost of
  the hot rungs. Their findings file is
  `~/devtests/htpolynet/bccsweep-20261116/analysis/TGFIT-FINDINGS.md`.

- **A heating ladder's pair-list buffer is sized for its coldest rung.**
  `PostSimLadder.build_mdp` (`analysis/postsim.py`) sets `ref_t` to the ladder's
  first temperature, which is `Tlo` for heating, and grompp sizes the Verlet buffer
  from `ref_t` under `verlet-buffer-tolerance`, so a 100-800 K heating ladder's
  buffer is sized for 100 K. Cooling ladders start at `Thi` and are conservative.
  Not shown to cause any failure: htpolynet-sweep first suspected it for the
  heating-branch crashes and then traced those to the timestep (entry above).
  Whether grompp consults the annealing schedule for the buffer in the GROMACS
  versions we support has not been checked; if it does not, setting `ref_t` to
  `max(Tlo, Thi)` while `gen-temp` stays at the starting temperature is the fix.

- **LINCS warnings are reported, not fatal.** `grompp_and_mdrun` now
  counts `LINCS WARNING` lines in mdrun's stderr (GROMACS does not write them to
  the `.log`) and logs a warning, so a run that
  warned thousands of times and still finished no longer looks clean. It does not
  fail the stage. Whether some count should, or should trigger the retry path,
  needs a threshold from data: htpolynet-sweep fails a cell on any warning, which
  may be too strict for the cure's hot, freshly-bonded stages.

- **`plots post` names its ladder files by config position.** `ladder{k}-data.csv`
  is the k-th ladder in the config, so a heating-only config writes heating as
  `ladder0`. Each file now carries a `direction` column and the log line
  names it. Naming the files `ladder-heating-data.csv` / `ladder-cooling-data.csv`
  would make the inversion impossible rather than detectable, but htpolynet-sweep
  and the manuscript scripts read `ladder0`/`ladder1` today; rename together with
  them, or keep both names for a release.

- **grompp warns 8 times per example 2 build about two transposed hydrogens.**
  Surfaced by 2.15.0 relaying grompp's warnings (htpolynet-sweep, v2.15.0
  sweep): atoms 76/77 are H11/H12 in GMA.top and H12/H11 in the GMAS-N
  conformers -- two equivalent hydrogens on one carbon.  GROMACS takes the
  topology's names, and the cached outputs agree afterwards, so nothing is
  wrong; but it is 8 of example 2's 15 warnings.  Fixing it means making the
  conformer generator keep the template's names for equivalent atoms, or
  having htpolynet recognize and quiet that one grompp warning.  Neither was
  done because the warning is accurate, and a filter on grompp's text is the
  kind of suppression that hides the next real one.

- **The halogen constraint failure is fixed but not explained.** v2.7.0
  switched the per-iteration equilibration to `constraints = h-bonds` with
  `lincs_order = 8`, which took a fluorinated bisphenol from 0 of 7 builds to
  4 of 4, and the eight-bridge series from 7 failures to 32 of 32. What is
  still not understood is the *timing*. The constraint artifact is present
  from the very first NPT step -- a melt of pristine, uncrosslinked BAF
  monomers at production density shows step-0 pressure of -1.34e5 bar, with
  no cure involved at all -- yet the old builds survived densification,
  precure and 4-6 cure iterations before dying. So it was a predisposing
  cause plus a threshold in the network's tolerance for it, not a single
  trigger, and nobody knows what sets the threshold. The failing structures
  were not preserved, so the LINCS atom indices were never mapped to
  residues; anyone chasing this should trap and keep them first. The
  diagnostic that identified it is worth reusing: halving `dt` made the
  artifact ~4x *worse*, and 1/dt^2 scaling is the signature of a one-shot
  constraint start-up projection rather than a physical clash.

- **`mdp_to_dict` crashes on any mdp line containing two `=` signs.** In
  `external/gromacs.py:239` it does `k,v = l.split('=')`, which raises
  `ValueError: too many values to unpack` rather than reporting anything
  useful. No packaged template trips it today -- checked across all eleven --
  but any comment containing an equals sign does, including the obvious one
  someone would write next to a timestep. It also does not strip `;`
  comments, so the comment text becomes part of the value and is re-emitted
  attached to it; GROMACS tolerates that, but `mdp_get` on a commented
  numeric key would not survive a `float()`. Split on the first `=` only,
  and strip comments.

- **`postsim` inherits `npt.mdp` wholesale, so cure defaults govern the
  production measurement.** `analysis/postsim.py:81` checks out `npt` and
  renames it; `build_mdp()` overrides `ref_t`, `ref_p`, `nsteps`, velocity
  generation and `tcoupl` (to `v-rescale`) but never touches `dt`,
  `constraints`, `lincs_*` or `pcoupl`. So whatever is chosen above also sets
  the timestep and constraint scheme of every postsim run, and the barostat
  there is still **Berendsen**, which does not sample a correct NPT ensemble
  and is deprecated in modern GROMACS. Changing the barostat is a physics
  change to published numbers; changing it silently would be worse than
  leaving it, so it wants a release note and probably a config knob.

## Usability

- **`ring-contacts` reads one structure, not a trajectory.**  The sulfone-triazine
  result it was ported for (htpolynet-study, 2026-10-06) got its energy from a
  temperature series: the enhancement averaged over ladder trajectories rose from 1.21x
  at 900 K to 1.87x at 300 K, and a van't Hoff fit above Tg gave dH = -5.5 +/- 1.1
  kJ/mol.  Reproducing that today means `gmx trjconv -sep` and one run per frame, which
  re-reads the topology and re-detects rings every time.  The fix is to load the
  topology and rings once and loop over frames of a `.trr`/`.xtc`, summing observed and
  expected counts rather than averaging per-frame ratios.  It needs a trajectory reader
  htpolynet does not have yet (MDAnalysis or `gmx trjconv` piped to gro), which is why
  it was left out.

- **The atom-serial column in `final.gro` wraps modulo 10000, and nothing
  says so.** That is the GROMACS `.gro` format, not an htpolynet bug -- atom
  10000 prints as `0` -- but every htpolynet system large enough to matter
  crosses it, and the natural analysis script joins `final.gro` to `final.top`
  on that column. In one 12,600-atom build 2,601 atoms (21%) have a `.gro`
  serial that differs from their `.top` index, so such a script is silently
  wrong for a fifth of the box with no error anywhere. Worth a sentence in the
  analysis docs saying to join on line order, not on the serial. Same family
  as the existing trap that `min_clearance_nm` is a substring of
  `blind_min_clearance_nm` while PyYAML emits keys alphabetically, so a naive
  grep of `repair-summary.yaml` picks the wrong one.

- **`gen-slurm-script` doesn't stage to scratch.** The emitted script
  runs in the submit directory. A cure run does heavy small-file I/O
  every iteration, so on a cluster whose home and group storage are NFS
  that is the wrong place. The cluster-correct pattern is to run in
  node-local or parallel scratch and copy results back, with a `trap` so
  partial results survive a timeout. It also cannot emit a job array,
  which is the right shape for sweeping a set of configs.
- **`-restart` is documented as "EXPERIMENTAL: broken at the cure
  stage".** A build that dies mid-cure currently has to start over — the
  worst possible time to lose work, since cure is the longest stage.
- **Make `input-check` a real config linter.** It currently reports only
  the initial atom count. Everything a new config gets wrong is checkable
  cheaply and statically, before the user spends hours discovering it:
  (a) that each `symmetry_equivalent_atoms` group really is topologically
  equivalent — RDKit canonical ranks with `breakTies=False` settle it in
  about ten lines, and a wrong group silently generates reaction templates
  the cure stage will never match; (b) that the A2+B3 site counts actually
  balance at the given monomer `count`s, and that `desired_conversion` is
  reachable given them; (c) that no `reactive_atoms` name collides with the
  bare element names `_reset_names_to_element` assigns to every unmapped
  atom, since the repair stage looks atoms up by name; (d) that the
  requested `charge_method` matches the provenance record of any cached
  parameterization of the same name -- the build itself now rejects a
  mismatch, but reporting it in the pre-flight is cheaper than discovering
  mid-run that half the molecules need re-parameterizing. Building the
  cyanate-ester bridge series meant doing (a) and (b) by hand in a throwaway
  RDKit script, which is exactly the work a user should not have to
  reinvent.
- **Generated topologies cannot be compared byte-wise, because ParmEd
  stamps them.** Every `.top` htpolynet writes opens with a ParmEd header
  recording the invoking user, the host, and the date:

      ;   File TAZ.top  was generated
      ;   By user: cfa (1000)
      ;   On host: panacea.chemeng.drexel.edu
      ;   At date: Fri. May  5 15:55:38 2026

  So two physically identical parameterizations never hash the same, and the
  obvious check -- "did these two builds produce the same parameters for the
  shared monomers?" -- returns a false difference. The calibration study hit
  this on its bridge series and nearly reported the series confounded on the
  strength of an md5; the fix on their side was to strip comment lines before
  comparing, which every user will have to reinvent. Note the header is
  itself provenance, but the wrong kind: it records *when and where* rather
  than *what directives*, which is what the `parm` record now covers, and it
  actively prevents the comparison you would want. The `.itp` files carry no
  such header and the `parm` records are JSON with sorted keys, so both
  already compare cleanly. Worth either normalizing the `.top` header away or
  shipping a comparison helper; this belongs with the manifest entry below,
  since both are about being able to answer "is this the same build?".

- **`-lib` is read-only, and nothing says so.** `pfs.checkout()` and
  `pfs.exists()` consult the `-lib` user library first, then the user cache,
  then the system library -- but `pfs.checkin()` writes unconditionally to the
  user cache, and `UserLibrary` has no `checkin()` method at all. So pointing
  a run at `-lib somewhere` redirects where it *reads* parameterizations from
  while leaving where it *writes* them untouched. That asymmetry is invisible
  from the flag, from `--help`, and from the docs, and it is a natural thing
  to get wrong: a user who passes `-lib` for provenance reasonably concludes
  their products are being contained there. Either `checkin()` should prefer
  the user library when one is configured, or the flag and docs should say
  plainly that it governs lookup only. Verified empirically 2026-08-23: with
  `userlibrary` set, `pfs.checkin()` still landed the file in the user cache.

  What makes this more than a naming problem is that the writes are silent
  and cumulative. Nothing logs them, nothing warns, and a run that is
  quietly depositing molecules into a shared library looks identical to one
  that is not -- the only way to discover it is to audit mtimes, which
  nobody does unprompted. The calibration study ran three sweeps believing
  `-lib` contained it, and would have added roughly seventy entries to
  `~/.htpolynet` across its remaining bridges; it was caught by reading
  `checkin()`, not by anything the tool said. Whatever the fix, a run should
  be able to say where its parameterizations went -- which is the same
  requirement as the build manifest below, approached from the write side
  rather than the read side. The two may well be one item: *where did this
  come from, and what produced it*.

- **No way to run without writing to the user library.** `pfs.checkin()`
  declines to *replace* an entry unless `--force-checkin` is given, but it
  always *writes* one the library does not yet hold, so any run adds every
  molecule name it produces to `~/.htpolynet`. The flag's help text said
  "force check-in of generated parameter files to the system library", which
  reads as though check-in happens only with the flag, and it named the wrong
  library; that wording is fixed, but the missing capability is real. The
  calibration study wanted exactly this: a way to develop against a config
  without its intermediate products accumulating in a library shared with
  other work. Today the only lever is pointing `HTPOLYNET_CACHE` elsewhere,
  which is a blunt instrument because it also hides the entries you *do* want
  to reuse. A `--no-checkin` flag threaded through
  `Runtime._checkin_parameterization()` would cover it in a few lines.

- **Nothing durable records that a build reused parameterizations of
  unverified provenance.** The parameterization stage now warns per molecule
  and again in a block at the end of the stage, but both live only in the
  log, and a log is the first thing discarded. Someone reading a result six
  months later -- or a reviewer asking what a published network was actually
  parameterized with -- has no artifact to check. htpolynet writes no build
  manifest today; `profile.json` holds timings only, and the diagnostic log
  is the log. A small `build-manifest.json` in the project directory listing
  each molecule, its origin (`newly parameterized` / `previously
  parameterized`), and its provenance record where one exists would carry
  that, and would be worth more than this one flag: it is also the natural
  home for the config hash, the htpolynet and AmberTools versions, and the
  seed (today in `seed.txt`). Raised by the calibration study, which caught the
  original cache bug from a wall-clock anomaly rather than from any log line.
  See also the `-lib` entry above: "a run should be able to say where its
  parameterizations went" and "a result should be able to say what produced
  it" are the same requirement from two directions, and a manifest that
  recorded the check-in destination would answer both.

- **A cached parameterization is not checked against the input structure
  it was built from.** The provenance record added alongside the cache now
  covers `charge_method`, `net_charge` and `atom_type` -- everything in the
  AmberTools invocation -- but not the structure antechamber consumed. So
  editing `lib/molecules/inputs/TAZ.mol2` and re-running still reuses the
  parameterization of the *old* geometry, silently, exactly as the charge
  method used to. Hashing the input would close it, and for a monomer that
  is easy: `Molecule.parameterize()` has the input file in the working
  directory at the moment it runs. Two things stopped it going in with the
  rest: (a) a molecule built by a reaction has no stable input to hash --
  `generate()` writes its mol2 from the merged reactant TopoCoord, whose
  coordinates vary run to run, so hashing it would make every generated
  molecule a permanent cache miss; the hash would have to be recorded only
  for `origin == 'unparameterized'` monomers and compared only when both
  sides carry one. (b) `Runtime._cached_parameterization_mismatch()` runs
  before `generate()` checks the input structure out, and `pfs` has no way
  to resolve a library file to an absolute path without copying it into the
  working directory -- `checkout()` always copies. A `pfs.locate(filename)`
  returning the resolved source path across user library, user cache and
  system library is the missing piece, and is worth having on its own.

- **Drop the pre-3.5 matplotlib fallback** in `analysis/plot.py`'s
  `_get_cmap()` once `matplotlib>=3.6` is a safe floor; the
  `matplotlib.colormaps` registry is then always present.

- **The 18 postsim TODO placeholders are the last unfinished tutorial work.**
  Every one of the seven `postsim.rst` pages carries `**TODO:** insert the
  rho_v_ns.png plots`, `**TODO:** insert tg.png` and `**TODO:** report the
  fractional free volume`, and `6-cyanate-ester/monomers.rst` still wants a
  `pics/TAZ.png`. These are unfinished rather than stale: nothing in them is
  wrong, the numbers and figures were simply never produced. Filling them
  needs real compute -- `htpolynet postsim` runs, which the 2026-09-08 example
  sweep did not do, since it ran `htpolynet run` only.

- **Tutorial timings are hardware-dependent and nothing said so until now.**
  The stage tables in examples 4, 5 and 6 were rewritten on 2026-09-09 from
  measured 24-core runs and now say "on 24 cores". Before that, example 5's
  table quoted ~12 hours from a 16-core run of an earlier configuration of
  that example, against 3h45m measured now -- and its iteration count was 15
  against 9 measured, which is a real behavior change rather than hardware.
  Whatever replaces this should either state the machine or stop quoting
  absolute times.

- **`htpolynet analyze` has no MSD stage, and one would have to be written
  carefully.** A user asked for an MSD workflow on a DGEBA/PACM network
  (2026-09-12), and the only thing to point them at was `gmx msd` directly.
  The trap for whoever adds one: `gmx msd` defaults to `-rmpbc`, which tries to
  make each molecule whole every frame, and for a periodic network that is
  impossible. It does not fail -- it prints "inconsistent shifts" and silently
  inflates the MSD, by about 2.4x at 100 ps on example 3 (0.379 against 0.154
  nm^2). The correct recipe is `trjconv -pbc nojump` and then
  `gmx msd -normpbc`. Avoid `-nopbc`, which segfaulted `gmx msd` in GROMACS
  2025.4. `-mol` is meaningless, since the whole network is one molecule. The
  documented recipe is on the "Analyzing Trajectories of Periodic Networks"
  page.

  Relatedly, the existing `freevolume` stage passes no `-normpbc`, so it also
  prints the warnings. For free volume they are harmless -- 0.211 +/- 0.007
  with default settings against 0.210 +/- 0.006 with `-normpbc` -- but they are
  noise a user will reasonably worry about. Adding `-normpbc` to its defaults
  would silence them; it is not done yet because `Analyze`'s option dict
  expects key/value pairs, and a bare boolean flag needs checking there.

- **Two published limits, from a user and a rival tool.** Orszulak *et al.*,
  *Eur. J. Pharm. Biopharm.* 207, 114581 (2025), built linear and star PVP
  with htpolynet but could not reach a 38 kDa chain: "Obtaining the linPVP38k
  system by HTPolyNet would be difficult for the reasonable system size for
  simulation purposes, therefore we have decided to make smaller systems but
  with proportions reflecting experimental systems". Long linear chains are
  a real use case that the iterative capture-radius cure handles poorly, and
  nobody has measured where it stops being practical. SuSi (Naranjo *et al.*,
  2025), a rival generator, says htpolynet "excels at constructing
  thermosetting networks but assumes predefined polymerization chemistries and
  is limited to specific force fields". The force-field half is accurate (GAFF
  only), and is the larger obstacle to new users. Gholami *et al.*, *Adv.
  Mater.* 36 (2024), used "a modified version" of the algorithm without saying
  what they changed; asking them could show what users need that is missing.
  All three quotes are in the library's findings files.

### From the 2026-12-02 codebase audit: features a user would expect

Found by a read-only review of the CLI, schema, docs and code against what a
careful user of a network builder would look for; none was on this ROADMAP
before.  The cheap ones are marked; the "build" items share one design and
should be done together.

- **The build summary has no build manifest.**  `final-results/summary.yaml`
  (2.19.x) records the version, config name and seed, but not the config's
  hash, the GROMACS/AmberTools versions, or which parameterizations were reused
  from a library; that is the manifest proposed under "Nothing durable records
  that a build reused parameterizations", and the summary is where it belongs.
  It also has no unreacted-monomer count: telling a leftover monomer from a
  small oligomer needs each monomer's atom count matched to the molecules, not
  just the molecule sizes it records now.  Small.

- **`postsim` and `analyze` configs are not validated.**  An unknown key is now a
  warning (2.19.x) instead of an INFO line, but the default still runs.  They
  should go through ycleptic schemas like `run` configs do.  Small to medium.

- **Reusing a `-proj` name resumes from its checkpoint without `-restart`.**
  For an existing named directory `do_workflow` reads the checkpoint and
  `do_cure` resumes from `cure_state.yaml` whatever the flag says, without the
  EXPERIMENTAL warning or any check that the config is unchanged.  Read from the
  code, not run.  Either refuse an existing directory without `-restart`, or say
  loudly that it is resuming.  Small.

- **No network characterization beyond bond conversion.**  Gel and sol fraction
  (by mass), crosslink density, molecular weight between crosslinks, dangling-end
  fraction and cycle rank are the numbers a reviewer asks for; `plots build -c`
  gives cluster sizes in molecules, and `plots build -n` (`mwbxl`) is fixed to
  example 2's GMA/STY names.  The connectivity graph is already built for those
  plots.  Medium.

- **No export beyond GROMACS.**  ParmEd is already a runtime dependency, so Amber
  prmtop/inpcrd, CHARMM PSF and PDB/mmCIF from `final.top`/`final.gro` are nearly
  free; LAMMPS data files are more work.  Small (ParmEd formats) to medium.

- **No thermal expansion coefficient from the Tg ladder.**  `tg.csv` (2.19.x)
  records the glassy and rubbery slopes of density against temperature, which
  give the volumetric CTE above and below Tg (alpha = -(1/rho) d rho/dT, at a
  stated temperature), but `plots post` does not report one.  The deform stage
  traces only Box-X and Pres-XX, so no Poisson ratio; there is no bulk modulus.
  Small (CTE) to medium.

- **`postsim` cannot resume.**  Every stage reruns from its inputs, with no
  `-cpi`; a walltime kill partway through a 141-rung ladder loses all of it,
  which is why htpolynet-sweep splits ladders across jobs.  Medium.

- **No control over disk use.**  `drag-*.mdp`/`relax-*.mdp` write full-precision
  `.trr` frames every 50 steps in every cure iteration and nothing removes them;
  the user guide says nothing about disk.  A `--keep-trajectories` (default off
  for iteration subdirectories) or an `nstxout: 0` default would bound it.
  Small to medium.

- **No cure progress or ETA.**  The per-iteration line gives conversion only;
  iterations-so-far versus `max_iterations`, bonds per iteration and wall time
  per iteration would give an estimate.  Small.

- **No property-versus-conversion series from one build.**  Tg or E against
  conversion needs N independent builds today; snapshots at chosen conversions,
  or continuing a finished build to a higher target, would give it from one.
  Medium to large.

- **No documented Python API.**  `Runtime` depends on global `pfs_setup` state and
  nothing in the docs shows `import htpolynet`.  Medium.

## Example depot

- **Example 6's postcure anneal peaks too close to *T*:sub:`g` to relax the
  network, and the fix is not simply "run it longer".** Measured on four
  independent BPA builds: the postcure NPT plateau gives 1.1712 ± 0.0029
  g/cm³ where the same systems melted and slowly re-cooled give 1.1983 ±
  0.0037 g/cm³ -- 2.31% apart, with the plateau 2.6-2.8% below experiment
  and the re-cooled value within 1%. The plateau is an under-relaxed
  structure.

  The mechanism, and the reason the obvious fix is the wrong one: the
  example anneals at a 500 K peak, and the measured *T*:sub:`g` for this
  system is 487.9 K. That is 12.1 K above the glass transition, for 80 ps.
  The Tg ladder that produced the relaxed value spent 15,785 ps above
  *T*:sub:`g`, peaking 112 K above it -- 197x the time, in the regime where
  a crosslinked network actually moves. Lengthening an anneal that sits 12 K
  above *T*:sub:`g` extends a process that barely moves anything, so the
  lever is the peak temperature, not the duration.

  **But raising the peak is unlikely to close the gap entirely.** Two
  structures of the same network were held for 5 ns at a 480 K setpoint
  that thermostatted to 477.1 K -- about 11 K *below* the measured
  *T*:sub:`g`, and far longer than the 80 ps the example spends near it.
  Relaxation there is fast at first and then stops: about 87% of an
  initial 34.8 kg/m³ density gap -- the gap measured over the first 200 ps
  -- closes within 3 ns, and the remaining 4.25 kg/m³ persists at
  7.2 sigma, with a last-half trend of +0.030 kg/m³/ns, i.e. not decaying.
  (State the baseline and the window whenever this number is quoted: the
  same data give 83.5-87.8% across the defensible choices of each, so a
  bare percentage is not a fact.)  So heat and time buy most of the
  relaxation quickly and then buy nothing, and a residual difference
  survives that a longer anneal at this scale does not appear able to
  remove.  Whatever replaces the current anneal should
  therefore be argued as a large improvement, not as a fix; an entry
  promising equilibration would oversell what was measured.

  Note what that hold also says about *T*:sub:`g` itself: **relaxation does
  not switch off at the glass transition**, it slows continuously through
  it.  A transition 20-34 K wide by experiment means 11 K below
  *T*:sub:`g` is inside the transition, not deep in the glass, so fast
  early relaxation there is expected rather than anomalous.  This does not
  soften the argument above -- the 197x figure is unchanged and a peak well
  clear of the transition is still the lever -- but it does mean *T*:sub:`g`
  is a soft kinetic boundary for this material, which any protocol
  expressed relative to it has to accommodate.

  **Untested.** Nobody has yet built with a hotter anneal and compared it
  against the melt-and-recool value, which is the experiment that would
  settle it; the argument above is mechanism, not measurement. That is why
  the example is documented rather than changed. Raising the peak also costs
  wall-clock in a tutorial that should stay small, so the test needs to
  report both whether it works and what it costs.

  The general problem is worth more than the instance: **any protocol whose
  relaxation depends on being above *T*:sub:`g` is fragile when *T*:sub:`g`
  is unknown at configuration time**, which it always is -- you cannot know
  it before building the thing. A fixed absolute peak temperature is a guess
  that happens to be right or wrong per chemistry, silently. Something
  expressed relative to an estimated or measured *T*:sub:`g`, or a postcure
  that measures *T*:sub:`g` and then anneals accordingly, would be robust
  where an absolute number is not. That is a real design change, not a
  config edit.

  Raised by the calibration study, which had already published the
  pessimistic density before catching it -- the failure mode is reporting a
  protocol artifact as a force-field result.

- **Example 5 is still not laptop-scale.** The `68d81fb` retune cut the
  monomer pool to make HTPB/IPDI "fit in a reasonable wall time on a
  laptop", but a validation run on 16 CPU cores took **10h17m** — about
  ten times any other example (the next longest, PACM/DGEBA, was 2h15m).
  The cost is structural: densification starts at 10 kg/m³ in a 27 nm box
  and needs all 50 NPT repeats to compress geometrically (a steady 2.9%
  box-side reduction per repeat) up to ~860 kg/m³, and the cure stage then
  does drag/relax on long chains. Worth revisiting whether the low
  starting density is really necessary, or whether the example can start
  denser with a shorter densification.


- **More cyanate-ester variants.** Example 6 covers bisphenol-A
  dicyanate. The same reaction and repair machinery carries over to other
  bisphenol bridges with only a SMILES swap in `constituents` — bisphenol
  F (methylene), bisphenol E (methylethylidene), hexafluorobisphenol A,
  thioether, sulfone, dicyclopentadiene. A homologous series would
  exercise the repair stage across chemistries and give the tutorials a
  structure-property story.


- **Every template is parameterized with its new bonds still about 2.2 A long, and
  whether that matters outside ring closures is unverified.**  htpolynet records a
  reaction's bonds and only relaxes the geometry after parameterization, so antechamber
  always sees a product whose new bonds are stretched -- a styrene dimer as much as a
  triazine.  For ring closures this was measured to be badly wrong (0.21 e per ring
  carbon; see the CHANGELOG for 2.11.1) and is now fixed by relaxing those templates
  first.  For an ordinary one-bond condensation nobody has checked.  The honest test is
  not the output mol2, because antechamber echoes its input coordinates into it: it is
  to parameterize a dimer template both as built and after relaxing it, and compare the
  charges near the new bond.  If they differ materially, the same relaxation should be
  applied to every product, which would move the charges of every template htpolynet has
  ever built -- so it wants measuring before it is done, and a deliberate decision about
  reproducibility against published results.
