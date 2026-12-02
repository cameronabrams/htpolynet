"""Runs a ring-closing cure: cyclotrimerization rather than pairwise crosslinking.

CURE forms one bond at a time between two reactants, growing a search radius until
enough candidates appear.  A cyclotrimerization forms three bonds among three groups
at once, and the ring has to be pulled shut before any of them exists, so the loop is
its own.  Everything else is shared: the same templates, the same relaxation and
equilibration machinery, the same postcure path.

What one iteration does:

1. find the triangles of unreacted groups whose three new bonds are all short enough
   (:mod:`htpolynet.cure.triplesearch`), and pack them so no group is used twice;
2. restrain all three pairs of every chosen ring and walk the restraints down to a
   bond length, which is what makes the ring closable at all;
3. form the bonds, splice the trimer template over each ring's three residues
   (:mod:`htpolynet.core.productsplice`), and settle the charge per molecule;
4. relax, and count the groups consumed.

Author: Cameron F. Abrams <cfa22@drexel.edu>
"""
import logging
import os

import numpy as np
import yaml

from ..analysis.plot import trace
from ..core import projectfilesystem as pfs
from ..core.productsplice import map_product_from_template
from ..cure.triplesearch import (_mic, bonds_by_atom, candidate_triples, drop_threaded,
                                 reactive_sites, residue_map, ring_threading_bonds,
                                 rings_threaded_by, select_disjoint, site_name_maps)
from ..geometry.ring import Ring
from ..external.gromacs import mdp_modify, stage_nsteps
from ..repair.topology_surgery import neutralize_touched_fragments

logger = logging.getLogger(__name__)


def _ring_atoms(bdf, triple):
    """The six atoms of one formed ring, in cyclic order.

    ``triple_bonds_dataframe`` writes a triple's three new bonds in the cycle order
    ``candidate_triples`` chose -- (a,b), (b,c), (c,a) -- as (donor of the first group,
    acceptor of the second).  Each group's own donor and acceptor are already bonded to
    each other, so reading the rows out as ai, aj, ai, aj, ai, aj walks the ring.
    """
    rows = bdf[bdf['triple'] == triple]
    ring = []
    for r in rows.itertuples():
        ring.extend((int(r.ai), int(r.aj)))
    return ring


def _triple_key(donors):
    """A ring's identity, in terms that survive from one iteration to the next.

    A triple is held as row numbers into the site table, and that table is rebuilt
    every iteration and shrinks as groups react, so those numbers name a different
    ring next time.  The three donor atoms do not move: one per group, unique to it,
    and fixed for the life of the system.

    The two ring orientations deliberately share a key.  :func:`candidate_triples`
    scores both and keeps the better one, so the orientation that was declined is the
    better one, and the other would have farther to go.
    """
    return frozenset(int(d) for d in donors)


class RingCureState:
    """How far a ring cure has got, and enough to resume it."""

    def __init__(self, iteration=1, rings=0, groups_consumed=0, radius_index=0, total_groups=0):
        self.iter = iteration
        self.rings = rings
        self.groups_consumed = groups_consumed
        self.radius_index = radius_index
        self.total_groups = total_groups

    def to_yaml(self, filename):
        """Writes this state's attributes to a YAML file.

        Args:
            filename (str): name of file to write
        """
        with open(filename, 'w') as f:
            yaml.dump(self.__dict__, f)

    @classmethod
    def from_yaml(cls, filename):
        """Reads a state written by :meth:`to_yaml`.

        Args:
            filename (str): name of file to read

        Returns:
            RingCureState: the state
        """
        with open(filename) as f:
            d = yaml.safe_load(f)
        # the attribute reads better as .iter, which is not what the constructor calls it
        d['iteration'] = d.pop('iter', 1)
        return cls(**d)

    @property
    def conversion(self):
        """Fraction of reactive groups consumed, which is what this chemistry reports.

        A cyclotrimerization consumes three groups per ring, so conversion is counted
        in groups rather than bonds -- the quantity experiments measure, and the one a
        bond count has to be mapped onto in the pre-formed-triazine route.
        """
        return self.groups_consumed / self.total_groups if self.total_groups else 0.0


class RingController:
    """Drives a cure whose reaction closes a ring."""

    defaults = {
        'search_radius': 0.5,
        'radial_increment': 0.05,
        'max_radius': 0.0,          # 0 -> half the shortest box vector
        'max_iterations': 100,
        'desired_conversion': 0.95,
        'max_rings_per_iteration': 0,
        'min_rings_per_iteration': 4,
        'min_ring_fraction_per_iteration': 0.0167,
        'reject_threaded_rings': True,
        'prefilter_threaded_candidates': False,
        'reject_new_threading': True,
        'same_molecule': False,
        'same_residue': False,
        'relax': [{'ensemble': 'min'},
                  {'ensemble': 'nvt', 'temperature': 600, 'nsteps': 1000},
                  {'ensemble': 'npt', 'temperature': 600, 'pressure': 1, 'nsteps': 2000}],
        'settle': [{'ensemble': 'min'},
                   {'ensemble': 'nvt', 'temperature': 300, 'nsteps': 2500}],
        'equilibrate': {'ensemble': 'npt', 'temperature': 300, 'pressure': 1,
                        'ps': 100, 'repeat': 0},
        'closure': {'nstages': 8, 'target': 0.15, 'kb': 300000.0, 'max_accept': 0.30,
                    'equilibration': [{'ensemble': 'min'},
                                      {'ensemble': 'nvt', 'temperature': 600, 'nsteps': 1000}]},
    }

    def __init__(self, ringdict=None, state=None):
        d = dict(self.defaults)
        d.update(ringdict or {})
        d['closure'] = {**self.defaults['closure'], **(d.get('closure') or {})}
        self.dicts = d
        self.state = state or RingCureState()
        self.rings_df = None
        self.declined = set()

    # ---- what the loop decides, all of it testable without MD ----

    def setup(self, total_groups, max_radius):
        """Records the system's total reactive groups and, unless configured, the largest search radius.

        Args:
            total_groups (int): reactive groups in the system, counted reacted or not
            max_radius (float): search-radius ceiling in nm, used when ``max_radius`` is 0
        """
        self.state.total_groups = total_groups
        if not self.dicts['max_radius']:
            self.dicts['max_radius'] = max_radius

    @property
    def radius(self):
        """Current search radius, grown by whole increments as iterations fail."""
        r = self.dicts['search_radius'] + self.state.radius_index * self.dicts['radial_increment']
        return min(r, self.dicts['max_radius']) if self.dicts['max_radius'] else r

    def is_cured(self):
        """True when the target conversion is reached or the iterations run out."""
        if self.state.conversion >= self.dicts['desired_conversion']:
            logger.info(f'Ring cure reached conversion {self.state.conversion:.3f}')
            return True
        if self.state.iter > self.dicts['max_iterations']:
            logger.info(f'Ring cure stopped after {self.dicts["max_iterations"]} iteration(s) '
                        f'at conversion {self.state.conversion:.3f}')
            return True
        return False

    def widen(self):
        """Grows the search radius after an iteration that found nothing.

        Returns:
            bool: False if there is room to grow, True if the radius is at its limit
                and the cure is therefore finished
        """
        if self.radius >= self.dicts['max_radius']:
            logger.info(f'No rings found at the maximum search radius {self.radius:.3f} nm')
            return True
        self.state.radius_index += 1
        logger.info(f'No rings found; widening the search to {self.radius:.3f} nm')
        return False

    def ring_floor(self):
        """How many rings an iteration should find before it stops widening.

        The pairwise cure grows its radius within an iteration until it has at least
        ``min_bonds_per_iteration`` bonds; this is the same rule counted in rings.
        Widening only when an iteration finds *nothing* is not enough: a rigid monomer
        keeps yielding one or two rings at the starting radius, so the radius never
        grows and the cure runs out of iterations far short of its target.  Measured on
        150 bisphenol A dicyanates, that is conversion 0.40 in eight iterations rather
        than the 0.60 asked for.

        The floor is the larger of ``min_rings_per_iteration`` and
        ``min_ring_fraction_per_iteration`` of the rings the whole system could form.  A
        count alone does not scale with the box: at a given concentration of unreacted
        groups a box 8 times larger finds 8 times the candidates, never drops below a floor
        of 4, never widens, and so never reaches the macrocycles a cyanate ester needs
        beyond 75 % conversion.  Example 6 at 2880 monomers stalled at 0.75 that way
        (htpolynet-sweep, 2026-11-09).  The default fraction, 0.0167, gives 4 at the 360
        monomers the floor of 4 was set on, and 32 at 2880.

        The floor is clamped against the rings still needed to reach the target, so the
        last iteration does not widen in search of rings it would decline to form.
        """
        remaining = self.dicts['desired_conversion'] * self.state.total_groups - self.state.groups_consumed
        needed = max(1, int(np.ceil(remaining / 3.0)))
        scaled = int(np.floor(float(self.dicts.get('min_ring_fraction_per_iteration', 0.0))
                              * self.state.total_groups / 3.0 + 1.e-9))
        floor = min(max(int(self.dicts['min_rings_per_iteration']), scaled), needed)
        if self.dicts['max_rings_per_iteration']:
            floor = min(floor, int(self.dicts['max_rings_per_iteration']))
        return max(1, floor)

    def search(self, adf, positions, box, resname, groups, bonds_of=None):
        """Finds and packs this iteration's rings, widening the radius until it has enough.

        Args:
            adf (pandas.DataFrame): the system's atoms
            positions (dict): global atom index -> position
            box (array-like): box diagonal
            resname (str): residue carrying the reactive groups
            groups (iterable): (donor, acceptor) atom-name pairs
            bonds_of (dict): atom -> the bonds it belongs to, for threading rejection;
                omit it to skip that check

        Returns:
            tuple: (sites, chosen) -- the groups considered and the rings accepted
        """
        sites = reactive_sites(adf, resname, groups=groups)
        floor = self.ring_floor()
        while True:
            cands = candidate_triples(sites, positions, self.radius, box,
                                      same_molecule=self.dicts['same_molecule'],
                                      same_residue=self.dicts['same_residue'])
            if self.dicts['prefilter_threaded_candidates'] and bonds_of:
                cands, threaded = drop_threaded(cands, sites, positions, bonds_of, box)
                if threaded:
                    logger.info(f'Iteration {self.state.iter}: rejected {threaded} '
                                f'candidate ring(s) that would close around an existing '
                                f'bond')
            allowed = self._drop_declined(cands, sites)
            chosen = select_disjoint(allowed, max_triples=self.dicts['max_rings_per_iteration'])
            passed = len(cands) - len(allowed)
            # concentration, not count, is what decides whether a fixed radius finds
            # enough candidates -- log it or the widening looks arbitrary in a cure
            # whose box is moving
            volume = float(np.prod(np.asarray(box, dtype=float)))
            conc = len(sites) / volume if volume > 0 else float('nan')
            logger.info(f'Iteration {self.state.iter}: {len(sites)} unreacted group(s) '
                        f'({conc:.4f} per nm^3), '
                        f'{len(cands)} candidate ring(s) within {self.radius:.3f} nm'
                        + (f' ({passed} passed over as already failed)' if passed else '')
                        + f', {len(chosen)} accepted')
            if len(chosen) >= floor or self.radius >= self.dicts['max_radius']:
                if not chosen and cands and self.declined:
                    # the memory is now the only thing keeping this iteration idle, and
                    # the groups have moved since they were declined; try them again
                    logger.info(f'Iteration {self.state.iter}: every ring in reach has '
                                f'failed before; forgetting {len(self.declined)} of them '
                                f'and offering them again')
                    self.declined.clear()
                    chosen = select_disjoint(cands,
                                             max_triples=self.dicts['max_rings_per_iteration'])
                return sites, chosen
            self.state.radius_index += 1
            logger.info(f'Radius increased to {self.radius:.3f} nm '
                        f'({len(chosen)}/{floor} ring(s) so far)')

    def _drop_declined(self, cands, sites):
        """Passes over the triples this cure has already failed to pull shut.

        A declined ring leaves its three groups unreacted by design, and the next search
        offers them again -- so a rigid endgame proposes the same triples, runs the same
        closure ladder, and declines them again.  Measured at conversion 0.97 with 24
        groups left: nine iterations running, 77 declines, about 67 s apiece, before one
        triple finally closed and the cure finished at 0.971.

        A preference, not a prohibition, because the geometry between one decline and the
        next search is not identical -- the inter-iteration relaxation moves the groups,
        which is how that cure escaped.  Skipping a triple saves a ladder that would
        almost certainly fail; refusing it outright would have ended that cure three
        iterations early.  :meth:`search` therefore lifts the whole memory rather than
        come back empty-handed.
        """
        if not self.declined:
            return cands
        return [c for c in cands
                if _triple_key(sites.at[a, 'donor'] for a in c[1]) not in self.declined]

    def record(self, chosen):
        """Counts the rings formed and the groups they consumed."""
        self.state.rings += len(chosen)
        self.state.groups_consumed += 3 * len(chosen)
        logger.info(f'Iteration {self.state.iter}: {len(chosen)} ring(s), '
                    f'{self.state.groups_consumed} of {self.state.total_groups} groups consumed '
                    f'(conversion {self.state.conversion:.3f})')

    # ---- the parts that need MD ----

    def close_rings(self, TC, bdf, gromacs_dict=None):
        """Pulls every chosen ring shut before any of its bonds exists.

        All three pairs of each ring are restrained together: with no bonds yet, a
        ladder on one pair lets the other two groups drift while it pulls.

        Args:
            TC (TopoCoord): the system
            bdf (pandas.DataFrame): this iteration's bonds, three rows per ring
            gromacs_dict (dict): gromacs directives

        Returns:
            pandas.DataFrame: the pairs, with their final distances
        """
        c = self.dicts['closure']
        work = bdf[['ai', 'aj']].copy().reset_index(drop=True)
        TC.add_length_attribute(work, attr_name='initial_distance')
        logger.info(f'Closing {work.shape[0] // 3} ring(s) from at most '
                    f'{work["initial_distance"].max():.3f} nm over {c["nstages"]} stages')
        TC.Topology.add_restraints(work, typ=6)
        for stage in range(c['nstages']):
            frac = (stage + 1) / c['nstages']
            lengths = work['initial_distance'] + frac * (c['target'] - work['initial_distance'])
            TC.Topology.set_restraint_parameters(work, lengths, c['kb'])
            # the MD reads the topology from disk, so the restraints have to be
            # written out again every stage or the run pulls on nothing
            TC.write_top(f'ringclose-{self.state.iter}-{stage + 1}.top')
            TC.write_gro(f'ringclose-{self.state.iter}-{stage + 1}.gro')
            self._run_stages(TC, f'ringclose-{self.state.iter}-{stage + 1}', c['equilibration'],
                             gromacs_dict or {})
            TC.add_length_attribute(work, attr_name='current_distance')
            logger.debug(f'ring-close stage {stage + 1}/{c["nstages"]}: '
                         f'max {work["current_distance"].max():.3f} nm')
        TC.Topology.remove_restraints(work)
        TC.add_length_attribute(work, attr_name='final_distance')
        worst = work['final_distance'].max()
        logger.info(f'Rings closed to at most {worst:.3f} nm (target {c["target"]:.3f})')
        return work

    def accept(self, bdf, work, chosen):
        """Drops any ring the closure ladder could not actually pull shut.

        Late in a cure the matrix is rigid enough that a ring sometimes stops well short
        -- one batch at conversion 0.95 ended 0.327 nm apart against a target of 0.150.
        Forming the bond anyway leaves it long: two ring bonds survived relaxation and a
        500 K anneal still 2.6 A apart, strained but stable, which is a defect the
        network then carries for good.

        Declining costs almost nothing.  The groups stay unreacted and are offered again
        next iteration, by which time the neighborhood has moved; only if they can never
        close does the cure lose them, which is the right outcome.

        The combination itself is recorded for :meth:`_drop_declined`, which prefers not
        to spend another ladder on it while any untried ring is in reach.  That is what
        a rigid endgame otherwise does: nine iterations running, 77 declines, the same
        few triples every time.

        Args:
            bdf (pandas.DataFrame): this iteration's bonds, three rows per ring
            work (pandas.DataFrame): the same pairs with their final distances
            chosen (list): the rings the search accepted

        Returns:
            tuple: (bdf, chosen) keeping only the rings that closed
        """
        limit = self.dicts['closure']['max_accept']
        if not limit:
            return bdf, chosen
        worst = work['final_distance'].to_numpy().reshape(-1, 3).max(axis=1)
        keep = [n for n in range(len(chosen)) if worst[n] <= limit]
        if len(keep) == len(chosen):
            return bdf, chosen
        for n in range(len(chosen)):
            if n not in keep:
                self.declined.add(_triple_key(bdf[bdf['triple'] == n]['ai']))
                logger.info(f'Iteration {self.state.iter}: declining a ring still '
                            f'{worst[n]:.3f} nm from closing (limit {limit:.3f} nm); its '
                            f'groups stay unreacted, and this combination waits until '
                            f'nothing untried is in reach')
        return self._keep_rings(bdf, chosen, keep)

    def _keep_rings(self, bdf, chosen, keep):
        """Reduces a bond table and its ring list to `keep`, renumbered contiguously.

        ``form_rings`` zips its residue and name maps against the triple column, so a
        gap would silently misalign them.
        """
        if len(keep) == len(chosen):
            return bdf, chosen
        renumber = {old: new for new, old in enumerate(keep)}
        bdf = bdf[bdf['triple'].isin(keep)].copy()
        bdf['triple'] = [renumber[t] for t in bdf['triple']]
        return bdf.reset_index(drop=True), [chosen[n] for n in keep]

    def reject_threaded(self, TC, bdf, chosen):
        """Drops a ring that has an existing bond through it, at the geometry it will
        actually be formed at.

        This is the authoritative threading test, and it runs here rather than at
        candidate time because here the question is unambiguous: the ladder has pulled
        the loop down to nearly its final size, so what is inside it now is what the
        triazine will enclose.

        The candidate-time screen surveys a much larger region.  A formed triazine has a
        circumscribed radius of about 1.37 A, near enough rigid across 233 of them, while
        a candidate loop is three groups a search radius apart -- nine times the enclosed
        area at a 1.0 nm radius and over twenty at 1.6 nm, which is where a cure spends
        its late iterations.  Threading would be preserved through the shrink if nothing
        moved, but the ladder runs six stages of NVT at 600 K and bonds move while the
        loop contracts, so a bond inside the candidate loop need not still be inside at
        closure.  Hence a cheap screen there, off by default, and the real test here.

        Args:
            TC (TopoCoord): the system
            bdf (pandas.DataFrame): this iteration's bonds, three rows per ring
            chosen (list): the rings that survived the closure ladder

        Returns:
            tuple: (bdf, chosen) keeping only the rings nothing is threaded through
        """
        if not self.dicts['reject_threaded_rings'] or not chosen:
            return bdf, chosen
        A = TC.Coordinates.A
        positions = {int(r.globalIdx): np.array([r.posX, r.posY, r.posZ])
                     for r in A.itertuples()}
        bonds_of = bonds_by_atom(TC.Topology.D['bonds'])
        box = TC.Coordinates.box.diagonal()
        keep = []
        for n in range(len(chosen)):
            ring = _ring_atoms(bdf, n)
            threading = ring_threading_bonds(ring, positions, bonds_of, box)
            if threading:
                ai, aj = threading[0]
                logger.info(f'Iteration {self.state.iter}: declining a ring that would '
                            f'close around bond {ai}-{aj}; threading it would trap that '
                            f'monomer for good, since escaping needs a bond to break')
                continue
            keep.append(n)
        return self._keep_rings(bdf, chosen, keep)

    def _system_rings(self, TC, positions, box):
        """The system's known rings, with a centroid each for cheap proximity filtering.

        ``Topology.rings`` is built once per molecule template and replicated; nothing
        updates it during a cure, which is why :meth:`form_rings` now registers each
        triazine it makes.  Before that it held only the rings monomers were built with
        --- overwhelmingly phenyls.
        """
        out = []
        for r in getattr(TC.Topology, 'rings', []) or []:
            idx = [int(x) for x in r.idx]
            if len(idx) < 3 or any(i not in positions for i in idx):
                continue
            anchor_pos = positions[idx[0]]
            pts = np.array([anchor_pos + _mic(positions[i] - anchor_pos, box) for i in idx])
            out.append((idx, pts.mean(axis=0)))
        return out

    def threading_census(self, TC, bdf, chosen):
        """What the participating monomers' bonds already thread, per candidate ring.

        Taken before the closure ladder and again after it, so only threadings the drag
        *created* count against a candidate.  Without the before-picture a monomer that
        arrived from packing already threaded through a phenyl would be refused every
        reaction forever, silently, and htpolynet-study found one of those.

        Returns:
            dict: triple number -> set of (ring key, bond) currently threaded
        """
        if not self.dicts['reject_new_threading'] or not chosen or bdf.empty:
            return {}
        A = TC.Coordinates.A
        positions = {int(r.globalIdx): np.array([r.posX, r.posY, r.posZ])
                     for r in A.itertuples()}
        box = np.asarray(TC.Coordinates.box.diagonal(), dtype=float)
        rings = self._system_rings(TC, positions, box)
        if not rings:
            return {}
        centroids = np.array([c for _, c in rings])
        bonds_of = bonds_by_atom(TC.Topology.D['bonds'])
        res_atoms = {}
        for r in A.itertuples():
            res_atoms.setdefault(int(r.resNum), []).append(int(r.globalIdx))

        census = {}
        for t in sorted(set(int(x) for x in bdf['triple'])):
            rows = bdf[bdf['triple'] == t]
            resids = {int(x) for x in rows['ri']} | {int(x) for x in rows['rj']}
            atoms = [a for rn in resids for a in res_atoms.get(rn, []) if a in positions]
            if not atoms:
                continue
            pts = np.array([positions[a] for a in atoms])
            here = pts.mean(axis=0)
            span = float(np.linalg.norm(_mic(pts - here, box), axis=1).max())
            near = np.linalg.norm(_mic(centroids - here, box), axis=1) <= span + 1.0
            bonds = set()
            for a in atoms:
                bonds.update(bonds_of.get(a, ()))
            census[t] = rings_threaded_by(bonds,
                                          [rings[i][0] for i in np.flatnonzero(near)],
                                          positions, box)
        return census

    def reject_new_threading(self, TC, bdf, chosen, before):
        """Drops a ring whose closure ladder pushed a monomer through an existing ring.

        :meth:`reject_threaded` asks whether the new ring would close around a bond.
        This asks the converse: whether dragging these three monomers together has run
        one of *their* bonds through a ring that was already there.  Both happen.
        htpolynet-study scanned ten builds and found the second kind is mostly phenyls,
        which outnumber triazines about six to one here, and that two of three were made
        by the cure rather than by packing -- one appearing in the same iteration as a
        triazine piercing, which is what identifies it as one event.

        Declining does not itself pull the monomer back out, and the relaxation that
        follows does not reliably do it either -- one build declined the same bond at two
        consecutive iterations, so the candidate came back and was refused again rather
        than the threading dissolving.  What declining reliably prevents is the threading
        being made **permanent**: no ring forms around it, so nothing locks it in, and the
        groups go back into the pool.  Measured over twelve builds, none of the declined
        threadings survived into the final structure.

        Args:
            TC (TopoCoord): the system
            bdf (pandas.DataFrame): this iteration's bonds, three rows per ring
            chosen (list): the rings still standing
            before (dict): the census taken before the ladder

        Returns:
            tuple: (bdf, chosen) without the rings that created a threading
        """
        if not self.dicts['reject_new_threading'] or not chosen:
            return bdf, chosen
        after = self.threading_census(TC, bdf, chosen)
        keep = []
        for n in range(len(chosen)):
            created = after.get(n, set()) - before.get(n, set())
            if created:
                ring_key, bond = sorted(created)[0]
                logger.info(f'Iteration {self.state.iter}: declining a ring whose closure '
                            f'pulled bond {bond[0]}-{bond[1]} through the existing '
                            f'{len(ring_key)}-ring at {ring_key[0]}; that monomer would be '
                            f'threaded for good once the ring formed')
                continue
            keep.append(n)
        return self._keep_rings(bdf, chosen, keep)

    def relax(self, TC, gromacs_dict=None):
        """Eases a freshly closed ring's bonds in, and lets the box respond.

        Writes the topology first, as every stage here must: Gromacs reads it from disk,
        and :meth:`form_rings` changes it only in memory.  Until 2.11.5 this stage and
        :meth:`equilibrate` both ran against whatever :meth:`close_rings` last wrote --
        the ladder topology, with its restraints still loaded and the ring bonds not yet
        formed.

        A ring bond is formed at whatever length the closure ladder reached, a good way
        short of the 1.34 A it wants, so the system is strained the moment the bonds
        exist.  CURE relaxes its new bonds for the same reason; without it here, the
        strain is still there when postcure MD starts, and that run dies.

        These stages mirror CURE's ``relax.equilibration`` exactly, and the whole
        sequence is above Tg rather than only its last stage.  The NVT ran at 300 K
        until 2.11.4, which cooled the network between the closure ladder at 600 K and
        the next ladder at 600 K, and would have handed the barostat a configuration
        equilibrated cold -- a good way to measure no densification and conclude the
        constant-pressure stage does not work.

        The last stage is constant-pressure, and above Tg, because a cure that never
        runs NPT cannot densify.  Before this, every ring-cure stage was NVT: measured
        over 22 iterations of a 233-triazine build the box stayed at 5.241 nm to four
        decimals and the density at 1155.9 kg/m3 from first ring to last, with the
        entire volume change deferred to a single postcure NPT.  CURE's density climbs
        through its cure, from about 1085 to 1170.  Cure shrinkage -- 0.0324 ml/g for
        BADCy by Snow -- cannot be reproduced at constant volume by construction, and a
        network formed in a box that cannot respond builds up internal stress with
        nowhere to put it.

        Args:
            TC (TopoCoord): the system
            gromacs_dict (dict): gromacs directives
        """
        # form_rings changed the topology in memory and wrote nothing, so without this
        # the run grompps against the last file on disk -- the ladder topology, whose
        # restraints are still in place and whose ring bonds do not exist yet
        TC.write_top(f'ringrelax-{self.state.iter}.top')
        TC.write_gro(f'ringrelax-{self.state.iter}.gro')
        self._run_stages(TC, f'ringrelax-{self.state.iter}', self.dicts['relax'],
                         gromacs_dict or {})
        logger.info(f'Iteration {self.state.iter}: new ring bonds relaxed')

    def equilibrate(self, TC, gromacs_dict=None):
        """Equilibrates the system at the end of an iteration, as CURE does.

        Identical in shape and in defaults to ``CURE.equilibrate``: NPT at 300 K and
        1 bar for 100 ps, once per iteration, after :meth:`relax`.  It runs
        through the same :meth:`TopoCoord.equilibrate` that the pairwise cure uses, so
        it picks up the plain ``npt.mdp`` with its constraints and 2 fs step, the box
        log, and the density series, rather than reimplementing any of that.

        This is the stage that makes the box *cycle*.  :meth:`relax` ends hot and
        constant-pressure, which expands; without something cold to pull it back the box
        only ever grows.  Measured with `relax` alone and no equilibration, a ring cure's
        box expands thermally for six iterations to +28% in volume and then comes back
        down as the network forms, the two legs nearly cancelling: path 0.4104 nm for a
        net of -0.0038 nm.  Those figures are RETRACTED as of 2.11.5 --- they were
        produced by this stage and :meth:`relax` running against the ladder topology,
        restraints loaded and rings unbonded, so the box was responding to the wrong
        system.  They are left here only because the shape of the argument survives:
        a cure is not just shrinkage -- the hot stages enlarge the
        box and the cold stage pulls it back -- which is why path length rather than net
        is the statistic to look at, and why the surrogate route travels three to nine
        times further in box length than it ends up moving.

        Running hot without this stage is not a disaster; it reaches the same
        conversion.  It is untrustworthy, because 2 ps at 600 K does not equilibrate, so
        what the box does mixes network formation with thermal relaxation that has not
        finished.  It also costs iterations: ``search_radius`` is an absolute length and
        does not scale with the box, so an expanded box encloses fewer groups per sphere
        and a triple is harder to find -- 25 iterations against 22 for the same
        conversion.

        It is also the expensive stage, about 99 s against a 280 s iteration, so it is
        the first place to look when a ring cure is too slow.  Whether 100 ps is the
        right number for either route has never been measured; see ROADMAP.md.

        Args:
            TC (TopoCoord): the system
            gromacs_dict (dict): gromacs directives

        Returns:
            list: the edr basenames produced, empty if equilibration is disabled
        """
        d = self.dicts['equilibrate']
        if not d:
            return []
        # as in relax: grompp reads the topology from disk, so it has to be the one
        # with the rings bonded and the restraints gone
        TC.write_top(f'ringequil-{self.state.iter}.top')
        TC.write_gro(f'ringequil-{self.state.iter}.gro')
        edr_list = TC.equilibrate(deffnm=f'ringequil-{self.state.iter}', edict=d,
                                  gromacs_dict=gromacs_dict or {}) or []
        if d.get('ensemble') == 'npt' and edr_list:
            trace('Density', edr_list,
                  outfile=os.path.join(pfs.proj(),
                                       f'plots/ring-iter-{self.state.iter}-density.png'),
                  yunits=r'kg/m$^3$')
        logger.info(f'Iteration {self.state.iter}: equilibrated')
        return edr_list

    def settle(self, TC, gromacs_dict=None):
        """Relaxes the network one last time before the cure hands it on.

        Every batch of rings but the last is relaxed twice: once by :meth:`relax` as
        soon as its bonds exist, and again -- much harder -- by the next iteration's
        closure ladder, which with the default directives is eight minimizations and 8 ps
        at 600 K against relax's one minimization and 3 ps at 600 K.  The final batch only ever gets the first,
        and whatever the cure ends on goes straight into postcure.

        Measured by htpolynet-study on three 2.11.1 builds, all of which ended on a
        ring-forming iteration, so all of which had been relaxed: bond energy entering
        the anneal tracked how many rings that last iteration formed -- 1, 1 and 4 rings
        for 18849, 26113 and 35959 kJ/mol, against 13619 +/- 226 for a route that enters
        already relaxed.  An inventory of one such structure found five bonds beyond
        2.0 A: one triazine's three ring bonds at 2.24 A, and two monomers whose own
        backbones the ladder had stretched to 2.34 and 3.20 A while pulling their two
        arms toward different rings.  Nothing after the restraints come off relieves
        either, and the strain then has to be absorbed by a 500 K anneal, which is where
        11 of 20 builds died.

        Unconditional on purpose.  The cure has four ways to end -- target reached,
        iterations exhausted, radius exhausted, every ring declined -- and which of them
        leaves strain behind is not worth reasoning about per exit when the remedy is
        this cheap.

        Args:
            TC (TopoCoord): the system
            gromacs_dict (dict): gromacs directives
        """
        stages = self.dicts['settle']
        if not stages:
            return False
        TC.write_top(f'ringsettle-{self.state.iter}.top')
        TC.write_gro(f'ringsettle-{self.state.iter}.gro')
        self._run_stages(TC, f'ringsettle-{self.state.iter}', stages, gromacs_dict or {})
        logger.info(f'Ring cure settled after {self.state.rings} ring(s); the network is '
                    f'relaxed before postcure rather than at 500 K')
        return True

    def _run_stages(self, TC, deffnm, stages, gromacs_dict):
        """Runs one equilibration sequence, as the cure's ladders do."""
        for stage in stages:
            ensemble = stage['ensemble']
            mdp = f'relax-{ensemble}' if ensemble != 'min' else 'relax-min'
            pfs.checkout(pfs.Dirs.mdp_file(mdp))
            if ensemble != 'min':
                mods = {'ref_t': stage.get('temperature', 300),
                        'gen-temp': stage.get('temperature', 300),
                        'gen-vel': 'yes', 'nsteps': stage_nsteps(stage, f'{mdp}.mdp', default=1000)}
                if ensemble == 'npt':
                    mods['ref_p'] = stage.get('pressure', 1)
                mdp_modify(f'{mdp}.mdp', mods)
            TC.grompp_and_mdrun(out=f'{deffnm}-{ensemble}', mdp=mdp, **gromacs_dict)

    def form_rings(self, TC, bdf, sites, chosen, template, template_resids, name_translations=None,
                   atom_names=None):
        """Forms each ring's bonds and gives its residues the template's parameters.

        Args:
            TC (TopoCoord): the system
            bdf (pandas.DataFrame): this iteration's bonds, with a triple column
            sites (pandas.DataFrame): the groups, from the search
            chosen (list): the accepted rings
            template (Molecule): the trimer template
            template_resids (list): its residue numbers, in reactant order
            name_translations (dict): {group label: {template name: that group's name}},
                for residues ringing through a site other than the template's
            atom_names (set): template atom names to splice, one reactive site's share of
                a residue, for a monomer carrying more than one

        Returns:
            dict: ``atoms`` touched and ``rings`` spliced
        """
        pairs = [(int(r.ai), int(r.aj), int(r.order)) for r in bdf.itertuples()]
        # an addition: nothing is lost, so no hydrogen is offered up for any of them
        TC.make_bonds(pairs, explicit_sacH={i: [] for i in range(len(pairs))})
        touched = set()
        maps = residue_map(chosen, sites, template_resids)
        names = site_name_maps(chosen, sites, template_resids, name_translations or {})
        for n, (rmap, nmap) in enumerate(zip(maps, names)):
            ring_bonds = [(int(r.ai), int(r.aj)) for r in bdf[bdf['triple'] == n].itertuples()]
            stats = map_product_from_template(TC, template, rmap, new_bonds=ring_bonds,
                                              name_maps=nmap, atom_names=atom_names)
            touched.update(stats['atoms'])
        # Topology.rings is template-derived and nothing else updates it, so a triazine
        # formed here is invisible to every ring-aware check until it is registered
        for n in range(len(chosen)):
            TC.Topology.rings.append(Ring(_ring_atoms(bdf, n)))
        # the splice replaces charges wholesale over three residues at a time, so the
        # molecules it touched have to be brought back to neutral
        neutralize_touched_fragments(TC, touched)
        for r in bdf.itertuples():
            for idx in (int(r.ai), int(r.aj)):
                TC.set_gro_attribute_by_attributes('z', 0, {'globalIdx': idx})
                TC.set_gro_attribute_by_attributes('nreactions', 1, {'globalIdx': idx})
        logger.info(f'Formed {len(chosen)} ring(s); {len(touched)} atom(s) took template parameters')
        return {'atoms': sorted(touched), 'rings': len(chosen)}
