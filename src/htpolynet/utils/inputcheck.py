"""Manages the inputcheck subcommand.

Author: Cameron F. Abrams <cfa22@drexel.edu>
"""
import importlib.resources
import os

from ..core import projectfilesystem as pfs
from ..core.configuration import Configuration
from ..core.coordinates import Coordinates
from ..core.topocoord import TopoCoord
from ..external.smiles_input import materialize_smiles_inputs

def molecule_roots(lib='lib'):
    """Returns the molecule directories input-check searches, in the order run uses.

    Args:
        lib (str): the user library given by ``-lib``, defaults to 'lib'

    Returns:
        list: ``molecules`` directories of the user library, the user cache
        (``$HTPOLYNET_CACHE`` or ``~/.htpolynet``), and the bundled library
    """
    cache = os.environ.get(pfs._CACHE_ENV_VAR, str(pfs._CACHE_DEFAULT))
    system = str(importlib.resources.files('htpolynet.resources'))
    return [os.path.join(r, 'molecules') for r in (lib, cache, system)]


def find_structure(mname, roots):
    """Finds a molecule's parameterized or input structure.

    Args:
        mname (str): molecule name
        roots (list): molecule directories to search, first match wins

    Returns:
        tuple: (kind, path) with kind one of 'parameterized', 'mol2', 'pdb';
        (None, None) if nothing is found
    """
    for root in roots:
        top = os.path.join(root, 'parameterized', f'{mname}.top')
        if os.path.exists(top):
            return 'parameterized', top[:-4]
        for ext in ('mol2', 'pdb'):
            f = os.path.join(root, 'inputs', f'{mname}.{ext}')
            if os.path.exists(f):
                return ext, f
    return None, None


def input_check(args):
    """Manages the input-check subcommand.

    Searches ``-lib``, then the user cache, then the bundled library, as ``run``
    does.  It used to look only in ``./lib/molecules`` whatever ``-lib`` said, and
    a constituent it did not find there was silently left out of the atom total.

    Args:
        args (argparse.Namespace): parsed arguments
    """
    lib = getattr(args, 'lib', 'lib') or 'lib'
    roots = molecule_roots(lib)
    C=Configuration.read(args.config)
    materialize_smiles_inputs(C.constituents, inputs_dir=os.path.join(roots[0],'inputs'))
    natoms=0
    tmass=0.0
    mmass={}
    missing=[]
    for mname,mrec in C.constituents.items():
        count=mrec.get('count',0)
        matoms=0
        mmass[mname]=0.0
        kind,path=find_structure(mname,roots)
        if kind=='parameterized':
            TC=TopoCoord(grofilename=f'{path}.gro',topfilename=f'{path}.top')
            matoms=TC.Coordinates.A.shape[0]
            mmass[mname]=TC.Topology.total_mass()
        elif kind=='mol2':
            matoms=Coordinates.read_mol2(path).A.shape[0]
        elif kind=='pdb':
            with open(path) as f:
                matoms=sum(1 for ln in f if ln.startswith(('ATOM','HETATM')))
        if count and not matoms:
            missing.append(mname)
        if matoms>0 and count:
            natoms+=count*matoms
            tmass+=count*mmass[mname]
            print(f'Molecule {mname}: {matoms} atoms, {count} molecules')
    print(f'{args.config}: {natoms} atoms in initial system.')
    if missing:
        print(f'WARNING: no structure found for {", ".join(missing)} in {", ".join(roots)}; '
              f'the total above leaves them out')
    if tmass>0.0:
        for mname,mrec in C.constituents.items():
            count=mrec.get('count',0)
            if count:
                wtpct=100.0*count*mmass[mname]/tmass
                print(f'Molecule {mname}: {wtpct:0.2f} wt-%')
    return natoms
