"""Methods for handling the gmx suite of executables.

Author: Cameron F. Abrams <cfa22@drexel.edu>
"""
import logging
import os

from collections import namedtuple
from itertools import product

import numpy as np
import pandas as pd

from ..core import seeding
from ..external import software as sw
from ..external.command import opts, run
logger=logging.getLogger(__name__)


def insert_molecules(composition,boxSize,outName,inputs_dir='.',**kwargs):
    """Launcher for gmx insert-molecules.

    Args:
        composition (dict): dictionary of molecule_name:count
        boxSize (list(3,float) or float): size of box as 3 floats or 1 float (if cubic box)
        outName (str): basename of output files
        inputs_dir (str): directory to search for input structures, defaults to '.'

    Raises:
        Exception: if gmx-insert molecules fails to insert the requested number of molecules
    """
    if type(boxSize)==int:
        boxSize=float(boxSize)
    if type(boxSize)==float:
        boxSize=[boxSize]*3
    box=' '.join([f'{x:.8f}' for x in boxSize])
    scale=kwargs.get('scale',0.4) # our default vdw radius scaling
    for name,num in composition.items():  # composition determines order
        ci=os.path.join(inputs_dir,f'{name}.gro')
        # an explicit seed: GROMACS' default (0) draws one and does not report it
        seed=seeding.gmx_seed('insert-molecules')
        logger.info(f'insert-molecules: {num} {name}, seed {seed}')
        if os.path.isfile(f'{outName}.gro'):
            logger.debug(f'gmx insert-molecules inserts into existing {outName}.gro')
            ''' final gro file exists; we must insert into it '''
            out,err=run(f'{sw.gmx} {sw.gmx_options} insert-molecules -f {outName}.gro -ci {ci} -nmol {num} -o {outName} -box {box} -scale {scale} -seed {seed}')
        else:
            ''' no final gro file yet; make it '''
            out,err=run(f'{sw.gmx} {sw.gmx_options} insert-molecules -ci {ci} -nmol {num} -o {outName} -box {box} -scale {scale} -seed {seed}')
        out+=err
        # logger.debug(f'Output of "{sw.gmx} insert-molecules"')
        # for ln in out.split('\n'):
        #     logger.debug(ln)
        if 'Added' in out:
            outlines=out.split('\n')
            for ol in outlines:
                if 'Added' in ol:
                    tokens=ol.split()
                    numadded=int(tokens[1])
                    break
            if numadded!=num:
                msg=(f'{sw.gmx} insert-molecules placed only {numadded} of {num} {name}: lower '
                     f'densification.initial_density or enlarge initial_boxsize')
                logger.error(msg)
                raise RuntimeError(msg)  # the user used to see only "need bigger box"

_DYNAMICAL_INTEGRATORS_ = ('md', 'md-vv', 'md-vv-avek', 'sd', 'bd')
"""GROMACS integrators that do dynamics; the rest (steep, cg, l-bfgs, nm, tpi, ...) do not."""

_DYNAMICS_ONLY_GPU_TASKS_ = ('pme', 'update', 'bonded')
"""mdrun tasks not forced onto a GPU without a dynamical integrator.

GROMACS refuses ``-pme gpu`` and ``-update gpu`` with a minimizer.  Whether it
accepts ``-bonded gpu`` there has not been checked, and a minimization is
cheap enough that running its bonded work on the CPU costs nothing that matters.
"""


def mdp_integrator(mdp_filename):
    """Returns the integrator an mdp file selects, lower-cased; 'md' if it does not say.

    Args:
        mdp_filename (str): mdp file name

    Returns:
        str: integrator name
    """
    value = mdp_to_dict(mdp_filename).get('integrator', 'md')
    return value.split(';')[0].strip().lower() or 'md'


def mdrun_options_for(mdrun_options, integrator):
    """Returns the mdrun options to use with a given integrator.

    One ``gromacs.mdrun_options`` serves every stage of a build, minimizations
    included.  GROMACS stops with a fatal error when ``-pme gpu`` or
    ``-update gpu`` is given with a minimizer, so for a minimizer these, and
    ``-bonded gpu``, become ``auto``.  Dynamics gets the options unchanged.

    Args:
        mdrun_options (dict): options from the configuration
        integrator (str): the mdp's integrator

    Returns:
        dict: options to pass to mdrun
    """
    if integrator in _DYNAMICAL_INTEGRATORS_:
        return mdrun_options
    adjusted = dict(mdrun_options)
    for task in _DYNAMICS_ONLY_GPU_TASKS_:
        if str(adjusted.get(task, '')).lower() == 'gpu':
            adjusted[task] = 'auto'
            logger.debug(f'integrator {integrator} cannot run {task} on the GPU; passing -{task} auto for this run')
    return adjusted


_GPU_TASK_OPTIONS_ = ('nb', 'pme', 'bonded', 'update')
"""mdrun options whose value can put a task on a GPU."""

_MPI_LAUNCHERS_ = ('mpirun', 'mpiexec', 'srun', 'gmx_mpi', 'mdrun_mpi', 'aprun')
"""Markers of an MPI mdrun, which takes its rank count from the launcher and rejects -ntmpi."""


def ensure_thread_mpi_ranks(mdrun_options, mdrun_cmd=''):
    """Returns the mdrun options with a thread-MPI rank count, where GROMACS insists on one.

    GROMACS stops with a fatal error when it is given OpenMP threads and a GPU
    but no rank count: "setting the number of OpenMP threads without
    specifying the number of ranks can lead to conflicting demands. Please
    specify the number of thread-MPI ranks as well (option -ntmpi)."  A build
    would then die at its first minimization, after parameterization is
    already paid for.  One rank is what a single-node, single-GPU run wants,
    so that is supplied when nothing else settles it.

    An MPI mdrun is left alone: it takes its rank count from mpirun or srun
    and rejects ``-ntmpi`` outright.

    Args:
        mdrun_options (dict): options from the configuration
        mdrun_cmd (str): the mdrun command line, to spot an MPI build

    Returns:
        dict: options to pass to mdrun
    """
    if 'ntomp' not in mdrun_options:
        return mdrun_options
    if any(k in mdrun_options for k in ('ntmpi', 'nt', 'npme')):
        return mdrun_options
    if not ('gpu_id' in mdrun_options
            or any(str(mdrun_options.get(k, '')).lower() == 'gpu' for k in _GPU_TASK_OPTIONS_)):
        return mdrun_options
    if any(m in mdrun_cmd for m in _MPI_LAUNCHERS_):
        return mdrun_options
    adjusted = dict(mdrun_options)
    adjusted['ntmpi'] = 1
    logger.info('mdrun_options sets ntomp and asks for a GPU but gives no rank count; '
                'passing -ntmpi 1, which GROMACS requires of a thread-MPI run')
    return adjusted


def report_grompp_warnings(out, err, mdp=''):
    """Logs the warnings grompp emitted, which are otherwise thrown away.

    htpolynet runs grompp with ``-maxwarn 4``, so up to four warnings do not stop a run,
    and :func:`~htpolynet.external.command.run` only echoes captured output when a
    command *fails*.  Between them, a Gromacs warning on a successful run reached
    neither the user nor the diagnostic log.

    That is how the Berendsen barostat deprecation --- emitted on every constant-pressure
    stage htpolynet runs, on every Gromacs since 2025 --- went unnoticed, and how an
    off-diagonal box element being deformed against a coupled compressibility would have
    gone unnoticed too.  Warnings are how Gromacs says the setup is questionable; they
    are worth seeing even when the run proceeds.

    Args:
        out (str): grompp stdout
        err (str): grompp stderr
        mdp (str): mdp basename, for the message

    Returns:
        list: the warning headings found
    """
    text = (out or '') + '\n' + (err or '')
    found, lines = [], text.split('\n')
    for i, line in enumerate(lines):
        if not line.startswith('WARNING'):
            continue
        body = []
        for nxt in lines[i + 1:]:
            if not nxt.strip() or nxt.startswith(('WARNING', 'NOTE', 'ERROR')):
                break
            body.append(nxt.strip())
        found.append(' '.join(body) or line)
    for w in found:
        logger.warning(f'grompp on {mdp}.mdp: {w}')
    return found


def _mdp_value(d, key, default=None):
    """Looks a key up in a parsed mdp, accepting '-' and '_' as GROMACS does."""
    for k in (key, key.replace('-', '_'), key.replace('_', '-')):
        if k in d:
            return d[k]
    return default


def seeded_mdp(mdp_filename, seeded_filename):
    """Gives a velocity-generating mdp an explicit, logged ``gen-seed``.

    A stage with ``gen-vel = yes`` and ``gen-seed = -1`` (or none) gets the next
    seed from the build's ``gen-seed`` stream, written into a copy; the original
    is not touched, because the cure reuses one mdp for many stages and a seed
    written into it would give them all the same velocities.  An mdp that sets
    its own ``gen-seed``, or does not generate velocities, is used as it is.

    Args:
        mdp_filename (str): the stage's mdp file
        seeded_filename (str): where to write the seeded copy

    Returns:
        str: the mdp file grompp should read
    """
    d = mdp_to_dict(mdp_filename)
    if str(_mdp_value(d, 'gen-vel', 'no')).lower() != 'yes':
        return mdp_filename
    if str(_mdp_value(d, 'gen-seed', '-1')).strip() != '-1':
        return mdp_filename
    seed = seeding.gmx_seed('gen-seed')
    logger.debug(f'{mdp_filename}: gen-seed {seed}')
    d = {k: v for k, v in d.items() if k.replace('_', '-') != 'gen-seed'}
    d['gen-seed'] = seed
    with open(seeded_filename, 'w') as f:
        for k, v in d.items():
            f.write(f'{k} = {v}\n')
    return seeded_filename


def stage_nsteps(stage, mdp_filename, default=None):
    """Returns a stage record's duration in timesteps, from ``nsteps`` or ``ps``.

    The cure's drag, relax and ring-cure stage records are documented as taking
    either; the drag/relax ladder read ``nsteps`` only, so a ``ps``-only stage
    raised KeyError there, and the ring cure silently ran 1000 steps instead.

    Args:
        stage (dict): the stage record
        mdp_filename (str): the stage's mdp, whose ``dt`` converts ``ps``
        default (int | None): steps when neither is given; None makes that an error

    Returns:
        int: number of timesteps

    Raises:
        ValueError: when neither is given and there is no default
    """
    if stage.get('repeat'):
        logger.warning(f'{stage.get("ensemble")} stage: repeat={stage["repeat"]} is ignored in cure stages')
    if stage.get('nsteps'):
        return int(stage['nsteps'])
    if stage.get('ps'):
        return int(round(float(stage['ps']) / float(mdp_get(mdp_filename, 'dt'))))
    if default is None:
        raise ValueError(f'{stage.get("ensemble")} stage gives neither nsteps nor ps')
    return default


def report_lincs_warnings(logfile):
    """Warns when an mdrun log holds LINCS warnings; returns how many it holds.

    A run that warns thousands of times can still finish and look successful, and
    that degraded case is the one that quietly corrupts a density.  A fatal
    ``Constraint error in algorithm Lincs`` already fails the run, but its earlier
    warnings are counted here too, so the log says the constraints were failing
    before the crash.

    Args:
        logfile (str): mdrun log file (``<deffnm>.log``); a missing file counts zero

    Returns:
        int: number of LINCS warnings in the log
    """
    if not os.path.exists(logfile):
        return 0
    with open(logfile, 'r', errors='replace') as f:
        n = sum(1 for line in f if 'LINCS WARNING' in line)
    if n:
        logger.warning(f'{logfile}: {n} LINCS warning(s); the constraints did not hold '
                       f'everywhere -- check the timestep and the temperature')
    return n


def grompp_and_mdrun(gro='',top='',out='',mdp='',boxSize=[],single_molecule=False,**kwargs):
    """Launcher for grompp and mdrun.

    Args:
        gro (str): input gro file, defaults to ''
        top (str): input top file, defaults to ''
        out (str): output file basename, defaults to ''
        mdp (str): input mdp file, defaults to ''
        boxSize (list): explicit box size, defaults to []
        single_molecule (bool): if true, a single-molecule system is simulated, defaults to False
    """
    logger.debug(kwargs)
    quiet=kwargs.get('quiet',True)
    ignore_codes=kwargs.get('ignore_codes',[-11])
    maxwarn=kwargs.get('maxwarn',4)
    mdrun_options=dict(kwargs.get('mdrun_options',{}))
    for option in ['rdd','dds','dlb','npme','nt','ntmpi','ntomp','ntomp_pme','nb','tunepme','pme','pmefft','bonded','update']:
        if option in kwargs and not option in mdrun_options:
            mdrun_options[option]=kwargs[option]

    #tunepme=kwargs.get('tunepme','yes')
    if gro=='' or top=='' or out=='' or mdp=='':
        raise Exception('grompp_and_mdrun requires gro, top, out, and mdp filename prefixes.')
    infiles=[f'{gro}.gro',f'{top}.top',f'{mdp}.mdp']
    assert all([os.path.exists(x) for x in infiles])
    if len(boxSize)>0:
        logger.debug(f'Resizing to {boxSize}')
        box_str = ' '.join(f'{x:.8f}' for x in boxSize)
        run(f'{sw.gmx} {sw.gmx_options} editconf -f {gro}.gro -o {gro} -box {box_str}', quiet=quiet)
    # nsteps=kwargs.get('nsteps',-2)
    mdpfile = seeded_mdp(f'{mdp}.mdp', f'{out}-seeded.mdp')
    try:
        _gout, _gerr = run(f'{sw.gmx} {sw.gmx_options} grompp -f {mdpfile} -c {gro}.gro -p {top}.top -o {out}.tpr -maxwarn {maxwarn}', quiet=quiet)
    finally:
        if mdpfile != f'{mdp}.mdp' and os.path.exists(mdpfile):
            os.remove(mdpfile)
    report_grompp_warnings(_gout, _gerr, mdp)
    mdrun_options = mdrun_options_for(mdrun_options, mdp_integrator(f'{mdp}.mdp'))
    mdrun_options = ensure_thread_mpi_ranks(
        mdrun_options, sw.mdrun_single_molecule if single_molecule else sw.mdrun)
    if 'gpu_id' in mdrun_options:
        unusable = sw.gpu_unusable_reasons()
        if unusable:
            logger.debug(f'mdrun_options specifies gpu_id={mdrun_options["gpu_id"]} but ' + '; '.join(unusable) + '; ignoring gpu_id')
            mdrun_options = {k: v for k, v in mdrun_options.items() if k != 'gpu_id'}
    mdrun = sw.mdrun_single_molecule if single_molecule else sw.mdrun
    try:
        run(f'{mdrun} ' + opts(deffnm=out, **mdrun_options), quiet=quiet, ignore_codes=ignore_codes)
    finally:
        report_lincs_warnings(f'{out}.log')
    if os.path.exists(f'{out}.gro'):
        pass
        # logger.info(f'grompp_and_mdrun completed.  Check {gro}.gro.')
    else:
        logger.error(f'{sw.mdrun} ended prematurely; {out}.gro not found.')
        raise Exception(f'{sw.mdrun} ended prematurely; {out}.gro not found.')

def get_energy_menu(edr,**kwargs):
    """Gets the menu provided by 'gmx energy' when applied to a particular edr file.

    Args:
        edr (str): name of edr file

    Returns:
        dict: menu dictionary
    """
    assert os.path.exists(edr+'.edr'),f'Error: {edr} not found'
    with open('_menugetter_','w') as f:
        f.write('\n')
    run(f'{sw.gmx} {sw.gmx_options} energy -f {edr}.edr -o {edr}-out.xvg -xvg none < _menugetter_ > _menu_ 2>&1', ignore_codes=(1, 2))
    with open('_menu_','r') as f:
        lines=f.read().split('\n')
    topline=lines.index('End your selection with an empty line or a zero.')
    botline=topline
    while len(lines[botline])>0:
        botline+=1
    menulines=lines[topline+2:botline]
    m=''.join(menulines)
    n=' '.join(m.split()).split()
    num,label=n[::2],n[1::2]
    menu={l:n for l,n in zip(label,num)}
    os.remove('_menu_')
    os.remove('_menugetter_')
    return menu

def gmx_energy_trace(edr,names=[],report_averages=False,keep_files=False,**kwargs):
    """Generates traces of data in edr file.

    Args:
        edr (str): name of edr file
        names (list): list of data names, defaults to []
        report_averages (bool): flag to indicate if averages of all data are to be computed here, defaults to False
        keep_files (bool): flag indicating caller would like to keep the raw input and output files for gmx energy, defaults to False

    Returns:
        pandas.DataFrame: dataframe of traces
    """
    assert os.path.exists(edr+'.edr'),f'Error: {edr}.edr not found'
    assert len(names)>0,f'Nothing to plot'
    xshift=kwargs.get('xshift',0)
    menu=get_energy_menu(edr)
    if not any([i in menu for i in names]):
        logger.debug(f'None of {names} in menu {menu}')
        return pd.DataFrame()
    logger.debug(f'report_averages? {report_averages} {names}')
    namvals=[]
    with open(f'{edr}-gmx.in','w') as f:
        for i in names:
            if i in menu:
                f.write(f'{menu[i]}\n')
                namvals.append((i,int(menu[i])))
        f.write('\n')
    namvals.sort(key=lambda x: x[1])
    run(f'{sw.gmx} {sw.gmx_options} energy -f {edr}.edr -o {edr}-out.xvg -xvg none < {edr}-gmx.in')
    colnames=[x[0] for x in namvals]
    colnames.insert(0,'time(ps)')
    data=pd.read_csv(f'{edr}-out.xvg',sep=r'\s+',header=None,names=colnames)
    data.iloc[:,0]+=xshift
    ndata=data.shape[0]
    if report_averages:
        for i in names:
            data[f'Running-average-{i}']=data[i].expanding(1).mean()
            data[f'Rolling-10-average-{i}']=data[i].rolling(window=ndata//10).mean()
            for ln in data.iloc[-1][[i,f'Running-average-{i}',f'Rolling-10-average-{i}']].to_string(float_format='{:.2f}'.format).split('\n'):
                logger.info(f'{ln}')
    if not keep_files:
        os.remove(f'{edr}-out.xvg')
        os.remove(f'{edr}-gmx.in')
    return data       

# make a bunch of 3-character filename prefixes so parallel invocations don't collide
_abc='abcdefghijklmnopqrstuwxyz'
_fnames=[''.join(i) for i in product(_abc,_abc,_abc)]
def gromacs_distance(idf,gro,new_column_name='r',pfx='tmp',force_recalculate=False,keep_files=False):
    """Uses 'gmx distance' to measure interatomic distances.

    Args:
        idf (pandas.DataFrame): dataframe of atom indexes in pairs ['ai','aj']
        gro (str): name of gromacs input file for 'gmx distance' to use
        new_column_name (str): name of column in idf where distances are stored, defaults to 'r'
        force_recalculate (bool): flag to force calculation of distances even if a distance column exists in idf, defaults to False
        keep_files (bool): flag indicating caller would like to keep the raw input and output files for gmx energy, defaults to False

    Returns:
        numpy.ndarray: list of distances parallel to idf columns
    """
    if type(idf)==tuple: # this is being called in parallel
        i,idf=idf # unpack index and actual data frame
        pfx=_fnames[i]
        logger.debug(f'packet {i} using fname {pfx}; dataframe size {idf.shape[0]}')
    npair=idf.shape[0]
    # logger.debug(f'idf dtype {idf["ai"].dtype}')
    if npair==0 or ('r' in idf and not force_recalculate):
        return idf
    ''' create the index file '''
    with open(f'{pfx}.ndx','w') as f:
        f.write('[ bonds-1 ]\n')
        idf[['ai','aj']].to_csv(f,sep=' ',header=False,index=False)
        # logger.debug('wrote tmp.ndx')
    ''' create the user-input file '''
    with open (f'{pfx}.in','w') as f:
        f.write('0\n\n')
    run(f'{sw.gmx} {sw.gmx_options} distance -f {gro} -n {pfx}.ndx -oall {pfx}.xvg -xvg none < {pfx}.in')
    ''' read the xvg file that 'gmx distance' creates '''
    with open (f'{pfx}.xvg','r') as f:
        datastr=f.read().split()
    datastr=datastr[1:]
    # logger.debug(f'0 {datastr[0]} - {len(datastr)-1} {datastr[-1]}')
    data=np.array([float(x) for x in datastr])
    nd=len(data)
    ''' clean up '''
    os.remove(f'{pfx}.ndx')
    os.remove(f'{pfx}.in')
    os.remove(f'{pfx}.xvg')
    ''' add the lengths back to the input dataframe '''
    idf[new_column_name]=data
    assert npair==nd
    return idf

def mdp_to_dict(mdp_filename):
    with open(mdp_filename,'r') as f:
        lines=f.read().split('\n')
    all_dict={}
    for l in lines:
        # ';' starts a comment, whole-line or inline, as it does for grompp.  An inline
        # comment used to stay in the value ('0.002 ; 2 fs'), so float(mdp_get(...,'dt'))
        # failed, and a comment holding two '=' raised in the unpack (htpolynet-sweep,
        # 2026-12-02)
        s=l.split(';',1)[0].strip()
        if '=' in s:
            k,v=s.split('=',1)
            all_dict[k.strip()]=v.strip()
        elif s:
            logger.debug(f'line {l} in {mdp_filename} skipped')
    return all_dict

def mdp_get(mdp_filename,key):
    all_dict=mdp_to_dict(mdp_filename)
    return all_dict.get(key,'NOT FOUND!')

def mdp_modify(mdp_filename,opt_dict,new_filename=None,add_if_missing=True):
    """Modifies a gromacs mdp file.

    Args:
        mdp_filename (str): name of mdp file to modify; overwritten if new_filename==None
        opt_dict (dict): keyword:value dictionary of mdp options
        new_filename (str): name of output file, defaults to None
        add_if_missing (bool): flag indicating whether to insert key:value into mdp file if not already there, defaults to True
    """
    all_dict=mdp_to_dict(mdp_filename)
    # logger.debug(f'mdp_modify: all_dict: {all_dict}')
    for k,v in opt_dict.items():
        if not k in all_dict:
            if add_if_missing:
                logger.debug(f'adding {k} = {v} to {mdp_filename}')
                all_dict[k]=v
        else:
            all_dict[k]=v
    if new_filename:
        with open(new_filename,'w') as f:
            for k,v in all_dict.items():
                f.write(f'{k} = {v}\n')
        # logger.debug(f'wrote {new_filename}.')
    else:
        with open(mdp_filename,'w') as f:
            for k,v in all_dict.items():
                f.write(f'{k} = {v}\n')
        # logger.debug(f'wrote {mdp_filename}.')

def gmx_traj_info(trr):
    Result=namedtuple('gmx_check','nframes time')
    out,err=run(f'{sw.gmx} {sw.gmx_options} check -f {trr}')
    out+=err
    for l in out.split('\n'):
        tok=l.split()
        if len(tok)==0:
            continue
        if tok[0]=='Step':
            # print(tok)
            nframes=int(tok[1])
            ts_ps=float(tok[2])
            break
    result=Result(nframes,(nframes-1)*ts_ps)
    return result

def gmx_command(name,options={},console_in=''):
    cmdstr = f'{sw.gmx} {sw.gmx_options} {name} {opts(**options)}'
    if console_in:
        cmdstr += f' < {console_in}'
    out, err = run(cmdstr)
    return out + err

def gro_from_trr(pfx,nzero=2,b=0,outpfx=''):
    if not outpfx:
        outpfx=pfx
    with open('tmp.in','w') as f:
        f.write('0\n')
    out,err=run(f'{sw.gmx} {sw.gmx_options} trjconv -f {pfx}.trr -s {pfx}.tpr -o {outpfx}.gro -sep -nzero {nzero} -b {b} < tmp.in')
    os.remove('tmp.in')
    out+=err