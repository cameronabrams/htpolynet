"""One seed per build, from which every random draw in the build is derived.

A build draws randomness in four places: which conformers go into the box,
``gmx insert-molecules``' packing, the bond search's acceptance dice, and
initial velocities in every stage that sets ``gen-vel = yes``.  Each draws from
its own named stream, derived from the build seed with
:class:`numpy.random.SeedSequence`, so the number of draws one stream makes
cannot shift another.

The seed does not reproduce a whole cure.  mdrun is not bitwise reproducible
across thread counts, domain decompositions or GPUs, and the dynamics are
chaotic, so a cure diverges after its first MD stage.  The two tiers are:

- **seed and record** -- the conformer choice and ``insert-molecules`` run before
  any MD, so the same seed gives the same starting box, bit for bit, on any
  machine.  An outlier build's packing can be rebuilt and cured again.
- **record only** -- the bond dice and ``gen-seed`` act on coordinates that have
  already been through MD.  Their seeds are provenance; they replay only a run
  repeated on the same hardware with ``mdrun -reprod``.

When no seed is given, one is drawn from the operating system, never a constant
(a constant default would make every user's replicates identical), and is
logged like a given one.
"""
import logging
import random

import numpy as np

logger = logging.getLogger(__name__)

#: largest seed; GROMACS reads its seeds as signed 32-bit integers
MAX_SEED = 2**31 - 1

#: the named streams, in a fixed order; a stream's spawn key is its index here,
#: so add new streams at the end or every existing derived seed changes
STREAMS = ('conformers', 'insert-molecules', 'bond-search', 'gen-seed')

_state = {'seed': None, 'source': None, 'rngs': {}}


def draw_seed():
    """Returns a fresh seed from the operating system's entropy source.

    Returns:
        int: a seed in [1, MAX_SEED]
    """
    return random.SystemRandom().randint(1, MAX_SEED)


def set_seed(seed=None, source='given'):
    """Sets the build seed and resets every stream.

    Args:
        seed (int | None): the seed; None draws one
        source (str): where the seed came from, for the log, defaults to 'given'

    Returns:
        int: the seed in use
    """
    if seed is None:
        seed, source = draw_seed(), 'drawn'
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)):
        raise ValueError(f'seed must be an integer, not {seed!r}')
    seed = int(seed)
    if not 0 < seed <= MAX_SEED:
        raise ValueError(f'seed must be between 1 and {MAX_SEED}, not {seed}')
    _state.update(seed=seed, source=source, rngs={})
    logger.info(f'Seed: {seed} ({source})')
    return seed


def seed():
    """Returns the build seed, drawing one first if none is set.

    Returns:
        int: the build seed
    """
    if _state['seed'] is None:
        set_seed()
    return _state['seed']


def source():
    """Returns where the build seed came from ('--seed', 'seed in <config>', 'recorded in <seed.txt>', 'drawn', or 'given'), or None."""
    return _state['source']


def rng(stream):
    """Returns the generator for one named stream.

    Args:
        stream (str): one of STREAMS

    Returns:
        numpy.random.Generator: the stream's generator; the same object on every call
    """
    if stream not in STREAMS:
        raise KeyError(f'unknown random stream {stream!r}; known: {", ".join(STREAMS)}')
    s = seed()
    if stream not in _state['rngs']:
        ss = np.random.SeedSequence(s, spawn_key=(STREAMS.index(stream),))
        _state['rngs'][stream] = np.random.default_rng(ss)
    return _state['rngs'][stream]


def gmx_seed(stream):
    """Draws the next GROMACS seed from a stream.

    Args:
        stream (str): one of STREAMS

    Returns:
        int: a seed in [1, MAX_SEED]; GROMACS treats 0 or -1 as "generate one"
    """
    return int(rng(stream).integers(1, MAX_SEED, endpoint=True))


def sample(stream, population, k):
    """Chooses k distinct items, keeping their order in the population.

    Args:
        stream (str): one of STREAMS
        population (list): items to choose from
        k (int): how many to choose

    Returns:
        list: the chosen items
    """
    idx = sorted(rng(stream).choice(len(population), size=k, replace=False))
    return [population[i] for i in idx]


def reset():
    """Forgets the seed and every stream; the next draw sets a fresh seed."""
    _state.update(seed=None, source=None, rngs={})
