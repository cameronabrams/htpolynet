"""Manages the data structure that keeps track of polymerized C-C bondchains.

Author: Cameron F. Abrams <cfa22@drexel.edu>
"""
import logging
logger=logging.getLogger(__name__)

class Chain:
    """An ordered list of atom global indices, head first, joined by C-C bonds.

    A chain starts as the two carbons of one former C=C double bond and grows as
    chain-growth bonds join chains head to tail.  A chain whose head bonds to its
    own tail is cyclic.
    """
    def __init__(self,head=-1,tail=-1,idx=-1):
        """Creates a chain from up to two atoms.

        Args:
            head (int): global index of the head atom; -1 for none
            tail (int): global index of the tail atom; -1 for none
            idx (int): this chain's index in its ChainManager
        """
        self.idx_list=[]
        if head!=-1:
            self.idx_list.append(head)
        if tail!=-1:
            self.idx_list.append(tail)
        self.is_cyclic=False
        self.idx=idx
    def is_head(self,a):
        """Returns True if atom a is the head of this (acyclic) chain."""
        return not self.is_cyclic and a==self.idx_list[0]
    def is_tail(self,a):
        """Returns True if atom a is the tail of this (acyclic) chain."""
        return not self.is_cyclic and a==self.idx_list[-1]
    def merge(self,other):
        """Appends other's atoms to this chain; the tail of self bonds to the head of other."""
        # tail of self bonds to head of other
        self.idx_list.extend(other.idx_list)

    def remap_idx(self,idx_mapper):
        """Renumbers this chain's atoms through idx_mapper (old index -> new index)."""
        self.idx_list=[idx_mapper[x] for x in self.idx_list]
    def shift(self,shift):
        """Adds shift to every atom index in this chain."""
        self.idx_list=[x+shift for x in self.idx_list]

class ChainManager:
    """Holds every C-C bondchain in a molecule or system and updates them as bonds form."""
    def __init__(self,**kwargs):
        """Creates an empty ChainManager.

        Args:
            create_if_missing (bool): keyword; if True, a bond between two atoms that are in no
                chain starts a new chain, defaults to False
        """
        self.chains=[]
        self.create_if_missing=kwargs.get('create_if_missing',False)

    def chain_of(self,a):
        """Returns the chain containing atom a, or None."""
        for c in self.chains:
            if a in c.idx_list:
                return c
        return None

    def new_chain(self,head,tail):
        """Appends a new two-atom chain."""
        self.chains.append(Chain(head=head,tail=tail,idx=len(self.chains)))

    def mergechains(self,dst,src):
        """Appends chain src to chain dst and removes src."""
        dst.merge(src)
        self.chains.remove(src)
        self.reindex()

    def injest_other(self,other):
        """Takes in all chains of another ChainManager (whose indices should already be shifted)."""
        self.chains.extend(other.chains)
        self.reindex()

    def reindex(self):
        """Renumbers the chains' idx attributes to match their list positions."""
        for i,c in enumerate(self.chains):
            c.idx=i

    def shift(self,shift):
        """Adds shift to every atom index in every chain."""
        for c in self.chains:
            c.shift(shift)

    def remap(self,idx_mapper):
        """Renumbers every chain's atoms through idx_mapper (old index -> new index)."""
        for c in self.chains:
            c.remap_idx(idx_mapper)

    def injest_bond(self,ai,aj):
        """Updates the chains for a new bond between atoms ai and aj.

        The bond may start a new chain (if create_if_missing), extend a chain by a
        non-chain atom, close a chain into a cycle, or join two chains head to tail.
        """
        ic=self.chain_of(ai)
        jc=self.chain_of(aj)
        if not ic and not jc:
            if self.create_if_missing:
                logger.debug(f'New chain with head {ai} and tail {aj}')
                self.new_chain(ai,aj)
            else:
                pass
        elif not ic:
            # aj is in a chain, ai is not.  This is unexpected for vinyl
            # polymerization (where every reactive C participates in a
            # former-C=C pair and is therefore in some chain from monomer
            # init) but is legitimate for multistep / non-vinyl chemistry
            # (e.g., HTPB chain assembly from butenes, where reactive
            # methyls are not part of any C=C pair).  Extend jc to include
            # ai by attaching at the closer end.
            logger.debug(f'j-Atom {aj} (chain {jc.idx}) bonds to non-chain atom {ai}; extending chain {jc.idx} with {ai}.')
            if jc.is_head(aj):
                jc.idx_list.insert(0, ai)
            else:
                jc.idx_list.append(ai)
        elif not jc:
            # symmetric counterpart of the above
            logger.debug(f'i-Atom {ai} (chain {ic.idx}) bonds to non-chain atom {aj}; extending chain {ic.idx} with {aj}.')
            if ic.is_tail(ai):
                ic.idx_list.append(aj)
            else:
                ic.idx_list.insert(0, aj)
        elif ic==jc:
            assert (ic.is_head(ai) and ic.is_tail(aj)) or (ic.is_head(aj) and ic.is_tail(ai))
            ic.is_cyclic=True
            logger.debug(f'New bond between {ai} and {aj} creates a cyclic chain of length ({len(ic.idx_list)})')
        elif ic.is_head(ai) and jc.is_tail(aj):
            assert not ic.is_cyclic and not jc.is_cyclic
            self.mergechains(jc,ic)
        elif jc.is_head(aj) and ic.is_tail(ai):
            assert not ic.is_cyclic and not jc.is_cyclic
            self.mergechains(ic,jc)

    def injest_bonds(self,bondlist):
        """Calls :meth:`injest_bond` for each bond; each item's first two elements are the atom indices."""
        for b in bondlist:
            self.injest_bond(b[0],b[1])

    def to_dataframe(self,D,lidx_col='bondchain_idx',gidx_col='bondchain'):
        """Writes chain membership into an atom dataframe, in place.

        Every atom gets its chain index in gidx_col and its position in that chain in
        lidx_col; atoms in no chain get -1 in both.

        Args:
            D (pandas.DataFrame): atom dataframe indexed so that row = globalIdx - 1
            lidx_col (str): column for the position within the chain, defaults to 'bondchain_idx'
            gidx_col (str): column for the chain index, defaults to 'bondchain'
        """
        assert lidx_col in D and gidx_col in D,f'Dataframe missing column {lidx_col} or {gidx_col}'
        # wipe out df
        D[lidx_col]=[-1]*D.shape[0]
        D[gidx_col]=[-1]*D.shape[0]
        for gidx,c in enumerate(self.chains):
            for lidx,atidx in enumerate(c.idx_list):
                df_idx=atidx-1 # should be true always
                D.loc[df_idx,lidx_col]=lidx
                D.loc[df_idx,gidx_col]=gidx

    def from_dataframe(self,D,lidx_col='bondchain_idx',gidx_col='bondchain'):
        """Rebuilds all chains from the columns :meth:`to_dataframe` writes, replacing any present.

        Args:
            D (pandas.DataFrame): atom dataframe indexed so that row = globalIdx - 1
            lidx_col (str): column holding the position within the chain, defaults to 'bondchain_idx'
            gidx_col (str): column holding the chain index, defaults to 'bondchain'
        """
        # overwrites whole thing
        self.chains=[]
        heads=D[D[lidx_col]==0].index+1 # always!
        headchains=D[D[lidx_col]==0][gidx_col]
        for h,hc in zip(heads,headchains):
            self.chains.append(Chain(head=h,idx=hc))
        self.chains.sort(key=lambda x: x.idx)
        old_idx=[x.idx for x in self.chains]
        self.reindex()
        assert all([(x==y) for x,y in zip([x.idx for x in self.chains],list(range(len(self.chains))))])
        next_idx=1
        while next_idx<D.shape[0]:
            if D[D[lidx_col]==next_idx].shape[0]==0:
                break
            next_ats=D[D[lidx_col]==next_idx].index+1 # always
            next_atchains=D[D[lidx_col]==next_idx][gidx_col]
            for a,ac in zip(next_ats,next_atchains):
                acidx=old_idx.index(ac)
                self.chains[acidx].idx_list.append(a)
            next_idx+=1
