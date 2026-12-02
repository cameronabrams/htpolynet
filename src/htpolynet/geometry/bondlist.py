"""Manages bidirectional interatomic bondlists.

Author: Cameron F. Abrams <cfa22@drexel.edu>
"""

import logging

import networkx as nx
import pandas as pd
logger=logging.getLogger(__name__)

class Bondlist:
    """ The member "B" is a dictionary keyed on atom index whose values are lists
    of atom indices indicating bond partners of the key atom
    """
    def __init__(self):
        self.B={}
    
    @classmethod
    def fromDataFrame(cls,df:pd.DataFrame):
        inst=cls()
        inst.update(df)
        return inst

    def update(self,df:pd.DataFrame):
        """Updates the bondlist using data in the parameter dataframe df.

        Args:
            df (pd.DataFrame): dataframe with minimally columns named 'ai' and 'aj'

        Raises:
            Exception: if no column 'ai' or 'aj' in df
        """
        if not 'ai' in df.columns or not 'aj' in df.columns:
            raise Exception('Bondlist expects a dataframe with columns "ai" and "aj".')
        assert df['ai'].dtype==int
        assert df['aj'].dtype==int
        aiset=set(df.ai)
        ajset=set(df.aj)
        keyset=aiset.union(ajset)
        keys=sorted(list(keyset))
        for k in keys:
            if k not in self.B:
                self.B[k] = []
        assert all([type(x)==int for x in self.B.keys()])
        for r in df.itertuples():
            ai=r.ai 
            aj=r.aj
            self.B[ai].append(aj)
            self.B[aj].append(ai)
        for k,v in self.B.items():
            this_check=all([type(x)==int for x in v])
            if not this_check:
                logger.error(f'{k} {v}')
            assert this_check

    def __str__(self):
        retstr=''
        for k,v in self.B.items():
            retstr+=f'{k}: '+' '.join(str(vv) for vv in v)+'\n'
        return retstr
    
    def partners_of(self,idx):
        """Returns a copy of the value of self.B[idx].

        Args:
            idx (int): atom index

        Returns:
            list: list of indices of atoms to which atom 'idx' is bound
        """
        if idx in self.B:
            assert all([type(x)==int for x in self.B[idx]])
            return self.B[idx][:]
        return []

    def are_bonded(self,idx,jdx):
        """Returns True if atoms with indices idx and jdx are bonded neighbors.

        Args:
            idx (int): atom index
            jdx (int): another atom index

        Returns:
            bool: True if idx and jdx are bonded neighbors
        """
        if idx in self.B and jdx in self.B:
            return jdx in self.B[idx]
        return False

    def append(self,pair):
        """Appends the bonded pair in parameter 'pair' to the bondlist.

        Args:
            pair (list-like container): pair atom indices
        """
        assert len(pair)==2
        ai,aj=min(pair),max(pair)
        assert type(ai)==int
        assert type(aj)==int
        if not ai in self.B:
            self.B[ai]=[]
        self.B[ai].append(aj)
        if not aj in self.B:
            self.B[aj]=[]
        self.B[aj].append(ai)

    def delete_atoms(self,idx):
        """Deletes all instances of atoms in the list idx from the bondlist.

        Args:
            idx (list): list of indices for atoms to delete
        """
        # delete entries
        for i in idx:
            if i in self.B:
                del self.B[i]
        # delete members in other entries
        for k,v in self.B.items():
            for i in idx:
                if i in v:
                    self.B[k].remove(i)
    
    def as_list(self,root,depth):
        """Recursively builds a list of the bonds that form a bonded cluster by traversing at most depth bonds.

        Args:
            root (list-like container of two ints): root bond
            depth (int): number of bonds to traverse to define bonded cluster

        Returns:
            list: the bonds in the cluster, as [i, j] pairs (oriented low-to-high when depth > 0); a bond may appear more than once
        """
        if depth==0:
            return [root]
        a,b=root
        abranch=[]
        for an in self.partners_of(a):
            if an!=b:
                abranch.extend(self.as_list([a,an],depth-1))
        bbranch=[]
        for bn in self.partners_of(b):
            if bn!=a:
                bbranch.extend(self.as_list([b,bn],depth-1))
        result=[root]
        result.extend(abranch)
        result.extend(bbranch)
        # orient each pair low-to-high (duplicates are kept)
        for i in range(len(result)):
            if result[i][0]>result[i][1]:
                result[i]=result[i][::-1]
        return result

    def graph(self):
        """Generates a networkx Graph object from the bondlist.

        Returns:
            networkx.Graph: a networkx Graph object
        """
        g=nx.Graph()
        for i,n in self.B.items():
            for j in n:
                g.add_edge(i,j)
        return g
