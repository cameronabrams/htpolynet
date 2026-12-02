"""The post-mapping NaN guards fire when ANY index column has a NaN, not only when all do."""
import numpy as np
import pandas as pd
import pytest

from htpolynet.utils.dataframetools import raise_on_nan


def test_one_bad_column_raises_and_is_named():
    df = pd.DataFrame({'ai': [1, 2], 'aj': [3, np.nan], 'ak': [5, 6]})
    with pytest.raises(ValueError, match=r'angles: aj in 1 row'):
        raise_on_nan(df, ['ai', 'aj', 'ak'], 'angles')


def test_clean_frame_passes():
    raise_on_nan(pd.DataFrame({'ai': [1], 'aj': [2]}), ['ai', 'aj'], 'pairs')


def test_unchecked_columns_are_ignored():
    raise_on_nan(pd.DataFrame({'ai': [1], 'aj': [2], 'c0': [np.nan]}), ['ai', 'aj'], 'pairs')
