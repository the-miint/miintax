from ._logger import logger
from ._cache import Cache
from ._constants import FRAGMENT, Accession


class Placements:
    def __init__(self, path):
        logger.info(f"Loading {self.__class__.__name__}({'path'})...")
        df, tree = self._load(path)
        self.df = df.collect()
        self.tree = tree

    def _load(self, path):
        placements, tree = Cache.fetch(path)

        return (self._normalize_placements(placements), self._normalize_tree(tree))

    def _normalize_placements(self, df):
        return df.rename({FRAGMENT: Accession.greengenes2})

    def _normalize_tree(self, tree):
        return tree
