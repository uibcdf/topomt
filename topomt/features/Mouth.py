import copy

from .Feature1D import Feature1D


class Mouth(Feature1D):
    patch_ids: list[int]  # Strict DFND hull patches when supplied by that query.

    def __init__(
        self,
        feature_id=None,
        atom_indices=None,
        surfaces=None,
        atom_labels=None,
        atom_label_format=None,
        source=None,
        source_id=None,
        topography=None,
        **kwargs,
    ):
        super().__init__(
            feature_id=feature_id,
            feature_type='mouth',
            atom_indices=atom_indices,
            surfaces=surfaces,
            atom_labels=atom_labels,
            atom_label_format=atom_label_format,
            source=source,
            source_id=source_id,
            topography=topography,
        )

        for key, value in kwargs.items():
            setattr(self, key, value)

    def copy(self, deep: bool = True) -> 'Mouth':
        """Return a copy of the Topography object.

        Parameters
        ----------
        deep : bool, optional
            If True (default), perform a deep copy of all internal
            data structures. If False, only a shallow copy is made.
        """
        return copy.deepcopy(self) if deep else copy.copy(self)

    def __copy__(self):

        new_feature = super().__copy__()
        return new_feature

    def __deepcopy__(self, memo):

        new_feature = super().__deepcopy__(memo)
        return new_feature
