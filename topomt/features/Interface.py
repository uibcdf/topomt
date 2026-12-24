from .Feature2D import Feature2D


class Interface(Feature2D):
    """A localized interface with a registered projected support.

    Obtain registered instances with
    ``Topography.register_projected_interface``.
    """

    def __init__(
        self, *, feature_id: str, source_id: str, atom_indices: list[int]
    ) -> None:
        super().__init__(
            feature_id=feature_id,
            feature_type='interface',
            source='dfnd',
            source_id=source_id,
            atom_indices=atom_indices,
        )
