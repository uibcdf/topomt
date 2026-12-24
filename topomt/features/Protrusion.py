from .Feature2D import Feature2D


class Protrusion(Feature2D):
    """A regional dry relief with a qualified captured volume."""

    def __init__(
        self, *, feature_id: str, source_id: str, atom_indices: list[int]
    ) -> None:
        super().__init__(
            feature_id=feature_id,
            feature_type='protrusion',
            source='dfnd',
            source_id=source_id,
            atom_indices=atom_indices,
        )
