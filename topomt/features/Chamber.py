from .Feature2D import Feature2D


class Chamber(Feature2D):
    """A certified probe-center chamber contained in a channel.

    Obtain registered instances with ``Topography.register_axial_chambers``.
    The parent and the admission evidence are recorded by ``part_of``.
    """

    def __init__(self, *, feature_id: str, source_id: str) -> None:
        super().__init__(
            feature_id=feature_id,
            feature_type='chamber',
            source='dfnd',
            source_id=source_id,
        )
