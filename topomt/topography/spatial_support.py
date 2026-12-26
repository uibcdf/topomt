"""References to captured spatial support, independent of feature display IDs."""

from dataclasses import dataclass
from typing import Literal, Optional


@dataclass(frozen=True, slots=True)
class SpatialContext:
    """Identify the source occurrence, subdivision and probe query.

    The source ID refers to the Topography's input context. The frame is None
    for explicit array inputs. The two opaque keys identify the subdivision
    and query within the supplying method. Probe radius is expressed in nm.
    """

    source_id: str
    structure_index: Optional[int]
    geometry_key: str
    result_key: str
    probe_radius_nm: float


@dataclass(frozen=True, slots=True)
class SpatialSupport:
    """Reference an identified region or opening in a captured result.

    The key is opaque within the supplying method and context. This record
    identifies the support independently of measurements computed on it.
    """

    method: str
    context: SpatialContext
    kind: Literal[
        'probe_center_region',
        'probe_center_opening',
        'projected_interface_patch',
        'dry_relief_volume',
        'reachable_shore_disk',
    ]
    key: str

    @property
    def status(self) -> Literal['available']:
        """Return the availability of this spatial reference."""
        return 'available'

    @property
    def dimension(self) -> Literal[2, 3]:
        """Return the geometric dimension of the referenced support."""
        return 3 if self.kind in ('probe_center_region', 'dry_relief_volume') else 2


@dataclass(frozen=True, slots=True)
class UnavailableSpatialSupport:
    """Explain an absent spatial reference and preserve supplying provenance.

    `not_captured` applies when the registry has no admitted spatial evidence.
    `region_not_recoverable` applies to a retained provider result whose region
    cannot be recovered under this contract. Provider fields identify the source
    record, independently of any usable original geometry or measurements.
    """

    reason: Literal['not_captured', 'region_not_recoverable']
    method: Optional[str] = None
    provider_run_id: Optional[str] = None
    source_record_id: Optional[str] = None

    @property
    def status(self) -> Literal['unavailable']:
        """Return the availability of this spatial reference."""
        return 'unavailable'
