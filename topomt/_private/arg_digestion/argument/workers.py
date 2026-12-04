from topomt._private.smonitor import ArgumentError


def digest_workers(workers, caller=None):
    from topomt.dfnd.core._native_clipping import _worker_count

    try:
        return _worker_count(workers)
    except ValueError as exc:
        raise ArgumentError(
            arg_name='workers', value=workers, caller=caller, reason=str(exc)
        ) from exc
