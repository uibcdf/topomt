from topomt._private.smonitor import ArgumentError


def digest_connectivity_policy(connectivity_policy, caller=None):
    if isinstance(connectivity_policy, str) and connectivity_policy in {
        'local_capacity',
        'shared_faces',
    }:
        return connectivity_policy
    raise ArgumentError(
        arg_name='connectivity_policy',
        value=connectivity_policy,
        caller=caller,
        reason='connectivity_policy must be local_capacity or shared_faces.',
    )
