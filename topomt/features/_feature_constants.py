_FEATURE_PREFIXES = {
    'base_feature': 'BSF',
    'feature_0d': 'F0D',
    'feature_1d': 'F1D',
    'feature_2d': 'F2D',
    'pocket': 'POC',
    'protrusion': 'PRO',
    'open_concavity': 'OCV',
    'groove': 'GRV',
    'interface': 'INT',
    'cleft': 'CLF',
    'void': 'VOI',
    'mouth': 'MOU',
    'channel': 'CHA',
    'chamber': 'CHM',
    'branched_channel': 'BCH',
    'percolating': 'PRC',
}

_FEATURE_TYPE_ALIASES = {
    'BaseFeature': 'base_feature',
    'Feature0D': 'feature_0d',
    'Feature1D': 'feature_1d',
    'Feature2D': 'feature_2d',
    'Pocket': 'pocket',
    'Protrusion': 'protrusion',
    'OpenConcavity': 'open_concavity',
    'Groove': 'groove',
    'Interface': 'interface',
    'Cleft': 'cleft',
    'Void': 'void',
    'Mouth': 'mouth',
    'Channel': 'channel',
    'Chamber': 'chamber',
    'BranchedChannel': 'branched_channel',
    'Percolating': 'percolating',
}

_FEATURE_TYPE_TO_CLASS_NAME = {
    'base_feature': 'BaseFeature',
    'feature_0d': 'Feature0D',
    'feature_1d': 'Feature1D',
    'feature_2d': 'Feature2D',
    'pocket': 'Pocket',
    'protrusion': 'Protrusion',
    'open_concavity': 'OpenConcavity',
    'groove': 'Groove',
    'interface': 'Interface',
    'cleft': 'Cleft',
    'void': 'Void',
    'mouth': 'Mouth',
    'channel': 'Channel',
    'chamber': 'Chamber',
    'branched_channel': 'BranchedChannel',
    'percolating': 'Percolating',
}

_FEATURE_TYPES_BY_SHAPE_TYPE = {
    'point': [
        'feature0d',
        'point',
        'pit',
        'apex',
        'summit',
        'bifurcation',
        'saddle_point',
        'ridge_tip',
    ],
    'boundary': [
        'feature1d',
        'mouth',
        'base_rim',
        'neck',
        'ridge',
        'furrow',
        'lip',
        'seam',
        'isthmus',
        'edge_loop',
        'branch_line',
        'hinge_line',
    ],
    # Public concave types include method-specific morphological refinements.
    'concavity': [
        'void',
        'pocket',
        'open_concavity',
        'groove',
        'cleft',
        'channel',
        'chamber',
        'branched_channel',
    ],
    'convexity': [
        'protrusion',
        'dome',
        'spine',
        'bulge',
        'ridge_cap',
        'knob',
        'buttress',
        'pinnacle',
    ],
    'mixed': ['feature2d', 'interface', 'patch', 'joint', 'saddle', 'trench'],
    # DFND can report a resident region with zero native wall faces as neutral.
    'neutral': ['percolating'],
}

# Provisional descriptions on native components, outside the public type registry.
_PENDING_MORPHOLOGY_LABELS = ['funnel']
# Sub-chamber *roles* inside one component (motifs on chamber_candidates): an
# antechamber, a flask bulb, a side recess. Relational, not standalone types.
_PENDING_CHAMBER_MOTIF_ROLES = ['vestibule', 'ampulla', 'alcove']

_SHAPE_TYPE_BY_FEATURE_TYPE = {}
_DIMENSIONALITY_BY_FEATURE_TYPE = {}
for shape_type, feature_types in _FEATURE_TYPES_BY_SHAPE_TYPE.items():
    for feature_type in feature_types:
        _SHAPE_TYPE_BY_FEATURE_TYPE[feature_type] = shape_type
        if shape_type in ['point']:
            _DIMENSIONALITY_BY_FEATURE_TYPE[feature_type] = 0
        elif shape_type in ['boundary']:
            _DIMENSIONALITY_BY_FEATURE_TYPE[feature_type] = 1
        elif shape_type in ['concavity', 'convexity', 'mixed', 'neutral']:
            _DIMENSIONALITY_BY_FEATURE_TYPE[feature_type] = 2
