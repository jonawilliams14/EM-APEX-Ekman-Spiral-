"""Launch groups inferred from the archive's initial times and positions."""

PAIRS = (
    ("xr_7779a", "xr_7781a"),
    ("xr_7783a", "xr_7786a"),
    ("xr_7787a", "xr_7788a"),
    ("xr_7780b", "xr_7784b"),
    ("xr_7700b", "xr_7701b"),
    ("xr_7785b", "xr_7786b"),
)
SINGLETONS = ("xr_7782b",)
FLOATS = tuple(float_id for pair in PAIRS for float_id in pair) + SINGLETONS


def group_name(ids):
    return "_".join(ids)
