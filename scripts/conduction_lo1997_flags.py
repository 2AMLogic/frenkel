"""Classify Lo et al. Fig. 2 dots at one voltage after tracking the four curves."""

FLOOR = 3e-8  # A/cm²


def flag_dots(label, tracked, unassigned):
    """Yield (x, y, J, flag) for the tracked dot and any ambiguous neighbours."""
    _, y, current = tracked
    if current < FLOOR:
        yield (*tracked, "floor")
        return

    # Only the 29 angstrom curve has extra dots. The 45 px window checks for
    # a second series below it, independently of the 8 px tracking tolerance.
    seconds = []
    if label == "29":
        seconds = [
            (x, y2, j) for x, y2, j in unassigned if 0 < y2 - y < 45 and j >= FLOOR
        ]
    yield (*tracked, "double" if seconds else "ok")
    for dot in seconds:
        yield (*dot, "double-second")
