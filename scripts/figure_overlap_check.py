#!/usr/bin/env python3
"""Measure text/legend/data collisions on a rendered matplotlib figure.

WHY. Inspecting a downscaled PNG by eye does not find collisions; it finds only the ones large
enough to survive downsampling. This module measures them on the real canvas, which is how the
frozen Figure 4 builder already guards itself (`_assert_native_geometry_and_text`).

The non-obvious part is line sampling. Checking a line's VERTICES misses the case that matters
most: an equality diagonal drawn as `ax.plot([0, 1], [0, 1])` has two vertices, both in the
corners, and can run straight through a label in the middle without either endpoint landing
inside it. Segments are therefore densified before testing.

`intentional` lets a caller exempt a deliberate overlap, such as a label that sits on the
reference line it names and carries an opaque bbox to mask it.
"""
from __future__ import annotations
import itertools
from typing import Callable, Iterable

import numpy as np

SAMPLES_PER_SEGMENT = 400
# Text bounding boxes carry a little padding beyond the inked glyphs, so neighbouring labels can
# register a sub-pixel intersection while being visually clear. Anything at or below this area is
# a touch, not a collision. Kept deliberately tiny: at 600 dpi one square pixel is about 0.04 mm
# on a side, well under what any reader or printer resolves.
MIN_OVERLAP_PX2 = 1.0


def _bbox(artist, renderer):
    try:
        return artist.get_window_extent(renderer=renderer)
    except Exception:
        return None


def _intersects(a, b) -> bool:
    return not (a.x1 <= b.x0 or b.x1 <= a.x0 or a.y1 <= b.y0 or b.y1 <= a.y0)


def find_overlaps(fig, intentional: Callable[[str, str], bool] | None = None,
                  axes: Iterable | None = None) -> list[str]:
    """Return a list of human-readable collision descriptions; empty means clean."""
    intentional = intentional or (lambda kind, detail: False)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    problems: list[str] = []

    for index, ax in enumerate(axes if axes is not None else fig.axes):
        tag = f"axes[{index}]"
        texts = [t for t in ax.texts if t.get_visible() and t.get_text().strip()]
        if ax.title.get_text().strip():
            texts.append(ax.title)

        for first, second in itertools.combinations(texts, 2):
            bf, bs = _bbox(first, renderer), _bbox(second, renderer)
            if bf and bs and _intersects(bf, bs):
                detail = f"{first.get_text()!r} x {second.get_text()!r}"
                overlap = ((min(bf.x1, bs.x1) - max(bf.x0, bs.x0))
                           * (min(bf.y1, bs.y1) - max(bf.y0, bs.y0)))
                if overlap > MIN_OVERLAP_PX2 and not intentional("text-text", detail):
                    problems.append(f"{tag} text over text: {detail} ({overlap:.0f} px^2)")

        for text in texts:
            bt = _bbox(text, renderer)
            if bt is None:
                continue
            for line in ax.lines:
                if not line.get_visible() or len(line.get_xdata()) < 2:
                    continue
                pts = ax.transData.transform(
                    np.column_stack([line.get_xdata(), line.get_ydata()]))
                dense = np.vstack([np.linspace(pts[i], pts[i + 1], SAMPLES_PER_SEGMENT)
                                   for i in range(len(pts) - 1)])
                hits = int(((dense[:, 0] >= bt.x0) & (dense[:, 0] <= bt.x1)
                            & (dense[:, 1] >= bt.y0) & (dense[:, 1] <= bt.y1)).sum())
                detail = f"{text.get_text()!r} vs line ls={line.get_linestyle()}"
                if hits and not intentional("text-line", detail):
                    problems.append(f"{tag} line through text: {detail} ({hits} sampled points)")

        legend = ax.get_legend()
        if legend is not None:
            bl = _bbox(legend, renderer)
            for collection in ax.collections:
                offsets = collection.get_offsets()
                if len(offsets) == 0:
                    continue
                pts = ax.transData.transform(offsets)
                covered = int(((pts[:, 0] >= bl.x0) & (pts[:, 0] <= bl.x1)
                               & (pts[:, 1] >= bl.y0) & (pts[:, 1] <= bl.y1)).sum())
                if covered and not intentional("legend-points", str(covered)):
                    problems.append(f"{tag} legend covers {covered} plotted points")
            for text in texts:
                bt = _bbox(text, renderer)
                if bt and _intersects(bl, bt) and not intentional("legend-text", text.get_text()):
                    problems.append(f"{tag} legend over text: {text.get_text()!r}")

        bax = ax.get_window_extent()
        for text in texts:
            bt = _bbox(text, renderer)
            if bt is None:
                continue
            outside = (bt.x0 < bax.x0 - 1 or bt.x1 > bax.x1 + 1 or bt.y1 > bax.y1 + 14)
            if outside and not intentional("text-outside", text.get_text()):
                problems.append(f"{tag} text leaves its axes: {text.get_text()!r}")

    return problems


def assert_no_overlaps(fig, intentional=None, axes=None) -> None:
    problems = find_overlaps(fig, intentional=intentional, axes=axes)
    if problems:
        raise AssertionError("figure has collisions:\n  " + "\n  ".join(problems))
