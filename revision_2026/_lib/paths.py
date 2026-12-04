# -*- coding: utf-8 -*-
"""Resolve the roots the revision scripts need, without hardcoding anything.

These scripts were written against a temporary scratchpad directory that no longer
exists, and several hardcoded the authoring machine's project path. Both are replaced
by the helpers below.

    import sys, os
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_lib"))
    from paths import proj, revision_out

    B   = proj()
    OUT = revision_out()

Resolution: environment variable first, then the default.
    NMD_PROJ          project root   default "." (so: run from the project root)
    NMD_REVISION_OUT  intermediates  default <proj>/revision_2026/_out
"""
import os


def proj():
    return os.environ.get("NMD_PROJ") or "."


def revision_out(create=True):
    """Shared intermediates between numbered steps.

    The numbered chains (R1-2c-ii runs 00 -> 13) pass data between steps through this
    directory, so every step must resolve the SAME one or a later step silently reads an
    older vintage -- or nothing at all.
    """
    d = os.environ.get("NMD_REVISION_OUT") or os.path.join(
        proj(), "revision_2026", "_out")
    if create and not os.path.isdir(d):
        os.makedirs(d, exist_ok=True)
    return d


def fig_data():
    d = os.path.join(proj(), "nmd_fig_data")
    if not os.path.isdir(d):
        raise SystemExit(
            "nmd_fig_data does not resolve: %s\n"
            "  Run from the project root, or set NMD_PROJ." % os.path.abspath(d))
    return d
