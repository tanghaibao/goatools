"""Manages a user-specified subset of a GO DAG."""

from __future__ import print_function

__copyright__ = "Copyright (C) 2016-present, DV Klopfenstein, H Tang, All rights reserved."
__author__ = "DV Klopfenstein"


def get_go2reldepth(goterms, relationship_set):
    """Calculate depth by tracing optional relationship_set"""
    return RelDepthCalc(relationship_set).get_go2reldepth_main(goterms)

# pylint: disable=too-few-public-methods
class RelDepthCalc:
    """Calculate depth by tracing optional relationship_set, except for has_part"""

    # In go.obo, has_part points down the hierarchy, from the whole to its part. It forms cycles
    # with the other relationships, and the longest path to the top is not defined in a cycle.
    rels_down = {'has_part'}

    def __init__(self, relationship_set):
        self.relationship_set = set(relationship_set).difference(self.rels_down)

    def get_go2reldepth_main(self, goterms):
        """Calculate depth by tracing optional relationship_set"""
        go2reldepth = {}
        for rec in goterms:
            if rec.item_id not in go2reldepth:
                self._get_reldepth(rec, go2reldepth)
        return go2reldepth

    def _get_reldepth(self, rec, go2reldepth):
        """Get reldepth by tracing optional relationship_set using recursive function"""
        if rec.item_id not in go2reldepth:
            anc = rec.get_goterms_upper_rels(self.relationship_set)
            reldepth = max(self._get_reldepth(rec, go2reldepth) for rec in anc) + 1 if anc else 0
            go2reldepth[rec.item_id] = reldepth
        return go2reldepth[rec.item_id]


# Copyright (C) 2016-present, DV Klopfenstein, H Tang, All rights reserved.
