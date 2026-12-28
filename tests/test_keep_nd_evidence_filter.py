"""keep_ND=True keeps ND annotations if evidence codes are also filtered"""

from goatools.anno.opts import AnnoOptions
from goatools.evidence_codes import EvidenceCodes


def _kept(**kws):
    """Return the evidence codes of the annotations that pass the options"""
    options = AnnoOptions(EvidenceCodes(), **kws)
    fnc = options.getfnc_qual_ev()
    return [code for code in ["EXP", "IEA", "ND"] if fnc(set(), code)]


def test_keep_nd_with_evidence_filter():
    """ND is kept unless it is excluded by name"""
    assert _kept(keep_ND=True) == ["EXP", "IEA", "ND"]
    assert _kept(keep_ND=True, ev_exclude={"IEA"}) == ["EXP", "ND"]
    assert _kept(keep_ND=True, ev_include={"Experimental"}) == ["EXP", "ND"]
    assert _kept(keep_ND=True, keep_NOT=True, ev_exclude={"IEA"}) == ["EXP", "ND"]
    assert _kept(keep_ND=True, ev_exclude={"ND"}) == ["EXP", "IEA"]
    assert _kept(ev_exclude={"IEA"}) == ["EXP"]
