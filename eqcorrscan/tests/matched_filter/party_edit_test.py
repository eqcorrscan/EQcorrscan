"""In-place edits of the families in a Party."""
import pytest
from obspy import UTCDateTime

from eqcorrscan import Detection, Family, Party, Template


def _family(name, time=0):
    """Make one family with one detection."""
    detection = Detection(
        template_name=name, detect_time=UTCDateTime(time), no_chans=1,
        detect_val=0.8, threshold=0.5, typeofdet="corr",
        threshold_type="absolute", threshold_input=0.5)
    return Family(template=Template(name=name), detections=[detection])


def test_append_and_merge():
    party = Party()
    first = _family("a")
    assert party.append(first) is party
    party.append(_family("b"))
    party.append(_family("a", time=1))
    assert party[0] is first
    assert [f.template.name for f in party] == ["a", "b"]
    assert len(party) == 3
    assert party.select("a")[1].detect_time == UTCDateTime(1)


def test_replace_family():
    party = Party([_family("a"), _family("b")])
    other = _family("c")
    party[0] = other
    assert party.select("a") is None
    assert party["c"] is other
    replacement = _family("b", time=2)
    party[-1] = replacement
    assert party[1] is replacement
    assert len(party) == 2


def test_invalid_edits_are_atomic():
    party = Party([_family("a"), _family("b")])
    before = list(party)
    with pytest.raises(TypeError):
        party.append(party[0][0])
    with pytest.raises(TypeError):
        party[0] = None
    with pytest.raises(TypeError):
        party[:] = party[0]
    with pytest.raises(IndexError):
        party[2] = _family("c")
    with pytest.raises(ValueError):
        party[0] = _family("b")
    assert all(a is b for a, b in zip(before, party))
    assert len(party.families) == 2
