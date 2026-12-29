"""Tests for the time reference and data coverage of Party.lag_calc."""
import numpy as np
import pytest
from obspy import Stream, Trace, UTCDateTime

from eqcorrscan import Detection, Family, Party, Template


def _family(station, lowcut=2.0):
    """Return a template and a detection four seconds into a short trace."""
    trace = Trace(np.random.default_rng(7).standard_normal(1000),
                  header=dict(network="XX", station=station, channel="HHZ",
                              sampling_rate=50., starttime=UTCDateTime(0)))
    window = trace.slice(UTCDateTime(4), UTCDateTime(5)).copy()
    template = Template(
        name=station.lower(), st=Stream([window]),
        lowcut=lowcut, highcut=18., samp_rate=50., filt_order=4,
        process_length=20., prepick=0.2)
    detection = Detection(
        template_name=template.name, detect_time=UTCDateTime(4),
        no_chans=1, chans=[(station, "HHZ")], detect_val=0.5,
        threshold=0.3, threshold_type="absolute", threshold_input=0.3,
        typeofdet="corr")
    detection._calculate_event(template=template, estimate_origin=False)
    return Family(template=template, detections=[detection]), Stream([trace])


@pytest.mark.parametrize("processed", [False, True])
def test_skip_missing_group(processed, caplog):
    missing, _ = _family("MISS", lowcut=3.)
    covered, stream = _family("GOOD")
    party = Party([missing, covered])
    catalog = party.lag_calc(stream, pre_processed=processed, parallel=False)
    assert len(catalog) == 1
    assert catalog[0].picks[0].waveform_id.station_code == "GOOD"
    assert "No matching" in caplog.text
    assert "miss" in caplog.text


def test_no_matching_channels(caplog):
    family, _ = _family("MISS")
    catalog = Party([family]).lag_calc(
        Stream(), pre_processed=False, parallel=False)
    assert len(catalog) == 0
    assert "No matching" in caplog.text


def test_partial_coverage_and_prepick(caplog):
    family, stream = _family("GOOD")
    later = family[0].copy()
    later.detect_time += 60
    later.id = "later"
    family += later
    catalog = Party([family]).lag_calc(
        stream, pre_processed=True, parallel=False)
    assert len(catalog) == 1
    assert catalog[0].picks[0].time == UTCDateTime(4.2)
    assert "Not all detections have matching data" in caplog.text


def test_time_relative_to_first_used_channel():
    family, _ = _family("GOOD")
    template, detection = family.template, family[0]
    early = template.st[0].copy()
    early.stats.station = "ABSENT"
    early.stats.starttime -= 1
    late = template.st[0].copy()
    late.stats.station = "LATE"
    late.stats.starttime += 0.5
    template.st = Stream([early, template.st[0], late])
    detection.chans.append(("LATE", "HHZ"))
    detection.no_chans = 2
    detection._calculate_event(template=template, estimate_origin=False)
    times = {p.waveform_id.station_code: p.time for p in detection.event.picks}
    assert times == {"GOOD": UTCDateTime(4.2), "LATE": UTCDateTime(4.7)}
