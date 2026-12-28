# SPDX-License-Identifier: GPL-3.0-only
"""Acquire a measured one-hour Homestake pilot, not the paper's full campaign.

No repository data writes; archive failures and gaps abort without fallback.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.signal import csd
from obspy import UTCDateTime
from obspy.clients.fdsn import Client
from et_instrument.newtonian_reference import body_wave_strain_csd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--start", default="2015-04-15T00:00:00")
    args = parser.parse_args()
    start = UTCDateTime(args.start)
    end = start + 3600
    if not UTCDateTime("2015-03-26") <= start < end <= UTCDateTime("2017-01-01"):
        parser.error("pilot must lie within the overlapping station metadata epochs")
    args.directory.mkdir(parents=True, exist_ok=True)
    client = Client("https://service.earthscope.org", timeout=120)
    data = {}
    rate = None
    evidence = []
    for station in ("D2000", "E2000"):
        inv = client.get_stations(network="X6", station=station, channel="HH*",
                                  starttime=start, endtime=end, level="response")
        xml = args.directory / f"{station}.xml"
        inv.write(str(xml), format="STATIONXML")
        for azimuth, direction in ((0, "N"), (90, "E")):
            matches = [(s, ch) for n in inv for s in n for ch in s
                       if abs(ch.dip) <= 1 and abs((ch.azimuth-azimuth+180)%360-180) <= 1
                       and ch.start_date <= start and (ch.end_date is None or ch.end_date >= end)]
            if len(matches) != 1:
                raise ValueError(f"{station}: no unique calibrated {direction} component")
            st, ch = matches[0]
            fs = float(ch.sample_rate)
            if fs <= 90 or (rate is not None and fs != rate):
                raise ValueError("pilot requires matching native rates above 90 Hz")
            rate = fs
            stream = client.get_waveforms("X6", st.code, ch.location_code, ch.code,
                                          start, end - 1/fs)
            if len(stream) != 1:
                raise ValueError("gap, overlap or multiple traces; no implicit merge")
            trace = stream[0]
            if (trace.stats.starttime != start or trace.stats.npts != round(3600*fs)
                    or trace.stats.sampling_rate != fs or np.ma.isMaskedArray(trace.data)):
                raise ValueError("incomplete or misaligned samples")
            raw = args.directory / f"{station}-{direction}.mseed"
            stream.write(str(raw), format="MSEED")
            trace.remove_response(inventory=inv, output="VEL",
                                  pre_filt=(0.1, 0.2, 40., 45.), water_level=None)
            if not np.isfinite(trace.data).all():
                raise ValueError("invalid calibrated velocity")
            data[(station, direction)] = trace.data
            evidence.append({"id": trace.id, "direction": direction, "rate_hz": fs,
                             "samples": trace.stats.npts, "unit": "m/s",
                             "waveform_sha256": hashlib.sha256(raw.read_bytes()).hexdigest(),
                             "stationxml_sha256": hashlib.sha256(xml.read_bytes()).hexdigest()})
    spectra = []
    for direction in ("N", "E"):
        f, spectrum = csd(data[("E2000", direction)], data[("D2000", direction)],
                          fs=rate, window="hann", nperseg=round(100*rate), noverlap=0,
                          detrend="constant", scaling="density")
        # scipy CSD uses conj(first)*second; arguments select D*conj(E).
        spectra.append(spectrum)
    keep = (f >= 1) & (f <= 40)
    v = (spectra[0][keep] + spectra[1][keep]) / 2
    h = body_wave_strain_csd(f[keep], v)
    summary = []
    for freq in (3., 10., 30.):
        i = int(np.argmin(abs(f[keep]-freq)))
        summary.append({"frequency_hz": float(f[keep][i]),
                        "velocity_csd_real": float(v[i].real), "velocity_csd_imag": float(v[i].imag),
                        "single_mass_strain_csd_real": float(h[i].real),
                        "single_mass_strain_csd_imag": float(h[i].imag)})
    print(json.dumps({"network": "X6", "start_utc": str(start), "end_exclusive_utc": str(end),
                      "channels": evidence, "segment_seconds": 100, "segments": 36,
                      "prefilter_hz": [0.1, 0.2, 40, 45], "csd_convention": "D2000 conj(E2000)",
                      "velocity_csd_unit": "(m/s)^2/Hz", "strain_csd_unit": "1/Hz",
                      "selected_bins": summary, "physics_qualified": False}, indent=2))


if __name__ == "__main__":
    main()
