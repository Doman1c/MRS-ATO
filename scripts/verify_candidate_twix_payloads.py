"""Verify derived WIP529 ADC payloads against original records byte-for-byte."""

import argparse
import json
from pathlib import Path
import struct


def verify(manifest_path):
    selection = json.loads(manifest_path.read_text(encoding="utf8"))
    original = Path(selection["source"])
    derived = Path(selection["destination"])
    with original.open("rb") as source, derived.open("rb") as target:
        start_src = struct.unpack("<I", source.read(4))[0]
        start_dst = struct.unpack("<I", target.read(4))[0]
        assert start_src == start_dst
        source.seek(start_src)
        npoints, ncoils = struct.unpack("<HH", source.read(32)[28:32])
        mdh_bytes = 128
        channel_bytes = mdh_bytes + 8 * npoints
        stride = channel_bytes * ncoils
        target.seek(start_dst)
        for idx, local_set in zip(selection["original_scan_counter"], selection["output_set_zero_based"], strict=True):
            source.seek(start_src + stride * (idx - 1))
            expected = bytearray(source.read(stride))
            for channel in range(ncoils):
                struct.pack_into("<H", expected, channel * channel_bytes + 46, local_set)
            actual = target.read(stride)
            assert actual == expected, f"Mismatch in candidate record from original scan counter {idx}"
        assert target.read(128)[20] & 1, "No acquisition terminator after selected ADCs"
    return {"selection_file": str(manifest_path), "adc_records_verified": selection["selected_acquired_transients"],
            "channels": ncoils, "points": npoints, "exact_adc_bytes_except_rebased_set": True}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifests", nargs="+", type=Path)
    args = parser.parse_args()
    print(json.dumps([verify(x) for x in args.manifests], indent=2))
