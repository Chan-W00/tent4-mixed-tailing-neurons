"""Read spike times from an Axion AxIS .spk file (Python port of the AxIS MATLAB reader in
<AxIS installation>/AxIS MATLAB Files: AxisFile.m, EntryRecord.m, BlockVectorHeader.m, ChannelArray.m,
ChannelMapping.m, SpikeDataSet.m). Only what a raster needs: per spike the electrode and the time.

    read_spikes(path) -> dict(fs=..., spikes=DataFrame[well, electrode, time_s, amp_uV, std_uV, thr_mult])

Electrode labels follow AxIS spike lists: "<well>_<electrode column><electrode row>", e.g. "A3_21".
Spike time = (startingSample + triggerSample) / fs, as in SpikeDataSet.LoadAllSpikes.
"""
import struct
import sys

import numpy as np
import pandas as pd

MAGIC = b"AxionBio"
PRIMARY_MAXENTRIES, SUB_MAXENTRIES = 123, 126
T_TERMINATE, T_CHANNELARRAY, T_BVHEADER, T_BVDATA, T_BVEXT = 0x00, 0x02, 0x03, 0x04, 0x05


def _records(slots):
    out = []
    for v in slots:
        typ = int(v >> 56)
        hi = (int(v) >> 32) & 0xFFFFFF
        lo = int(v) & 0xFFFFFFFF
        length = float("inf") if (hi == 0xFFFFFF and lo == 0xFFFFFFFF) else (hi << 32) | lo
        out.append((typ, length))
    return out


def read_spikes(path):
    f = open(path, "rb")
    assert f.read(8) == MAGIC, "not an AxIS file"
    _ptype, vmaj, vmin = struct.unpack("<3H", f.read(6))
    _notes_start, notes_len = struct.unpack("<QI", f.read(12))
    assert vmaj == 1 and notes_len == 600, f"unsupported header {vmaj}.{vmin}"
    entries_start = struct.unpack("<q", f.read(8))[0]
    recs = _records(np.frombuffer(f.read(8 * PRIMARY_MAXENTRIES), "<u8"))
    f.seek(entries_start)
    chans, hdr, data = None, None, None
    while True:
        done = False
        for typ, length in recs:
            if typ == T_TERMINATE:
                done = True
                break
            start = f.tell()
            if typ == T_CHANNELARRAY:
                _plate, n = struct.unpack("<2I", f.read(8))
                m = np.frombuffer(f.read(8 * n), dtype=[("wcol", "u1"), ("wrow", "u1"), ("ecol", "u1"),
                                                         ("erow", "u1"), ("achk", "u1"), ("idx", "u1"),
                                                         ("aux", "<u2")])
                chans = {(int(r["achk"]), int(r["idx"])):
                         (f"{chr(64 + r['wrow'])}{r['wcol']}", f"{r['ecol']}{r['erow']}") for r in m}
            elif typ == T_BVHEADER:
                fs, vscale = struct.unpack("<2d", f.read(16))
                f.read(28)                                   # two DateTime (7 x uint16 each)
                first, nch, nsamp, bhs = struct.unpack("<q3I", f.read(20))
                hdr = dict(fs=fs, vscale=vscale, first=first, nch=nch, nsamp=nsamp, bhs=bhs)
            elif typ == T_BVDATA:
                data = (start, length)
                if length != float("inf"):
                    f.seek(start + length)
                else:
                    done = True
                    break
            else:
                f.seek(start + length)
        if done:
            break
        magic = f.read(8)
        if magic != MAGIC:
            raise ValueError("bad sub-header")
        recs = _records(np.frombuffer(f.read(8 * SUB_MAXENTRIES), "<u8"))
        f.read(4 + 4)                                        # CRC + pad
    assert hdr and chans and data, "spike header / channel array / data not found"
    assert hdr["nch"] == 1 and hdr["bhs"] >= 30, "not a spike (Spike_v1) data set"
    reserved = hdr["bhs"] - 30
    fields = [("start", "<i8"), ("channel", "u1"), ("chip", "u1"), ("trig", "<i4"), ("std", "<f8"),
              ("mult", "<f8")]
    if reserved:
        fields.append(("res", f"V{reserved}"))
    fields.append(("wave", "<i2", (hdr["nsamp"],)))
    dt = np.dtype(fields)
    f.seek(0, 2)
    end = f.tell()
    length = data[1] if data[1] != float("inf") else end - data[0]
    n = int(length // dt.itemsize)
    arr = np.memmap(path, dtype=dt, mode="r", offset=data[0], shape=(n,))
    lab = [chans[(int(c), int(i))] for c, i in zip(arr["chip"], arr["channel"])]
    wave = np.asarray(arr["wave"], float) * hdr["vscale"] * 1e6          # uV
    trig = np.clip(np.asarray(arr["trig"]), 0, hdr["nsamp"] - 1)
    amp = np.abs(wave[np.arange(n), trig])
    df = pd.DataFrame({"well": [a for a, _ in lab], "electrode": [f"{a}_{b}" for a, b in lab],
                       "time_s": (np.asarray(arr["start"], float) + np.asarray(arr["trig"], float)) / hdr["fs"],
                       "amp_uV": amp, "std_uV": np.abs(np.asarray(arr["std"])) * 1e6,          # stored in volts
                       "thr_mult": np.asarray(arr["mult"])})
    f.close()
    return dict(fs=hdr["fs"], spikes=df.sort_values("time_s", kind="stable").reset_index(drop=True))


if __name__ == "__main__":
    r = read_spikes(sys.argv[1])
    s = r["spikes"]
    print(f"fs {r['fs']}, spikes {len(s):,}, threshold multiplier {s.thr_mult.unique()[:5]}")
    print(s.head())
