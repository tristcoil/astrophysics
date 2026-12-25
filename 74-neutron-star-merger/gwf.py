"""A small reader for gravitational-wave frame files (.gwf), written from the spec.

LIGO and Virgo store their data in the "frame" format of the Common Data Frame
Format specification (LIGO-T970130 / VIR-067A-08). The glitch-subtracted
Livingston data this project needs exist only as a frame file, and no frame
library is installed here, so this module reads version-8 frames directly.

The format is self-describing, which keeps the reader small:

- A 40-byte file header ("IGWD", the format version, the sizes of the integer
  and float types, and known constants -- 0x1234, pi -- written in the file's
  byte order so a reader can check it).
- Then a sequence of *structures*. Each starts with its total length (8
  bytes), a checksum type (1), a class number (1) and an instance number (4).
- Two classes are fixed: FrSH (class 1) announces a structure type -- its name
  and the class number this file uses for it -- and the FrSE (class 2) entries
  that follow list its elements in order: name and type, e.g. ``nData INT_8U``
  or ``dx REAL_8[nDim]``. Every other structure is decoded with that dictionary.
- Data live in FrVect structures: a name (the channel), a compression code, a
  type code, the number of samples, the (possibly compressed) bytes, then the
  sampling step and start offset. FrameH carries the frame's GPS start time,
  FrProcData/FrAdcData a channel's offset from it.

Only what the LIGO open-data frames use is implemented: raw and zlib-compressed
vectors (codes 0, 1, 3 "differential + gzip", 6 "gzip for floats"). Anything else
raises, rather than returning wrong numbers. Large data blocks are not read
into memory until asked for, so listing a 1 GB file's channels is instant.

Checked in ``test_gwf.py`` against GWOSC files distributed in both HDF5 and GWF:
the samples agree bit for bit.
"""

from __future__ import annotations

import re
import struct
import zlib
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

# Scalar element types: (struct code, size). STRING and PTR_STRUCT are special.
_SCALARS = {
    "CHAR": ("b", 1), "CHAR_U": ("B", 1),
    "INT_2S": ("h", 2), "INT_2U": ("H", 2),
    "INT_4S": ("i", 4), "INT_4U": ("I", 4),
    "INT_8S": ("q", 8), "INT_8U": ("Q", 8),
    "REAL_4": ("f", 4), "REAL_8": ("d", 8),
    "COMPLEX_8": ("ff", 8), "COMPLEX_16": ("dd", 16),
}
#: FrVect "type" codes -> numpy dtype (without byte order).
_VECT_DTYPES = {
    0: "i1", 1: "i2", 2: "f8", 3: "f4", 4: "i4", 5: "i8", 6: "c8", 7: "c16",
    9: "u2", 10: "u4", 11: "u8", 12: "u1",
}
_ARRAY = re.compile(r"^(\w+)\[(\w+)\]$")
#: Data blocks larger than this are not read while scanning; their position is kept.
_LAZY_BYTES = 1 << 16


@dataclass
class Vect:
    """One FrVect: a named, possibly compressed, array with its sampling."""

    name: str
    compress: int
    type: int
    n_data: int
    n_bytes: int
    data_offset: int          # file offset of the (compressed) bytes
    dx: float
    start_x: float
    unit_x: str
    unit_y: str
    raw: bytes | None = None  # filled for small vectors

    @property
    def little_endian(self) -> bool:
        return bool(self.compress & 0x100)

    @property
    def algorithm(self) -> int:
        return self.compress & 0xFF


@dataclass
class Channel:
    """A channel's data vector placed in time: GPS start, sample step, vector."""

    name: str
    gps_start: float
    dt: float
    vect: Vect
    kind: str  # "proc", "adc" or "sim"


@dataclass
class FrameFile:
    """Index of a frame file: its channels and where their data sit."""

    path: Path
    version: int
    little_endian: bool
    #: channel name -> its segments, one per frame, in file order
    channels: dict[str, list[Channel]] = field(default_factory=dict)
    frames: list[dict] = field(default_factory=list)


class _Reader:
    """Sequential decoder for one file, driven by the file's own dictionary."""

    def __init__(self, f, endian: str):
        self.f = f
        self.e = endian
        self.classes: dict[int, str] = {1: "FrSH", 2: "FrSE"}
        self.layouts: dict[str, list[tuple[str, str]]] = {}
        self._current_sh: str | None = None

    # -- primitive reads --------------------------------------------------
    def read(self, n: int) -> bytes:
        b = self.f.read(n)
        if len(b) != n:
            raise EOFError("frame file ended inside a structure")
        return b

    def scalar(self, t: str):
        code, size = _SCALARS[t]
        v = struct.unpack(self.e + code, self.read(size))
        return complex(*v) if len(v) == 2 else v[0]

    def string(self) -> str:
        n = struct.unpack(self.e + "H", self.read(2))[0]
        return self.read(n).rstrip(b"\x00").decode("latin-1") if n else ""

    def pointer(self) -> tuple[int, int]:
        return struct.unpack(self.e + "HI", self.read(6))

    # -- one element of a structure --------------------------------------------
    def element(self, typestr: str, values: dict):
        typestr = typestr.strip()
        if typestr == "STRING":
            return self.string()
        if typestr.startswith("PTR_STRUCT"):
            return self.pointer()
        if typestr in _SCALARS:
            return self.scalar(typestr)
        m = _ARRAY.match(typestr.replace(" ", ""))
        if not m:
            raise ValueError(f"unsupported frame element type {typestr!r}")
        base, count = m.groups()
        n = int(count) if count.isdigit() else int(values[count])
        if base == "STRING":
            return [self.string() for _ in range(n)]
        if base.startswith("PTR_STRUCT"):
            return [self.pointer() for _ in range(n)]
        if base in ("CHAR", "CHAR_U") and n > _LAZY_BYTES:
            pos = self.f.tell()
            self.f.seek(n, 1)
            return ("lazy", pos, n)
        code, size = _SCALARS[base]
        raw = self.read(size * n)
        if base in ("CHAR", "CHAR_U"):
            return raw
        dtype = {"b": "i1", "B": "u1", "h": "i2", "H": "u2", "i": "i4", "I": "u4",
                 "q": "i8", "Q": "u8", "f": "f4", "d": "f8"}[code[0]]
        if code in ("ff", "dd"):
            dtype = "c8" if code == "ff" else "c16"
        return np.frombuffer(raw, dtype=("<" if self.e == "<" else ">") + dtype).copy()

    # -- whole structures -----------------------------------------------------
    def structure(self):
        """Decode the next structure: (class name, fields, class number, instance)."""
        start = self.f.tell()
        head = self.f.read(14)
        if len(head) < 14:
            return None
        length, _chk, cls, inst = struct.unpack(self.e + "QBBI", head)
        if length < 14:
            raise ValueError(f"corrupt structure length {length} at byte {start}")
        name = self.classes.get(cls)
        if name == "FrSH":
            sh_name = self.string()
            sh_class = self.scalar("INT_2U")
            self.string()  # comment
            self.classes[sh_class] = sh_name
            self.layouts[sh_name] = []
            self._current_sh = sh_name
            fields = {"name": sh_name, "class": sh_class}
        elif name == "FrSE":
            se_name, se_type = self.string(), self.string()
            self.string()  # comment
            self.layouts[self._current_sh].append((se_name, se_type))
            fields = {"name": se_name, "type": se_type}
        elif name in ("FrVect", "FrameH", "FrProcData", "FrAdcData", "FrSimData"):
            fields = {}
            for el_name, el_type in self.layouts[name]:
                fields[el_name] = self.element(el_type, fields)
        else:
            fields = {}
        self.f.seek(start + length)
        return name or f"class{cls}", fields, cls, inst


def scan(path) -> FrameFile:
    """Index every channel in a frame file (no large data are read)."""
    path = Path(path)
    with open(path, "rb") as f:
        head = f.read(40)
        if head[:4] != b"IGWD":
            raise ValueError(f"{path.name} is not a frame file")
        version = head[5]
        if version != 8:
            raise ValueError(f"frame format version {version}; this reader handles version 8")
        # The file states its byte order by writing 0x1234 as a 2-byte integer.
        endian = "<" if head[12:14] == b"\x34\x12" else ">"
        if struct.unpack(endian + "d", head[30:38])[0] != np.pi:
            raise ValueError("byte-order check failed")
        rd = _Reader(f, endian)
        ff = FrameFile(path=path, version=version, little_endian=(endian == "<"))

        vects: dict[tuple[int, int], Vect] = {}
        pending = []   # channel structures of the current frame: (kind, fields)
        frame_gps = None

        def resolve():
            # Pointers are (class, instance) pairs valid within one frame.
            for kind, fv in pending:
                ptr = fv["data"][0] if isinstance(fv["data"], list) else fv["data"]
                v = vects.get(tuple(int(x) for x in ptr))
                if v is None:
                    continue
                offset = float(fv.get("timeOffset", 0.0) or 0.0)
                seg = Channel(name=fv["name"], gps_start=frame_gps + offset + v.start_x, dt=v.dx,
                              vect=v, kind={"FrProcData": "proc", "FrAdcData": "adc",
                                            "FrSimData": "sim"}[kind])
                ff.channels.setdefault(fv["name"], []).append(seg)
            pending.clear()
            vects.clear()

        while True:
            item = rd.structure()
            if item is None:
                break
            name, fv, cls, inst = item
            if name == "FrameH":
                resolve()
                frame_gps = fv["GTimeS"] + 1e-9 * fv["GTimeN"]
                ff.frames.append({"gps": frame_gps, "dt": fv["dt"], "run": fv["run"]})
            elif name in ("FrProcData", "FrAdcData", "FrSimData"):
                pending.append((name, fv))
            elif name == "FrVect":
                data = fv["data"]
                lazy = isinstance(data, tuple) and data[0] == "lazy"
                vects[(cls, inst)] = Vect(
                    name=fv["name"], compress=int(fv["compress"]), type=int(fv["type"]),
                    n_data=int(fv["nData"]), n_bytes=int(fv["nBytes"]),
                    data_offset=data[1] if lazy else -1,
                    dx=float(fv["dx"][0]) if len(fv["dx"]) else 0.0,
                    start_x=float(fv["startX"][0]) if len(fv["startX"]) else 0.0,
                    unit_x=(fv["unitX"][0] if fv["unitX"] else ""), unit_y=fv["unitY"],
                    raw=None if lazy else bytes(data))
        resolve()
    return ff


def read_vect(path, v: Vect) -> np.ndarray:
    """Decode one FrVect's samples (decompressing as needed)."""
    dtype = np.dtype(_VECT_DTYPES[v.type]).newbyteorder("<" if v.little_endian else ">")
    if v.raw is not None:
        blob = v.raw
    else:
        with open(path, "rb") as f:
            f.seek(v.data_offset)
            if v.algorithm == 0:
                blob = f.read(v.n_bytes)
            else:
                # Stream the decompression so a 0.5 GB block never sits in memory twice.
                out = np.empty(v.n_data * dtype.itemsize, dtype=np.uint8)
                d = zlib.decompressobj()
                pos, left = 0, v.n_bytes
                while left:
                    chunk = f.read(min(left, 1 << 22))
                    left -= len(chunk)
                    piece = d.decompress(chunk)
                    out[pos:pos + len(piece)] = np.frombuffer(piece, np.uint8)
                    pos += len(piece)
                piece = d.flush()
                out[pos:pos + len(piece)] = np.frombuffer(piece, np.uint8)
                pos += len(piece)
                if pos != out.size:
                    raise ValueError(f"{v.name}: decompressed {pos} bytes, expected {out.size}")
                return _undifference(np.frombuffer(out.tobytes(), dtype), v)
    if v.algorithm == 0:
        arr = np.frombuffer(blob, dtype)
    elif v.algorithm in (1, 3, 6):
        arr = np.frombuffer(zlib.decompress(blob), dtype)
    else:
        raise NotImplementedError(f"{v.name}: frame compression code {v.algorithm} not supported")
    if arr.size != v.n_data:
        raise ValueError(f"{v.name}: {arr.size} samples, header says {v.n_data}")
    return _undifference(arr, v)


def _undifference(arr: np.ndarray, v: Vect) -> np.ndarray:
    """Code 3 stores differences of integers; floats are never differenced."""
    if v.algorithm == 3 and arr.dtype.kind in "iu":
        arr = np.cumsum(arr, dtype=arr.dtype)
    if v.algorithm not in (0, 1, 3, 6):
        raise NotImplementedError(f"{v.name}: frame compression code {v.algorithm} not supported")
    return arr.astype(arr.dtype.newbyteorder("="))


def read_channel(path, name: str, *, index: FrameFile | None = None):
    """``(gps_start, dt, samples)`` for one channel, frames joined end to end."""
    ff = index or scan(path)
    if name not in ff.channels:
        raise KeyError(f"{name} not in {Path(path).name}; channels: {sorted(ff.channels)}")
    segs = ff.channels[name]
    parts = [read_vect(path, seg.vect) for seg in segs]
    for a, b, pa in zip(segs[:-1], segs[1:], parts[:-1]):
        gap = b.gps_start - (a.gps_start + len(pa) * a.dt)
        if abs(gap) > 0.5 * a.dt or b.dt != a.dt:
            raise ValueError(f"{name}: frames are not contiguous (gap {gap} s)")
    return segs[0].gps_start, segs[0].dt, parts[0] if len(parts) == 1 else np.concatenate(parts)
