"""Read time slices of the public MediaWiki history dumps by HTTP range request.

The dumps are time-sorted bz2 TSV files. bz2 blocks decode independently: find the
48-bit block magic at any bit offset, re-align, and wrap one block as its own stream.
"""
import bz2, time, http.client, ssl
from datetime import datetime

HOST, ROOT = "dumps.wikimedia.org", "/other/mediawiki_history/2026-11"
MAGIC, EOS = 0x314159265359, 0x177245385090
CTX = ssl.create_default_context()


class Remote:
    """One dump file over one keep-alive connection."""

    def __init__(self, wiki, part):
        self.path = f"{ROOT}/{wiki}/2026-11.{wiki}.{part}.tsv.bz2"
        self.c, self.nbytes = None, 0
        self.size = int(self.req("HEAD").getheader("Content-Length"))

    def req(self, method, rng=None):
        for k in range(6):
            try:
                if self.c is None:
                    self.c = http.client.HTTPSConnection(HOST, timeout=60, context=CTX)
                h = {"User-Agent": "research-script/1.0"}
                if rng:
                    h["Range"] = "bytes=%d-%d" % rng
                self.c.request(method, self.path, headers=h)
                r = self.c.getresponse()
                r.data = r.read()
                if r.status not in (200, 206):
                    raise OSError(f"HTTP {r.status} {self.path}")
                return r
            except (OSError, http.client.HTTPException) as e:
                err, self.c = e, None
                if "HTTP 404" in str(e):
                    break
                time.sleep(4 * (k + 1))
        raise err

    def get(self, a, n):
        d = self.req("GET", (a, min(a + n, self.size) - 1)).data
        self.nbytes += len(d)
        return d


def find_marks(buf):
    """Sorted (bit offset, magic) of block / end-of-stream marks in buf."""
    marks = []
    for m in (MAGIC, EOS):
        for s in range(8):
            p = (m << (8 - s)).to_bytes(7, "big")[1:6]
            i = buf.find(p)
            while i != -1:
                j = i - 1
                if j >= 0 and j + 7 <= len(buf):
                    v = int.from_bytes(buf[j:j + 7], "big")
                    if (v >> (8 - s)) & ((1 << 48) - 1) == m:
                        marks.append((j * 8 + s, m))
                i = buf.find(p, i + 1)
    return sorted(marks)


def decode_block(buf, b0, b1):
    """Decompress the single block occupying bits [b0, b1); its CRC is checked by bz2."""
    n, B0, B1 = b1 - b0, b0 // 8, (b1 + 7) // 8
    v = (int.from_bytes(buf[B0:B1], "big") >> (B1 * 8 - b1)) & ((1 << n) - 1)
    crc = (v >> (n - 80)) & 0xFFFFFFFF
    nb = n + 80
    pad = -nb % 8
    return bz2.decompress(b"BZh9" + (((v << 80) | (EOS << 32) | crc) << pad).to_bytes((nb + pad) // 8, "big"))


def blocks(buf, marks):
    """Yield (data, start_bit, end_bit) of complete consecutive blocks (false marks merged)."""
    i = 0
    while i < len(marks) - 1:
        if marks[i][1] == EOS:
            i += 1
            continue
        for j in range(i + 1, min(i + 4, len(marks))):
            try:
                d = decode_block(buf, marks[i][0], marks[j][0])
            except (OSError, EOFError, ValueError):
                continue
            yield d, marks[i][0], marks[j][0]
            i = j
            break
        else:
            i += 1


def ts(s):
    return (datetime.strptime(s, "%Y-%m-%d %H:%M:%S") - datetime(1970, 1, 1)).total_seconds()


def row_ts(ln):
    f = ln.split(b"\t", 5)
    return ts(f[4][:19].decode()) if len(f) > 5 and f[4][:2] == b"20" else None


def probe(R, off, n=330_000):
    while True:
        buf = R.get(off, n)
        for d, _, _ in blocks(buf, find_marks(buf)):
            for ln in d.split(b"\n")[1:-1]:
                t = row_ts(ln)
                if t is not None:
                    return t
        if off + n >= R.size:
            return None
        n *= 2


def read(R, t0, t1, span, slack=1500):
    """All rows (split) with t0 <= ts < t1. span = (file start time, file end time)."""
    lo, hi, tlo, thi = 0, R.size, span[0], span[1]
    for k in range(25):
        if t0 - tlo <= slack or hi - lo < 700_000:
            break
        rate = (hi - lo) / max(thi - tlo, 1)
        x = lo + (t0 - slack / 2 - tlo) * rate if k % 4 != 3 else (lo + hi) / 2
        x = int(min(max(x, lo + 100_000), hi - 300_000))
        t = probe(R, x)
        if t is None or t >= t0:
            hi, thi = x, (t if t is not None else thi)
        else:
            lo, tlo = x, t
    pos, buf, rest, base = lo, b"", None, None
    step = 1_500_000
    while pos < R.size:
        d0 = R.get(pos, step)
        pos += len(d0)
        buf += d0
        end = None
        for d, b0, b1 in blocks(buf, find_marks(buf)):
            if end is not None and b0 != end:
                raise ValueError("gap between blocks")
            end = b1
            if rest is None:
                d = d.split(b"\n", 1)[1] if lo > 0 else d
                rest = b""
            parts = (rest + d).split(b"\n")
            rest = parts.pop()
            for ln in parts:
                t = row_ts(ln)
                if t is None:
                    continue
                if base is None:
                    base = t
                    if lo > 0 and t >= t0:
                        raise ValueError("seek overshot")
                if t >= t1:
                    return
                if t >= t0:
                    yield t, ln.split(b"\t")
        if end is not None:
            buf = buf[end // 8:]
            # keep the mark findable: find_marks needs one byte before it
            if end % 8 == 0 or True:
                buf = b"\0" + buf
