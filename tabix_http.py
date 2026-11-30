# -*- coding: utf-8 -*-
"""手写 tabix over HTTPS：解析 .tbi + Range 请求取区域数据（不依赖 pysam）"""
import struct, zlib, time, urllib.request

LEVELS = [(1, 26), (9, 23), (73, 20), (585, 17), (4681, 14)]

def reg2bins(beg, end):
    end -= 1
    bins = [0]
    for off, shift in LEVELS:
        for k in range(off + (beg >> shift), off + (end >> shift) + 1):
            bins.append(k)
    return bins

def bgzf_inflate(buf):
    out = []
    i = 0
    while i < len(buf):
        d = zlib.decompressobj(16 + zlib.MAX_WBITS)
        chunk = d.decompress(buf[i:])
        out.append(chunk)
        used = len(buf[i:]) - len(d.unused_data)
        if used == 0:
            break
        i += used
    return b"".join(out)

def read_tbi(path_or_bytes):
    if isinstance(path_or_bytes, bytes):
        raw = bgzf_inflate(path_or_bytes)
    else:
        raw = bgzf_inflate(open(path_or_bytes, "rb").read())
    off = 0
    magic, n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm = struct.unpack_from("<4s8i", raw, off)
    assert magic == b"TBI\x01", "not a tbi"
    off += 36
    names = raw[off:off + l_nm].split(b"\x00")[:-1]
    off += l_nm
    refs = {}
    for name in names:
        name = name.decode()
        n_bin, = struct.unpack_from("<i", raw, off); off += 4
        bins = {}
        for _ in range(n_bin):
            bin_id, n_chunk = struct.unpack_from("<Ii", raw, off); off += 8
            chunks = []
            for _c in range(n_chunk):
                b, e = struct.unpack_from("<QQ", raw, off); off += 16
                chunks.append((b, e))
            bins[bin_id] = chunks
        n_intv, = struct.unpack_from("<i", raw, off); off += 4
        off += 8 * n_intv  # linear index 不用
        refs[name] = bins
    return refs

def fetch_range(url, start, end_incl, retries=4):
    req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end_incl}", "User-Agent": "tabix-client"})
    for a in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except Exception as e:
            print(f"  range retry {a}: {e}", flush=True)
            time.sleep(10)
    raise RuntimeError("range fetch failed")

def region_chunks(bins_dict, beg, end):
    chunks = []
    for b in reg2bins(beg, end):
        chunks += bins_dict.get(b, [])
    if not chunks:
        return []
    chunks.sort()
    merged = [list(chunks[0])]
    for b, e in chunks[1:]:
        if b <= merged[-1][1] + (1 << 16):  # 相邻虚拟偏移合并
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([b, e])
    # 虚拟偏移：(coffset<<16)|boffset；块长 = 末块coffset - 首块coffset + 一个块(64KB)
    return [(b >> 16, ((e >> 16) - (b >> 16)) + 65536) for b, e in merged]

def get_header(url):
    """读文件头几个 bgzf 块拿表头"""
    buf = fetch_range(url, 0, 65535)
    txt = bgzf_inflate(buf).decode("utf-8", "ignore")
    for line in txt.splitlines():
        if line.startswith("#") or "chrom" in line.lower() or "pos" in line.lower():
            return line
    return txt.splitlines()[0]

def query_region(url, tbi_refs, chrom, beg, end, col_names=None, throttle=2.0):
    bins_dict = tbi_refs.get(chrom) or tbi_refs.get(f"chr{chrom}") or tbi_refs.get(chrom.replace("chr", ""))
    if bins_dict is None:
        raise RuntimeError(f"chrom {chrom} not in tbi refs: {list(tbi_refs)[:5]}")
    ranges = region_chunks(bins_dict, beg, end)
    if not ranges:
        return []
    lines = []
    for cs, length in ranges:
        buf = fetch_range(url, cs, cs + length - 1)
        txt = bgzf_inflate(buf).decode("utf-8", "ignore")
        for line in txt.splitlines():
            if line and not line.startswith("#"):
                lines.append(line)
        time.sleep(throttle)  # EBI 要求限速
    return lines
