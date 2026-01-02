#!/usr/bin/env python3
"""
DecoyFasta.py (xxhash version)

Fast decoy FASTA generator for large expansions (e.g., 20k targets with 128x expansion).

Rules:
- Tryptic digest (cleave after K/R unless next is P)
- Only peptides length >= --min-pep-len are shuffled (non-C-term shuffled, last AA fixed)
- If peptide can't find acceptable shuffle within --max-tries => DROP peptide from decoy sequence
- "Not in target" via TARGET Bloom filter (memory-stable)
- "Best-effort globally" via SHARED MEMORY decoy Bloom filter across workers
  (probabilistic + non-atomic byte OR updates; acceptable per user spec)

Hashing:
- Uses xxhash (xxh3_128) when available for fast hashing.
- Falls back to blake2b-128 if xxhash isn't installed.

Install:
  pip install xxhash

Usage:
  python DecoyFasta.py -i target.fasta -o out.fasta -f 128 -p 10
"""

from __future__ import annotations

import argparse
import hashlib
import math
import multiprocessing as mp
import os
import random
import sys
import tempfile
from dataclasses import dataclass
from multiprocessing import shared_memory
from typing import List, Optional, Tuple, TextIO

# ---------------- Optional fast hash: xxhash ----------------

try:
    import xxhash  # type: ignore

    def fast_hash128(data: bytes) -> Tuple[int, int]:
        # xxh3_128 gives 128-bit; split into 2x64 little-endian
        v = xxhash.xxh3_128_digest(data)  # 16 bytes
        h1 = int.from_bytes(v[:8], "little")
        h2 = int.from_bytes(v[8:], "little") | 1  # ensure odd step
        return h1, h2

    _HASH_IMPL = "xxhash.xxh3_128"
except Exception:
    def fast_hash128(data: bytes) -> Tuple[int, int]:
        d = hashlib.blake2b(data, digest_size=16).digest()
        h1 = int.from_bytes(d[:8], "little")
        h2 = int.from_bytes(d[8:], "little") | 1
        return h1, h2

    _HASH_IMPL = "hashlib.blake2b_128 (fallback)"

# ---------------- FASTA I/O ----------------


def fasta_iter(path: str):
    header = None
    seq_parts: List[str] = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(seq_parts)
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line)
        if header is not None:
            yield header, "".join(seq_parts)


def write_record(out: TextIO, header: str, seq: str, width: int = 60) -> None:
    out.write(f">{header}\n")
    for i in range(0, len(seq), width):
        out.write(seq[i : i + width] + "\n")


def extract_accession(header: str) -> str:
    token = header.split()[0]
    parts = token.split("|")
    if len(parts) >= 3 and parts[0] in {"sp", "tr"}:
        return parts[1]
    return token


# ---------------- Tryptic digest ----------------

K = ord("K")
R = ord("R")
P = ord("P")


def tryptic_cuts(seq_b: bytes) -> List[Tuple[int, int]]:
    n = len(seq_b)
    cuts: List[Tuple[int, int]] = []
    start = 0
    i = 0
    while i < n:
        aa = seq_b[i]
        if aa == K or aa == R:
            if i + 1 < n and seq_b[i + 1] == P:
                i += 1
                continue
            end = i + 1
            cuts.append((start, end))
            start = end
        i += 1
    if start < n:
        cuts.append((start, n))
    return cuts


# ---------------- Bloom filters ----------------


def bloom_params(n_items: int, fp_rate: float) -> Tuple[int, int]:
    n_items = max(1, int(n_items))
    fp_rate = min(max(fp_rate, 1e-12), 0.5)
    m = int(-n_items * math.log(fp_rate) / (math.log(2) ** 2))
    k = max(1, int((m / n_items) * math.log(2)))
    return m, k


class BloomLocal:
    def __init__(self, m_bits: int, k: int):
        self.m = m_bits
        self.k = k
        self.bytes_len = (m_bits + 7) // 8
        self.bits = bytearray(self.bytes_len)

    def _hashes(self, data: bytes):
        h1, h2 = fast_hash128(data)
        m = self.m
        for i in range(self.k):
            yield (h1 + i * h2) % m

    def add(self, data: bytes) -> None:
        for hv in self._hashes(data):
            self.bits[hv >> 3] |= (1 << (hv & 7))

    def contains(self, data: bytes) -> bool:
        for hv in self._hashes(data):
            if (self.bits[hv >> 3] & (1 << (hv & 7))) == 0:
                return False
        return True


class BloomShared:
    def __init__(self, shm: shared_memory.SharedMemory, m_bits: int, k: int):
        self.shm = shm
        self.m = m_bits
        self.k = k
        self.buf = shm.buf

    def _hashes(self, data: bytes):
        h1, h2 = fast_hash128(data)
        m = self.m
        for i in range(self.k):
            yield (h1 + i * h2) % m

    def contains(self, data: bytes) -> bool:
        for hv in self._hashes(data):
            b = self.buf[hv >> 3]
            if (b & (1 << (hv & 7))) == 0:
                return False
        return True

    def add(self, data: bytes) -> None:
        for hv in self._hashes(data):
            idx = hv >> 3
            mask = (1 << (hv & 7))
            self.buf[idx] = self.buf[idx] | mask


def zero_shared_memory(shm: shared_memory.SharedMemory, chunk_bytes: int = 1 << 20) -> None:
    mv = shm.buf.cast("B")
    zero = b"\x00" * chunk_bytes
    n = len(mv)
    for off in range(0, n, chunk_bytes):
        take = min(chunk_bytes, n - off)
        mv[off : off + take] = zero[:take]


# ---------------- Shuffling ----------------


def fisher_yates_shuffle(core: bytearray, rng: random.Random) -> None:
    for i in range(len(core) - 1, 0, -1):
        j = rng.randrange(i + 1)
        core[i], core[j] = core[j], core[i]


def core_low_entropy(core: bytearray) -> bool:
    if not core:
        return True
    x = core[0]
    for b in core[1:]:
        if b != x:
            return False
    return True


def make_shuf_pep_drop_on_fail(
    pep_b: bytes,
    rng: random.Random,
    target_bloom: BloomLocal,
    decoy_bloom_shared: Optional[BloomShared],
    local_seen: set[bytes],
    max_tries: int,
) -> Optional[bytes]:
    fixed = pep_b[-1]
    core = bytearray(pep_b[:-1])

    if core_low_entropy(core):
        cand = bytes(core) + bytes([fixed])
        if target_bloom.contains(cand) or cand in local_seen:
            return None
        if decoy_bloom_shared is not None and decoy_bloom_shared.contains(cand):
            return None
        return cand

    for _ in range(max_tries):
        fisher_yates_shuffle(core, rng)
        cand = bytes(core) + bytes([fixed])
        if target_bloom.contains(cand):
            continue
        if cand in local_seen:
            continue
        if decoy_bloom_shared is not None and decoy_bloom_shared.contains(cand):
            continue
        return cand

    return None


def build_decoy_protein(
    seq_b: bytes,
    rng: random.Random,
    target_bloom: BloomLocal,
    decoy_bloom_shared: Optional[BloomShared],
    min_len: int,
    max_tries: int,
) -> bytes:
    cuts = tryptic_cuts(seq_b)
    chunks: List[bytes] = []
    local_seen: set[bytes] = set()

    for a, b in cuts:
        pep = seq_b[a:b]
        if (b - a) < min_len:
            chunks.append(pep)
            continue

        shuf = make_shuf_pep_drop_on_fail(
            pep_b=pep,
            rng=rng,
            target_bloom=target_bloom,
            decoy_bloom_shared=decoy_bloom_shared,
            local_seen=local_seen,
            max_tries=max_tries,
        )
        if shuf is None:
            continue

        chunks.append(shuf)
        local_seen.add(shuf)

        if decoy_bloom_shared is not None:
            decoy_bloom_shared.add(shuf)

    return b"".join(chunks)


# ---------------- Worker process ----------------


@dataclass
class WorkerConfig:
    worker_id: int
    n_decoys: int
    seed: int
    min_len: int
    max_tries: int
    wrap_width: int
    shm_name: str
    decoy_m_bits: int
    decoy_k: int
    tmp_path: str


_G_HEADERS: List[str] = []
_G_SEQS: List[bytes] = []
_G_TARGET_BLOOM: Optional[BloomLocal] = None


def _init_worker(headers: List[str], seqs: List[bytes], target_bloom_bits: bytes, target_m_bits: int, target_k: int):
    global _G_HEADERS, _G_SEQS, _G_TARGET_BLOOM
    _G_HEADERS = headers
    _G_SEQS = seqs
    tb = BloomLocal(target_m_bits, target_k)
    tb.bits[:] = target_bloom_bits
    _G_TARGET_BLOOM = tb


def worker_run(cfg: WorkerConfig) -> Tuple[str, int]:
    assert _G_TARGET_BLOOM is not None

    shm = shared_memory.SharedMemory(name=cfg.shm_name)
    decoy_bloom = BloomShared(shm, cfg.decoy_m_bits, cfg.decoy_k)

    rng = random.Random((cfg.seed << 32) ^ cfg.worker_id ^ 0x9E3779B97F4A7C15)

    n_targets = len(_G_SEQS)
    acc_counts: dict[str, int] = {}
    written = 0

    with open(cfg.tmp_path, "w", encoding="utf-8") as out:
        for _ in range(cfg.n_decoys):
            t_idx = rng.randrange(n_targets)

            acc = extract_accession(_G_HEADERS[t_idx])
            acc_counts[acc] = acc_counts.get(acc, 0) + 1
            n = acc_counts[acc]

            decoy_id = f"{acc}_{cfg.worker_id}_{n}"
            header = f"shuf|{decoy_id}|{decoy_id}_shuf"

            decoy_b = b""
            for _attempt in range(50):
                decoy_b = build_decoy_protein(
                    seq_b=_G_SEQS[t_idx],
                    rng=rng,
                    target_bloom=_G_TARGET_BLOOM,
                    decoy_bloom_shared=decoy_bloom,
                    min_len=cfg.min_len,
                    max_tries=cfg.max_tries,
                )
                if decoy_b:
                    break
                t_idx = rng.randrange(n_targets)

            if not decoy_b:
                continue

            write_record(out, header, decoy_b.decode("ascii", "ignore"), width=cfg.wrap_width)
            written += 1

    shm.close()
    return cfg.tmp_path, written


# ---------------- CLI / main ----------------


def parse_args(argv: List[str]) -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Fast decoy FASTA: target bloom + shared decoy bloom (best-effort), parallel temp outputs. Uses xxhash if available."
    )
    p.add_argument("-i", "--input", required=True, help="Target FASTA")
    p.add_argument("-o", "--output", required=True, help="Output FASTA (targets + decoys)")
    p.add_argument(
        "-f",
        "--fraction",
        type=float,
        required=True,
        help="Adds round(N*f) decoy proteins. Example 128 => adds 128x decoys (total ~129x).",
    )
    p.add_argument("--seed", type=int, default=1337, help="Stable seed (default 1337)")
    p.add_argument("--min-pep-len", type=int, default=7, help="Min tryptic peptide length (default 7)")
    p.add_argument("--max-tries", type=int, default=2000, help="Max tries per peptide (default 2000)")
    p.add_argument("--wrap-width", type=int, default=60, help="FASTA wrap width (default 60)")
    p.add_argument("-p", "--processes", type=int, default=max(1, (os.cpu_count() or 1) - 1), help="Worker processes")
    p.add_argument("--target-fpr", type=float, default=1e-5, help="Target bloom FPR (default 1e-5)")
    p.add_argument("--decoy-fpr", type=float, default=1e-4, help="Decoy bloom FPR (default 1e-4)")
    p.add_argument(
        "--decoy-peps-mult",
        type=float,
        default=1.15,
        help="Multiplier on estimated total decoy peptides for sizing decoy bloom (default 1.15)",
    )
    p.add_argument("--tmpdir", default=None, help="Temp directory for worker FASTAs (default: system temp)")
    return p.parse_args(argv)


def main(argv: List[str]) -> int:
    args = parse_args(argv)
    if args.fraction < 0:
        print("ERROR: --fraction must be >= 0", file=sys.stderr)
        return 2

    headers: List[str] = []
    seqs: List[bytes] = []
    for h, s in fasta_iter(args.input):
        headers.append(h)
        seqs.append(s.strip().upper().encode("ascii", "ignore"))

    n_targets = len(headers)
    if n_targets == 0:
        print("ERROR: No FASTA records found.", file=sys.stderr)
        return 2

    n_decoys_req = int(round(n_targets * args.fraction))
    if n_decoys_req == 0:
        with open(args.output, "w", encoding="utf-8") as out:
            for h, seq_b in zip(headers, seqs):
                write_record(out, h, seq_b.decode("ascii", "ignore"), width=args.wrap_width)
        print(f"Wrote {n_targets} targets, no decoys requested -> {args.output}", file=sys.stderr)
        return 0

    # Count target peptides and avg peptides/protein
    pep_counts = 0
    for seq_b in seqs:
        for a, b in tryptic_cuts(seq_b):
            if (b - a) >= args.min_pep_len:
                pep_counts += 1
    avg_peps_per_prot = pep_counts / max(1, n_targets)

    # Target bloom
    target_m_bits, target_k = bloom_params(pep_counts, args.target_fpr)
    target_bloom = BloomLocal(target_m_bits, target_k)
    for seq_b in seqs:
        for a, b in tryptic_cuts(seq_b):
            if (b - a) >= args.min_pep_len:
                target_bloom.add(seq_b[a:b])

    # Decoy bloom sizing
    est_decoy_peps = int(args.decoy_peps_mult * n_decoys_req * avg_peps_per_prot)
    decoy_m_bits, decoy_k = bloom_params(est_decoy_peps, args.decoy_fpr)
    decoy_bytes_len = (decoy_m_bits + 7) // 8

    total_mult = 1.0 + args.fraction
    print(
        f"Hash: {_HASH_IMPL}\n"
        f"Targets: {n_targets} | Decoys requested: {n_decoys_req} (~{total_mult:.1f}x total)\n"
        f"Avg tryptic peps/prot (len>={args.min_pep_len}): {avg_peps_per_prot:.2f}\n"
        f"Target bloom: {pep_counts} items, fpr={args.target_fpr:g}, size~{(target_bloom.bytes_len/(1024*1024)):.1f} MB, k={target_k}\n"
        f"Decoy bloom:  ~{est_decoy_peps} items, fpr={args.decoy_fpr:g}, size~{(decoy_bytes_len/(1024*1024)):.1f} MB, k={decoy_k}\n"
        f"Processes: {args.processes} | max-tries: {args.max_tries}",
        file=sys.stderr,
    )

    tmpdir = args.tmpdir or tempfile.gettempdir()
    os.makedirs(tmpdir, exist_ok=True)

    nproc = max(1, args.processes)
    base = n_decoys_req // nproc
    rem = n_decoys_req % nproc
    per_worker = [base + (1 if i < rem else 0) for i in range(nproc)]

    tmp_paths: List[str] = []
    cfgs: List[WorkerConfig] = []
    for wid, ndec in enumerate(per_worker):
        if ndec == 0:
            continue
        tmp_path = os.path.join(tmpdir, f"decoys_worker{wid}_{os.getpid()}.fasta")
        tmp_paths.append(tmp_path)
        cfgs.append(
            WorkerConfig(
                worker_id=wid,
                n_decoys=ndec,
                seed=args.seed,
                min_len=args.min_pep_len,
                max_tries=args.max_tries,
                wrap_width=args.wrap_width,
                shm_name="",
                decoy_m_bits=decoy_m_bits,
                decoy_k=decoy_k,
                tmp_path=tmp_path,
            )
        )

    target_bloom_bits = bytes(target_bloom.bits)

    written_total = 0
    shm: Optional[shared_memory.SharedMemory] = None

    try:
        shm = shared_memory.SharedMemory(create=True, size=decoy_bytes_len)
        zero_shared_memory(shm)

        for c in cfgs:
            c.shm_name = shm.name

        with mp.Pool(
            processes=nproc,
            initializer=_init_worker,
            initargs=(headers, seqs, target_bloom_bits, target_m_bits, target_k),
        ) as pool:
            for tmp_path, written in pool.imap_unordered(worker_run, cfgs, chunksize=1):
                written_total += written
                print(f"Worker finished: {tmp_path} (decoys written: {written})", file=sys.stderr)

        with open(args.output, "w", encoding="utf-8") as out:
            for h, seq_b in zip(headers, seqs):
                write_record(out, h, seq_b.decode("ascii", "ignore"), width=args.wrap_width)
            for tp in tmp_paths:
                if not os.path.exists(tp):
                    continue
                with open(tp, "r", encoding="utf-8") as f:
                    for line in f:
                        out.write(line)

        print(
            f"Done. Wrote {n_targets} targets + {written_total} decoys = {n_targets + written_total} records -> {args.output}",
            file=sys.stderr,
        )
        return 0

    finally:
        for tp in tmp_paths:
            try:
                os.remove(tp)
            except Exception:
                pass

        if shm is not None:
            try:
                shm.close()
            except Exception:
                pass
            try:
                shm.unlink()
            except Exception:
                pass


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
