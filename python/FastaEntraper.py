#!/usr/bin/env python3
from __future__ import annotations

import argparse
import random
import sys
from typing import Dict, List, Set, Tuple, Optional, TextIO

# --- FASTA streaming I/O ---

def fasta_iter(path: str):
    """Yield (header, seq_str) records from FASTA."""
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

def write_record(out: TextIO, header: str, seq: str, width: int):
    out.write(f">{header}\n")
    for i in range(0, len(seq), width):
        out.write(seq[i:i+width] + "\n")

def extract_accession(header: str) -> str:
    token = header.split()[0]
    parts = token.split("|")
    if len(parts) >= 3 and parts[0] in {"sp", "tr"}:
        return parts[1]
    return token

# --- tryptic digest as slice indices (bytes) ---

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

# --- fast shuffle core (non-C-term) ---

def fisher_yates_shuffle(core: bytearray, rng: random.Random) -> None:
    for i in range(len(core) - 1, 0, -1):
        j = rng.randrange(i + 1)
        core[i], core[j] = core[j], core[i]

def make_unique_shuf_peptide(
    pep_b: bytes,
    rng: random.Random,
    target_set: Set[bytes],
    decoy_shards: Optional[List[Set[bytes]]],
    local_set: Set[bytes],
    max_tries: int,
) -> Optional[bytes]:
    """
    Shuffle pep_b[:-1] (non-C-term), keep pep_b[-1] fixed.
    Enforce uniqueness against target_set, decoy_shards (if global), and local_set.
    On failure, return None (caller will drop the peptide).
    """
    fixed = pep_b[-1]
    core = bytearray(pep_b[:-1])

    nshards = len(decoy_shards) if decoy_shards is not None else 0

    for _ in range(max_tries):
        fisher_yates_shuffle(core, rng)
        cand = bytes(core) + bytes([fixed])

        if cand in target_set:
            continue
        if cand in local_set:
            continue
        if decoy_shards is not None:
            shard = decoy_shards[hash(cand) & (nshards - 1)]
            if cand in shard:
                continue
        return cand

    # If no unique shuffle is possible within max_tries, exclude peptide
    return None

def add_to_global(decoy_shards: List[Set[bytes]], pep: bytes) -> None:
    decoy_shards[hash(pep) & (len(decoy_shards) - 1)].add(pep)

def build_target_peptide_set(seqs_b: List[bytes], min_len: int) -> Set[bytes]:
    s: Set[bytes] = set()
    for seq_b in seqs_b:
        for a, b in tryptic_cuts(seq_b):
            if b - a >= min_len:
                s.add(seq_b[a:b])
    return s

def make_decoy_seq(
    seq_b: bytes,
    rng: random.Random,
    target_peps: Set[bytes],
    decoy_shards: Optional[List[Set[bytes]]],
    min_len: int,
    max_tries: int,
) -> bytes:
    cuts = tryptic_cuts(seq_b)
    chunks: List[bytes] = []
    local_new: Set[bytes] = set()

    for a, b in cuts:
        pep = seq_b[a:b]
        if (b - a) < min_len:
            chunks.append(pep)
            continue

        shuf = make_unique_shuf_peptide(
            pep_b=pep,
            rng=rng,
            target_set=target_peps,
            decoy_shards=decoy_shards,
            local_set=local_new,
            max_tries=max_tries,
        )
        if shuf is None:
            # NEW: exclude peptide from final sequence
            continue

        chunks.append(shuf)
        local_new.add(shuf)

    # commit local_new to global shards after protein is built
    if decoy_shards is not None:
        for pep in local_new:
            add_to_global(decoy_shards, pep)

    return b"".join(chunks)

# --- CLI ---

def parse_args(argv: List[str]) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Fast shuffled-tryptic decoy FASTA appender for large proteomes.")
    p.add_argument("-i", "--input", required=True, help="Input target FASTA")
    p.add_argument("-o", "--output", required=True, help="Output FASTA (targets + decoys)")
    p.add_argument("-f", "--fraction", type=float, required=True,
                   help="Adds round(N*f) decoy proteins sampled with replacement.")
    p.add_argument("--seed", type=int, default=1337, help="Stable RNG seed (default 1337)")
    p.add_argument("--min-pep-len", type=int, default=7, help="Min peptide length (default 7)")
    p.add_argument("--max-tries", type=int, default=5000, help="Max tries per peptide (default 5000)")
    p.add_argument("--wrap-width", type=int, default=60, help="FASTA wrap width (default 60)")

    p.add_argument("--unique-scope", choices=["global", "target"], default="global",
                   help="global: forbid shuffled peptides appearing anywhere in decoys (strict, more RAM). "
                        "target: only forbid peptides in target DB (faster, less RAM).")
    p.add_argument("--shards", type=int, default=64,
                   help="Power-of-two shard count for global decoy peptide set (default 64). "
                        "Only used when --unique-scope global.")
    return p.parse_args(argv)

def is_power_of_two(x: int) -> bool:
    return x > 0 and (x & (x - 1) == 0)

def main(argv: List[str]) -> int:
    args = parse_args(argv)
    if args.fraction < 0:
        print("ERROR: --fraction must be >= 0", file=sys.stderr)
        return 2

    if args.unique_scope == "global" and not is_power_of_two(args.shards):
        print("ERROR: --shards must be a power of two (e.g., 32, 64, 128).", file=sys.stderr)
        return 2

    rng = random.Random(args.seed)

    # Load targets into memory for sampling with replacement
    headers: List[str] = []
    seqs_b: List[bytes] = []
    for h, s in fasta_iter(args.input):
        headers.append(h)
        seqs_b.append(s.strip().upper().encode("ascii", "ignore"))

    n_targets = len(headers)
    if n_targets == 0:
        print("ERROR: No FASTA records found.", file=sys.stderr)
        return 2

    n_decoys = int(round(n_targets * args.fraction))

    # Build target peptide set once
    target_peps = build_target_peptide_set(seqs_b, min_len=args.min_pep_len)

    # Prepare global decoy peptide tracking (optional)
    decoy_shards: Optional[List[Set[bytes]]] = None
    if args.unique_scope == "global":
        decoy_shards = [set() for _ in range(args.shards)]

    dropped_peptides = 0
    written_decoys = 0

    with open(args.output, "w", encoding="utf-8") as out:
        # targets
        for h, seq_b in zip(headers, seqs_b):
            write_record(out, h, seq_b.decode("ascii", "ignore"), args.wrap_width)

        # decoys
        acc_counts: Dict[str, int] = {}
        for _ in range(n_decoys):
            idx = rng.randrange(n_targets)
            h = headers[idx]
            seq_b = seqs_b[idx]

            acc = extract_accession(h)
            acc_counts[acc] = acc_counts.get(acc, 0) + 1
            n = acc_counts[acc]
            decoy_id = f"{acc}_{n}"
            decoy_header = f"shuf|{decoy_id}|{decoy_id}_shuf"

            # build decoy, counting drops by comparing peptide counts is expensive,
            # so we estimate by re-running only when needed? Instead: count drops inside generation
            # We'll do a light instrumentation: count drops by modifying make_decoy_seq? kept simple here:
            before_len = None

            decoy_b = make_decoy_seq(
                seq_b=seq_b,
                rng=rng,
                target_peps=target_peps,
                decoy_shards=decoy_shards,
                min_len=args.min_pep_len,
                max_tries=args.max_tries,
            )

            # If everything got dropped (rare but possible), still write an empty sequence?
            # Better: skip writing that decoy record entirely if empty.
            if len(decoy_b) == 0:
                continue

            write_record(out, decoy_header, decoy_b.decode("ascii", "ignore"), args.wrap_width)
            written_decoys += 1

    total = n_targets + written_decoys
    print(
        f"Wrote {n_targets} targets + {written_decoys} decoys = {total} records to {args.output} "
        f"(requested {n_decoys} decoys; unique-scope={args.unique_scope}).",
        file=sys.stderr,
    )
    return 0

if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
