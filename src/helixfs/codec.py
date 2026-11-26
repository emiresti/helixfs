"""Homopolymer-free rotating-ternary DNA storage codec with XOR fountain recovery.

Implements:
1. Stream framing with length headers, optional zlib compression, and CRC-32 checksum.
2. Systematic XOR fountain / parity redundancy oligos with deterministic mask schedule
   and hybrid Peeling + GF(2) Gaussian elimination erasure decoder.
3. Goldman et al. (Nature, 2013) rotating base-3 (trit) encoding guaranteeing strictly
   ZERO homopolymers (`max_run == 1`) throughout the encoded body and full oligos.
4. Biological screening via per-oligo whitening nonces (Erlich & Zielinski, Science 2017)
   to achieve balanced GC (~45-55%) and avoid hairpins / restriction sites.
5. Blind k-mer read clustering, exact-length majority voting, banded Needleman-Wunsch
   multiple-sequence alignment (MSA) consensus for Nanopore indels, and soft-decision
   CRC-16 ambiguity repair.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache
import hashlib
import math
import random
import struct
from typing import Mapping, Sequence
import zlib

from helixfs.constraints import (
    OligoQCReport,
    PoolQCReport,
    analyze_oligo,
    analyze_pool,
    normalize_sequence,
)

# Wet-lab-clean PCR primer adapters (each 8 nt, 50% GC, max homopolymer = 1,
# zero restriction sites, zero mutual/self hairpins).
PRIMER_5: str = "ACGTCTGA"
PRIMER_3: str = "TGCTAGAC"

FRAME_MAGIC: bytes = b"HF"
CODEC_VERSION: int = 1
FLAG_COMPRESSED: int = 0x01

# Goldman rotating base-3 transition table: previous base -> (trit 0, trit 1, trit 2).
# Because no transition maps a base to itself, consecutive identical bases are impossible.
ROTATION_TABLE: dict[str, tuple[str, str, str]] = {
    "A": ("C", "G", "T"),
    "C": ("G", "T", "A"),
    "G": ("T", "A", "C"),
    "T": ("A", "C", "G"),
}

INV_ROTATION_TABLE: dict[tuple[str, str], int] = {
    (prev, nxt): trit
    for prev, choices in ROTATION_TABLE.items()
    for trit, nxt in enumerate(choices)
}

# Oligo binary packet overhead:
# nonce (1B) + [oligo_id (2B) + num_data (2B) + chunk_size (1B) + crc16 (2B)] = 8B
PACKET_OVERHEAD_BYTES: int = 8
FRAME_HEADER_FMT: str = ">2sBIII"  # magic, ver_flags, orig_len, stored_len, crc32
FRAME_HEADER_SIZE: int = struct.calcsize(FRAME_HEADER_FMT)  # 15 bytes


@dataclass(frozen=True)
class Oligo:
    """A single synthesized DNA oligonucleotide carrying a data or parity droplet."""

    oligo_id: int
    role: str  # "data" or "parity"
    sequence: str  # Full synthesizable oligo (PRIMER_5 + body_dna + spacer + PRIMER_3)
    body_dna: str  # Pure rotating-ternary body (mathematically max_run == 1)
    nonce: int
    source_indices: tuple[int, ...]
    qc: OligoQCReport

    def fasta_header(self) -> str:
        src = ",".join(str(i) for i in self.source_indices)
        return (
            f">helixfs_oligo_{self.oligo_id:04d} "
            f"role={self.role} len={len(self.sequence)} "
            f"gc={self.qc.gc_content:.1f} hp={self.qc.max_homopolymer} "
            f"score={self.qc.readiness_score:.1f} src={src}"
        )

    def to_dict(self) -> dict[str, object]:
        return {
            "oligo_id": self.oligo_id,
            "role": self.role,
            "sequence": self.sequence,
            "body_dna": self.body_dna,
            "length": len(self.sequence),
            "nonce": self.nonce,
            "source_indices": list(self.source_indices),
            "qc": self.qc.to_dict(),
        }


@dataclass(frozen=True)
class EncodedPool:
    """Complete encoded DNA oligonucleotide pool with metadata and QC summary."""

    oligos: list[Oligo]
    original_bytes: bytes
    original_length: int
    framed_length: int
    compressed: bool
    crc32: int
    chunk_size: int
    num_data_oligos: int
    num_parity_oligos: int
    redundancy: float
    oligo_length: int
    total_nucleotides: int
    net_density_bits_per_nt: float
    body_density_bits_per_nt: float
    pool_qc: PoolQCReport

    @property
    def total_oligos(self) -> int:
        return len(self.oligos)

    def to_fasta(self) -> str:
        return to_fasta(self.oligos)

    def to_dict(self, include_oligos: bool = True) -> dict[str, object]:
        data: dict[str, object] = {
            "original_length": self.original_length,
            "framed_length": self.framed_length,
            "compressed": self.compressed,
            "crc32": f"0x{self.crc32:08X}",
            "chunk_size": self.chunk_size,
            "total_oligos": self.total_oligos,
            "num_data_oligos": self.num_data_oligos,
            "num_parity_oligos": self.num_parity_oligos,
            "redundancy": self.redundancy,
            "oligo_length": self.oligo_length,
            "total_nucleotides": self.total_nucleotides,
            "net_density_bits_per_nt": self.net_density_bits_per_nt,
            "body_density_bits_per_nt": self.body_density_bits_per_nt,
            "primer_5": PRIMER_5,
            "primer_3": PRIMER_3,
            "pool_qc": self.pool_qc.to_dict(include_per_oligo=False),
        }
        if include_oligos:
            data["oligos"] = [o.to_dict() for o in self.oligos]
        return data


@dataclass(frozen=True)
class DecodedOligoPacket:
    """Validated binary packet decoded from a single DNA oligo or read consensus."""

    oligo_id: int
    num_data: int
    chunk_size: int
    nonce: int
    payload: bytes
    sequence: str
    body_dna: str


@dataclass(frozen=True)
class ConsensusOutcome:
    """Result of consensus voting & soft-decision error repair on a read cluster."""

    sequence: str
    packet: DecodedOligoPacket | None
    method: str
    ambiguous_positions: int
    read_count: int


@dataclass(frozen=True)
class DecodeResult:
    """Result of end-to-end DNA pool decoding, consensus voting, and erasure recovery."""

    success: bool
    crc32_verified: bool
    crc32_expected: int | None
    crc32_actual: int | None
    recovered_bytes: bytes
    num_data_oligos: int
    consensus_oligos_recovered: int
    consensus_packets: dict[int, DecodedOligoPacket]
    parity_recovered_ids: list[int]
    missing_data_ids: list[int]
    clusters_processed: int
    failed_clusters: int
    error: str | None = None

    @property
    def recovered_text(self) -> str:
        return self.recovered_bytes.decode("utf-8", errors="replace")

    def to_dict(self) -> dict[str, object]:
        return {
            "success": self.success,
            "crc32_verified": self.crc32_verified,
            "crc32_expected": (
                f"0x{self.crc32_expected:08X}" if self.crc32_expected is not None else None
            ),
            "crc32_actual": (
                f"0x{self.crc32_actual:08X}" if self.crc32_actual is not None else None
            ),
            "recovered_length": len(self.recovered_bytes),
            "recovered_text": self.recovered_text,
            "num_data_oligos": self.num_data_oligos,
            "consensus_oligos_recovered": self.consensus_oligos_recovered,
            "parity_recovered_ids": list(self.parity_recovered_ids),
            "parity_recovered_count": len(self.parity_recovered_ids),
            "missing_data_ids": list(self.missing_data_ids),
            "clusters_processed": self.clusters_processed,
            "failed_clusters": self.failed_clusters,
            "error": self.error,
        }


# ---------------------------------------------------------------------------
# Low-level checksum, whitening, and rotating base-3 primitives
# ---------------------------------------------------------------------------

def crc16_ccitt(data: bytes) -> int:
    """Compute CRC-16/CCITT-FALSE (poly=0x1021, init=0xFFFF)."""
    crc = 0xFFFF
    for byte in data:
        crc ^= byte << 8
        for _ in range(8):
            if crc & 0x8000:
                crc = ((crc << 1) ^ 0x1021) & 0xFFFF
            else:
                crc = (crc << 1) & 0xFFFF
    return crc


def _whiten_stream(nonce: int, length: int) -> bytes:
    """Generate deterministic SHA-256 CTR pseudorandom mask bytes for biological screening."""
    out = bytearray()
    counter = 0
    while len(out) < length:
        digest = hashlib.sha256(
            b"HelixFS-v1-whiten:" + bytes((nonce & 0xFF, counter & 0xFF))
        ).digest()
        out.extend(digest)
        counter += 1
    return bytes(out[:length])


def _xor_bytes(a: bytes, b: bytes) -> bytes:
    return bytes(x ^ y for x, y in zip(a, b))


@lru_cache(maxsize=512)
def trits_for_bytes(num_bytes: int) -> int:
    """Exact minimum number of base-3 trits required to encode `num_bytes` bytes."""
    if num_bytes <= 0:
        return 0
    limit = 1 << (8 * num_bytes)
    t = int(math.ceil(8.0 * num_bytes / math.log2(3.0)))
    while 3**t < limit:
        t += 1
    while t > 0 and 3 ** (t - 1) >= limit:
        t -= 1
    return t


@lru_cache(maxsize=2048)
def bytes_for_trits(num_trits: int) -> int | None:
    """Inverse of `trits_for_bytes`: exact byte count matching `num_trits`, or None."""
    if num_trits <= 0:
        return None
    approx = int(math.floor(num_trits * math.log2(3.0) / 8.0))
    for candidate in (approx - 1, approx, approx + 1):
        if candidate > 0 and trits_for_bytes(candidate) == num_trits:
            return candidate
    return None


def bytes_to_trits(data: bytes) -> list[int]:
    """Convert raw bytes into a fixed-length list of base-3 trits (0, 1, 2)."""
    n_trits = trits_for_bytes(len(data))
    value = int.from_bytes(data, "big")
    trits = [0] * n_trits
    for idx in range(n_trits - 1, -1, -1):
        value, rem = divmod(value, 3)
        trits[idx] = rem
    return trits


def trits_to_bytes(trits: Sequence[int], num_bytes: int) -> bytes | None:
    """Convert a list of base-3 trits back into `num_bytes` big-endian bytes."""
    value = 0
    for trit in trits:
        value = value * 3 + trit
    if value >= (1 << (8 * num_bytes)):
        return None
    return value.to_bytes(num_bytes, "big")


def trits_to_dna(trits: Sequence[int], anchor: str = PRIMER_5[-1]) -> str:
    """Encode trits into strictly homopolymer-free DNA via Goldman base rotation."""
    prev = anchor
    bases: list[str] = []
    for trit in trits:
        nxt = ROTATION_TABLE[prev][trit]
        bases.append(nxt)
        prev = nxt
    return "".join(bases)


def dna_to_trits(
    dna: str,
    anchor: str = PRIMER_5[-1],
) -> tuple[list[int] | None, list[int]]:
    """Decode rotating-ternary DNA back to trits, returning any violation indices."""
    prev = anchor
    trits: list[int] = []
    violations: list[int] = []
    for idx, base in enumerate(dna):
        trit = INV_ROTATION_TABLE.get((prev, base))
        if trit is None:
            violations.append(idx)
            trits.append(0)
        else:
            trits.append(trit)
        prev = base
    if violations:
        return None, violations
    return trits, []


def _choose_transition_spacer(last_body_base: str, next_primer_base: str) -> str:
    """Select a single transition base guaranteeing `last != spacer != next`."""
    for candidate in ROTATION_TABLE[last_body_base]:
        if candidate != next_primer_base:
            return candidate
    return ROTATION_TABLE[last_body_base][0]


# ---------------------------------------------------------------------------
# Deterministic systematic XOR fountain / parity schedule & GF(2) decoder
# ---------------------------------------------------------------------------

@lru_cache(maxsize=64)
def _parity_schedule_prefix(num_data: int, count: int) -> tuple[int, ...]:
    """Generate deterministic parity bitmasks for parity indices 0..count-1.

    Each mask depends solely on `(num_data, parity_index)`, allowing stateless
    recovery regardless of which parity oligos survive or drop out.
    """
    if count <= 0 or num_data <= 0:
        return ()

    if num_data == 1:
        return tuple(1 for _ in range(count))

    if num_data == 2:
        cycle = (0b11, 0b01, 0b10)
        return tuple(cycle[j % 3] for j in range(count))

    rng = random.Random(0x48454C49 ^ ((num_data * 2654435761) & 0xFFFFFFFF))
    coverage = [0] * num_data
    seen: set[int] = set()
    masks: list[int] = []

    # First parity oligo is always global XOR parity across all K chunks:
    # guarantees any single dropout is immediately recoverable by peeling.
    all_mask = (1 << num_data) - 1
    masks.append(all_mask)
    seen.add(all_mask)
    for i in range(num_data):
        coverage[i] += 1

    degree_cycle = (
        max(2, num_data // 3),
        max(2, (num_data + 1) // 2),
        min(num_data - 1, max(2, (2 * num_data) // 3)),
    )

    for j in range(1, count):
        deg = min(num_data - 1, degree_cycle[(j - 1) % len(degree_cycle)])
        # Prioritize least-covered source chunks with deterministic tie-breaking.
        ranked = sorted(range(num_data), key=lambda idx: (coverage[idx], rng.random()))
        chosen = ranked[:deg]
        mask = 0
        for idx in chosen:
            mask |= 1 << idx

        # Avoid duplicate parity masks whenever possible so GF(2) rank is maximized.
        attempts = 0
        while mask in seen and attempts < 16:
            sample = rng.sample(range(num_data), deg)
            mask = 0
            for idx in sample:
                mask |= 1 << idx
            attempts += 1

        masks.append(mask)
        seen.add(mask)
        for idx in range(num_data):
            if (mask >> idx) & 1:
                coverage[idx] += 1

    return tuple(masks)


def parity_mask_for(num_data: int, parity_index: int) -> int:
    """Return the deterministic source-chunk bitmask for `parity_index` (>= 0)."""
    # Round prefix length up in blocks of 32 for cache reuse.
    block = ((parity_index // 32) + 1) * 32
    return _parity_schedule_prefix(num_data, block)[parity_index]


def _mask_to_indices(mask: int) -> tuple[int, ...]:
    indices: list[int] = []
    idx = 0
    while mask:
        if mask & 1:
            indices.append(idx)
        mask >>= 1
        idx += 1
    return tuple(indices)


def _solve_gf2_erasures(
    packets: Mapping[int, DecodedOligoPacket],
    num_data: int,
    chunk_size: int,
) -> tuple[dict[int, bytes], list[int], list[int]]:
    """Recover missing data droplets via Peeling + GF(2) Gaussian elimination."""
    known: dict[int, bytes] = {}
    for oid in range(num_data):
        pkt = packets.get(oid)
        if pkt is not None and len(pkt.payload) == chunk_size:
            known[oid] = pkt.payload

    unknown = [i for i in range(num_data) if i not in known]
    if not unknown:
        return known, [], []

    # Build linear equations (bitmask, rhs_bytearray) from surviving parity oligos.
    equations: list[tuple[int, bytearray]] = []
    for oid, pkt in sorted(packets.items()):
        if oid < num_data or len(pkt.payload) != chunk_size:
            continue
        mask = parity_mask_for(num_data, oid - num_data)
        rhs = bytearray(pkt.payload)

        # Substitute already-known systematic chunks.
        tmp = mask
        while tmp:
            lsb = tmp & -tmp
            idx = lsb.bit_length() - 1
            if idx in known:
                known_chunk = known[idx]
                for b in range(chunk_size):
                    rhs[b] ^= known_chunk[b]
                mask ^= lsb
            tmp ^= lsb

        if mask != 0:
            equations.append((mask, rhs))

    parity_recovered: list[int] = []

    # Phase 1: Fast belief-propagation peeling for degree-1 equations.
    progress = True
    while progress and len(known) < num_data:
        progress = False
        next_eqs: list[tuple[int, bytearray]] = []
        for mask, rhs in equations:
            # Substitute newly solved chunks first.
            tmp = mask
            while tmp:
                lsb = tmp & -tmp
                idx = lsb.bit_length() - 1
                if idx in known:
                    kc = known[idx]
                    for b in range(chunk_size):
                        rhs[b] ^= kc[b]
                    mask ^= lsb
                tmp ^= lsb

            if mask == 0:
                continue
            if mask.bit_count() == 1:
                idx = mask.bit_length() - 1
                known[idx] = bytes(rhs)
                parity_recovered.append(idx)
                progress = True
            else:
                next_eqs.append((mask, rhs))
        equations = next_eqs

    # Phase 2: Exact GF(2) Gauss-Jordan elimination (RREF) for stopping sets / cycles.
    if len(known) < num_data and equations:
        pivots: dict[int, tuple[int, bytearray]] = {}
        for mask, rhs in equations:
            cur_mask = mask
            cur_rhs = bytearray(rhs)
            while cur_mask:
                pivot_bit = cur_mask.bit_length() - 1
                if pivot_bit in pivots:
                    p_mask, p_rhs = pivots[pivot_bit]
                    cur_mask ^= p_mask
                    for b in range(chunk_size):
                        cur_rhs[b] ^= p_rhs[b]
                else:
                    # Back-substitute into all existing pivot rows to maintain RREF.
                    for existing_bit in list(pivots.keys()):
                        e_mask, e_rhs = pivots[existing_bit]
                        if (e_mask >> pivot_bit) & 1:
                            e_mask ^= cur_mask
                            for b in range(chunk_size):
                                e_rhs[b] ^= cur_rhs[b]
                            pivots[existing_bit] = (e_mask, e_rhs)
                    pivots[pivot_bit] = (cur_mask, cur_rhs)
                    break

        for p_mask, p_rhs in pivots.values():
            if p_mask.bit_count() == 1:
                idx = p_mask.bit_length() - 1
                if idx not in known:
                    known[idx] = bytes(p_rhs)
                    parity_recovered.append(idx)

    parity_recovered.sort()
    missing = [i for i in range(num_data) if i not in known]
    return known, parity_recovered, missing


# ---------------------------------------------------------------------------
# Oligo packet serialization & biological synthesis screening
# ---------------------------------------------------------------------------

def _pack_oligo_packet(
    oligo_id: int,
    num_data: int,
    chunk_size: int,
    nonce: int,
    payload: bytes,
) -> bytes:
    header = struct.pack(">HHB", oligo_id, num_data, chunk_size)
    crc_input = bytes((nonce & 0xFF,)) + header + payload
    crc16 = crc16_ccitt(crc_input)
    plain_tail = header + payload + struct.pack(">H", crc16)
    mask = _whiten_stream(nonce, len(plain_tail))
    return bytes((nonce & 0xFF,)) + _xor_bytes(plain_tail, mask)


def _unpack_oligo_packet(
    packet_bytes: bytes,
    sequence: str,
    body_dna: str,
) -> DecodedOligoPacket | None:
    if len(packet_bytes) <= PACKET_OVERHEAD_BYTES:
        return None
    nonce = packet_bytes[0]
    masked_tail = packet_bytes[1:]
    mask = _whiten_stream(nonce, len(masked_tail))
    plain_tail = _xor_bytes(masked_tail, mask)

    oligo_id, num_data, chunk_size = struct.unpack(">HHB", plain_tail[:5])
    if num_data == 0 or chunk_size == 0:
        return None
    if len(plain_tail) != 5 + chunk_size + 2:
        return None
    if oligo_id >= max(64, num_data * 8):
        return None

    payload = plain_tail[5 : 5 + chunk_size]
    expected_crc16 = struct.unpack(">H", plain_tail[5 + chunk_size :])[0]
    actual_crc16 = crc16_ccitt(bytes((nonce,)) + plain_tail[: 5 + chunk_size])
    if actual_crc16 != expected_crc16:
        return None

    return DecodedOligoPacket(
        oligo_id=oligo_id,
        num_data=num_data,
        chunk_size=chunk_size,
        nonce=nonce,
        payload=payload,
        sequence=sequence,
        body_dna=body_dna,
    )


def _synthesize_screened_oligo(
    oligo_id: int,
    role: str,
    num_data: int,
    chunk_size: int,
    payload: bytes,
    source_indices: tuple[int, ...],
    max_screen_attempts: int = 48,
) -> Oligo:
    """Encode an oligo packet and screen whitening nonces for optimal wet-lab QC."""
    start_nonce = (oligo_id * 37 + 11) & 0xFF
    best_candidate: tuple[float, float, int, str, str, OligoQCReport] | None = None

    for attempt in range(max_screen_attempts):
        nonce = (start_nonce + attempt) & 0xFF
        packet = _pack_oligo_packet(oligo_id, num_data, chunk_size, nonce, payload)
        trits = bytes_to_trits(packet)
        body_dna = trits_to_dna(trits, anchor=PRIMER_5[-1])
        spacer = _choose_transition_spacer(body_dna[-1], PRIMER_3[0])
        sequence = PRIMER_5 + body_dna + spacer + PRIMER_3
        qc = analyze_oligo(sequence)

        gc_dist = abs(qc.gc_content - 50.0)
        # Prefer 100/100 score with tight 45-55% GC in the first 16 trials.
        if qc.passed and qc.readiness_score == 100.0 and (gc_dist <= 5.0 or attempt >= 16):
            return Oligo(
                oligo_id=oligo_id,
                role=role,
                sequence=sequence,
                body_dna=body_dna,
                nonce=nonce,
                source_indices=source_indices,
                qc=qc,
            )

        rank = (qc.readiness_score, -gc_dist)
        if best_candidate is None or rank > (best_candidate[0], best_candidate[1]):
            best_candidate = (qc.readiness_score, -gc_dist, nonce, sequence, body_dna, qc)

    assert best_candidate is not None
    _, _, nonce, sequence, body_dna, qc = best_candidate
    return Oligo(
        oligo_id=oligo_id,
        role=role,
        sequence=sequence,
        body_dna=body_dna,
        nonce=nonce,
        source_indices=source_indices,
        qc=qc,
    )


# ---------------------------------------------------------------------------
# Public Encoding API
# ---------------------------------------------------------------------------

def encode_bytes(
    data: bytes,
    *,
    redundancy: float = 0.5,
    chunk_size: int = 16,
    compress: bool = True,
) -> EncodedPool:
    """Encode arbitrary bytes into a wet-lab-ready homopolymer-free DNA oligo pool."""
    if not isinstance(data, (bytes, bytearray)):
        raise TypeError("data must be bytes or bytearray")
    raw = bytes(data)
    if chunk_size < 4 or chunk_size > 128:
        raise ValueError("chunk_size must be between 4 and 128 bytes")
    if redundancy < 0.0 or redundancy > 3.0:
        raise ValueError("redundancy must be between 0.0 and 3.0")

    crc32_val = zlib.crc32(raw) & 0xFFFFFFFF
    body = raw
    used_compression = False
    if compress and len(raw) > 0:
        compressed_body = zlib.compress(raw, level=6)
        if len(compressed_body) < len(raw):
            body = compressed_body
            used_compression = True

    ver_flags = (CODEC_VERSION << 4) | (FLAG_COMPRESSED if used_compression else 0)
    frame = (
        struct.pack(FRAME_HEADER_FMT, FRAME_MAGIC, ver_flags, len(raw), len(body), crc32_val)
        + body
    )

    num_data = max(1, math.ceil(len(frame) / chunk_size))
    padded_len = num_data * chunk_size
    padded_frame = frame + b"\x00" * (padded_len - len(frame))
    data_chunks = [
        padded_frame[i * chunk_size : (i + 1) * chunk_size] for i in range(num_data)
    ]

    if redundancy == 0.0:
        num_parity = 0
    else:
        num_parity = max(1, math.ceil(num_data * redundancy))

    oligos: list[Oligo] = []
    for idx, chunk in enumerate(data_chunks):
        oligos.append(
            _synthesize_screened_oligo(
                oligo_id=idx,
                role="data",
                num_data=num_data,
                chunk_size=chunk_size,
                payload=chunk,
                source_indices=(idx,),
            )
        )

    for j in range(num_parity):
        oid = num_data + j
        mask = parity_mask_for(num_data, j)
        src_indices = _mask_to_indices(mask)
        parity_payload = bytearray(chunk_size)
        for src_idx in src_indices:
            src_chunk = data_chunks[src_idx]
            for b in range(chunk_size):
                parity_payload[b] ^= src_chunk[b]
        oligos.append(
            _synthesize_screened_oligo(
                oligo_id=oid,
                role="parity",
                num_data=num_data,
                chunk_size=chunk_size,
                payload=bytes(parity_payload),
                source_indices=src_indices,
            )
        )

    oligo_length = len(oligos[0].sequence)
    body_length = len(oligos[0].body_dna)
    total_nt = sum(len(o.sequence) for o in oligos)
    total_body_nt = body_length * len(oligos)
    raw_bits = len(raw) * 8
    packet_bits = (chunk_size + PACKET_OVERHEAD_BYTES) * 8

    net_density = round(raw_bits / total_nt, 4) if total_nt > 0 else 0.0
    body_density = round(packet_bits / body_length, 4) if body_length > 0 else 0.0
    pool_qc = analyze_pool([o.sequence for o in oligos])

    return EncodedPool(
        oligos=oligos,
        original_bytes=raw,
        original_length=len(raw),
        framed_length=len(frame),
        compressed=used_compression,
        crc32=crc32_val,
        chunk_size=chunk_size,
        num_data_oligos=num_data,
        num_parity_oligos=num_parity,
        redundancy=redundancy,
        oligo_length=oligo_length,
        total_nucleotides=total_nt,
        net_density_bits_per_nt=net_density,
        body_density_bits_per_nt=body_density,
        pool_qc=pool_qc,
    )


def encode_text(
    text: str,
    *,
    redundancy: float = 0.5,
    chunk_size: int = 16,
    compress: bool = True,
) -> EncodedPool:
    """Encode a UTF-8 string into a HelixFS DNA oligonucleotide pool."""
    return encode_bytes(
        text.encode("utf-8"),
        redundancy=redundancy,
        chunk_size=chunk_size,
        compress=compress,
    )


# ---------------------------------------------------------------------------
# FASTA Serialization & Parsing
# ---------------------------------------------------------------------------

def to_fasta(oligos: Sequence[Oligo | str]) -> str:
    """Serialize HelixFS oligos (or raw DNA strings) into FASTA format."""
    lines: list[str] = []
    for idx, item in enumerate(oligos):
        if isinstance(item, Oligo):
            lines.append(item.fasta_header())
            lines.append(item.sequence)
        else:
            clean = normalize_sequence(item)
            lines.append(f">seq_{idx:04d} len={len(clean)}")
            lines.append(clean)
    return "\n".join(lines) + ("\n" if lines else "")


def parse_fasta(fasta_text: str) -> list[tuple[str, str]]:
    """Parse FASTA text into `(header, normalized_sequence)` tuples.

    Also accepts bare newline-delimited DNA sequences if no `>` headers exist.
    """
    records: list[tuple[str, str]] = []
    current_header: str | None = None
    chunks: list[str] = []

    raw_lines = [line.strip() for line in fasta_text.splitlines() if line.strip()]
    if not raw_lines:
        return []

    if not any(line.startswith(">") for line in raw_lines):
        for idx, line in enumerate(raw_lines):
            seq = normalize_sequence(line)
            if seq:
                records.append((f"seq_{idx:04d}", seq))
        return records

    for line in raw_lines:
        if line.startswith(">"):
            if current_header is not None:
                seq = normalize_sequence("".join(chunks))
                if seq:
                    records.append((current_header, seq))
            current_header = line[1:].strip() or f"seq_{len(records):04d}"
            chunks = []
        else:
            chunks.append(line)

    if current_header is not None:
        seq = normalize_sequence("".join(chunks))
        if seq:
            records.append((current_header, seq))

    return records


# ---------------------------------------------------------------------------
# Single-Oligo Decoding, Banded MSA Consensus & Blind Read Clustering
# ---------------------------------------------------------------------------

def decode_single_oligo(sequence: str) -> DecodedOligoPacket | None:
    """Decode and CRC-16-verify a single DNA oligo sequence."""
    clean = normalize_sequence(sequence)
    overhead_nt = len(PRIMER_5) + len(PRIMER_3) + 1
    if len(clean) <= overhead_nt + 20:
        return None

    body_dna = clean[len(PRIMER_5) : len(clean) - len(PRIMER_3) - 1]
    num_bytes = bytes_for_trits(len(body_dna))
    if num_bytes is None or num_bytes <= PACKET_OVERHEAD_BYTES:
        return None

    trits, violations = dna_to_trits(body_dna, anchor=PRIMER_5[-1])
    if trits is None or violations:
        return None

    packet_bytes = trits_to_bytes(trits, num_bytes)
    if packet_bytes is None:
        return None

    spacer = _choose_transition_spacer(body_dna[-1], PRIMER_3[0])
    canonical_seq = PRIMER_5 + body_dna + spacer + PRIMER_3
    return _unpack_oligo_packet(packet_bytes, canonical_seq, body_dna)


def _soft_decision_repair(
    consensus_seq: str,
    column_candidates: list[list[str]],
) -> DecodedOligoPacket | None:
    """Repair 1 or 2 ambiguous base positions using consensus runner-ups + CRC-16."""
    prefix_len = len(PRIMER_5)
    body_end = len(consensus_seq) - len(PRIMER_3) - 1
    if body_end <= prefix_len:
        return None

    body = list(consensus_seq[prefix_len:body_end])
    prefix = PRIMER_5
    suffix = consensus_seq[body_end:]

    # Collect body indices that either have homopolymer violations or runner-up votes.
    _, violations = dna_to_trits("".join(body), anchor=PRIMER_5[-1])
    uncertain: list[tuple[int, int, list[str]]] = []

    for body_idx in range(len(body)):
        seq_idx = prefix_len + body_idx
        alts = [b for b in column_candidates[seq_idx] if b != body[body_idx]]
        is_viol = body_idx in violations or (body_idx + 1) in violations
        if is_viol:
            prev_base = PRIMER_5[-1] if body_idx == 0 else body[body_idx - 1]
            for valid_b in ROTATION_TABLE.get(prev_base, ("A", "C", "G", "T")):
                if valid_b != body[body_idx] and valid_b not in alts:
                    alts.append(valid_b)
        if alts:
            priority = 0 if is_viol else 1
            uncertain.append((priority, body_idx, alts))

    uncertain.sort(key=lambda item: (item[0], len(item[2])))
    top = uncertain[:8]

    # Single-base flip pass.
    for _, b_idx, alts in top:
        orig = body[b_idx]
        for alt in alts:
            body[b_idx] = alt
            cand_seq = prefix + "".join(body) + suffix
            pkt = decode_single_oligo(cand_seq)
            if pkt is not None:
                return pkt
        body[b_idx] = orig

    # Two-base flip pass across top 6 uncertain positions.
    pair_pool = top[:6]
    for i in range(len(pair_pool)):
        _, idx1, alts1 = pair_pool[i]
        orig1 = body[idx1]
        for j in range(i + 1, len(pair_pool)):
            _, idx2, alts2 = pair_pool[j]
            orig2 = body[idx2]
            for a1 in alts1[:2]:
                body[idx1] = a1
                for a2 in alts2[:2]:
                    body[idx2] = a2
                    cand_seq = prefix + "".join(body) + suffix
                    pkt = decode_single_oligo(cand_seq)
                    if pkt is not None:
                        return pkt
            body[idx2] = orig2
        body[idx1] = orig1

    return None


def _banded_nw_align(template: str, read: str, band: int) -> tuple[str, str]:
    """Fast banded Needleman-Wunsch global alignment (match=+2, mismatch=-1, gap=-2)."""
    n = len(template)
    m = len(read)
    w = max(band, abs(n - m) + 4)
    neg_inf = -10**9

    # dp[i][j] stored only for j in [max(0, i-w), min(m, i+w)]
    dp: list[dict[int, int]] = [dict() for _ in range(n + 1)]
    bt: list[dict[int, int]] = [dict() for _ in range(n + 1)]  # 0=diag, 1=up(del), 2=left(ins)

    dp[0][0] = 0
    for j in range(1, min(m, w) + 1):
        dp[0][j] = -2 * j
        bt[0][j] = 2

    for i in range(1, n + 1):
        j_lo = max(0, i - w)
        j_hi = min(m, i + w)
        row_dp = dp[i]
        row_bt = bt[i]
        prev_dp = dp[i - 1]
        t_ch = template[i - 1]

        for j in range(j_lo, j_hi + 1):
            best = neg_inf
            move = 0

            if j > 0 and (j - 1) in prev_dp:
                score = prev_dp[j - 1] + (2 if t_ch == read[j - 1] else -1)
                if score > best:
                    best = score
                    move = 0

            if j in prev_dp:
                score = prev_dp[j] - 2
                if score > best:
                    best = score
                    move = 1

            if j > j_lo and (j - 1) in row_dp:
                score = row_dp[j - 1] - 2
                if score > best:
                    best = score
                    move = 2

            row_dp[j] = best
            row_bt[j] = move

    # Backtrack from (n, m).
    aln_t: list[str] = []
    aln_r: list[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        move = bt[i].get(j)
        if move == 0:
            aln_t.append(template[i - 1])
            aln_r.append(read[j - 1])
            i -= 1
            j -= 1
        elif move == 1 or j == 0:
            aln_t.append(template[i - 1])
            aln_r.append("-")
            i -= 1
        else:
            aln_t.append("-")
            aln_r.append(read[j - 1])
            j -= 1

    aln_t.reverse()
    aln_r.reverse()
    return "".join(aln_t), "".join(aln_r)


def _homopolymer_count(seq: str) -> int:
    return sum(1 for i in range(1, len(seq)) if seq[i] == seq[i - 1])


def _msa_consensus(
    reads: Sequence[str],
    expected_len: int,
) -> tuple[str, list[list[str]], list[tuple[float, str, int, str]]]:
    """Build banded-MSA consensus anchored on the cleanest template read.

    Returns `(consensus_seq, per_column_alts, borderline_indel_edits)`.
    """
    # Select template read closest to expected_len with fewest homopolymers & best primers.
    def template_rank(r: str) -> tuple[int, int, int]:
        len_diff = abs(len(r) - expected_len)
        hp = _homopolymer_count(r)
        p5_mm = sum(1 for a, b in zip(r[: len(PRIMER_5)], PRIMER_5) if a != b)
        p3_mm = sum(1 for a, b in zip(r[-len(PRIMER_3) :], PRIMER_3) if a != b)
        return (len_diff, p5_mm + p3_mm, hp)

    template = min(reads, key=template_rank)
    t_len = len(template)
    n_reads = len(reads)

    col_votes: list[Counter[str]] = [Counter() for _ in range(t_len)]
    ins_votes: list[Counter[str]] = [Counter() for _ in range(t_len + 1)]

    for read in reads:
        if read == template:
            for idx, base in enumerate(template):
                col_votes[idx][base] += 1
            continue
        aln_t, aln_r = _banded_nw_align(template, read, band=10)
        t_pos = 0
        pending_ins: list[str] = []
        for tc, rc in zip(aln_t, aln_r):
            if tc == "-":
                pending_ins.append(rc)
            else:
                if pending_ins:
                    ins_votes[t_pos]["".join(pending_ins)] += 1
                    pending_ins = []
                col_votes[t_pos][rc] += 1
                t_pos += 1
        if pending_ins:
            ins_votes[t_pos]["".join(pending_ins)] += 1

    # Assemble consensus bases & track close indel decisions.
    out_bases: list[str] = []
    out_alts: list[list[str]] = []
    borderline_indels: list[tuple[float, str, int, str]] = []  # (margin, kind, pos, base)

    for idx in range(t_len + 1):
        # Check insertions before template position `idx`.
        ins_total = sum(ins_votes[idx].values())
        if ins_total > 0:
            top_ins, top_cnt = ins_votes[idx].most_common(1)[0]
            if ins_total > n_reads / 2.0:
                ins_start = len(out_bases)
                for ch in top_ins:
                    out_bases.append(ch)
                    out_alts.append([ch])
                margin = (ins_total - n_reads / 2.0) / max(1, n_reads)
                if len(top_ins) == 1:
                    borderline_indels.append((margin, "drop", ins_start, top_ins))
            else:
                margin = (n_reads / 2.0 - ins_total) / max(1, n_reads)
                if len(top_ins) == 1 and top_cnt >= 1:
                    borderline_indels.append((margin, "insert", len(out_bases), top_ins))

        if idx == t_len:
            break

        votes = col_votes[idx]
        del_cnt = votes.get("-", 0)
        base_votes = [(b, c) for b, c in votes.items() if b in ("A", "C", "G", "T")]
        base_votes.sort(key=lambda kv: (-kv[1], kv[0]))

        if del_cnt > n_reads / 2.0 or not base_votes:
            if base_votes:
                margin = (del_cnt - n_reads / 2.0) / max(1, n_reads)
                borderline_indels.append((margin, "insert", len(out_bases), base_votes[0][0]))
            continue

        # Tie-break against homopolymers when top two bases are tied.
        prev_b = out_bases[-1] if out_bases else ""
        if len(base_votes) >= 2 and base_votes[0][1] == base_votes[1][1] and base_votes[0][0] == prev_b:
            base_votes[0], base_votes[1] = base_votes[1], base_votes[0]

        out_bases.append(base_votes[0][0])
        out_alts.append([b for b, _ in base_votes])
        if del_cnt > 0:
            margin = (n_reads / 2.0 - del_cnt) / max(1, n_reads)
            borderline_indels.append((margin, "drop", len(out_bases) - 1, base_votes[0][0]))

    borderline_indels.sort(key=lambda item: item[0])
    return "".join(out_bases), out_alts, borderline_indels


def consensus_cluster(
    reads: Sequence[str],
    target_len: int | None = None,
) -> ConsensusOutcome:
    """Compute error-corrected consensus sequence from a cluster of reads."""
    clean_reads = [normalize_sequence(r) for r in reads if r]
    if not clean_reads:
        return ConsensusOutcome("", None, "empty", 0, 0)

    n_reads = len(clean_reads)
    if target_len is None:
        length_counts = Counter(len(r) for r in clean_reads)
        expected_len = length_counts.most_common(1)[0][0]
    else:
        expected_len = target_len

    # Fast path 1: Exact-length majority vote (dominant for clean pools & Illumina).
    exact_reads = [r for r in clean_reads if len(r) == expected_len]
    if exact_reads and len(exact_reads) >= max(1, math.ceil(n_reads * 0.4)):
        cons_chars: list[str] = []
        col_alts: list[list[str]] = []
        ambiguous = 0
        for pos in range(expected_len):
            counts = Counter(r[pos] for r in exact_reads if r[pos] in ("A", "C", "G", "T"))
            ranked = counts.most_common()
            if not ranked:
                cons_chars.append("A")
                col_alts.append(["A", "C", "G", "T"])
                ambiguous += 1
                continue
            prev_b = cons_chars[-1] if cons_chars else ""
            if len(ranked) >= 2 and ranked[0][1] == ranked[1][1] and ranked[0][0] == prev_b:
                ranked[0], ranked[1] = ranked[1], ranked[0]
            if len(ranked) > 1:
                ambiguous += 1
            cons_chars.append(ranked[0][0])
            col_alts.append([b for b, _ in ranked])

        cons_seq = "".join(cons_chars)
        pkt = decode_single_oligo(cons_seq)
        if pkt is not None:
            return ConsensusOutcome(cons_seq, pkt, "majority", ambiguous, n_reads)

        repaired = _soft_decision_repair(cons_seq, col_alts)
        if repaired is not None:
            return ConsensusOutcome(repaired.sequence, repaired, "soft_majority", ambiguous, n_reads)

    # Path 2: Banded MSA consensus (handles Nanopore insertions & deletions).
    if n_reads >= 2:
        msa_seq, msa_alts, borderline = _msa_consensus(clean_reads, expected_len)
        ambiguous = sum(1 for alts in msa_alts if len(alts) > 1)

        if len(msa_seq) == expected_len:
            pkt = decode_single_oligo(msa_seq)
            if pkt is not None:
                return ConsensusOutcome(msa_seq, pkt, "msa", ambiguous, n_reads)
            repaired = _soft_decision_repair(msa_seq, msa_alts)
            if repaired is not None:
                return ConsensusOutcome(repaired.sequence, repaired, "soft_msa", ambiguous, n_reads)
        elif abs(len(msa_seq) - expected_len) == 1:
            needed = "insert" if len(msa_seq) < expected_len else "drop"
            for _, kind, pos, ch in borderline[:8]:
                if kind != needed:
                    continue
                if kind == "insert":
                    cand = msa_seq[:pos] + ch + msa_seq[pos:]
                    cand_alts = msa_alts[:pos] + [[ch]] + msa_alts[pos:]
                else:
                    cand = msa_seq[:pos] + msa_seq[pos + 1 :]
                    cand_alts = msa_alts[:pos] + msa_alts[pos + 1 :]
                pkt = decode_single_oligo(cand)
                if pkt is not None:
                    return ConsensusOutcome(cand, pkt, "msa_indel_fix", ambiguous, n_reads)
                repaired = _soft_decision_repair(cand, cand_alts)
                if repaired is not None:
                    return ConsensusOutcome(
                        repaired.sequence, repaired, "soft_msa_indel_fix", ambiguous, n_reads
                    )

    # Path 3: Direct valid read fallback (e.g., 1 clean read among damaged Nanopore reads).
    valid_votes: Counter[tuple[int, bytes]] = Counter()
    valid_map: dict[tuple[int, bytes], DecodedOligoPacket] = {}
    for r in exact_reads:
        pkt = decode_single_oligo(r)
        if pkt is not None:
            key = (pkt.oligo_id, pkt.payload)
            valid_votes[key] += 1
            valid_map[key] = pkt
    if valid_votes:
        best_key = valid_votes.most_common(1)[0][0]
        best_pkt = valid_map[best_key]
        return ConsensusOutcome(best_pkt.sequence, best_pkt, "direct_read", 0, n_reads)

    return ConsensusOutcome(clean_reads[0], None, "failed", 0, n_reads)


def _extract_kmers(seq: str, k: int = 9, stride: int = 2) -> list[str]:
    start = len(PRIMER_5)
    end = len(seq) - len(PRIMER_3)
    if end - start < k:
        start, end = 0, len(seq)
    return [seq[i : i + k] for i in range(start, max(start, end - k + 1), stride)]


def _cluster_reads(reads: Sequence[str], k: int = 9, min_hits: int = 3) -> list[list[str]]:
    """Blindly cluster noisy DNA sequencing reads by shared interior k-mers."""
    clusters: list[list[str]] = []
    centroids: list[str] = []
    kmer_index: dict[str, list[int]] = defaultdict(list)

    # Process reads ordered by descending exact multiplicity so clean copies seed clusters first.
    counts = Counter(normalize_sequence(r) for r in reads if r)
    ordered_unique = [seq for seq, _ in counts.most_common()]

    for seq in ordered_unique:
        qty = counts[seq]
        kmers = _extract_kmers(seq, k=k, stride=1)
        hit_counts: Counter[int] = Counter()
        for km in kmers:
            for cid in kmer_index.get(km, ()):
                hit_counts[cid] += 1

        best_cid: int | None = None
        if hit_counts:
            cand_cid, hits = hit_counts.most_common(1)[0]
            if hits >= min_hits and abs(len(seq) - len(centroids[cand_cid])) <= 12:
                best_cid = cand_cid

        if best_cid is not None:
            clusters[best_cid].extend([seq] * qty)
        else:
            cid = len(clusters)
            clusters.append([seq] * qty)
            centroids.append(seq)
            for km in set(_extract_kmers(seq, k=k, stride=2)):
                kmer_index[km].append(cid)

    return clusters


# ---------------------------------------------------------------------------
# Public Decoding API
# ---------------------------------------------------------------------------

def _unpack_stream_frame(
    data_chunks: Mapping[int, bytes],
    num_data: int,
) -> tuple[bool, bool, int | None, int | None, bytes, str | None]:
    """Reassemble ordered data chunks, validate header, decompress, and check CRC-32."""
    raw_stream = b"".join(data_chunks[i] for i in range(num_data))
    if len(raw_stream) < FRAME_HEADER_SIZE:
        return False, False, None, None, b"", "Reassembled stream shorter than frame header"

    magic, ver_flags, orig_len, stored_len, expected_crc = struct.unpack(
        FRAME_HEADER_FMT, raw_stream[:FRAME_HEADER_SIZE]
    )
    if magic != FRAME_MAGIC:
        return False, False, expected_crc, None, b"", "Invalid HelixFS frame magic header"

    version = (ver_flags >> 4) & 0x0F
    if version != CODEC_VERSION:
        return False, False, expected_crc, None, b"", f"Unsupported codec version: {version}"

    if FRAME_HEADER_SIZE + stored_len > len(raw_stream):
        return False, False, expected_crc, None, b"", "Frame payload length exceeds reassembled stream"

    body = raw_stream[FRAME_HEADER_SIZE : FRAME_HEADER_SIZE + stored_len]
    is_compressed = bool(ver_flags & FLAG_COMPRESSED)
    if is_compressed:
        try:
            recovered = zlib.decompress(body)
        except zlib.error as exc:
            return False, False, expected_crc, None, b"", f"zlib decompression failed: {exc}"
    else:
        recovered = body

    if len(recovered) != orig_len:
        actual_crc = zlib.crc32(recovered) & 0xFFFFFFFF
        return (
            False,
            False,
            expected_crc,
            actual_crc,
            recovered,
            f"Length mismatch: expected {orig_len} bytes, got {len(recovered)}",
        )

    actual_crc = zlib.crc32(recovered) & 0xFFFFFFFF
    verified = actual_crc == expected_crc
    err = None if verified else "CRC-32 checksum mismatch"
    return verified, verified, expected_crc, actual_crc, recovered, err


def decode_reads(
    reads: Sequence[str],
    *,
    target_oligo_len: int | None = None,
) -> DecodeResult:
    """Decode raw or noisy multi-copy DNA reads with clustering, consensus & XOR recovery."""
    clean_reads = [normalize_sequence(r) for r in reads if r and r.strip()]
    if not clean_reads:
        return DecodeResult(
            success=False,
            crc32_verified=False,
            crc32_expected=None,
            crc32_actual=None,
            recovered_bytes=b"",
            num_data_oligos=0,
            consensus_oligos_recovered=0,
            consensus_packets={},
            parity_recovered_ids=[],
            missing_data_ids=[],
            clusters_processed=0,
            failed_clusters=0,
            error="No DNA reads supplied",
        )

    if target_oligo_len is None:
        len_counts = Counter(len(r) for r in clean_reads)
        inferred_len = len_counts.most_common(1)[0][0]
    else:
        inferred_len = target_oligo_len

    clusters = _cluster_reads(clean_reads)
    candidate_packets: dict[int, list[DecodedOligoPacket]] = defaultdict(list)
    failed_clusters = 0

    for cluster in clusters:
        outcome = consensus_cluster(cluster, target_len=inferred_len)
        if outcome.packet is not None:
            candidate_packets[outcome.packet.oligo_id].append(outcome.packet)
        else:
            failed_clusters += 1

    # Select consistent `(num_data, chunk_size)` across decoded packets by majority vote.
    shape_votes: Counter[tuple[int, int]] = Counter()
    for pkts in candidate_packets.values():
        for pkt in pkts:
            shape_votes[(pkt.num_data, pkt.chunk_size)] += 1

    if not shape_votes:
        return DecodeResult(
            success=False,
            crc32_verified=False,
            crc32_expected=None,
            crc32_actual=None,
            recovered_bytes=b"",
            num_data_oligos=0,
            consensus_oligos_recovered=0,
            consensus_packets={},
            parity_recovered_ids=[],
            missing_data_ids=[],
            clusters_processed=len(clusters),
            failed_clusters=failed_clusters,
            error="No valid HelixFS oligos could be decoded from reads",
        )

    num_data, chunk_size = shape_votes.most_common(1)[0][0]
    consensus_packets: dict[int, DecodedOligoPacket] = {}
    for oid, pkts in candidate_packets.items():
        matching = [p for p in pkts if p.num_data == num_data and p.chunk_size == chunk_size]
        if matching:
            consensus_packets[oid] = matching[0]

    known_chunks, parity_recovered_ids, missing_data_ids = _solve_gf2_erasures(
        consensus_packets, num_data=num_data, chunk_size=chunk_size
    )

    if missing_data_ids:
        return DecodeResult(
            success=False,
            crc32_verified=False,
            crc32_expected=None,
            crc32_actual=None,
            recovered_bytes=b"",
            num_data_oligos=num_data,
            consensus_oligos_recovered=len(consensus_packets),
            consensus_packets=consensus_packets,
            parity_recovered_ids=parity_recovered_ids,
            missing_data_ids=missing_data_ids,
            clusters_processed=len(clusters),
            failed_clusters=failed_clusters,
            error=(
                f"Erasure recovery incomplete: {len(missing_data_ids)} of {num_data} "
                f"data oligos unrecoverable"
            ),
        )

    success, verified, exp_crc, act_crc, recovered, err = _unpack_stream_frame(
        known_chunks, num_data=num_data
    )
    return DecodeResult(
        success=success,
        crc32_verified=verified,
        crc32_expected=exp_crc,
        crc32_actual=act_crc,
        recovered_bytes=recovered,
        num_data_oligos=num_data,
        consensus_oligos_recovered=len(consensus_packets),
        consensus_packets=consensus_packets,
        parity_recovered_ids=parity_recovered_ids,
        missing_data_ids=[],
        clusters_processed=len(clusters),
        failed_clusters=failed_clusters,
        error=err,
    )


def decode_oligos(oligos: Sequence[Oligo | str]) -> DecodeResult:
    """Decode a collection of HelixFS `Oligo` objects or raw DNA sequence strings."""
    seqs = [item.sequence if isinstance(item, Oligo) else item for item in oligos]
    return decode_reads(seqs)


def decode_fasta(fasta_text: str) -> DecodeResult:
    """Parse FASTA content and decode it back into the original payload."""
    records = parse_fasta(fasta_text)
    seqs = [seq for _, seq in records]
    return decode_reads(seqs)
