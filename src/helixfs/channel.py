"""Wet-Lab DNA Aging, PCR Bias & Sequencing Channel Simulator.

Models end-to-end physical storage and readout of synthesized DNA pools:
1. Arrhenius depurination & strand-breakage kinetics over 0-2000 years across
   cryogenic to warm temperatures (-80°C to +37°C).
2. Spontaneous cytosine deamination (C -> T ancient DNA damage).
3. Lognormal-modulated Poisson PCR amplification bias and coverage depth.
4. Platform-specific sequencing read errors:
   - Illumina SBS (substitution-dominated)
   - Oxford Nanopore (substitutions + insertions + deletions)
5. Blind consensus + XOR fountain GF(2) erasure decoding with exact telemetry.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import random
from typing import Mapping

from helixfs.codec import EncodedPool, decode_reads

# Physical constants for dry/encapsulated archival DNA depurination kinetics
# calibrated to Allentoft et al. (Proc. R. Soc. B, 2012) & Grass et al. (Angew. Chem., 2015).
GAS_CONSTANT_R: float = 8.314462618  # J / (mol * K)
ACTIVATION_ENERGY_EA: float = 115_000.0  # J / mol (115 kJ/mol)
REF_TEMP_C: float = 20.0
REF_TEMP_K: float = REF_TEMP_C + 273.15
REF_OLIGO_LENGTH: float = 150.0
REF_HALF_LIFE_YEARS: float = 500.0  # Half-life of a 150-nt oligo at 20°C

SEQUENCING_PROFILES: dict[str, dict[str, float]] = {
    "illumina": {
        "sub_rate": 0.008,
        "ins_rate": 0.0002,
        "del_rate": 0.0002,
    },
    "nanopore": {
        "sub_rate": 0.014,
        "ins_rate": 0.007,
        "del_rate": 0.009,
    },
}

_OTHER_BASES: dict[str, tuple[str, str, str]] = {
    "A": ("C", "G", "T"),
    "C": ("A", "G", "T"),
    "G": ("A", "C", "T"),
    "T": ("A", "C", "G"),
}
_ALL_BASES: tuple[str, str, str, str] = ("A", "C", "G", "T")


@dataclass(frozen=True)
class ChannelConfig:
    """Configuration for wet-lab aging, PCR amplification, and sequencing simulation."""

    years: float = 150.0
    temperature_c: float = 20.0
    platform: str = "illumina"
    coverage: int = 10
    seed: int = 42
    pcr_bias_sigma: float = 0.32
    sub_rate: float | None = None
    ins_rate: float | None = None
    del_rate: float | None = None

    def validate(self) -> None:
        if not (0.0 <= self.years <= 2000.0):
            raise ValueError("years must be between 0 and 2000")
        if not (-80.0 <= self.temperature_c <= 60.0):
            raise ValueError("temperature_c must be between -80 and 60 °C")
        if self.platform.lower() not in SEQUENCING_PROFILES:
            valid = ", ".join(sorted(SEQUENCING_PROFILES))
            raise ValueError(f"Unknown sequencing platform '{self.platform}'. Choose from: {valid}")
        if not (1 <= self.coverage <= 100):
            raise ValueError("coverage must be between 1 and 100")
        if not (0.0 <= self.pcr_bias_sigma <= 2.0):
            raise ValueError("pcr_bias_sigma must be between 0.0 and 2.0")

    def resolved_error_rates(self) -> tuple[float, float, float]:
        profile = SEQUENCING_PROFILES[self.platform.lower()]
        sub = profile["sub_rate"] if self.sub_rate is None else self.sub_rate
        ins = profile["ins_rate"] if self.ins_rate is None else self.ins_rate
        dele = profile["del_rate"] if self.del_rate is None else self.del_rate
        return sub, ins, dele


@dataclass(frozen=True)
class OligoChannelStatus:
    """Per-oligo fate after wet-lab aging, sequencing, consensus, and XOR recovery."""

    oligo_id: int
    role: str
    status: str  # intact | repaired | parity_recovered | lost | parity_used | parity_standby | dropped | corrupted
    survived_aging: bool
    read_count: int
    mutated_bases: int
    repaired_bases: int
    gc_content: float
    readiness_score: float

    def to_dict(self) -> dict[str, object]:
        return {
            "oligo_id": self.oligo_id,
            "role": self.role,
            "status": self.status,
            "survived_aging": self.survived_aging,
            "read_count": self.read_count,
            "mutated_bases": self.mutated_bases,
            "repaired_bases": self.repaired_bases,
            "gc_content": self.gc_content,
            "readiness_score": self.readiness_score,
        }


@dataclass(frozen=True)
class SimulationReport:
    """Comprehensive wet-lab aging, sequencing, and error-corrected recovery report."""

    years: float
    temperature_c: float
    platform: str
    coverage: int
    seed: int
    half_life_years: float
    survival_probability: float
    deamination_rate: float
    sub_rate: float
    ins_rate: float
    del_rate: float
    total_oligos: int
    data_oligos: int
    parity_oligos: int
    surviving_oligos: int
    dropped_oligos: int
    surviving_oligos_pct: float
    total_reads: int
    total_bases_sequenced: int
    corrupted_bases: int
    consensus_repaired_bases: int
    consensus_valid_oligos: int
    consensus_failed_oligos: int
    parity_recovered_oligos: int
    unrecoverable_data_oligos: int
    crc32_expected: int
    crc32_actual: int | None
    crc32_verified: bool
    bit_exact_match: bool
    recovered_bytes: bytes
    error: str | None
    per_oligo_status: list[OligoChannelStatus]

    @property
    def recovered_text(self) -> str:
        return self.recovered_bytes.decode("utf-8", errors="replace")

    def to_dict(self, include_per_oligo: bool = True) -> dict[str, object]:
        payload: dict[str, object] = {
            "years": self.years,
            "temperature_c": self.temperature_c,
            "platform": self.platform,
            "coverage": self.coverage,
            "seed": self.seed,
            "half_life_years": round(self.half_life_years, 2),
            "survival_probability": round(self.survival_probability, 6),
            "deamination_rate": round(self.deamination_rate, 6),
            "error_rates": {
                "substitution": self.sub_rate,
                "insertion": self.ins_rate,
                "deletion": self.del_rate,
            },
            "total_oligos": self.total_oligos,
            "data_oligos": self.data_oligos,
            "parity_oligos": self.parity_oligos,
            "surviving_oligos": self.surviving_oligos,
            "dropped_oligos": self.dropped_oligos,
            "surviving_oligos_pct": self.surviving_oligos_pct,
            "total_reads": self.total_reads,
            "total_bases_sequenced": self.total_bases_sequenced,
            "corrupted_bases": self.corrupted_bases,
            "consensus_repaired_bases": self.consensus_repaired_bases,
            "consensus_valid_oligos": self.consensus_valid_oligos,
            "consensus_failed_oligos": self.consensus_failed_oligos,
            "parity_recovered_oligos": self.parity_recovered_oligos,
            "unrecoverable_data_oligos": self.unrecoverable_data_oligos,
            "crc32_expected": f"0x{self.crc32_expected:08X}",
            "crc32_actual": (
                f"0x{self.crc32_actual:08X}" if self.crc32_actual is not None else None
            ),
            "crc32_verified": self.crc32_verified,
            "bit_exact_match": self.bit_exact_match,
            "recovered_length": len(self.recovered_bytes),
            "recovered_text": self.recovered_text,
            "error": self.error,
        }
        if include_per_oligo:
            payload["per_oligo_status"] = [s.to_dict() for s in self.per_oligo_status]
        return payload


def arrhenius_decay_rate(
    temperature_c: float,
    oligo_length: int = int(REF_OLIGO_LENGTH),
) -> float:
    """Compute first-order DNA strand breakage rate constant k (yr^-1) via Arrhenius law."""
    temp_k = temperature_c + 273.15
    if temp_k <= 0.0:
        raise ValueError("Temperature must be above absolute zero")
    k_ref = math.log(2.0) / REF_HALF_LIFE_YEARS
    exponent = -(ACTIVATION_ENERGY_EA / GAS_CONSTANT_R) * ((1.0 / temp_k) - (1.0 / REF_TEMP_K))
    # Clamp exponent for extreme cold to prevent underflow anomalies while preserving precision.
    exponent = max(-700.0, min(700.0, exponent))
    length_scale = max(1.0, float(oligo_length)) / REF_OLIGO_LENGTH
    return k_ref * math.exp(exponent) * length_scale


def arrhenius_half_life_years(
    temperature_c: float,
    oligo_length: int = int(REF_OLIGO_LENGTH),
) -> float:
    """Return DNA oligo half-life in years at `temperature_c` for `oligo_length` nt."""
    k = arrhenius_decay_rate(temperature_c, oligo_length)
    if k <= 0.0:
        return float("inf")
    return math.log(2.0) / k


def _sample_poisson(rng: random.Random, lam: float) -> int:
    """Draw a Poisson(lam) integer using Knuth's algorithm (or Gaussian approx for large lam)."""
    if lam <= 0.0:
        return 0
    if lam > 40.0:
        return max(0, int(round(rng.gauss(lam, math.sqrt(lam)))))
    threshold = math.exp(-lam)
    k = 0
    prod = 1.0
    while True:
        k += 1
        prod *= rng.random()
        if prod <= threshold:
            return k - 1


def _mutate_read(
    sequence: str,
    rng: random.Random,
    sub_rate: float,
    ins_rate: float,
    del_rate: float,
    deamination_rate: float,
) -> tuple[str, int]:
    """Simulate ancient cytosine deamination + platform sequencing errors on one read."""
    out: list[str] = []
    errors = 0

    for base in sequence:
        # Optional pre-base insertion event.
        if ins_rate > 0.0 and rng.random() < ins_rate:
            out.append(_ALL_BASES[int(rng.random() * 4)])
            errors += 1

        # Deletion event.
        if del_rate > 0.0 and rng.random() < del_rate:
            errors += 1
            continue

        cur = base
        # Spontaneous cytosine deamination (C -> T).
        if cur == "C" and deamination_rate > 0.0 and rng.random() < deamination_rate:
            cur = "T"
            errors += 1
        elif sub_rate > 0.0 and rng.random() < sub_rate:
            cur = _OTHER_BASES[cur][int(rng.random() * 3)]
            errors += 1

        out.append(cur)

    return "".join(out), errors


def simulate_channel(
    pool: EncodedPool,
    config: ChannelConfig | None = None,
) -> SimulationReport:
    """Simulate aging, PCR bias, sequencing noise, and error-corrected recovery."""
    cfg = ChannelConfig() if config is None else config
    cfg.validate()

    rng = random.Random(cfg.seed)
    sub_rate, ins_rate, del_rate = cfg.resolved_error_rates()

    k_decay = arrhenius_decay_rate(cfg.temperature_c, pool.oligo_length)
    half_life = math.log(2.0) / k_decay if k_decay > 0.0 else float("inf")
    survival_prob = math.exp(-k_decay * cfg.years)
    deamination_rate = min(0.015, 0.004 * (1.0 - survival_prob)) if cfg.years > 0 else 0.0

    # Stage 1 & 2: Arrhenius aging dropout + PCR biased read generation.
    all_reads: list[str] = []
    oligo_read_counts: dict[int, int] = {}
    oligo_mutated_bases: dict[int, int] = {}
    oligo_survived_aging: dict[int, bool] = {}

    total_bases_sequenced = 0
    total_corrupted_bases = 0

    for oligo in pool.oligos:
        survived = True if cfg.years == 0.0 else (rng.random() < survival_prob)
        oligo_survived_aging[oligo.oligo_id] = survived
        if not survived:
            oligo_read_counts[oligo.oligo_id] = 0
            oligo_mutated_bases[oligo.oligo_id] = 0
            continue

        # Lognormal-modulated Poisson PCR amplification copy count.
        if cfg.pcr_bias_sigma > 0.0:
            pcr_factor = math.exp(
                rng.gauss(-0.5 * (cfg.pcr_bias_sigma**2), cfg.pcr_bias_sigma)
            )
        else:
            pcr_factor = 1.0
        n_reads = _sample_poisson(rng, cfg.coverage * pcr_factor)
        if n_reads == 0 and cfg.coverage >= 4:
            # At >= 4x nominal coverage, intact oligos almost always yield >= 1 read.
            n_reads = 1

        oligo_read_counts[oligo.oligo_id] = n_reads
        mut_sum = 0
        for _ in range(n_reads):
            noisy_read, n_err = _mutate_read(
                oligo.sequence,
                rng=rng,
                sub_rate=sub_rate,
                ins_rate=ins_rate,
                del_rate=del_rate,
                deamination_rate=deamination_rate,
            )
            all_reads.append(noisy_read)
            total_bases_sequenced += len(noisy_read)
            mut_sum += n_err

        oligo_mutated_bases[oligo.oligo_id] = mut_sum
        total_corrupted_bases += mut_sum

    # Shuffle reads completely so the decoder receives a blind, unindexed sequencing pool.
    rng.shuffle(all_reads)

    # Stage 3: Blind clustering, MSA consensus voting & GF(2) XOR erasure decoding.
    decode_res = decode_reads(all_reads, target_oligo_len=pool.oligo_length)

    parity_recovered_set = set(decode_res.parity_recovered_ids)
    used_parity = len(parity_recovered_set) > 0

    # Map expected sequences for exact base-repair accounting.
    expected_by_id: Mapping[int, str] = {o.oligo_id: o.sequence for o in pool.oligos}

    per_oligo_status: list[OligoChannelStatus] = []
    surviving_oligos = 0
    consensus_valid_oligos = 0
    consensus_failed_oligos = 0
    consensus_repaired_bases = 0

    for oligo in pool.oligos:
        oid = oligo.oligo_id
        r_cnt = oligo_read_counts[oid]
        mut_cnt = oligo_mutated_bases[oid]
        survived_tube = r_cnt > 0

        if survived_tube:
            surviving_oligos += 1

        pkt = decode_res.consensus_packets.get(oid)
        consensus_exact = pkt is not None and pkt.sequence == expected_by_id[oid]

        if survived_tube:
            if consensus_exact:
                consensus_valid_oligos += 1
                repaired = mut_cnt
                consensus_repaired_bases += repaired
            else:
                consensus_failed_oligos += 1
                repaired = 0
        else:
            repaired = 0

        if oligo.role == "data":
            if consensus_exact:
                status = "intact" if mut_cnt == 0 else "repaired"
            elif oid in parity_recovered_set:
                status = "parity_recovered"
            else:
                status = "lost"
        else:
            if consensus_exact:
                status = "parity_used" if used_parity else "parity_standby"
            elif not survived_tube:
                status = "dropped"
            else:
                status = "corrupted"

        per_oligo_status.append(
            OligoChannelStatus(
                oligo_id=oid,
                role=oligo.role,
                status=status,
                survived_aging=oligo_survived_aging[oid],
                read_count=r_cnt,
                mutated_bases=mut_cnt,
                repaired_bases=repaired,
                gc_content=oligo.qc.gc_content,
                readiness_score=oligo.qc.readiness_score,
            )
        )

    dropped_oligos = pool.total_oligos - surviving_oligos
    surviving_pct = round((surviving_oligos / pool.total_oligos) * 100.0, 2) if pool.total_oligos else 0.0
    bit_exact = decode_res.crc32_verified and decode_res.recovered_bytes == pool.original_bytes

    return SimulationReport(
        years=cfg.years,
        temperature_c=cfg.temperature_c,
        platform=cfg.platform.lower(),
        coverage=cfg.coverage,
        seed=cfg.seed,
        half_life_years=half_life,
        survival_probability=survival_prob,
        deamination_rate=deamination_rate,
        sub_rate=sub_rate,
        ins_rate=ins_rate,
        del_rate=del_rate,
        total_oligos=pool.total_oligos,
        data_oligos=pool.num_data_oligos,
        parity_oligos=pool.num_parity_oligos,
        surviving_oligos=surviving_oligos,
        dropped_oligos=dropped_oligos,
        surviving_oligos_pct=surviving_pct,
        total_reads=len(all_reads),
        total_bases_sequenced=total_bases_sequenced,
        corrupted_bases=total_corrupted_bases,
        consensus_repaired_bases=consensus_repaired_bases,
        consensus_valid_oligos=consensus_valid_oligos,
        consensus_failed_oligos=consensus_failed_oligos,
        parity_recovered_oligos=len(decode_res.parity_recovered_ids),
        unrecoverable_data_oligos=len(decode_res.missing_data_ids),
        crc32_expected=pool.crc32,
        crc32_actual=decode_res.crc32_actual,
        crc32_verified=decode_res.crc32_verified,
        bit_exact_match=bit_exact,
        recovered_bytes=decode_res.recovered_bytes,
        error=decode_res.error,
        per_oligo_status=per_oligo_status,
    )
