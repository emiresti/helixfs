"""HelixFS — Bio-Constrained DNA Data Storage Codec & Wet-Lab Aging Simulator."""

from __future__ import annotations

from helixfs.channel import (
    ChannelConfig,
    OligoChannelStatus,
    SimulationReport,
    arrhenius_decay_rate,
    arrhenius_half_life_years,
    simulate_channel,
)
from helixfs.codec import (
    PRIMER_3,
    PRIMER_5,
    DecodeResult,
    EncodedPool,
    Oligo,
    decode_fasta,
    decode_oligos,
    decode_reads,
    encode_bytes,
    encode_text,
    parse_fasta,
    to_fasta,
)
from helixfs.constraints import (
    RESTRICTION_ENZYMES,
    HairpinMatch,
    HomopolymerRun,
    OligoQCReport,
    PoolQCReport,
    RestrictionSiteMatch,
    analyze_oligo,
    analyze_pool,
    reverse_complement,
)

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "PRIMER_5",
    "PRIMER_3",
    "RESTRICTION_ENZYMES",
    "HomopolymerRun",
    "RestrictionSiteMatch",
    "HairpinMatch",
    "OligoQCReport",
    "PoolQCReport",
    "analyze_oligo",
    "analyze_pool",
    "reverse_complement",
    "Oligo",
    "EncodedPool",
    "DecodeResult",
    "encode_bytes",
    "encode_text",
    "decode_oligos",
    "decode_reads",
    "decode_fasta",
    "to_fasta",
    "parse_fasta",
    "ChannelConfig",
    "OligoChannelStatus",
    "SimulationReport",
    "arrhenius_decay_rate",
    "arrhenius_half_life_years",
    "simulate_channel",
]
