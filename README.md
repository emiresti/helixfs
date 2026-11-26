# HelixFS

[![Live Demo](https://img.shields.io/badge/▶_Live_Demo-emiresti.github.io/helixfs-34d399?style=for-the-badge&labelColor=0b1022)](https://emiresti.github.io/helixfs/) [![CI](https://github.com/emiresti/helixfs/actions/workflows/ci.yml/badge.svg)](https://github.com/emiresti/helixfs/actions/workflows/ci.yml)

**Bio-Constrained DNA Data Storage Codec & Wet-Lab Aging / Sequencing Simulator**

[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-38bdf8.svg)](https://www.python.org/)
[![Zero Dependencies](https://img.shields.io/badge/dependencies-zero%20(stdlib%20only)-2dd4bf.svg)](#installation)
[![License: MIT](https://img.shields.io/badge/license-MIT-34d399.svg)](LICENSE)

**HelixFS** is a zero-dependency, research-grade Python 3.10+ bioinformatics package, CLI, and interactive dark-lab web laboratory for **synthetic DNA data storage**. It encodes arbitrary digital payloads (UTF-8 text, JSON, binary data) into wet-lab synthesizable oligonucleotide pools that obey biochemical synthesis constraints, simulates centuries of Arrhenius DNA depurination decay alongside PCR bias and Illumina / Oxford Nanopore sequencing noise, and performs blind multi-read consensus + GF(2) XOR fountain erasure recovery verified by CRC-32.

---

## Architecture Overview

```text
Digital Payload (bytes / UTF-8)
  │
  ▼  1. Stream Framing: magic ("HF") + length + optional zlib + CRC-32
  │
  ▼  2. Systematic XOR Fountain Encoding (K data droplets + P parity droplets)
  │
  ▼  3. Biological Nonce Screening (SHA-256 whitening + QC optimization)
  │
  ▼  4. Goldman Rotating Base-3 (Trit) Encoding  ──►  Strictly ZERO homopolymers (max_run = 1)
  │
  ▼  5. Wet-Lab Oligo Pool (5' Primer + Body + Transition Spacer + 3' Primer)
  │
  ╠══► Wet-Lab QC Analyzer (GC%, Homopolymers, 5 Restriction Enzymes, Hairpins, 0-100 Score)
  │
  ▼  6. Wet-Lab Aging & Sequencing Channel Simulator
  │     • Arrhenius strand-breakage kinetics (0–2,000 yr, -80°C to +37°C)
  │     • Ancient DNA cytosine deamination (C → T)
  │     • Lognormal-Poisson PCR bias + Illumina SBS / Oxford Nanopore read errors
  │
  ▼  7. Blind Decoder Pipeline
        • 9-mer seed read clustering (zero oracle / ground-truth blind)
        • Exact-length majority vote & banded Needleman-Wunsch MSA (for Nanopore indels)
        • Soft-decision CRC-16 ambiguity repair
        • Hybrid Peeling + GF(2) Gauss-Jordan erasure solver
        • Stream CRC-32 bit-exact integrity verification
```

---

## Key Scientific Principles

### 1. Goldman Rotating Base-3 (Homopolymer-Free) Encoding
DNA synthesis and nanopore/SBS sequencing degrade sharply on long homopolymer runs (`AAAA`, `GGGG`). Following **Goldman et al. (*Nature*, 2013)**, HelixFS converts each binary oligo packet into base-3 digits (trits `{0, 1, 2}`) and maps each trit through a state-dependent base transition table:

| Previous Base | Trit `0` | Trit `1` | Trit `2` |
| :---: | :---: | :---: | :---: |
| **`A`** | `C` | `G` | `T` |
| **`C`** | `G` | `T` | `A` |
| **`G`** | `T` | `A` | `C` |
| **`T`** | `A` | `C` | `G` |

Because no base ever transitions to itself:
- **Mathematical Zero-Homopolymer Guarantee**: Every rotating-trit payload body (and every full oligo, via a single transition spacer between body and 3' primer) has strictly **`max_homopolymer == 1`** (`AA`, `TT`, `GG`, `CC` can never appear).
- **Automatic Restriction-Site Elimination**: All five canonical restriction enzyme recognition motifs (*EcoRI* `GAATTC`, *BamHI* `GGATCC`, *HindIII* `AAGCTT`, *BsaI* `GGTCTC`/`GAGACC`, *NotI* `GCGGCCGC`) contain at least one dinucleotide repeat (`AA`, `TT`, `GG`, or `CC`), making them **mathematically impossible** in valid HelixFS strands.
- **Intrinsic Error Detection**: Any sequencing substitution creating a homopolymer (`b[i] == b[i-1]`) immediately flags a physical constraint violation for soft-decision repair.

### 2. Biological Nonce Screening & Wet-Lab Synthesis QC (`constraints.py`)
Inspired by **DNA Fountain screening (Erlich & Zielinski, *Science* 2017)**, each oligo carries a 1-byte whitening nonce expanding a deterministic SHA-256 XOR mask over its packet. During encoding, HelixFS screens candidate nonces against its wet-lab QC analyzer to select strands with ideal GC balance (~45–55%) and zero secondary-structure hairpins—even on pathological all-zero or repetitive inputs.

Every oligo is graded on a **0–100 Synthesis Readiness Score**:
- **Homopolymer runs**: Flags runs `> 3 nt`
- **GC content**: Ideal window `40% – 60%`
- **Restriction enzyme cut sites**: *EcoRI*, *BamHI*, *HindIII*, *BsaI* (both strands), *NotI*
- **Secondary-structure hairpin stems**: Maximal antiparallel reverse-complement stems `>= 6 bp` with loop lengths `3–12 nt`

### 3. Systematic XOR Fountain Erasure Recovery & Banded MSA Consensus (`codec.py`)
- **Erasure Recovery**: In addition to `K` systematic data oligos, HelixFS synthesizes `P = ceil(K * redundancy)` XOR parity oligos using a deterministic, coverage-balanced parity schedule. When whole oligos drop out due to strand breakage, HelixFS solves missing chunks using **iterative peeling** followed by exact **GF(2) Gauss-Jordan elimination (RREF)** over Python bitmasks.
- **Multi-Copy Sequencing Consensus**: Unlabeled, shuffled sequencing reads are blindly clustered by interior 9-mer similarity. Illumina reads are repaired via column-wise majority voting, while indel-prone **Oxford Nanopore** reads are reconstructed using **banded Needleman-Wunsch Multiple Sequence Alignment (MSA)** plus soft-decision CRC-16 runner-up base repair.

### 4. Arrhenius DNA Decay Kinetics & Sequencing Profiles (`channel.py`)
DNA strand breakage via depurination is modeled with first-order Arrhenius kinetics calibrated to dry/encapsulated archival DNA literature (**Allentoft et al. 2012**; **Grass et al. 2015**), scaled linearly with oligo length $L$:

$$k(T, L) = k_{\text{ref}} \cdot \exp\!\left(-\frac{E_a}{R}\left(\frac{1}{T} - \frac{1}{T_{\text{ref}}}\right)\right) \cdot \frac{L}{150}, \qquad S(t) = e^{-k(T, L)\,t}$$

with $E_a = 115\text{ kJ/mol}$, $T_{\text{ref}} = 293.15\text{ K}$ ($20^\circ\text{C}$), and $t_{1/2}(20^\circ\text{C}, 150\text{ nt}) = 500\text{ years}$:

| Storage Temperature | Approximate Half-Life $t_{1/2}$ (150 nt) | 150-Year Strand Survival | 1,000-Year Strand Survival |
| :---: | :---: | :---: | :---: |
| **`-80°C`** (Ultra-low cryo) | $> 10^{11}$ years | `100.0%` | `100.0%` |
| **`-20°C`** (Lab freezer) | `~864,000` years | `99.99%` | `99.92%` |
| **`4°C`** (Cold vault) | `~7,620` years | `98.6%` | `91.3%` |
| **`20°C`** (Room temp) | `500` years | `81.2%` | `25.0%` |
| **`37°C`** (Tropical / body) | `~37.7` years | `6.3%` | `~0.0%` |

Sequencing error profiles:
- **`illumina`**: Substitution-dominated (`0.8%` sub, `0.02%` ins, `0.02%` del)
- **`nanopore`**: Substitutions + insertions + deletions (`1.4%` sub, `0.7%` ins, `0.9%` del)

---

## Installation

HelixFS requires **Python 3.10+** and has **zero external dependencies**.

```bash
pip install -e .
```

Or run directly from source without installing:

```bash
PYTHONPATH=src python -m helixfs --help
```

---

## CLI Usage

```bash
# 1. Encode a message into homopolymer-free DNA oligos (FASTA)
helixfs encode --text "Hello from 22nd century DNA archive!" --redundancy 0.5 --output pool.fasta

# 2. Run wet-lab synthesis QC on a FASTA pool or raw DNA sequence
helixfs qc --fasta pool.fasta
helixfs qc --seq ACGTAAAAAGAATTCACGTCGATTTTTATCGACGT

# 3. Simulate 150 years at 20°C + Illumina 10x sequencing & XOR recovery
helixfs simulate --text "Rosalind Franklin Photo 51" --years 150 --temp 20 --platform illumina --coverage 10 --seed 42

# 4. Simulate 1000 years in a 4°C cold vault + Oxford Nanopore indel sequencing
helixfs simulate --text "Millennium cold archive" --years 1000 --temp 4 --platform nanopore --coverage 12 --seed 7

# 5. Decode a FASTA oligo pool back to bit-exact payload
helixfs decode --fasta pool.fasta

# 6. Launch the interactive dark-lab Web UI (with EN / TR language toggle)
helixfs serve --port 8765
```

Every analytical command (`encode`, `qc`, `simulate`, `decode`) also supports `--json` for pipeline integration.

---

## Python API Example

```python
from helixfs import ChannelConfig, analyze_oligo, decode_oligos, encode_text, simulate_channel

# Encode UTF-8 text into wet-lab-screened DNA oligos
pool = encode_text("Bio-constrained DNA data storage in Python!", redundancy=0.5)
print(f"Oligos: {pool.total_oligos} ({pool.num_data_oligos} data + {pool.num_parity_oligos} parity)")
print(f"Max homopolymer: {pool.pool_qc.max_homopolymer} nt, Mean GC: {pool.pool_qc.mean_gc:.1f}%")
print(f"Mean Synthesis Readiness: {pool.pool_qc.mean_readiness_score:.1f}/100")

# Verify clean bit-exact roundtrip
decoded = decode_oligos(pool.oligos)
assert decoded.crc32_verified and decoded.recovered_text == "Bio-constrained DNA data storage in Python!"

# Simulate 150 years at room temperature (20°C) with 10x Illumina reads
report = simulate_channel(
    pool,
    ChannelConfig(years=150, temperature_c=20.0, platform="illumina", coverage=10, seed=42),
)
print(f"Surviving oligos: {report.surviving_oligos_pct:.1f}%")
print(f"Consensus repaired: {report.consensus_repaired_bases}/{report.corrupted_bases} bases")
print(f"Parity recovered: {report.parity_recovered_oligos} oligos")
print(f"Bit-exact CRC-32 verified: {report.bit_exact_match}")

# Inspect an arbitrary sequence for synthesis defects
qc = analyze_oligo("ACGTAAAAAGAATTCACGTCGATTTTTATCGACGT")
print(qc.readiness_score, qc.issues)
```

---

## Interactive Web Laboratory

Run `helixfs serve` and visit `http://127.0.0.1:8765` to open the offline, zero-dependency dark-lab studio featuring:
- **EN / TR bilingual toggle** translating all controls, presets, legends, and verdicts live
- **Canvas 2D Synthesized DNA Oligo Pool Visualizer** with nucleotide color-coding (`A/T/G/C`), primer markers, GC% bars, homopolymer badges, interactive strand inspector, and one-click **FASTA download**
- **Custom Oligo QC Bench** for testing arbitrary sequences against homopolymer, restriction enzyme, and hairpin detectors
- **Wet-Lab Time Machine & Sequencing Simulator** with live animated Canvas 2D recovery streams showing dropped crimson strands, consensus repair sparks, glowing teal XOR parity reconstruction arcs, and a real-time **CRC-32 Bit-Exact Recovery Verdict**

---

## Running Tests

```bash
PYTHONPATH=src python -m unittest discover -s tests -v
```

---

## References

1. Goldman, N., Bertone, P., Chen, S., Dessimoz, C., LeProust, E. M., Sipos, B., & Birney, E. (2013). *Towards practical, high-capacity, low-maintenance information storage in synthesized DNA*. **Nature**, 494(7435), 77–80.
2. Erlich, Y., & Zielinski, D. (2017). *DNA Fountain enables a robust and efficient storage architecture*. **Science**, 355(6328), 950–954.
3. Allentoft, M. E., et al. (2012). *The half-life of DNA in bone: measuring decay kinetics in 158 dated fossils*. **Proceedings of the Royal Society B**, 279(1748), 4724–4733.
4. Grass, R. N., Heckel, R., Puddu, M., Paunescu, D., & Stark, W. J. (2015). *Robust chemical preservation of digital information on DNA in silica with error-correcting codes*. **Angewandte Chemie International Edition**, 54(8), 2552–2555.
5. Organick, L., et al. (2018). *Random access in large-scale DNA data storage*. **Nature Biotechnology**, 36(3), 242–248.
6. Briggs, A. W., et al. (2007). *Patterns of damage in genomic DNA sequences from a Neandertal*. **PNAS**, 104(37), 14616–14621.

---

## License

MIT License © 2026 Muhammed Emir Esti
