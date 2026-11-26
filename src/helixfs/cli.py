"""Command-line interface for HelixFS DNA Data Storage & Wet-Lab Simulator."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Sequence

from helixfs import __version__
from helixfs.channel import ChannelConfig, simulate_channel
from helixfs.codec import (
    decode_fasta,
    encode_bytes,
    parse_fasta,
)
from helixfs.constraints import analyze_oligo, analyze_pool


def _read_payload_bytes(args: argparse.Namespace) -> bytes:
    if getattr(args, "text", None) is not None:
        return args.text.encode("utf-8")
    if getattr(args, "input", None) is not None:
        return Path(args.input).read_bytes()
    if not sys.stdin.isatty():
        return sys.stdin.buffer.read()
    raise ValueError("Provide --text, --input FILE, or pipe data via stdin.")


def _read_fasta_text(args: argparse.Namespace) -> str:
    if getattr(args, "fasta", None) is not None:
        return Path(args.fasta).read_text(encoding="utf-8")
    if not sys.stdin.isatty():
        return sys.stdin.read()
    raise ValueError("Provide --fasta FILE or pipe FASTA via stdin.")


def _cmd_encode(args: argparse.Namespace) -> int:
    data = _read_payload_bytes(args)
    pool = encode_bytes(
        data,
        redundancy=args.redundancy,
        chunk_size=args.chunk_size,
        compress=not args.no_compress,
    )
    fasta_str = pool.to_fasta()

    if args.output:
        Path(args.output).write_text(fasta_str, encoding="utf-8")

    if args.json:
        payload = pool.to_dict(include_oligos=not args.output)
        if not args.output:
            payload["fasta"] = fasta_str
        print(json.dumps(payload, indent=2, ensure_ascii=False))
        return 0

    qc = pool.pool_qc
    print(f"HelixFS v{__version__} — DNA Oligo Pool Encoded")
    print(
        f"  Payload      : {pool.original_length} bytes "
        f"(compressed={pool.compressed}, CRC-32=0x{pool.crc32:08X})"
    )
    print(
        f"  Oligos       : {pool.total_oligos} total "
        f"({pool.num_data_oligos} data + {pool.num_parity_oligos} XOR parity, "
        f"{pool.oligo_length} nt each)"
    )
    print(
        f"  Density      : {pool.net_density_bits_per_nt:.3f} net bits/nt "
        f"({pool.body_density_bits_per_nt:.3f} rotating-body bits/nt)"
    )
    print(
        f"  Wet-Lab QC   : mean GC={qc.mean_gc:.1f}% ({qc.min_gc:.1f}-{qc.max_gc:.1f}%), "
        f"max homopolymer={qc.max_homopolymer} nt, "
        f"enzymes={qc.total_restriction_sites}, hairpins={qc.total_hairpins}, "
        f"readiness={qc.mean_readiness_score:.1f}/100 ({qc.passed_oligos}/{qc.total_oligos} PASS)"
    )
    if args.output:
        print(f"  FASTA Saved  : {args.output}")
    else:
        print()
        print(fasta_str, end="")
    return 0


def _cmd_qc(args: argparse.Namespace) -> int:
    records: list[tuple[str, str]] = []
    if args.seq:
        records = [("query_oligo", args.seq)]
    else:
        fasta_text = _read_fasta_text(args)
        records = parse_fasta(fasta_text)

    if not records:
        raise ValueError("No DNA sequences found to analyze.")

    reports = [(name, analyze_oligo(seq)) for name, seq in records]
    pool_report = analyze_pool([seq for _, seq in records])

    if args.json:
        out = {
            "summary": pool_report.to_dict(include_per_oligo=False),
            "sequences": [
                {"name": name, "qc": rep.to_dict()} for name, rep in reports
            ],
        }
        print(json.dumps(out, indent=2, ensure_ascii=False))
        return 0

    print(f"HelixFS v{__version__} — Wet-Lab Synthesis QC Report")
    print(
        f"  Pool Summary : {pool_report.passed_oligos}/{pool_report.total_oligos} PASS "
        f"({pool_report.pass_rate:.1f}%), mean GC={pool_report.mean_gc:.1f}%, "
        f"max HP={pool_report.max_homopolymer} nt, "
        f"mean score={pool_report.mean_readiness_score:.1f}/100"
    )
    print()
    for name, rep in reports:
        badge = "PASS" if rep.passed else "WARN"
        sites = (
            ", ".join(f"{m.enzyme}@{m.start}" for m in rep.restriction_sites)
            if rep.restriction_sites
            else "none"
        )
        print(
            f"  [{badge}] {name} | len={rep.sequence_length} nt | "
            f"GC={rep.gc_content:.1f}% | maxHP={rep.max_homopolymer} | "
            f"enzymes={sites} | hairpins={len(rep.hairpins)} | "
            f"score={rep.readiness_score:.1f}/100"
        )
        for issue in rep.issues:
            print(f"         - {issue}")
    return 0


def _cmd_simulate(args: argparse.Namespace) -> int:
    if args.fasta:
        fasta_text = Path(args.fasta).read_text(encoding="utf-8")
        decoded_clean = decode_fasta(fasta_text)
        if not decoded_clean.success:
            raise ValueError(f"Could not load valid pool from FASTA: {decoded_clean.error}")
        pool = encode_bytes(
            decoded_clean.recovered_bytes,
            redundancy=args.redundancy,
            chunk_size=args.chunk_size,
        )
    else:
        data = _read_payload_bytes(args)
        pool = encode_bytes(
            data,
            redundancy=args.redundancy,
            chunk_size=args.chunk_size,
        )

    cfg = ChannelConfig(
        years=args.years,
        temperature_c=args.temp,
        platform=args.platform,
        coverage=args.coverage,
        seed=args.seed,
    )
    report = simulate_channel(pool, cfg)

    if args.json:
        print(
            json.dumps(
                {
                    "pool": pool.to_dict(include_oligos=False),
                    "simulation": report.to_dict(include_per_oligo=True),
                },
                indent=2,
                ensure_ascii=False,
            )
        )
        return 0

    verdict = "VERIFIED (BIT-EXACT)" if report.bit_exact_match else "RECOVERY FAILED"
    hl_str = (
        f"{report.half_life_years:,.1f} yr"
        if report.half_life_years < 1e7
        else f"{report.half_life_years:.2e} yr"
    )
    print(f"HelixFS v{__version__} — Wet-Lab Aging & Sequencing Simulation")
    print(
        f"  Channel      : {report.years:.0f} yr @ {report.temperature_c:+.1f}°C | "
        f"platform={report.platform} | coverage={report.coverage}x | seed={report.seed}"
    )
    print(
        f"  Kinetics     : Arrhenius t1/2={hl_str} | "
        f"strand survival P={report.survival_probability * 100:.2f}%"
    )
    print(
        f"  Oligo Pool   : {report.surviving_oligos}/{report.total_oligos} survived "
        f"({report.surviving_oligos_pct:.1f}%), {report.dropped_oligos} dropped"
    )
    print(
        f"  Sequencing   : {report.total_reads} reads ({report.total_bases_sequenced} nt) | "
        f"corrupted bases={report.corrupted_bases} | "
        f"consensus repaired={report.consensus_repaired_bases}"
    )
    print(
        f"  Error Repair : consensus valid={report.consensus_valid_oligos} | "
        f"XOR parity recovered={report.parity_recovered_oligos} | "
        f"unrecoverable={report.unrecoverable_data_oligos}"
    )
    actual_crc = f"0x{report.crc32_actual:08X}" if report.crc32_actual is not None else "N/A"
    print(
        f"  CRC-32 Check : {verdict} "
        f"(expected=0x{report.crc32_expected:08X}, actual={actual_crc})"
    )
    if report.bit_exact_match:
        preview = report.recovered_text.replace("\n", "\\n")
        if len(preview) > 120:
            preview = preview[:117] + "..."
        print(f"  Payload      : {preview}")
    elif report.error:
        print(f"  Diagnostic   : {report.error}")
    return 0


def _cmd_decode(args: argparse.Namespace) -> int:
    fasta_text = _read_fasta_text(args)
    result = decode_fasta(fasta_text)

    if args.output and result.success:
        Path(args.output).write_bytes(result.recovered_bytes)

    if args.json:
        print(json.dumps(result.to_dict(), indent=2, ensure_ascii=False))
        return 0 if result.success else 1

    if not result.success:
        print(f"HelixFS Decode FAILED: {result.error}", file=sys.stderr)
        return 1

    if args.output:
        print(
            f"HelixFS Decode VERIFIED (CRC-32=0x{result.crc32_actual:08X}, "
            f"{len(result.recovered_bytes)} bytes, "
            f"{len(result.parity_recovered_ids)} parity-recovered oligos) -> {args.output}"
        )
    else:
        print(result.recovered_text)
    return 0


def _cmd_serve(args: argparse.Namespace) -> int:
    from helixfs.web.server import run_server

    run_server(host=args.host, port=args.port, open_browser=not args.no_browser)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="helixfs",
        description=(
            "HelixFS — Bio-Constrained DNA Data Storage Codec & "
            "Wet-Lab Aging / Sequencing Simulator"
        ),
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )

    sub = parser.add_subparsers(dest="command", required=True)

    # encode
    p_enc = sub.add_parser(
        "encode",
        help="Encode text or binary payload into homopolymer-free DNA oligos (FASTA).",
    )
    p_enc.add_argument("--text", type=str, help="UTF-8 text message to encode.")
    p_enc.add_argument("--input", type=str, help="Path to input file to encode.")
    p_enc.add_argument(
        "--redundancy",
        type=float,
        default=0.5,
        help="XOR parity redundancy ratio (default: 0.5, i.e. 50%% parity overhead).",
    )
    p_enc.add_argument(
        "--chunk-size",
        type=int,
        default=16,
        help="Droplet payload size in bytes per oligo (default: 16).",
    )
    p_enc.add_argument(
        "--no-compress",
        action="store_true",
        help="Disable automatic zlib compression before framing.",
    )
    p_enc.add_argument("--output", type=str, help="Write synthesized oligo FASTA to file.")
    p_enc.add_argument("--json", action="store_true", help="Emit structured JSON output.")
    p_enc.set_defaults(func=_cmd_encode)

    # qc
    p_qc = sub.add_parser(
        "qc",
        help="Run wet-lab synthesis QC (GC%%, homopolymers, restriction sites, hairpins).",
    )
    p_qc.add_argument("--seq", type=str, help="Single DNA sequence string to inspect.")
    p_qc.add_argument("--fasta", type=str, help="Path to FASTA file of DNA oligos.")
    p_qc.add_argument("--json", action="store_true", help="Emit structured JSON output.")
    p_qc.set_defaults(func=_cmd_qc)

    # simulate
    p_sim = sub.add_parser(
        "simulate",
        help="Simulate Arrhenius DNA aging, PCR bias, sequencing errors, and recovery.",
    )
    p_sim.add_argument("--text", type=str, help="UTF-8 text payload to encode and simulate.")
    p_sim.add_argument("--input", type=str, help="Path to input file to encode and simulate.")
    p_sim.add_argument("--fasta", type=str, help="Existing HelixFS FASTA pool to simulate.")
    p_sim.add_argument(
        "--years",
        type=float,
        default=150.0,
        help="Archival storage duration in years, 0 to 2000 (default: 150).",
    )
    p_sim.add_argument(
        "--temp",
        type=float,
        default=20.0,
        help="Storage temperature in Celsius, -80 to 60 (default: 20).",
    )
    p_sim.add_argument(
        "--platform",
        choices=("illumina", "nanopore"),
        default="illumina",
        help="Sequencing error profile: illumina or nanopore (default: illumina).",
    )
    p_sim.add_argument(
        "--coverage",
        type=int,
        default=10,
        help="Mean sequencing read depth per surviving oligo (default: 10).",
    )
    p_sim.add_argument(
        "--redundancy",
        type=float,
        default=0.5,
        help="XOR parity redundancy ratio when encoding (default: 0.5 = 50%%).",
    )
    p_sim.add_argument(
        "--chunk-size",
        type=int,
        default=16,
        help="Droplet payload size in bytes per oligo (default: 16).",
    )
    p_sim.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Deterministic PRNG seed for reproducible simulation (default: 42).",
    )
    p_sim.add_argument("--json", action="store_true", help="Emit structured JSON output.")
    p_sim.set_defaults(func=_cmd_simulate)

    # decode
    p_dec = sub.add_parser(
        "decode",
        help="Decode HelixFS FASTA oligo or read pool with consensus and XOR recovery.",
    )
    p_dec.add_argument("--fasta", type=str, help="Path to FASTA file to decode.")
    p_dec.add_argument("--output", type=str, help="Write recovered payload bytes to file.")
    p_dec.add_argument("--json", action="store_true", help="Emit structured JSON output.")
    p_dec.set_defaults(func=_cmd_decode)

    # serve
    p_srv = sub.add_parser(
        "serve",
        help="Launch the interactive HelixFS web laboratory server.",
    )
    p_srv.add_argument("--host", type=str, default="127.0.0.1", help="Bind host (default: 127.0.0.1).")
    p_srv.add_argument("--port", type=int, default=8765, help="Bind port (default: 8765).")
    p_srv.add_argument(
        "--no-browser",
        action="store_true",
        help="Start server without automatically opening a browser tab.",
    )
    p_srv.set_defaults(func=_cmd_serve)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except (ValueError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
