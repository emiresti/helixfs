"""Comprehensive unit test suite for HelixFS."""

from __future__ import annotations

import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest

from helixfs.channel import (
    ChannelConfig,
    arrhenius_half_life_years,
    simulate_channel,
)
from helixfs.cli import main as cli_main
from helixfs.codec import (
    decode_fasta,
    decode_oligos,
    encode_bytes,
    encode_text,
    parse_fasta,
)
from helixfs.constraints import (
    analyze_oligo,
    analyze_pool,
    find_hairpins,
    find_homopolymers,
    find_restriction_sites,
    reverse_complement,
)
from helixfs.web.server import handle_api_request


class TestConstraintsQC(unittest.TestCase):
    """Tests for wet-lab DNA oligonucleotide QC analyzer."""

    def test_reverse_complement(self) -> None:
        self.assertEqual(reverse_complement("ACGTCTGA"), "TCAGACGT")
        self.assertEqual(reverse_complement("gaattc"), "GAATTC")

    def test_homopolymer_detection(self) -> None:
        max_run, violations = find_homopolymers("ACGTAAAACGTGGGGGC")
        self.assertEqual(max_run, 5)
        self.assertEqual(len(violations), 2)
        self.assertEqual(violations[0].base, "A")
        self.assertEqual(violations[0].length, 4)
        self.assertEqual(violations[1].base, "G")
        self.assertEqual(violations[1].length, 5)

        rep = analyze_oligo("ACGTAAAACGTACGT")
        self.assertFalse(rep.homopolymer_ok)
        self.assertFalse(rep.passed)
        self.assertLess(rep.readiness_score, 90.0)

    def test_gc_balance_bounds(self) -> None:
        low_gc = analyze_oligo("ATATATATATATATATATAT")
        self.assertEqual(low_gc.gc_content, 0.0)
        self.assertFalse(low_gc.gc_ok)
        self.assertFalse(low_gc.passed)

        high_gc = analyze_oligo("GCGCGCGCGCGCGCGCGCGC")
        self.assertEqual(high_gc.gc_content, 100.0)
        self.assertFalse(high_gc.gc_ok)
        self.assertFalse(high_gc.passed)

    def test_restriction_enzyme_detection_all_five(self) -> None:
        seq = "ACGTGAATTCACGTGGATCCACGTAAGCTTACGTGGTCTCACGTGAGACCACGTGCGGCCGCACGT"
        hits = find_restriction_sites(seq)
        found_enzymes = {h.enzyme for h in hits}
        self.assertEqual(found_enzymes, {"EcoRI", "BamHI", "HindIII", "BsaI", "NotI"})
        # BsaI must be caught on both forward (GGTCTC) and reverse (GAGACC) motifs.
        bsai_motifs = {h.motif for h in hits if h.enzyme == "BsaI"}
        self.assertEqual(bsai_motifs, {"GGTCTC", "GAGACC"})

        rep = analyze_oligo(seq)
        self.assertFalse(rep.restriction_ok)
        self.assertFalse(rep.passed)

    def test_hairpin_stem_detector(self) -> None:
        # 8 bp antiparallel stem ("ACGTCGAT" / revcomp "ATCGACGT") with 4 nt loop ("TTTT")
        # surrounded by non-complementary flanks ("CCATACC" vs "CCATACC").
        hairpin_seq = "CCATACC" + "ACGTCGAT" + "TTTT" + "ATCGACGT" + "CCATACC"
        hps = find_hairpins(hairpin_seq)
        self.assertGreaterEqual(len(hps), 1)
        longest = max(hps, key=lambda h: h.stem_length)
        self.assertEqual(longest.stem_length, 8)
        self.assertEqual(longest.loop_length, 4)
        self.assertEqual(longest.stem5, "ACGTCGAT")
        self.assertEqual(longest.stem3, "ATCGACGT")

        rep = analyze_oligo(hairpin_seq)
        self.assertFalse(rep.hairpin_ok)
        self.assertFalse(rep.passed)

        # Short 5 bp stem should NOT trigger (>= 6 bp threshold)
        no_hp = find_hairpins("ACGTC" + "AAAA" + "GACGT")
        self.assertEqual(no_hp, [])

    def test_pool_qc_summary(self) -> None:
        pool_qc = analyze_pool(["ACGTCTGACGTACGTCTGAC", "AAAAACGGGGGCGAATTC"])
        self.assertEqual(pool_qc.total_oligos, 2)
        self.assertEqual(pool_qc.passed_oligos, 1)
        self.assertEqual(pool_qc.max_homopolymer, 5)
        self.assertEqual(pool_qc.total_restriction_sites, 1)


class TestHelixFSCodec(unittest.TestCase):
    """Tests for homopolymer-free rotating-ternary DNA encoding & GF(2) XOR recovery."""

    def test_zero_homopolymers_invariant_across_payloads(self) -> None:
        payloads = [
            b"",
            b"Hello, HelixFS!",
            b"\x00" * 128,
            b"\xff" * 128,
            bytes(range(256)),
            ("A" * 160).encode("ascii"),
            "İstanbul DNA depolama testi: ğüşıöçĞÜŞİÖÇ!".encode("utf-8"),
        ]
        for raw in payloads:
            pool = encode_bytes(raw, redundancy=0.5, chunk_size=16)
            for oligo in pool.oligos:
                # Strictly max_run == 1 inside rotating-trit body AND <= 3 overall (actually 1!).
                body_max_run, _ = find_homopolymers(oligo.body_dna, max_allowed=1)
                self.assertEqual(body_max_run, 1, f"Homopolymer found in body: {oligo.body_dna}")
                self.assertLessEqual(oligo.qc.max_homopolymer, 3)
                self.assertEqual(oligo.qc.max_homopolymer, 1)
                self.assertEqual(len(oligo.qc.restriction_sites), 0)
            self.assertGreaterEqual(pool.pool_qc.mean_readiness_score, 95.0)

    def test_bit_exact_roundtrip_ascii_utf8_binary_empty(self) -> None:
        cases: list[bytes] = [
            b"",
            b"Rosalind Franklin Photo 51 - DNA X-ray diffraction.",
            "İstanbul'da sentetik DNA veri depolama: ğ, ü, ş, ı, ö, ç, Ğ, Ü, Ş, İ, Ö, Ç!".encode("utf-8"),
            bytes(range(256)) + b"\x00\x00\x00",
            json.dumps({"plasmid": "pHelixFS", "bp": 4286, "verified": True}).encode("utf-8"),
        ]
        for raw in cases:
            for compress in (True, False):
                pool = encode_bytes(raw, redundancy=0.5, chunk_size=16, compress=compress)
                res = decode_oligos(pool.oligos)
                self.assertTrue(res.success, f"Decode failed: {res.error}")
                self.assertTrue(res.crc32_verified)
                self.assertEqual(res.recovered_bytes, raw)

                # FASTA roundtrip
                fasta = pool.to_fasta()
                self.assertEqual(len(parse_fasta(fasta)), pool.total_oligos)
                res_fasta = decode_fasta(fasta)
                self.assertTrue(res_fasta.success)
                self.assertTrue(res_fasta.crc32_verified)
                self.assertEqual(res_fasta.recovered_bytes, raw)

    def test_xor_parity_erasure_recovery_multi_dropout(self) -> None:
        text = (
            "DNA storage enables ultra-dense archival preservation across millennia "
            "using fountain-style XOR parity droplets and homopolymer-free trits."
        )
        pool = encode_text(text, redundancy=0.6, chunk_size=12, compress=False)
        self.assertGreaterEqual(pool.num_data_oligos, 8)
        self.assertGreaterEqual(pool.num_parity_oligos, 5)

        # Drop 3 different data oligos simultaneously and verify exact GF(2) reconstruction.
        drop_ids = {0, 2, 5}
        surviving = [o for o in pool.oligos if o.oligo_id not in drop_ids]
        res = decode_oligos(surviving)
        self.assertTrue(res.success, f"Erasure recovery failed: {res.error}")
        self.assertTrue(res.crc32_verified)
        self.assertEqual(res.recovered_text, text)
        self.assertEqual(set(res.parity_recovered_ids), drop_ids)


class TestWetLabChannelSimulator(unittest.TestCase):
    """Tests for Arrhenius aging, PCR bias, Illumina & Nanopore sequencing simulator."""

    def test_arrhenius_half_life_monotonic_with_temperature(self) -> None:
        hl_m80 = arrhenius_half_life_years(-80.0, 150)
        hl_m20 = arrhenius_half_life_years(-20.0, 150)
        hl_4 = arrhenius_half_life_years(4.0, 150)
        hl_20 = arrhenius_half_life_years(20.0, 150)
        hl_37 = arrhenius_half_life_years(37.0, 150)
        self.assertGreater(hl_m80, hl_m20)
        self.assertGreater(hl_m20, hl_4)
        self.assertGreater(hl_4, hl_20)
        self.assertGreater(hl_20, hl_37)
        self.assertAlmostEqual(hl_20, 500.0, places=3)

    def test_moderate_aging_illumina_bit_exact_recovery(self) -> None:
        msg = (
            "Science and everyday life cannot and should not be separated. "
            "-- Rosalind Franklin (1952) | Türkçe doğrulama: ğüşıöç"
        )
        pool = encode_text(msg, redundancy=0.6, chunk_size=14)
        cfg = ChannelConfig(
            years=150.0,
            temperature_c=20.0,
            platform="illumina",
            coverage=10,
            seed=42,
        )
        report_a = simulate_channel(pool, cfg)
        report_b = simulate_channel(pool, cfg)

        # Deterministic reproducibility
        self.assertEqual(report_a.corrupted_bases, report_b.corrupted_bases)
        self.assertEqual(report_a.surviving_oligos, report_b.surviving_oligos)

        # Real mutations were injected and repaired via consensus, yielding 100% bit-exact payload
        self.assertGreater(report_a.corrupted_bases, 0)
        self.assertGreater(report_a.consensus_repaired_bases, 0)
        self.assertLessEqual(report_a.consensus_repaired_bases, report_a.corrupted_bases)
        self.assertTrue(report_a.crc32_verified)
        self.assertTrue(report_a.bit_exact_match)
        self.assertEqual(report_a.recovered_text, msg)

    def test_nanopore_indels_repaired_by_banded_msa(self) -> None:
        msg = "Oxford Nanopore R10.4.1 banded MSA indel consensus verification payload!"
        pool = encode_text(msg, redundancy=0.6, chunk_size=16)
        cfg = ChannelConfig(
            years=400.0,
            temperature_c=4.0,
            platform="nanopore",
            coverage=12,
            seed=101,
        )
        report = simulate_channel(pool, cfg)
        self.assertGreater(report.corrupted_bases, 20)
        self.assertTrue(report.crc32_verified, f"Nanopore recovery failed: {report.error}")
        self.assertTrue(report.bit_exact_match)
        self.assertEqual(report.recovered_text, msg)

    def test_aging_dropout_recovered_by_xor_parity(self) -> None:
        msg = (
            "HelixFS archival fountain recovery test: even when centuries of "
            "Arrhenius depurination break entire data strands inside the wet-lab tube, "
            "GF(2) XOR parity droplets reconstruct the missing oligos bit-for-bit!"
        )
        pool = encode_text(msg, redundancy=0.7, chunk_size=16, compress=False)
        cfg = ChannelConfig(
            years=200.0,
            temperature_c=20.0,
            platform="illumina",
            coverage=10,
            seed=42,
        )
        report = simulate_channel(pool, cfg)
        self.assertGreater(report.dropped_oligos, 0)
        self.assertGreater(report.parity_recovered_oligos, 0)
        self.assertTrue(report.crc32_verified, f"Parity recovery failed: {report.error}")
        self.assertTrue(report.bit_exact_match)
        self.assertEqual(report.recovered_text, msg)

    def test_catastrophic_decay_fails_cleanly(self) -> None:
        pool = encode_text("Warm extreme decay test message for HelixFS.", redundancy=0.4)
        cfg = ChannelConfig(
            years=1000.0,
            temperature_c=37.0,
            platform="illumina",
            coverage=10,
            seed=7,
        )
        report = simulate_channel(pool, cfg)
        self.assertEqual(report.surviving_oligos, 0)
        self.assertFalse(report.crc32_verified)
        self.assertFalse(report.bit_exact_match)


class TestWebAPIRouter(unittest.TestCase):
    """Tests for the decoupled REST API router (no live socket required)."""

    def test_health_and_presets(self) -> None:
        code, body = handle_api_request("GET", "/api/health")
        self.assertEqual(code, 200)
        self.assertEqual(body["status"], "ok")

        code, presets = handle_api_request("GET", "/api/presets")
        self.assertEqual(code, 200)
        self.assertGreaterEqual(len(presets["presets"]), 3)

    def test_encode_decode_qc_simulate_endpoints(self) -> None:
        # Encode
        code, enc = handle_api_request(
            "POST",
            "/api/encode",
            json.dumps({"text": "API roundtrip test: ğüşıöç", "redundancy": 0.5}).encode(),
        )
        self.assertEqual(code, 200)
        self.assertIn("fasta", enc)
        self.assertEqual(enc["pool"]["pool_qc"]["max_homopolymer"], 1)

        # Decode
        code, dec = handle_api_request(
            "POST",
            "/api/decode",
            json.dumps({"fasta": enc["fasta"]}).encode(),
        )
        self.assertEqual(code, 200)
        self.assertTrue(dec["result"]["crc32_verified"])
        self.assertEqual(dec["result"]["recovered_text"], "API roundtrip test: ğüşıöç")

        # QC single sequence with defects
        code, qc = handle_api_request(
            "POST",
            "/api/qc",
            json.dumps({"sequence": "ACGTAAAAAGAATTCACGTCGATTTTTATCGACGT"}).encode(),
        )
        self.assertEqual(code, 200)
        self.assertFalse(qc["qc"]["passed"])

        # Simulate
        code, sim = handle_api_request(
            "POST",
            "/api/simulate",
            json.dumps(
                {
                    "text": "API simulation test",
                    "redundancy": 0.6,
                    "years": 120,
                    "temperature_c": 20,
                    "platform": "illumina",
                    "coverage": 10,
                    "seed": 42,
                }
            ).encode(),
        )
        self.assertEqual(code, 200)
        self.assertTrue(sim["simulation"]["bit_exact_match"])

    def test_error_handling_400_and_404(self) -> None:
        code, _ = handle_api_request("POST", "/api/encode", b"{bad json")
        self.assertEqual(code, 400)

        code, _ = handle_api_request("POST", "/api/qc", json.dumps({}).encode())
        self.assertEqual(code, 400)

        code, _ = handle_api_request(
            "POST",
            "/api/simulate",
            json.dumps({"text": "x", "platform": "unknown_seq"}).encode(),
        )
        self.assertEqual(code, 400)

        code, _ = handle_api_request("GET", "/api/does-not-exist")
        self.assertEqual(code, 404)


class TestCLISubcommands(unittest.TestCase):
    """Tests for CLI subcommands and Python 3.14 argparse help formatting."""

    def _run_cli(self, argv: list[str]) -> tuple[int, str, str]:
        out_buf = io.StringIO()
        err_buf = io.StringIO()
        with contextlib.redirect_stdout(out_buf), contextlib.redirect_stderr(err_buf):
            try:
                rc = cli_main(argv)
            except SystemExit as exc:
                rc = int(exc.code) if isinstance(exc.code, int) else 0
        return rc, out_buf.getvalue(), err_buf.getvalue()

    def test_all_help_screens_python314_safe(self) -> None:
        for argv in (
            ["--help"],
            ["encode", "--help"],
            ["qc", "--help"],
            ["simulate", "--help"],
            ["decode", "--help"],
            ["serve", "--help"],
        ):
            rc, stdout, _ = self._run_cli(argv)
            self.assertEqual(rc, 0, f"Help failed for {argv}")
            self.assertTrue(len(stdout) > 20)

    def test_encode_qc_simulate_decode_cli_workflow(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            fasta_path = Path(tmpdir) / "pool.fasta"
            decoded_path = Path(tmpdir) / "recovered.txt"
            sample = "HelixFS CLI end-to-end test: DNA archive 2026!"

            rc, out, err = self._run_cli(
                ["encode", "--text", sample, "--redundancy", "0.5", "--output", str(fasta_path)]
            )
            self.assertEqual(rc, 0, err)
            self.assertTrue(fasta_path.is_file())
            self.assertIn("max homopolymer=1 nt", out)

            rc, out, err = self._run_cli(["qc", "--fasta", str(fasta_path), "--json"])
            self.assertEqual(rc, 0, err)
            qc_data = json.loads(out)
            self.assertEqual(qc_data["summary"]["max_homopolymer"], 1)

            rc, out, err = self._run_cli(
                [
                    "simulate",
                    "--fasta",
                    str(fasta_path),
                    "--years",
                    "100",
                    "--temp",
                    "20",
                    "--platform",
                    "illumina",
                    "--coverage",
                    "10",
                    "--seed",
                    "42",
                    "--json",
                ]
            )
            self.assertEqual(rc, 0, err)
            sim_data = json.loads(out)
            self.assertTrue(sim_data["simulation"]["bit_exact_match"])

            rc, out, err = self._run_cli(
                ["decode", "--fasta", str(fasta_path), "--output", str(decoded_path)]
            )
            self.assertEqual(rc, 0, err)
            self.assertEqual(decoded_path.read_text(encoding="utf-8"), sample)


if __name__ == "__main__":
    unittest.main()
