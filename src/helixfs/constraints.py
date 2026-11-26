"""Wet-lab DNA oligonucleotide Quality Control (QC) & synthesis constraint analyzer.

Evaluates DNA strands against real-world oligonucleotide synthesis and sequencing
constraints:
- Homopolymer run length (flags runs > 3 nt)
- GC content balance (ideal 40% - 60%)
- Unwanted restriction enzyme recognition sites (EcoRI, BamHI, HindIII, BsaI, NotI)
- Secondary-structure self-complementary hairpin stems (>= 6 bp stem, 3-12 nt loop)
- Composite 0-100 Synthesis Readiness Score
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

COMPLEMENT: dict[str, str] = {
    "A": "T",
    "T": "A",
    "G": "C",
    "C": "G",
}

VALID_BASES: frozenset[str] = frozenset("ACGT")

RESTRICTION_ENZYMES: dict[str, tuple[str, ...]] = {
    "EcoRI": ("GAATTC",),
    "BamHI": ("GGATCC",),
    "HindIII": ("AAGCTT",),
    "BsaI": ("GGTCTC", "GAGACC"),
    "NotI": ("GCGGCCGC",),
}

DEFAULT_MAX_HOMOPOLYMER: int = 3
IDEAL_GC_MIN: float = 40.0
IDEAL_GC_MAX: float = 60.0
MIN_HAIRPIN_STEM: int = 6
MIN_HAIRPIN_LOOP: int = 3
MAX_HAIRPIN_LOOP: int = 12


@dataclass(frozen=True)
class HomopolymerRun:
    """A contiguous homopolymer stretch exceeding the allowed threshold."""

    base: str
    start: int
    length: int

    def to_dict(self) -> dict[str, object]:
        return {
            "base": self.base,
            "start": self.start,
            "end": self.start + self.length,
            "length": self.length,
        }


@dataclass(frozen=True)
class RestrictionSiteMatch:
    """An unwanted restriction enzyme recognition motif found inside an oligo."""

    enzyme: str
    motif: str
    start: int
    end: int

    def to_dict(self) -> dict[str, object]:
        return {
            "enzyme": self.enzyme,
            "motif": self.motif,
            "start": self.start,
            "end": self.end,
        }


@dataclass(frozen=True)
class HairpinMatch:
    """A self-complementary inverted repeat capable of forming a hairpin stem-loop."""

    stem5_start: int
    stem3_start: int
    stem_length: int
    loop_length: int
    stem5: str
    loop: str
    stem3: str

    def to_dict(self) -> dict[str, object]:
        return {
            "stem5_start": self.stem5_start,
            "stem3_start": self.stem3_start,
            "stem_length": self.stem_length,
            "loop_length": self.loop_length,
            "stem5": self.stem5,
            "loop": self.loop,
            "stem3": self.stem3,
        }


@dataclass(frozen=True)
class OligoQCReport:
    """Complete wet-lab synthesis QC report for a single DNA oligonucleotide."""

    sequence_length: int
    gc_content: float
    gc_ok: bool
    max_homopolymer: int
    homopolymer_ok: bool
    homopolymer_violations: list[HomopolymerRun]
    restriction_sites: list[RestrictionSiteMatch]
    restriction_ok: bool
    hairpins: list[HairpinMatch]
    hairpin_ok: bool
    invalid_bases: int
    readiness_score: float
    passed: bool
    issues: list[str]

    def to_dict(self) -> dict[str, object]:
        return {
            "sequence_length": self.sequence_length,
            "gc_content": self.gc_content,
            "gc_ok": self.gc_ok,
            "max_homopolymer": self.max_homopolymer,
            "homopolymer_ok": self.homopolymer_ok,
            "homopolymer_violations": [h.to_dict() for h in self.homopolymer_violations],
            "restriction_sites": [r.to_dict() for r in self.restriction_sites],
            "restriction_ok": self.restriction_ok,
            "hairpins": [hp.to_dict() for hp in self.hairpins],
            "hairpin_ok": self.hairpin_ok,
            "invalid_bases": self.invalid_bases,
            "readiness_score": self.readiness_score,
            "passed": self.passed,
            "issues": list(self.issues),
        }


@dataclass(frozen=True)
class PoolQCReport:
    """Aggregated QC metrics across a pool of synthesized DNA oligonucleotides."""

    total_oligos: int
    passed_oligos: int
    pass_rate: float
    mean_gc: float
    min_gc: float
    max_gc: float
    max_homopolymer: int
    total_restriction_sites: int
    total_hairpins: int
    mean_readiness_score: float
    min_readiness_score: float
    oligo_reports: list[OligoQCReport]

    def to_dict(self, include_per_oligo: bool = False) -> dict[str, object]:
        result: dict[str, object] = {
            "total_oligos": self.total_oligos,
            "passed_oligos": self.passed_oligos,
            "pass_rate": self.pass_rate,
            "mean_gc": self.mean_gc,
            "min_gc": self.min_gc,
            "max_gc": self.max_gc,
            "max_homopolymer": self.max_homopolymer,
            "total_restriction_sites": self.total_restriction_sites,
            "total_hairpins": self.total_hairpins,
            "mean_readiness_score": self.mean_readiness_score,
            "min_readiness_score": self.min_readiness_score,
        }
        if include_per_oligo:
            result["oligo_reports"] = [r.to_dict() for r in self.oligo_reports]
        return result


def normalize_sequence(seq: str) -> str:
    """Strip whitespace and convert a DNA sequence to uppercase."""
    return "".join(seq.split()).upper()


def reverse_complement(seq: str) -> str:
    """Return the 5'->3' reverse complement of a DNA string."""
    clean = normalize_sequence(seq)
    return "".join(COMPLEMENT.get(base, "N") for base in reversed(clean))


def find_homopolymers(
    seq: str,
    max_allowed: int = DEFAULT_MAX_HOMOPOLYMER,
) -> tuple[int, list[HomopolymerRun]]:
    """Measure maximum homopolymer run length and list all runs > `max_allowed`."""
    clean = normalize_sequence(seq)
    if not clean:
        return 0, []

    max_run = 1
    violations: list[HomopolymerRun] = []
    run_start = 0
    run_base = clean[0]
    run_len = 1

    for idx in range(1, len(clean)):
        base = clean[idx]
        if base == run_base:
            run_len += 1
        else:
            if run_len > max_run:
                max_run = run_len
            if run_len > max_allowed:
                violations.append(HomopolymerRun(base=run_base, start=run_start, length=run_len))
            run_start = idx
            run_base = base
            run_len = 1

    if run_len > max_run:
        max_run = run_len
    if run_len > max_allowed:
        violations.append(HomopolymerRun(base=run_base, start=run_start, length=run_len))

    return max_run, violations


def find_restriction_sites(
    seq: str,
    enzymes: dict[str, tuple[str, ...]] | None = None,
) -> list[RestrictionSiteMatch]:
    """Scan a DNA sequence for unwanted restriction enzyme recognition sites."""
    clean = normalize_sequence(seq)
    enzyme_map = RESTRICTION_ENZYMES if enzymes is None else enzymes
    matches: list[RestrictionSiteMatch] = []

    for enzyme, motifs in enzyme_map.items():
        for motif in motifs:
            start = 0
            motif_len = len(motif)
            while True:
                pos = clean.find(motif, start)
                if pos == -1:
                    break
                matches.append(
                    RestrictionSiteMatch(
                        enzyme=enzyme,
                        motif=motif,
                        start=pos,
                        end=pos + motif_len,
                    )
                )
                start = pos + 1

    matches.sort(key=lambda m: (m.start, m.enzyme))
    return matches


def find_hairpins(
    seq: str,
    min_stem: int = MIN_HAIRPIN_STEM,
    min_loop: int = MIN_HAIRPIN_LOOP,
    max_loop: int = MAX_HAIRPIN_LOOP,
) -> list[HairpinMatch]:
    """Detect maximal self-complementary hairpin stems (>= `min_stem` bp, loop 3-12 nt).

    Scans every canonical loop window `seq[loop_start : loop_end]` and extends
    antiparallel Watson-Crick base pairs symmetrically outward to report unique,
    maximal stem-loop structures without redundant nested sub-stems.
    """
    clean = normalize_sequence(seq)
    n = len(clean)
    if n < 2 * min_stem + min_loop:
        return []

    matches: list[HairpinMatch] = []

    for loop_len in range(min_loop, max_loop + 1):
        max_loop_start = n - min_stem - loop_len
        for loop_start in range(min_stem, max_loop_start + 1):
            loop_end = loop_start + loop_len

            # Skip non-minimal loops whose inner edge bases already pair
            # when tightening the loop by 2 nt still leaves >= min_loop bases.
            if (
                loop_len >= min_loop + 2
                and COMPLEMENT.get(clean[loop_start]) == clean[loop_end - 1]
            ):
                continue

            stem_len = 0
            left = loop_start - 1
            right = loop_end
            while left >= 0 and right < n:
                if COMPLEMENT.get(clean[left]) == clean[right]:
                    stem_len += 1
                    left -= 1
                    right += 1
                else:
                    break

            if stem_len >= min_stem:
                stem5_start = loop_start - stem_len
                matches.append(
                    HairpinMatch(
                        stem5_start=stem5_start,
                        stem3_start=loop_end,
                        stem_length=stem_len,
                        loop_length=loop_len,
                        stem5=clean[stem5_start:loop_start],
                        loop=clean[loop_start:loop_end],
                        stem3=clean[loop_end : loop_end + stem_len],
                    )
                )

    matches.sort(key=lambda h: (h.stem5_start, -h.stem_length, h.loop_length))
    return matches


def analyze_oligo(
    seq: str,
    max_homopolymer_allowed: int = DEFAULT_MAX_HOMOPOLYMER,
    gc_min: float = IDEAL_GC_MIN,
    gc_max: float = IDEAL_GC_MAX,
    min_hairpin_stem: int = MIN_HAIRPIN_STEM,
) -> OligoQCReport:
    """Evaluate a DNA oligonucleotide against wet-lab synthesis QC constraints."""
    clean = normalize_sequence(seq)
    n = len(clean)
    if n == 0:
        return OligoQCReport(
            sequence_length=0,
            gc_content=0.0,
            gc_ok=False,
            max_homopolymer=0,
            homopolymer_ok=False,
            homopolymer_violations=[],
            restriction_sites=[],
            restriction_ok=True,
            hairpins=[],
            hairpin_ok=True,
            invalid_bases=0,
            readiness_score=0.0,
            passed=False,
            issues=["Empty sequence"],
        )

    invalid_bases = sum(1 for base in clean if base not in VALID_BASES)
    gc_count = clean.count("G") + clean.count("C")
    gc_content = round((gc_count / n) * 100.0, 2)
    gc_ok = gc_min <= gc_content <= gc_max

    max_run, hp_violations = find_homopolymers(clean, max_allowed=max_homopolymer_allowed)
    homopolymer_ok = max_run <= max_homopolymer_allowed

    restriction_sites = find_restriction_sites(clean)
    restriction_ok = len(restriction_sites) == 0

    hairpins = find_hairpins(clean, min_stem=min_hairpin_stem)
    hairpin_ok = len(hairpins) == 0

    score = 100.0
    issues: list[str] = []

    if invalid_bases > 0:
        score -= min(40.0, 20.0 + invalid_bases * 5.0)
        issues.append(f"Contains {invalid_bases} non-ACGT base(s)")

    if not homopolymer_ok:
        extra_runs = max(0, len(hp_violations) - 1)
        penalty = min(40.0, 15.0 + (max_run - max_homopolymer_allowed - 1) * 8.0 + extra_runs * 3.0)
        score -= penalty
        issues.append(
            f"Homopolymer run of {max_run} nt exceeds limit ({max_homopolymer_allowed} nt)"
        )

    if not gc_ok:
        deviation = (gc_min - gc_content) if gc_content < gc_min else (gc_content - gc_max)
        penalty = min(30.0, deviation * 1.5)
        score -= penalty
        issues.append(f"GC content {gc_content:.1f}% outside ideal {gc_min:.0f}-{gc_max:.0f}% range")

    if not restriction_ok:
        penalty = min(35.0, len(restriction_sites) * 15.0)
        score -= penalty
        names = ", ".join(sorted({m.enzyme for m in restriction_sites}))
        issues.append(f"Restriction site(s) detected: {names}")

    if not hairpin_ok:
        hp_penalty = sum(12.0 + max(0, hp.stem_length - min_hairpin_stem) * 2.0 for hp in hairpins)
        score -= min(35.0, hp_penalty)
        max_stem = max(hp.stem_length for hp in hairpins)
        issues.append(f"{len(hairpins)} hairpin stem(s) detected (max {max_stem} bp)")

    readiness_score = round(max(0.0, min(100.0, score)), 1)
    passed = invalid_bases == 0 and homopolymer_ok and gc_ok and restriction_ok and hairpin_ok

    return OligoQCReport(
        sequence_length=n,
        gc_content=gc_content,
        gc_ok=gc_ok,
        max_homopolymer=max_run,
        homopolymer_ok=homopolymer_ok,
        homopolymer_violations=hp_violations,
        restriction_sites=restriction_sites,
        restriction_ok=restriction_ok,
        hairpins=hairpins,
        hairpin_ok=hairpin_ok,
        invalid_bases=invalid_bases,
        readiness_score=readiness_score,
        passed=passed,
        issues=issues,
    )


def analyze_pool(sequences: Sequence[str]) -> PoolQCReport:
    """Run wet-lab QC across an entire pool of DNA oligos and summarize metrics."""
    reports = [analyze_oligo(seq) for seq in sequences]
    total = len(reports)
    if total == 0:
        return PoolQCReport(
            total_oligos=0,
            passed_oligos=0,
            pass_rate=0.0,
            mean_gc=0.0,
            min_gc=0.0,
            max_gc=0.0,
            max_homopolymer=0,
            total_restriction_sites=0,
            total_hairpins=0,
            mean_readiness_score=0.0,
            min_readiness_score=0.0,
            oligo_reports=[],
        )

    passed = sum(1 for r in reports if r.passed)
    gcs = [r.gc_content for r in reports]
    scores = [r.readiness_score for r in reports]

    return PoolQCReport(
        total_oligos=total,
        passed_oligos=passed,
        pass_rate=round((passed / total) * 100.0, 2),
        mean_gc=round(sum(gcs) / total, 2),
        min_gc=round(min(gcs), 2),
        max_gc=round(max(gcs), 2),
        max_homopolymer=max(r.max_homopolymer for r in reports),
        total_restriction_sites=sum(len(r.restriction_sites) for r in reports),
        total_hairpins=sum(len(r.hairpins) for r in reports),
        mean_readiness_score=round(sum(scores) / total, 2),
        min_readiness_score=round(min(scores), 2),
        oligo_reports=reports,
    )
