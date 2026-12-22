"""Module contains a GATK interface for variant calling and preprocessing."""

from __future__ import annotations

import json
import logging
import re
import subprocess
import warnings
from dataclasses import dataclass
from pathlib import Path
from subprocess import CompletedProcess
from typing import TYPE_CHECKING, Callable, Mapping, Sequence

if TYPE_CHECKING:
    import pandas as pd

from mmalignments.models.aligners.samtools import Samtools
from mmalignments.models.artifacts import ArtifactSet
from mmalignments.models.callers.candidates import (
    Allele,
    Metrics,
    allele_filter,
    candidate_resource,
    reconcile,
)
from mmalignments.models.elements import (
    Element,
    FileSource,
    MappedElement,
    Source,
    VcfElement,
    element,
)
from mmalignments.models.genome import (
    EnsemblGenome as Genome,  # type: ignore[import]
)
from mmalignments.models.overlay import (
    CfgType,
    ElementTag,
    FileSpec,
    OutSpec,
    OutType,
    Par,
    ParType,
    SpecValues,
    TagType,
    pick_spec,
)
from mmalignments.models.parameters import ParamSet
from mmalignments.models.specs import CallSpec, Runnable
from mmalignments.models.tags import (
    Method,
    Omics,
    Stage,
    State,
)
from mmalignments.services.dependencies import stable_hash
from mmalignments.services.io import read_frame, read_vcf, write_frame

from ..externals import External, SubroutineIn, subroutine

logger = logging.getLogger(__name__)


_INFO_NAMES = {
    "ECNT": "events_in_region",
    "ECNTH": "events_in_haplotype",
    "GERMQ": "germline_quality",
    "POPAF": "population_af_annotation",
    "MFRL": "median_fragment_length",
    "AS_SB_TABLE": "allele_strand_counts",
}
_VECTORS = {
    "MBQ": "median_base_quality",
    "MMQ": "median_mapping_quality",
    "MFRL": "median_fragment_length",
    "F1R2": "f1r2",
    "F2R1": "f2r1",
}
_STRANDS = ("ref_forward", "ref_reverse", "alt_forward", "alt_reverse")
_EXPANDED = (
    *_INFO_NAMES.values(),
    *_STRANDS,
    *(f"{side}_{label}" for label in _VECTORS.values() for side in ("ref", "alt")),
    "read_vaf_percent",
    "fragment_vaf_percent",
    "mutect_af_percent",
    "alt_read_observed",
    "alt_fragment_observed",
    "allele_pass",
)


def _expand_evidence(data: Metrics, index: int, count: int) -> Metrics:
    """Resolve ALT-specific vectors without indexing a split record twice."""
    original = str(data.get("ORIGINAL_RECORD") or "").split("|")

    def select(parts: list[str]) -> str | None:
        if len(parts) == count:
            value = parts[index - 1]
        elif (
            count == 1
            and len(original) == 5
            and original[-1].isdigit()
            and len(original[3].split(",")) == len(parts)
            and 1 <= int(original[-1]) <= len(parts)
        ):
            value = parts[int(original[-1]) - 1]
        else:
            return None
        return value if value not in {"", "."} else None

    result: Metrics = {}
    for key, label in _INFO_NAMES.items():
        value = data.get(key)
        result[label] = (
            select(str(value).split(","))
            if value is not None and key in {"ECNTH", "POPAF", "GERMQ"}
            else value
        )
    for key, label in _VECTORS.items():
        parts = str(data.get(key) or ".").split(",")
        result["ref_" + label] = parts[0] if parts[0] != "." else None
        result["alt_" + label] = select(parts[1:])
    groups = str(data.get("AS_SB_TABLE") or "").split("|")
    pair = select(groups[1:])
    # Prefer per-allele strand counts when a site has multiple alternatives.
    sb = str(data.get("SB") or "").split(",")
    if pair and (count > 1 or len(original) == 5 or len(sb) != 4):
        sb = (groups[0] + "," + pair).split(",")
    elif count > 1 or (len(original) == 5 and "," in original[3]):
        sb = []
    if len(sb) == 4 and all(x.isdecimal() for x in sb):
        result.update(dict(zip(_STRANDS, map(int, sb))))
    return result


def _number(row: Mapping[str, object], key: str) -> float | None:
    """Treat unavailable evidence separately from measured zeros."""
    from math import isfinite

    try:
        value = float(str(row.get(key)))
    except ValueError:
        return None
    return value if isfinite(value) else None


def _quality(row: Mapping[str, object], fold: float, delta: float) -> Metrics:
    """Flag conflicting measurements without removing the original values."""
    reads, fragments, depth, total, rv, fv, af = (
        _number(row, k)
        for k in (
            "alt_count",
            "alt_fragment_count",
            "depth",
            "fragment_depth",
            "read_vaf_percent",
            "vaf_percent",
            "af_percent",
        )
    )

    def difference(x: float | None) -> float | None:
        return abs(x - fv) if x is not None and fv is not None else None

    def conflict(x: float | None) -> bool:
        if x is None or fv is None:
            return False
        return abs(x - fv) >= delta and max(x, fv) >= fold * min(x, fv)

    warnings = []
    if conflict(rv):
        warnings.append("Read and fragment frequencies disagree")
    if conflict(af):
        warnings.append("Model and fragment frequencies disagree")
    if reads is not None and fragments is not None and bool(reads) != bool(fragments):
        warnings.append("Only one counting method detects the variant")
    discordant = bool(warnings)
    discrepancy = ". ".join(warnings) or None
    excess = fragments > reads if fragments is not None and reads is not None else None
    excess_depth = total > depth if total is not None and depth is not None else None
    if excess:
        warnings.append("More alternative fragments than alternative reads")
    if excess_depth:
        warnings.append("Fragment depth exceeds read depth")
    forward, reverse = (_number(row, k) for k in ("alt_forward", "alt_reverse"))
    one_way = (
        min(forward, reverse) == 0 and max(forward, reverse) > 0
        if forward is not None and reverse is not None
        else None
    )
    if one_way:
        warnings.append("All supporting reads are in one direction")
    ref, alt = str(row["ref"]), str(row["alt"])
    change = len(alt) - len(ref)
    kind = (
        ("SNV" if len(ref) == 1 else "MNV")
        if not change
        else (
            ("insertion" if change > 0 else "deletion")
            if min(len(ref), len(alt)) == 1
            else "complex"
        )
    )
    state = row.get("measurement_state")
    if fragments and (forward is None or reverse is None):
        warnings.append("Direction of supporting reads is unavailable")
    if state in ("unevaluated", "insufficient_depth") or fv is None:
        warnings.append("No usable fragment frequency")
    return {
        "variant_class": kind,
        "ref_length": len(ref),
        "alt_length": len(alt),
        "length_change": change,
        "alt_fragment_read_ratio": fragments / reads
        if reads and fragments is not None
        else None,
        "fragment_read_depth_ratio": total / depth
        if depth and total is not None
        else None,
        "vaf_difference_pp": difference(rv),
        "af_difference_pp": difference(af),
        "alt_fragments_exceed_reads": excess,
        "fragment_depth_exceeds_reads": excess_depth,
        "frequency_discordant": discordant,
        "frequency_discordance_reason": discrepancy,
        "one_direction_only": one_way,
        "qc_warnings": ". ".join(warnings),
    }


def _assessment(
    row: Mapping[str, object], min_depth: int, min_alt: int, min_percent: float
) -> Metrics:
    """Apply conservative review rules to one sample and allele."""

    def yes(key: str) -> bool:
        return str(row.get(key)).lower() == "true"

    reads, fragments, depth, fv, af, rv, forward, reverse = (
        _number(row, k)
        for k in (
            "alt_count",
            "alt_fragment_count",
            "fragment_depth",
            "vaf_percent",
            "af_percent",
            "read_vaf_percent",
            "alt_forward",
            "alt_reverse",
        )
    )

    def decision(status: str, quant: str, reason: str) -> Metrics:
        return {
            "evidence_status": status,
            "quantification_status": quant,
            "confident": status == "strong_support",
            "reason": reason,
        }

    if row.get("measurement_state") == "insufficient_depth" or (
        depth is not None and depth < min_depth
    ):
        return decision(
            "limited_support",
            "low_depth",
            "Fragment depth is below the reporting threshold. Frequency is uncertain.",
        )
    if fv is None or fragments is None or not depth:
        return decision(
            "unevaluated",
            "unavailable",
            "No usable fragment measurement. Presence cannot be assessed.",
        )
    if yes("frequency_discordant") or yes("one_direction_only"):
        return decision(
            "conflicting_support",
            "discordant" if yes("frequency_discordant") else "potential_artifact",
            str(row["qc_warnings"]) + ". Do not rely on this frequency.",
        )
    if fragments == 0 and reads is None:
        return decision(
            "limited_support",
            "review",
            "No supporting fragments. Read counts are unavailable.",
        )
    if fragments == 0:
        return decision(
            "no_alt_support",
            "observed_zero",
            f"No supporting fragments among {depth:,.0f} assessed. A lower frequency remains possible.",
        )
    if af is None or rv is None or reads is None or forward is None or reverse is None:
        return decision(
            "limited_support",
            "unavailable",
            "Some read, direction or frequency evidence is missing.",
        )
    if (
        min(forward, reverse) == 0
        or af <= 0
        or rv <= 0
        or yes("alt_fragments_exceed_reads")
        or yes("fragment_depth_exceeds_reads")
    ):
        return decision(
            "limited_support",
            "potential_artifact",
            "Read and fragment assignments need review before reporting a frequency.",
        )
    if row["variant_class"] != "SNV":
        return decision(
            "limited_support",
            "review",
            "Confirm the sequence change across the affected region before relying on this measurement.",
        )
    if fragments < min_alt or fv < min_percent or min(forward, reverse) < 2:
        return decision(
            "limited_support",
            "review",
            "Low frequency or limited supporting evidence. Confirm independently before interpreting.",
        )
    filters = str(row.get("force_filter"))
    allele = str(row.get("AS_FilterStatus"))
    if (
        (filters == "PASS" and allele == "clustered_events")
        or filters not in {"PASS", "clustered_events"}
        or allele
        not in {
            "PASS",
            "SITE",
            ".",
            "clustered_events",
        }
    ):
        return decision(
            "limited_support",
            "review",
            "The caller flagged possible interference or uncertain support. Review before reporting.",
        )
    clustered = "clustered_events" in {filters, allele}
    if clustered and (
        not yes("discovery_emitted")
        or str(row.get("discovery_AS_FilterStatus"))
        not in {"PASS", "SITE", ".", "clustered_events"}
        or _number(row, "discovery_vaf_percent") is None
        or abs(float(str(row["discovery_vaf_percent"])) - fv) > max(1.0, 0.2 * fv)
        or str(row.get("discovery_filter")) not in {"PASS", "clustered_events"}
    ):
        return decision(
            "limited_support",
            "review",
            "Nearby changes complicate interpretation. Consistent initial evidence is missing.",
        )
    reason = (
        f"{fragments:,.0f} of {depth:,.0f} fragments support this change. "
        "Reads support it in both directions and frequency estimates are consistent."
    )
    if clustered:
        reason += (
            " Nearby changes were flagged, but both analyses of the same data agree."
        )
    else:
        reason += " The call passed filtering."
    return decision("strong_support", "consistent", reason)


@dataclass(frozen=True)
class SupportLimits:
    """Minimum support required for a reporting tier.

    Parameters
    ----------
    depth, fragments, strand : int
        Total and alternative fragments and ALT reads per direction.
    base_quality, mapping_quality, end_distance, lod : int
        Median ALT qualities, read-end distance and tumor log odds.
    """

    depth: int
    fragments: int
    strand: int
    base_quality: int
    mapping_quality: int
    end_distance: int
    lod: int


@dataclass(frozen=True)
class AssessmentRules:
    """Provisional review criteria shared by scoring and documentation.

    Parameters
    ----------
    snv, low, indel : SupportLimits
        Minimum evidence for each tier.
    low_percent, standard_percent : float
        Lower boundaries in percent.
    max_indel : int
        Maximum simple insertion or deletion length.
    strand_gap : float
        Maximum difference between forward fractions for REF and ALT.
    """

    snv: SupportLimits = SupportLimits(100, 20, 2, 20, 30, 5, 10)
    low: SupportLimits = SupportLimits(1000, 50, 5, 20, 40, 10, 20)
    indel: SupportLimits = SupportLimits(200, 30, 5, 20, 40, 10, 20)
    low_percent: float = 1.0
    standard_percent: float = 5.0
    max_indel: int = 3
    strand_gap: float = 0.30

    def __post_init__(self) -> None:
        """Reject invalid support thresholds."""
        if not (
            0 < self.low_percent < self.standard_percent <= 100
            and 0 <= self.strand_gap <= 1
            and self.max_indel > 0
        ):
            raise ValueError("Invalid assessment thresholds")
        if any(
            min(vars(tier).values()) <= 0 for tier in (self.snv, self.low, self.indel)
        ):
            raise ValueError("Support thresholds must be positive")


_SUPPORT_LABELS = {
    "strong_support": "Strong sequencing support",
    "strong_low_frequency": "Strong low-frequency support",
    "limited_support": "Needs confirmation",
    "conflicting_support": "Conflicting evidence",
    "no_alt_support": "No supporting fragments",
    "no_alt_reads": "No supporting reads",
    "unevaluated": "Unable to assess",
}
_FREQUENCY_LABELS = {
    "consistent": "Consistent frequency estimates",
    "moderate": "Approximate frequency",
    "severe": "frequency estimates uncertain",
    "presence_discordance": "frequency estimates uncertain",
    "observed_zero": "No observed alternative support",
    "low_depth": "Insufficient depth",
    "unavailable": "Unable to quantify",
    "artifact": "frequency estimates uncertain",
}


def _agreement(value: float | None, fragment: float | None) -> str:
    """Compare two percentages without dividing by zero."""
    if value is None or fragment is None:
        return "unavailable"
    gap = abs(value - fragment)
    high, low = max(value, fragment), min(value, fragment)
    if gap >= 20 or (gap >= 1 and high >= 3 * low):
        return "severe"
    if gap >= 5 or (gap >= 0.5 and gap >= 0.30 * high):
        return "moderate"
    return "consistent"


def _repeat_flags(
    paths: Sequence[Path], wanted: set[Allele]
) -> dict[tuple[str, Allele], str]:
    """Read only Mutect2 repeat annotations for candidate short indels."""
    import gzip

    result: dict[tuple[str, Allele], str] = {}
    if not wanted:
        return result
    for path in paths:
        opener = gzip.open if path.suffix in {".gz", ".bgz", ".bgzf"} else open
        with opener(path, "rt") as handle:
            declared = False
            sample = None
            for line in handle:
                if line.startswith("##INFO=<ID=STR,"):
                    declared = True
                if line.startswith("#CHROM"):
                    columns = line.rstrip().split("\t")
                    if len(columns) != 10:
                        raise ValueError(f"Expected single sample in {path}")
                    sample = columns[9]
                if line.startswith("#") or not line.strip():
                    continue
                chrom, pos, _, ref, alts, _, _, info = line.split("\t", 8)[:8]
                for alt in alts.split(","):
                    key = (chrom, int(pos), ref, alt)
                    if key not in wanted:
                        continue
                    if not sample:
                        raise ValueError(f"Missing sample in {path}")
                    tags = set(info.split(";"))
                    repeat = "STR" in tags or any(
                        x.startswith(("RU=", "RPA="))
                        and x.split("=", 1)[1] not in {"", "."}
                        for x in tags
                    )
                    result[sample, key] = (
                        "repeat" if repeat else "unflagged" if declared else "unknown"
                    )
    return result


def _review_measurement(
    row: Mapping[str, object], rules: AssessmentRules, repeat: str
) -> Metrics:
    """Assess one observation without consulting other samples."""

    def number(key: str) -> float | None:
        return _number(row, key)

    reads, fragments, depth = (
        number(k) for k in ("alt_count", "alt_fragment_count", "fragment_depth")
    )
    rv, fv, af = (number(k) for k in ("read_vaf_percent", "vaf_percent", "af_percent"))
    rf, rr, fwd, rev = (number(k) for k in _STRANDS)

    def fraction(a: float | None, b: float | None) -> float | None:
        return a / (a + b) if a is not None and b is not None and a + b else None

    ref_share, alt_share = fraction(rf, rr), fraction(fwd, rev)
    gap = (
        abs(ref_share - alt_share)
        if ref_share is not None and alt_share is not None
        else None
    )
    read_grade, model_grade = _agreement(rv, fv), _agreement(af, fv)
    grades = {read_grade, model_grade}
    grade = next(
        x for x in ("severe", "unavailable", "moderate", "consistent") if x in grades
    )

    snv = row.get("variant_class") == "SNV"
    low = snv and fv is not None and fv < rules.standard_percent
    limits = rules.low if low else rules.snv if snv else rules.indel
    floor = rules.low_percent if low else rules.standard_percent

    def finish(status: str, reason: str, quant: str = grade) -> Metrics:
        confident = status in {"strong_support", "strong_low_frequency"}
        if quant in {"moderate", "severe"}:
            reason += (
                " The frequency is approximate."
                if quant == "moderate"
                else " The estimates disagree substantially. The precise frequency is uncertain."
            )
        label = _SUPPORT_LABELS[status]
        # Annotate positive measurements even when an earlier QC check took priority.
        if not confident and reads and fragments and fv is not None:
            min_frequency = (
                rules.low_percent if row.get("variant_class") == "MNV" else floor
            )
            if (
                fv < min_frequency
                or (depth is not None and depth < limits.depth)
                or min(reads, fragments) < limits.fragments
                or (
                    fwd is not None
                    and rev is not None
                    and min(fwd, rev) < limits.strand
                )
            ):
                label += " (support below threshold)"
        return {
            "assessment": label,
            "evidence_status": status,
            "confident": confident,
            "reason": reason,
            "frequency_assessment": _FREQUENCY_LABELS[quant],
            "quantification_status": quant,
            "frequency_reliable": confident and quant == "consistent",
            "read_fragment_agreement": read_grade,
            "model_fragment_agreement": model_grade,
            "ref_forward_fraction": ref_share,
            "alt_forward_fraction": alt_share,
            "strand_gap_pp": 100 * gap if gap is not None else None,
            "repeat_annotation": repeat,
        }

    if reads == 0:
        if fragments:
            return finish(
                "no_alt_reads",
                "No alternative reads. Fragment assignments alone cannot establish presence.",
                "presence_discordance",
            )
        if fragments is None or not depth:
            return finish(
                "no_alt_reads",
                "No alternative reads. Fragment depth could not be evaluated.",
                "unavailable",
            )
        if depth < rules.snv.depth:
            return finish(
                "no_alt_support",
                "No alternative reads or fragments. Coverage is limited.",
                "low_depth",
            )
        return finish(
            "no_alt_support",
            f"No alternative reads or fragments among {depth:,.0f} fragments assessed. Lower frequencies remain possible.",
            "observed_zero",
        )
    if reads is None or fragments is None or not depth:
        return finish(
            "unevaluated", "Read or fragment evidence is missing.", "unavailable"
        )
    if fragments == 0:
        return finish(
            "conflicting_support",
            "Only the read count supports this change. No alternative fragments were assigned.",
            "presence_discordance",
        )
    if fv is None or depth < rules.snv.depth:
        return finish(
            "limited_support", "Insufficient usable fragment coverage.", "low_depth"
        )
    if fwd is None or rev is None:
        return finish(
            "limited_support",
            "The direction of supporting reads is unavailable.",
            "unavailable",
        )
    if (
        gap is not None
        and gap > rules.strand_gap
        and rf is not None
        and rr is not None
        and rf + rr >= 20
    ):
        return finish(
            "conflicting_support",
            f"Forward reads account for {alt_share:.0%} of variant support and {ref_share:.0%} of reference support. This imbalance needs review.",
            "artifact",
        )
    if min(fwd, rev) == 0:
        return finish(
            "limited_support",
            "Support is confined to one direction or absent from the strand counts. Amplicon geometry may contribute.",
            "artifact",
        )
    if rv is None or af is None:
        return finish(
            "limited_support", "A frequency estimate is missing.", "unavailable"
        )
    if min(rv, fv, af) <= 0 or (fragments > reads and grade == "severe"):
        return finish(
            "conflicting_support",
            "The read, fragment or model assignments need review.",
            "artifact",
        )

    if not snv:
        ref, alt = str(row["ref"]), str(row["alt"])
        if not (
            min(len(ref), len(alt)) == 1
            and 1 <= abs(len(ref) - len(alt)) <= rules.max_indel
            and ref[0] == alt[0]
            and set(ref + alt) <= set("ACGT")
        ):
            return finish(
                "limited_support",
                "A complex or longer change requires separate confirmation.",
                "artifact",
            )
    if depth < limits.depth:
        return finish(
            "limited_support",
            f"Fewer than {limits.depth:,} fragments were assessed for this type of change.",
            "low_depth",
        )
    if (
        fv < floor
        or min(reads, fragments) < limits.fragments
        or min(fwd, rev) < limits.strand
    ):
        return finish(
            "limited_support",
            "Frequency or support in reads, fragments or individual directions is below the review threshold.",
        )
    if not snv and repeat != "unflagged":
        return finish(
            "limited_support",
            "A repeat was flagged or repeat information is unavailable.",
            "artifact",
        )
    checks = (
        ("alt_median_base_quality", limits.base_quality, "base quality"),
        ("alt_median_mapping_quality", limits.mapping_quality, "alignment quality"),
        ("MPOS", limits.end_distance, "distance from a read end"),
        ("TLOD", limits.lod, "statistical support"),
    )
    for field, cutoff, label in checks:
        value = number(field)
        if value is None or value < cutoff:
            return finish(
                "limited_support",
                f"The {label} is missing or below {cutoff}.",
                "artifact",
            )

    def accepted(prefix: str) -> bool:
        site = str(row.get("discovery_filter" if prefix else "force_filter"))
        allele = str(row.get(prefix + "AS_FilterStatus"))
        return (site == "PASS" and allele in {"PASS", "SITE", "."}) or (
            snv
            and site == "clustered_events"
            and allele in {"PASS", "SITE", ".", "clustered_events"}
        )

    if not accepted(""):
        return finish(
            "limited_support",
            "The caller flagged possible interference or uncertain support.",
            "artifact",
        )
    clustered = row.get("force_filter") == "clustered_events"
    if clustered or low or not snv:
        prior = number("discovery_vaf_percent")
        if (
            str(row.get("discovery_emitted")).lower() != "true"
            or not accepted("discovery_")
            or prior is None
            or prior <= 0
            or abs(prior - fv) > max(1.0, 0.2 * fv)
        ):
            return finish(
                "limited_support",
                "The initial analysis lacks comparable evidence for this change.",
            )
    if not snv and (
        grade != "consistent"
        or row.get("representation") not in {"exact", "equivalent"}
        or row.get("discovery_representation") not in {"exact", "equivalent"}
    ):
        return finish(
            "limited_support",
            "The indel needs consistent frequencies and a matching sequence in both analyses.",
        )
    if low and grade == "severe":
        return finish(
            "limited_support", "The low-frequency observation needs confirmation."
        )
    reason = f"{fragments:,.0f} of {depth:,.0f} fragments support this change, with reads in both directions."
    if low:
        reason += " The low-frequency signal meets the additional quality checks."
    if clustered:
        reason += " Nearby changes were flagged, but the initial and targeted estimates agree."
    if grade == "severe":
        reason += " Both read and fragment counts support presence."
    return finish("strong_low_frequency" if low else "strong_support", reason)


def _methods_notes(rules: AssessmentRules) -> list[tuple[str, str]]:
    """Use the same criteria in the printable guide and workbook."""
    notes = [
        (
            "Purpose",
            "We first search for changes and then measure the selected changes in each sample. Both analyses use the same sequencing data. All samples are treated equally. No parental or background comparison is used.",
        ),
        (
            "Reading the table",
            "Assessment describes evidence for presence. Frequency assessment describes how closely the estimates agree. Confident means strong sequencing support. Frequency reliable additionally requires consistent estimates. Neither establishes an acquired mutation, a functional effect or a diagnosis.",
        ),
        (
            "Support below threshold",
            "A signal was measured in both reads and fragments, but its frequency, coverage, supporting counts or support in one direction falls below a reporting minimum. This label does not prove absence. Complex changes still need review.",
        ),
        (
            "Calling history",
            "Emitted means the caller listed the change. Pass means the site passed filtering. Discovery is the initial search and force is the targeted measurement. The allele flag also checks the individual change. Historical call records initial detection in this study.",
        ),
        (
            "Three estimates",
            "Read and fragment percentages divide the corresponding alternative count by its informative total. Paired reads can overlap. The model estimate also uses uncertainty about sequence assignments. Percentages describe sequenced material, not the percentage of cells.",
        ),
        (
            "Zero support",
            "A count of zero alternative reads never qualifies as evidence of presence, even if the model or fragment estimate is positive. Reads without supporting fragments also need review. A blank is unavailable. A zero cannot exclude a rarer population.",
        ),
    ]
    for name, interval, t in [
        ("Single-base change", f"at least {rules.standard_percent:g}%", rules.snv),
        (
            "Strong low-frequency support",
            f"from {rules.low_percent:g}% to below {rules.standard_percent:g}%",
            rules.low,
        ),
        (
            "Simple insertion or deletion",
            f"at least {rules.standard_percent:g}% and up to {rules.max_indel} bases",
            rules.indel,
        ),
    ]:
        notes.append(
            (
                name,
                f"Fragment frequency {interval}. Minimums are {t.depth:,} total fragments, {t.fragments} supporting fragments and reads each, {t.strand} supporting reads per direction, median base quality {t.base_quality}, median mapping quality {t.mapping_quality}, median distance from a read end {t.end_distance} bases and tumor log odds {t.lod}. The frequency boundary applies to the fragment estimate.",
            )
        )
    notes.extend(
        [
            (
                "Caller checks",
                "Site and allele filters must allow the change. Nearby clustered changes alone can be accepted for single-base changes. Those cases, low-frequency calls and short insertions or deletions require the same allele in discovery with positive fragment frequency within the larger of 1 percentage point and 20% of the targeted estimate. Both rounds must meet filter requirements.",
            ),
            (
                "Small insertions and deletions",
                "Both rounds must pass filtering, match the sequence and have compatible representation. Frequency estimates must be consistent. A repeat alert or unavailable repeat annotation requires review. Only caller annotations are used. They cannot exclude every repetitive sequence or verify both ends of a change.",
            ),
            (
                "Direction check",
                f"One-direction evidence needs review. With at least 20 reference reads we flag forward proportions differing by more than {100 * rules.strand_gap:g} percentage points. Too few reference reads limit this comparison.",
            ),
            (
                "Frequency agreement",
                "We compare the fragment percentage with the read and model percentages separately. A difference of at least 5 percentage points, or at least 0.5 points and 30% of the larger estimate, is moderate. Severe means at least 20 points, or at least 1 point and a threefold difference. The larger warning governs. Strong ordinary single-base evidence can coexist with uncertain frequency. Severe disagreement prevents strong low-frequency support.",
            ),
            (
                "Additional review",
                "Missing evidence, insufficient depth, nonpositive frequency estimates with positive counts, or severe disagreement with more supporting fragments than reads prevent automatic acceptance. A technical concern can make a frequency uncertain even when the percentages agree.",
            ),
            (
                "Limits",
                "These are provisional research review criteria, not a validated detection limit. PCR amplification can produce many copies of one molecule. Both read directions may come from the same fragment. Low-level signals can include background error or carryover. Confirm consequential findings independently.",
            ),
        ]
    )
    return notes


def _write_methods(
    path: Path, block: str, frame: pd.DataFrame, notes: list[tuple[str, str]]
) -> None:
    """Write a printable, self-contained explanation of the actual thresholds."""
    from html import escape

    title = f"{escape(block)} · How to read the variant results"
    html = [
        f"""<!doctype html><html lang="en"><meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1"><title>{title}</title>
    <style>body{{max-width:48rem;margin:auto;padding:2rem;color:#153245;font:16px/1.5 system-ui}}
    h1,h2{{line-height:1.2}}h2{{font-size:1.13rem;color:#056360;margin-bottom:.3rem}}
    section,tr{{break-inside:avoid}}table{{border-collapse:collapse;width:100%}}
    td,th{{text-align:left;border-bottom:1px solid #acc;padding:.35rem}}td:last-child{{text-align:right}}
    @media print{{body{{font-size:10pt;padding:0}}}}</style>
    <h1>{title}</h1><p>{frame["sample"].nunique()} samples · {frame["mutation_id"].nunique()} variants · {len(frame)} sample–variant measurements</p>
    <table><tr><th>Assessment</th><th>Measurements</th></tr>"""
    ]
    for label in sorted(frame["assessment"].unique()):
        html.append(
            f"<tr><td>{escape(label)}</td><td>{frame['assessment'].eq(label).sum()}</td></tr>"
        )
    html.append("</table>")
    for heading, text in notes:
        html.append(f"<section><h2>{escape(heading)}</h2>{escape(text)}</section>")
    path.write_text("".join(html) + "</html>", encoding="utf-8")


def _review_table(
    data: pd.DataFrame, rules: AssessmentRules, paths: Sequence[Path]
) -> pd.DataFrame:
    """Retain the original diagnostics alongside revised presence and frequency grades."""
    import pandas as pd

    keys = [
        (str(c), int(p), str(r), str(a))
        for c, p, r, a in data[["chrom", "pos", "ref", "alt"]].itertuples(
            index=False, name=None
        )
    ]
    wanted = {
        k
        for k, frequency in zip(keys, data["vaf_percent"])
        if pd.notna(frequency)
        and frequency >= rules.standard_percent
        and min(len(k[2]), len(k[3])) == 1
        and 0 < abs(len(k[2]) - len(k[3])) <= rules.max_indel
    }
    flags = _repeat_flags(paths, wanted)
    rows = [
        _review_measurement(
            row,
            rules,
            flags.get(
                (str(row["sample"]), k), "unknown" if k in wanted else "not_applicable"
            ),
        )
        for k, row in zip(keys, data.to_dict("records"))
    ]
    fields = list(_review_measurement({}, rules, "unknown"))
    revised = pd.DataFrame(rows, columns=fields, index=data.index)
    legacy = ("frequency_discordant", "frequency_discordance_reason", "qc_warnings")
    frame = (
        data.rename(
            columns={
                key: "previous_" + key for key in [*fields, *legacy] if key in data
            }
        )
        .join(revised)
        .copy()
    )
    grade_flags = (
        frame[["read_fragment_agreement", "model_fragment_agreement"]]
        .isin(["moderate", "severe"])
        .any(axis=1)
    )
    frame["frequency_discordant"] = (grade_flags & frame["alt_count"].gt(0)) | frame[
        "quantification_status"
    ].eq("presence_discordance")
    frame["frequency_discordance_reason"] = (
        "Read vs fragment: "
        + frame["read_fragment_agreement"]
        + ". Model vs fragment: "
        + frame["model_fragment_agreement"]
    ).where(frame["frequency_discordant"])
    missing_support = frame["quantification_status"].eq("presence_discordance")
    frame.loc[missing_support, "frequency_discordance_reason"] = frame.loc[
        missing_support, "reason"
    ]
    frame["qc_warnings"] = frame["reason"].where(~frame["frequency_reliable"].eq(True))
    return frame


def _predicted_effect(value: object) -> str:
    """Translate sequence consequences without inferring pathogenicity."""
    terms = set(str(value).split(","))
    for term, text in (
        ("splice_acceptor_variant", "May disrupt RNA splicing"),
        ("splice_donor_variant", "May disrupt RNA splicing"),
        ("frameshift_variant", "Changes the protein reading frame"),
        ("stop_gained", "Introduces a premature stop"),
        ("stop_lost", "Removes a stop signal"),
        ("missense_variant", "Changes one amino acid"),
        ("synonymous_variant", "No amino acid change predicted"),
        ("inframe_deletion", "Removes amino acids"),
        ("inframe_insertion", "Inserts amino acids"),
        ("intron_variant", "Intronic change. Effect uncertain"),
    ):
        if term in terms:
            return text
    return "Effect uncertain"


def _report_frame(path: Path) -> pd.DataFrame:
    """Preserve genomic identifiers and sample labels on TSV round trips."""
    import pandas as pd

    return pd.read_csv(
        path,
        sep="\t",
        dtype={
            key: str
            for key in ("block", "mutation_id", "chrom", "ref", "alt", "sample")
        },
        keep_default_na=False,
        na_values=[""],
    )


def _variant_summary(frame: pd.DataFrame, parental: str | None) -> pd.DataFrame:
    """Summarize measured frequencies and name strongly supported samples."""
    import pandas as pd

    columns = [
        "mutation_id",
        "hgvs_c",
        "hgvs_p",
        "vep_consequence",
        "n_samples",
        "n_discovery_pass",
        "n_force_pass",
        "n_alt_observed",
        "n_evaluable",
        "n_discordant",
        "max_vaf_percent",
        "max_vaf_sample",
        "median_vaf_percent",
        "parental_sample",
        "parental_vaf_percent",
        "parental_alt_fragments",
        "parental_fragment_depth",
        "confident_samples",
        "recurring_filters",
    ]
    rows = []
    for key, group in frame.groupby("mutation_id", sort=False):
        values = group["vaf_percent"].dropna()
        baseline = group.loc[group["sample"].eq(parental)]
        first = group.iloc[0]
        filters = (
            group["force_filter"].dropna().str.split(";").explode().value_counts()
            if group["force_filter"].notna().any()
            else {}
        )
        rows.append(
            [
                key,
                first.get("hgvs_c"),
                first.get("hgvs_p"),
                first.get("vep_consequence"),
                len(group),
                group["discovery_pass"].sum(min_count=1),
                group["force_pass"].sum(min_count=1),
                int((values > 0).sum()),
                len(values),
                int(group["frequency_discordant"].sum()),
                values.max(),
                group.loc[values.idxmax(), "sample"] if len(values) else None,
                values.median(),
                parental,
                *(
                    baseline.iloc[0][field] if len(baseline) else None
                    for field in ("vaf_percent", "alt_fragment_count", "fragment_depth")
                ),
                ", ".join(group.loc[group["confident"], "sample"]),
                ", ".join(
                    f"{k} ({v})" for k, v in filters.items() if k != "PASS" and v > 1
                ),
            ]
        )
    return pd.DataFrame(rows, columns=columns)


def _customer_reports(
    frame: pd.DataFrame,
    selected: pd.DataFrame,
    summary: pd.DataFrame,
    files: ArtifactSet,
    min_depth: int,
    min_alt: int,
    min_percent: float,
    *,
    guide: list[tuple[str, str]] | None = None,
) -> None:
    """Write an offline dashboard and an annotated workbook."""
    import pandas as pd
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    notes = guide or [
        (
            "Interpretation",
            "Confidence describes sequencing support only. Origin and effect on p53 require separate assessment.",
        ),
        (
            "Review criteria",
            f"Strong support requires at least {min_depth} fragments, {min_alt} supporting fragments and {min_percent:g}% fragment frequency, plus consistency and direction checks.",
        ),
        (
            "Limitations",
            "Review criteria are provisional. PCR copies may come from the same DNA molecule. Both calling rounds reuse the same data.",
        ),
        (
            "Frequency",
            "Percentages are on a 0 to 100 scale. Blank means unavailable. Zero indicates no measured support by that method.",
        ),
        ("Read", "A sequencing observation. Paired reads can cover the same position."),
        (
            "Fragment",
            "A DNA fragment assigned by the caller. Assignment may depend on nearby changes.",
        ),
        (
            "Model",
            "The caller estimates allele frequency using the likelihood of each sequence.",
        ),
        (
            "Summary",
            "Maximum and median include flagged measurements. Check the assessment for each sample.",
        ),
        (
            "Identifiers",
            "Chromosome and position locate the change. REF and ALT describe reference and observed sequences.",
        ),
        (
            "HGVS",
            "g describes genomic DNA, c coding DNA and p the predicted protein change.",
        ),
    ]
    with pd.ExcelWriter(files["workbook"].resolve(), engine="openpyxl") as writer:
        for title, table in (
            ("Guide", pd.DataFrame(notes, columns=["Topic", "Meaning"])),
            ("Supported", selected.loc[selected["confident"].eq(True)]),
            ("All measurements", selected),
            ("Variant summary", summary),
        ):
            table.to_excel(writer, sheet_name=title, index=False)
            sheet = writer.sheets[title]
            sheet.freeze_panes = "B2"
            sheet.auto_filter.ref = sheet.dimensions
            for cells in sheet.columns:
                sheet.column_dimensions[cells[0].column_letter].width = min(
                    65, max(14, max(len(str(c.value)) for c in cells) + 2)
                )
                for cell in cells:
                    if cell.data_type == "f":
                        cell.data_type = "s"
                    if len(str(cell.value)) > 55:
                        from openpyxl.styles import Alignment

                        cell.alignment = Alignment(wrap_text=True, vertical="top")
    fig = make_subplots(
        rows=3,
        cols=1,
        vertical_spacing=0.1,
        subplot_titles=(
            "Fragment frequencies (%) · × requires review",
            "Model vs fragment frequency (%)",
            "Fragment frequency (%) by sample",
        ),
    )
    grid = frame.pivot(index="mutation_id", columns="sample", values="vaf_percent")
    fig.add_trace(
        go.Heatmap(
            z=grid.to_numpy(),
            x=grid.columns,
            y=grid.index,
            colorscale="Blues",
            zmin=0,
            zmax=100,
            colorbar={"len": 0.25, "y": 0.88},
            hoverongaps=False,
        ),
        row=1,
        col=1,
    )
    flagged = frame.loc[
        frame["evidence_status"].isin(["limited_support", "conflicting_support"])
    ]
    fig.add_trace(
        go.Scatter(
            x=flagged["sample"],
            y=flagged["mutation_id"],
            mode="markers",
            marker={"symbol": "x", "color": "darkorange"},
            text=flagged["reason"],
            showlegend=False,
        ),
        row=1,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=[0, 100], y=[0, 100], mode="lines", line={"dash": "dot"}, showlegend=False
        ),
        row=2,
        col=1,
    )
    from plotly.colors import qualitative

    palette = qualitative.Dark24
    for i, (sample, group) in enumerate(frame.groupby("sample", sort=False)):
        color = palette[i % len(palette)]
        fig.add_trace(
            go.Scatter(
                x=group["af_percent"],
                y=group["vaf_percent"],
                mode="markers",
                text=group["mutation_id"] + " · " + group["reason"],
                name=sample,
                marker_color=color,
                legendgroup=sample,
            ),
            row=2,
            col=1,
        )
        fig.add_trace(
            go.Bar(
                x=group["mutation_id"],
                y=group["vaf_percent"],
                name=sample,
                hovertext=group["reason"],
                marker_color=color,
                legend="legend2",
                showlegend=True,
                legendgroup=sample,
            ),
            row=3,
            col=1,
        )
    fig.update_xaxes(title_text="Model AF (%)", row=2, col=1)
    fig.update_yaxes(title_text="Fragment VAF (%)", row=2, col=1)
    fig.update_layout(
        height=max(1300, 55 * len(grid)),
        barmode="group",
        legend=dict(title_text="Sample", x=1.02, y=0.62, yanchor="top"),
        legend2=dict(title_text="Sample", x=1.02, y=0.265, yanchor="top"),
        plot_bgcolor="#eeeeee",
        updatemenus=[
            dict(
                y=0.29,
                buttons=[
                    dict(
                        label=f"Bars 0–{limit}%",
                        method="relayout",
                        args=[{"yaxis3.range": [0, limit]}],
                    )
                    for limit in (100, 10, 1)
                ]
                + [
                    dict(
                        label="Automatic",
                        method="relayout",
                        args=[{"yaxis3.autorange": True}],
                    )
                ],
            )
        ],
    )
    fig.write_html(files["plots"].resolve(), include_plotlyjs=True)


_EVIDENCE = (
    *_INFO_NAMES,
    "TLOD",
    "AS_FilterStatus",
    "SB",
    "F1R2",
    "F2R1",
    "MBQ",
    "MMQ",
    "MPOS",
    "PGT",
    "PID",
    "PS",
    "DP",
    "AD",
    "FAD",
    "ORIGINAL_RECORD",
    "alt_index",
)
_CALL_HISTORY = (
    "historical_call",
    "discovery_emitted",
    "discovery_pass",
    "discovery_filter",
    "force_emitted",
    "force_pass",
    "force_filter",
    "force_allele_pass",
)
_MEASURES = (
    "called_by_mutect",
    "mutect_filter",
    "ref_count",
    "alt_count",
    "other_count",
    "depth",
    "ref_fragment_count",
    "alt_fragment_count",
    "fragment_depth",
    "af_percent",
    "vaf_percent",
    "measurement_state",
    "depth_assessed",
    "ad_fad_discordant",
    "representation",
    "related_events",
    *_EVIDENCE,
    *_EXPANDED,
)


def _compact_counts(frame: pd.DataFrame) -> pd.DataFrame:
    """Keep candidate metadata and key measurements. Full VCF evidence lives in events."""
    metadata = list(frame.columns[: frame.columns.get_loc("sample")])
    keep = [
        *metadata,
        "sample",
        *_CALL_HISTORY,
        "discovery_allele_pass",
        "ref_count",
        "alt_count",
        "other_count",
        "depth",
        "ref_fragment_count",
        "alt_fragment_count",
        "fragment_depth",
        "read_vaf_percent",
        "vaf_percent",
        "af_percent",
        "measurement_state",
        "representation",
        "related_events",
        "TLOD",
        "AS_FilterStatus",
        "MPOS",
        *_STRANDS,
        "alt_median_base_quality",
        "alt_median_mapping_quality",
        "events_in_region",
        "events_in_haplotype",
        "discovery_AS_FilterStatus",
        "discovery_representation",
        "discovery_alt_fragment_count",
        "discovery_fragment_depth",
        "discovery_vaf_percent",
        "discovery_af_percent",
    ]
    if "passing_by_model" in frame:
        keep.extend(["PGT", "PID", "PS"])
    return frame.loc[:, keep]


def _evaluation_columns(frame: pd.DataFrame) -> pd.DataFrame:
    """Retain the measurements and checks explaining each final decision."""
    return frame.loc[
        :,
        [
            "block",
            "mutation_id",
            "chrom",
            "pos",
            "ref",
            "alt",
            "hgvs_g",
            "hgvs_c",
            "hgvs_p",
            "predicted_effect",
            "sample",
            *_CALL_HISTORY,
            "variant_class",
            "alt_count",
            "depth",
            "alt_fragment_count",
            "fragment_depth",
            "read_vaf_percent",
            "fragment_vaf_percent",
            "mutect_af_percent",
            "discovery_vaf_percent",
            "alt_forward",
            "alt_reverse",
            "strand_gap_pp",
            "alt_median_base_quality",
            "alt_median_mapping_quality",
            "MPOS",
            "TLOD",
            "AS_FilterStatus",
            "repeat_annotation",
            "read_fragment_agreement",
            "model_fragment_agreement",
            "confident",
            "assessment",
            "frequency_reliable",
            "frequency_assessment",
            "reason",
        ],
    ]


def _candidate_allele_metrics(
    vcf: pd.DataFrame,
    sample: str,
    wanted: set[Allele] | None,
    vcf_path: Path,
    min_fragment_depth: int | None = None,
) -> dict[Allele, Metrics]:
    """Extract single-sample allele support, including filtered records."""
    observations: dict[Allele, Metrics] = {}
    columns = ["CHROM", "POS", "REF", "ALT", "FILTER", "INFO", "FORMAT", sample]
    for chrom, pos, ref, alt, filters, info, fmt, values in vcf[columns].itertuples(
        index=False, name=None
    ):
        keys = [(chrom, pos, ref, allele) for allele in alt.split(",")]
        if wanted is not None and wanted.isdisjoint(keys):
            continue
        fields = dict(zip(fmt.split(":"), values.split(":")))
        vectors = {}
        for field in ("AD", "FAD", "AF", "FRAG_VAF"):
            raw = fields.get(field, ".")
            size = len(keys) + int(field in {"AD", "FAD"})
            parts = raw.split(",") if raw not in {"", "."} else ["."] * size
            if len(parts) != size:
                raise ValueError(
                    f"Invalid {field} {raw!r} at {chrom}:{pos} in {vcf_path}"
                )
            vectors[field] = parts
        ad = [int(x) for x in vectors["AD"] if x not in {"", "."}]
        fad = [int(x) for x in vectors["FAD"] if x not in {"", "."}]
        if min(ad + fad, default=0) < 0:
            raise ValueError(f"Negative depth at {chrom}:{pos} in {vcf_path}")
        if len(ad) != len(keys) + 1:
            ad = []
        if len(fad) != len(keys) + 1:
            fad = []
        # Single-sample TOTAL_FAD preserves other ALT fragments after splitting.
        total = re.search(r"(?:^|;)TOTAL_FAD=(\d+)(?:;|$)", info)
        depth = int(total[1]) if total else sum(fad) if fad else None
        if depth is not None and depth < sum(fad):
            raise ValueError(f"Inconsistent TOTAL_FAD at {chrom}:{pos} in {vcf_path}")
        annotations = dict(
            item.split("=", 1) for item in info.split(";") if "=" in item
        )
        reads = int(annotations.get("TOTAL_AD", sum(ad))) if ad else None
        if reads is not None and reads < sum(ad):
            raise ValueError(f"Inconsistent TOTAL_AD at {chrom}:{pos} in {vcf_path}")
        for i, key in enumerate(keys, 1):
            if wanted is not None and key not in wanted:
                continue
            if key in observations:
                raise ValueError(f"Duplicate candidate allele {key} in {vcf_path}")
            af = vectors["AF"][i - 1]
            frag = vectors["FRAG_VAF"][i - 1]
            if not fad or depth is None:
                state = "unevaluated"
            elif depth == 0 or (
                min_fragment_depth is not None and depth < min_fragment_depth
            ):
                state = "insufficient_depth"
            elif fad[i]:
                state = "alt_observed"
            else:
                state = "observed_zero"
            if state in {"unevaluated", "insufficient_depth"}:
                vaf = None
            elif frag not in {"", "."}:
                vaf = float(frag)
            else:
                vaf = fad[i] / depth if fad and depth else None
            evidence: Metrics = {
                name: fields.get(name, annotations.get(name)) for name in _EVIDENCE
            }
            evidence["alt_index"] = i
            evidence["AS_FilterStatus"] = allele_filter(annotations, i, len(keys))
            tlods = annotations.get("TLOD", ".").split(",")
            if len(tlods) == len(keys):
                evidence["TLOD"] = tlods[i - 1]
            evidence.update(_expand_evidence(evidence, i, len(keys)))
            observations[key] = {
                "read_vaf_percent": 100 * ad[i] / reads if ad and reads else None,
                "fragment_vaf_percent": vaf * 100 if vaf is not None else None,
                "mutect_af_percent": float(af) * 100 if af not in {"", "."} else None,
                "alt_read_observed": bool(ad[i]) if ad else None,
                "alt_fragment_observed": bool(fad[i]) if fad else None,
                "allele_pass": filters == "PASS"
                and evidence["AS_FilterStatus"] in {"PASS", "SITE", "."},
                **evidence,
                "measurement_state": state,
                "depth_assessed": min_fragment_depth is not None and bool(fad),
                "ad_fad_discordant": bool(ad[i]) != bool(fad[i])
                if ad and fad
                else None,
                "called_by_mutect": filters == "PASS",
                "mutect_filter": filters,
                "ref_count": ad[0] if ad else None,
                "alt_count": ad[i] if ad else None,
                "other_count": reads - ad[0] - ad[i] if reads is not None else None,
                "depth": reads,
                "ref_fragment_count": fad[0] if fad else None,
                "alt_fragment_count": fad[i] if fad else None,
                "fragment_depth": depth,
                "af_percent": float(af) * 100 if af not in {"", "."} else None,
                "vaf_percent": vaf * 100 if vaf is not None else None,
            }
    return observations


class GATK(External):
    """GATK (Genome Analysis Toolkit) interface.

    Provides wrapper methods for GATK tools used in variant calling pipelines.
    Each method returns a zero-argument callable that can be chained as
    post-processing steps or executed independently.

    GATK is invoked as: gatk <ToolName> <toolArgs>

    Examples
    --------
    Mark duplicates in a BAM file::

        gatk = GATK(primary_binary="code/gatk-4.6.2.0/gatk")
        mark_dups_runner = gatk.mark_duplicates(
            input_bam="sorted.bam", output_bam="dedup.bam", metrics_file="metrics.txt"
        )
        mark_dups_runner()  # Execute

    Run Mutect2 for somatic variant calling::

        mutect_runner = gatk.mutect2(
            reference="genome.fa",
            input_bams=["tumor.bam", "normal.bam"],
            tumor_sample="TUMOR",
            normal_sample="NORMAL",
            output_vcf="tumor.vcf.gz",
            intervals="targets.bed",
        )
        mutect_runner()

    Chain multiple GATK steps::

        mark_dups = gatk.mark_duplicates("in.bam", "dedup.bam", "metrics.txt")
        learn_orient = gatk.learn_read_orientation("f1r2.tar.gz", "model.tar.gz")
        # Execute in sequence
        mark_dups()
        learn_orient()
    """

    def __init__(
        self,
        name: str = "gatk",
        primary_binary: str = "gatk",
        version: str | None = None,
        source: str = "https://github.com/broadinstitute/gatk",
        parameters: Mapping[str, ParamSet] | ParamSet | str | Path | None = None,
    ) -> None:
        """
        Initialize GATK wrapper.

        Parameters
        ----------
        name : str
            Tool name (default: "gatk").
        primary_binary : str
            Path to GATK executable (default: "gatk").
            Can be absolute path like "code/gatk-4.6.2.0/gatk".
        version : str | None
            Version string override (e.g., "4.6.2.0").
        source : str
            URL/source for the tool.
        parameters : Mapping[str, ParamSet] | ParamSet | str | Path | None
            Set of parameters for invocations. If the tool has subroutines,
            this can be a mapping from subroutine names to parameter sets.
            This will be used for default parameters, validation and
            constructing cli arguments in the ``build_cmd`` function.
            Custom registries must provide every option used by each subcommand,
            with native defaults recorded for documentation only. Keys must match
            the long GATK flag with leading dashes removed and hyphens replaced
            by underscores. Case is preserved. _thread_spec is scheduler metadata.
            Pass file dependencies directly to element methods, never via Par.
            If a file path or string is provided, it will be loaded from JSON
            and converted to ParamSet.
        """
        parameters_file = Path(__file__).parent / "gatk.json"
        parameters = parameters or parameters_file
        metadata = json.loads(parameters_file.read_text())
        if isinstance(parameters, (str, Path)) and Path(parameters) != parameters_file:
            for cmd, entries in json.loads(Path(parameters).read_text()).items():
                for key, entry in entries.items():
                    metadata.setdefault(cmd, {}).setdefault(key, {}).update(entry)
        self._dependencies = {
            cmd: {
                key: spec["dependency"]
                for name, spec in entries.items()
                if "dependency" in spec
                for key in (name, *spec.get("input_aliases", ()))
            }
            for cmd, entries in metadata.items()
        }

        super().__init__(
            name=name,
            primary_binary=primary_binary,
            version=version,
            source=source,
            parameters=parameters or {},
        )

    @staticmethod
    def _interval_is_path(value: object) -> bool:
        """Distinguish literal contigs and coordinates from interval files."""
        if not isinstance(value, str) or "/" in value or "\\" in value:
            return True
        name = value.lower().removesuffix(".gz").removesuffix(".bgz")
        return (
            name.endswith(
                (
                    ".bed",
                    ".interval_list",
                    ".intervals",
                    ".list",
                    ".vcf",
                    ".bcf",
                    ".picard",
                    ".txt",
                    ".gff",
                    ".gff3",
                    ".gtf",
                )
            )
            or Path(value).is_file()
        )

    def to_cli(self, params: ParType, subroutine: str | None = None) -> list[str]:
        """Validate explicit GATK options and render only the supplied values.

        Parameters
        ----------
        params : ParType
            Options for this invocation. File dependencies belong to the DAG.
        subroutine : str | None
            Registered GATK subcommand.

        Returns
        -------
        list[str]
            Registered long flags and their values, including explicit false and zero.
        """
        specs = self.get_paramset(subroutine).specs
        dependencies = self._dependencies.get(subroutine, {})
        tokens: list[str] = []
        for name, value in params.items():
            values = value if isinstance(value, (list, tuple)) else [value]
            dependency = dependencies.get(name)
            if (
                dependency == "file"
                or any(isinstance(v, (Element, FileSource)) for v in values)
                or (
                    dependency == "interval"
                    and any(self._interval_is_path(v) for v in values if v is not None)
                )
            ):
                raise ValueError(
                    f"{subroutine}: {name} cannot be passed via Par. Pre-calculated "
                    "file dependencies may only be injected as Elements or Source "
                    "objects directly into the element method."
                )
            spec = specs.get(name)
            if spec is None or name == "_thread_spec":
                raise ValueError(
                    f"Unknown parameter {name!r} for {subroutine} in GATK registry"
                )
            flag = spec.flag
            if (
                not flag
                or not flag.startswith("--")
                or name != flag[2:].replace("-", "_")
            ):
                raise ValueError(
                    f"Invalid registry flag {flag!r} for {subroutine}.{name}"
                )
            for item in values:
                if item is None:
                    continue
                if name == "pcr_indel_model" and item not in (
                    "CONSERVATIVE",
                    "HOSTILE",
                    "AGGRESSIVE",
                    "NONE",
                ):
                    raise ValueError(f"Invalid pcr_indel_model: {item}")
                tokens.extend(
                    [flag, str(item).lower() if isinstance(item, bool) else str(item)]
                )
        return tokens

    def signature_determinants(
        self, params: ParType | None, subroutine: str | None = None
    ) -> tuple[str, ...]:
        """Track explicit overrides without injecting tool defaults.

        Parameters
        ----------
        params : ParType | None
            Options supplied by the caller before runtime thread allocation.
        subroutine : str | None
            GATK subcommand whose registry controls output sensitivity.

        Returns
        -------
        tuple[str, ...]
            Stable determinants for options affecting the output.
        """
        if not params:
            return ()
        specs = self.get_paramset(subroutine).specs
        return Par(
            **{
                name: value
                for name, value in params.to_dict().items()
                if name not in specs or specs[name].affects_output
            }
        ).determinants

    def get_version(self, fallback: str | None = None) -> str | None:
        """Get GATK version string.

        Parameters
        ----------
        fallback : str | None
            Value to return if version cannot be determined.

        Returns
        -------
        str | None
            Version string (e.g., "4.6.2.0") or fallback if not found.
        """
        if self._version:
            return self._version

        if not self.primary_binary or not self.ensure_binary():
            return fallback

        try:
            # GATK version is typically extracted from the jar path or --version
            # Many GATK installations fail on --version without java, so we
            # try to extract from the binary path or jar name
            binary_path = Path(self.primary_binary)
            if "gatk-4." in str(binary_path.parent):
                # Extract from path like "gatk-4.6.2.0/"
                version_str = str(binary_path.parent.name).replace("gatk-", "")
                return version_str

            # Try running --version (may fail without proper java setup)
            cp = subprocess.run(
                [self.primary_binary, "--version"],
                capture_output=True,
                text=True,
                check=False,
                timeout=10,
            )
            if cp.returncode == 0:
                match = re.search(r"GATK\)?\s+v?(\d+(?:\.\d+)+)", cp.stdout + cp.stderr)
                if match:
                    return match.group(1)
        except Exception:
            pass

        return fallback

    ###########################################################################
    # Helper
    ###########################################################################
    @staticmethod
    def check_mapped(element: Element):
        if not hasattr(element, "bam"):
            raise ValueError(
                f"Each normal Element must have a 'bam' artifact. Missing in {element.name}"  # noqa: E501
            )

    @staticmethod
    def index_by_sam(bam_file: str | Path) -> Callable[[], CompletedProcess]:
        """
        Convenience method for calling samtools to index a bam.

        Use as post-callable for GATK steps that produce BAM outputs, since
        GATK does not automatically index BAM files. This will create a
        zero-argument callable that can be chained as a post-processing step to
        index the BAM file using samtools.

        Parameters
        ----------
        bam_file : str | Path
            Path to the BAM file to be indexed.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that indexes the BAM file using samtools.
        """
        return Samtools().index_bam(bam_file)

    ###########################################################################
    # Mark duplicates
    ###########################################################################

    @subroutine
    def mark_duplicates(
        self,
        input_bam: Path | str,
        output_bam: Path | str,
        metrics_file: Path | str,
        *,
        index_off: bool = False,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Mark duplicate reads in a BAM file using GATK MarkDuplicates.

        Creates a zero-argument callable that marks PCR/optical duplicates
        and writes the output BAM with duplicates flagged.

        Parameters
        ----------
        input_bam : Path | str
            Input BAM file.
        output_bam : Path | str
            Output BAM file with duplicates marked.
        metrics_file : Path | str
            Output metrics file containing duplication statistics.
        index_off : bool
            If True, do not create BAM index after marking duplicates. Default
            is False.
        par : ParType | None
            Additional GATK parameters (e.g., Par(REMOVE_DUPLICATES=True)).
        cfg : CfgType | None
            Configuration for running the command.


        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes MarkDuplicates.

        Examples
        --------
        >>> gatk = GATK()
        >>> mark_dups = gatk.mark_duplicates("in.bam", "dedup.bam", "metrics.txt")
        >>> mark_dups()
        """
        # Build command: gatk MarkDuplicates -I input.bam -O output.bam -M metrics.txt
        subcommand = "MarkDuplicates"
        arguments = [
            subcommand,
            "-I",
            self.abs(input_bam),
            "-O",
            self.abs(output_bam),
            "-M",
            self.abs(metrics_file),
        ]
        post = self.index_by_sam(output_bam) if not index_off else None
        return (
            arguments,
            subcommand,
            [input_bam],
            [output_bam, metrics_file],
            None,
            None,
            post,
        )

    @element
    def mark(
        self,
        mapped: MappedElement,
        *,
        index_off: bool = False,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """
        High-level function for mark duplicate. Marks duplicate reads in a BAM
        file using GATK MarkDuplicates.

        Creates an Element object that can be run to invoke the low-level
        mark_duplicates function.

        Parameters
        ----------
        mapped : MappedElement
            MappedElement that contains the input BAM file.
        index_off : bool
            If True, do not create BAM index after marking duplicates.
            Default is False.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the directory of the
            input BAM and extension ``bam``. The metrics file is written next
            to the BAM as ``<bam>.metrics.txt``.
        par : ParType | None
            Additional GATK parameters (e.g., Par(REMOVE_DUPLICATES=True)).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that can be run and will produce the marked duplicates
            BAM and metrics file.

        Examples
        --------
        >>> gatk = GATK()
        >>> marked = gatk.mark(mapped)
        """

        resolved_tag = mapped.tag.bump(method=Method.GATK, state=State.DEDUP).resolve(
            tag
        )
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=mapped.bam.parent, ext="bam"), out
        )
        output_bam = resolved_out.file
        metrics_file = output_bam.with_suffix(".metrics.txt")

        runner = self.mark_duplicates(
            input_bam=mapped.bam,
            output_bam=output_bam,
            metrics_file=metrics_file,
            index_off=index_off,
            par=par,
            cfg=cfg,
        )
        artifacts = ArtifactSet(output_bam, primary_name="bam").with_extra(
            "metrics", metrics_file
        )
        if not index_off:
            artifacts = artifacts.with_extra(
                "bai", output_bam.with_suffix(output_bam.suffix + ".bai")
            )

        determinants = self.signature_determinants(par, "MarkDuplicates")
        key = Element.generate_key(
            resolved_tag, self.version_name, "MarkDuplicates", input=mapped.bam.stem
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            artifacts=artifacts,
            determinants=determinants,
            inputs=(mapped.bam,),
            pres=(mapped,),
        )

    ###########################################################################
    # Learn Read Orientation Model
    ###########################################################################

    @subroutine
    def learn_read_orientation(
        self,
        f1r2_tar_gz: Path | str | list[Path | str],
        output_model: Path | str,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Learn read orientation model for filtering artifacts.

        Creates a zero-argument callable that learns orientation bias from
        F1R2 metrics collected during Mutect2 runs (useful for FFPE samples).

        Parameters
        ----------
        f1r2_tar_gz : Path | str | list[Path | str]
            Input F1R2 metrics file(s) in .tar.gz format.
            Can be a single file or list of files.
        output_model : Path | str
            Output orientation model file (.tar.gz).
        par : ParType | None
            Additional GATK parameters (e.g., Par()).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes LearnReadOrientationModel.

        Examples
        --------
        >>> gatk = GATK()
        >>> learn = gatk.learn_read_orientation("f1r2.tar.gz", "model.tar.gz")
        >>> learn()
        """
        if isinstance(f1r2_tar_gz, (list, tuple)):
            f1r2_files = [Path(f) for f in f1r2_tar_gz]
        else:
            f1r2_files = [Path(f1r2_tar_gz)]

        # Build command: gatk LearnReadOrientationModel -I f1r2.tar.gz -O model.tar.gz
        subcommand = "LearnReadOrientationModel"
        arguments = [subcommand]
        for f in f1r2_files:
            arguments.extend(["-I", self.strabs(f)])
        arguments.extend(["-O", self.strabs(output_model)])
        return arguments, subcommand, [*f1r2_files], [output_model], None, None, None

    @element
    def readorientation(
        self,
        mutect_element: Element,
        *,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """High-level function for learning read orientation model.

        Creates an Element that learns orientation bias from F1R2 metrics
        collected during Mutect2 runs (useful for FFPE samples).

        Parameters
        ----------
        mutect_element : Element
            Element containing the F1R2 metrics file from a Mutect2 run.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the directory of the
            F1R2 file and extension ``tar.gz``.
        par : ParType | None
            Additional GATK parameters (e.g., Par()).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that learns a read orientation model when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> orientation = gatk.readorientation(mutect_element)
        """
        resolved_tag = mutect_element.tag.bump(
            method=Method.GATK, state=State.MODEL
        ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=mutect_element.f1r2.parent, ext="tar.gz"), out
        )
        output_model_file = resolved_out.file
        runner = self.learn_read_orientation(
            f1r2_tar_gz=mutect_element.f1r2,
            output_model=output_model_file,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "LearnReadOrientationModel")
        key = Element.generate_key(
            resolved_tag,
            self.version_name,
            "LearnReadOrientationModel",
            f1r2=f"{mutect_element.f1r2.stem}",
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=(mutect_element.f1r2,),
            artifacts=ArtifactSet(output_model_file, primary_name="orientation"),
            pres=(mutect_element,),
        )

    ###########################################################################
    # Mutect2
    ###########################################################################

    @staticmethod
    def _realigned_bam(output_vcf: Path | str, tumor_bam: Path | str) -> Path:
        """Name the single BAM after the first tumor in the output directory."""
        return (
            Path(output_vcf).parent / Path(tumor_bam).with_suffix(".realigned.bam").name
        )

    @staticmethod
    def _vcf_index(vcf: Path) -> Path:
        """Return the index path for a plain or compressed VCF."""
        return Path(str(vcf) + (".idx" if vcf.suffix == ".vcf" else ".tbi"))

    @staticmethod
    def _allele_files(alleles: Element | FileSource) -> tuple[Path, Path]:
        """Validate declared artifacts without requiring upstream files to exist yet."""
        if not isinstance(alleles, (Element, FileSource)):
            raise TypeError("alleles must be an Element or FileSource")
        vcf = getattr(alleles, "vcf", None)
        if vcf is None:
            vcf = alleles.artifacts.primary
        index = getattr(alleles, "index", None)
        if not isinstance(vcf, Path) or not vcf.name.endswith((".vcf", ".vcf.gz")):
            raise ValueError("alleles must expose a VCF path via .vcf or .file")
        if not isinstance(index, Path) or index.absolute() != GATK._vcf_index(
            vcf.absolute()
        ):
            raise ValueError(
                "alleles.index must be the VCF path with .tbi (.vcf.gz) or .idx (.vcf) appended"
            )
        return vcf.absolute(), index.absolute()

    @subroutine
    def mutect2_bam(
        self,
        reference: Path | str,
        input_bams_tumor: Mapping[str, Path | str],
        output_vcf: Path | str,
        *,
        input_bams_normal: Mapping[str, Path | str] | None = None,
        targets_padded_bed: Path | str | None = None,
        germline_resource: Path | str | None = None,
        panel_of_normals: Path | str | None = None,
        alleles: Path | str | None = None,
        realigned_out: bool = False,
        f1r2_tar_gz: Path | str | None = None,
        index_off: bool = False,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Run Mutect2 for somatic variant calling.

        Creates a zero-argument callable that runs GATK Mutect2 to call
        somatic mutations from tumor/normal BAM pairs.

        Parameters
        ----------
        reference : Path | str
            Reference genome FASTA file.
        input_bams_tumor : Mapping[str, Path | str]
            Mapping of tumor sample name -> tumor BAM path.
        output_vcf : Path | str
            Output VCF file (will be gzipped).
        input_bams_normal : Mapping[str, Path | str] | None
            Mapping of normal sample name -> normal BAM path (optional).
        targets_padded_bed : Path | str | None
            BED file or interval list restricting calling regions.
        germline_resource : Path | str | None
            Germline resource VCF for filtering.
        panel_of_normals : Path | str | None
            Panel of normals VCF.
        alleles : Path | str | None
            Known variants VCF for force calling.
        realigned_out : bool
            Write one realigned BAM named after the first tumor BAM alongside the VCF.
        f1r2_tar_gz : Path | str | None
            Output file for F1R2 metrics (for orientation model).
        index_off : bool
            If True, do not create an index for the output VCF file. By default,
            an index will be created.
        par : ParType | None
            Use disable_read_filter="NotDuplicateReadFilter" to include duplicates.
            Supports max_reads_per_alignment_start
            (50, zero disables downsampling) and pcr_indel_model (CONSERVATIVE,
            HOSTILE, AGGRESSIVE or NONE).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes Mutect2.

        Examples
        --------
        >>> gatk = GATK()
        >>> mutect = gatk.mutect2_bam(
        ...     reference="genome.fa",
        ...     input_bams_tumor=["tumor.bam"],
        ...     output_vcf="variants.vcf.gz",
        ...     tumor_sample=["TUMOR"],
        ...     normal_sample=["NORMAL"],
        ...     input_bams_normal=["normal.bam"],
        ... )
        >>> mutect()
        """
        # Build command: gatk Mutect2 -R ref.fa -I tumor.bam -I normal.bam ...
        subcommand = "Mutect2"
        arguments = [subcommand, "-R", self.strabs(reference)]
        in_paths = [reference]

        for bam in input_bams_tumor.values():
            arguments.extend(["-I", self.strabs(bam)])
            in_paths.append(bam)
        if input_bams_normal:
            for name, bam in input_bams_normal.items():
                arguments.extend(["-I", self.strabs(bam)])
                arguments.extend(["--normal-sample", name])
                in_paths.append(bam)

        if targets_padded_bed:
            arguments.extend(["-L", self.strabs(targets_padded_bed)])
            in_paths.append(targets_padded_bed)
        if germline_resource:
            arguments.extend(["--germline-resource", self.strabs(germline_resource)])
            in_paths.append(germline_resource)
        if panel_of_normals:
            arguments.extend(["--panel-of-normals", self.strabs(panel_of_normals)])
            in_paths.append(panel_of_normals)
        if alleles is not None:
            arguments.extend(["--alleles", self.strabs(alleles)])
            in_paths.append(alleles)
        outputs = [output_vcf]
        if realigned_out:
            bam = self._realigned_bam(output_vcf, next(iter(input_bams_tumor.values())))
            arguments.extend(["--bam-output", self.strabs(bam)])
            outputs.append(bam)
        if f1r2_tar_gz:
            arguments.extend(["--f1r2-tar-gz", self.strabs(f1r2_tar_gz)])
            outputs.append(f1r2_tar_gz)

        output = self.strabs(output_vcf)
        arguments.extend(["-O", output])
        # by default also calculate an index
        post = self.index_feature_file(output) if not index_off else None
        return arguments, subcommand, in_paths, outputs, None, None, post

    @element
    def mutect2(
        self,
        marked_tumor: MappedElement | Mapping[str, MappedElement],
        reference: Genome,
        *,
        marked_normal: MappedElement | Mapping[str, MappedElement] | None = None,
        bam_indices: Element | Mapping[str, Element] | None = None,
        targets_padded: Element | None = None,
        germline_resource: Element | None = None,
        panel_of_normals: Element | None = None,
        alleles: Element | FileSource | None = None,
        realigned_out: bool = False,
        f1r2_tar_gz: bool = True,
        index_off: bool = False,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """High-level function for somatic variant calling with Mutect2.

        Creates an Element that runs GATK Mutect2 on the BAM file(s) from the
        given MappedElement(s).

        Parameters
        ----------
        marked_tumor : MappedElement | Mapping[str, MappedElement]
            MappedElement(s) representing the tumor sample(s).
        reference : Genome
            Reference genome object containing the FASTA file.
        marked_normal : MappedElement | Mapping[str, MappedElement]
            MappedElement(s) representing the normal sample(s).
        bam_indices : Element | Mapping[str, Element] | None
            Optional BAM-index Element(s), keyed by sample name when multiple
            tumor/normal BAMs are supplied. These prerequisites ensure indexes
            are generated before Mutect2 runs.
        targets_padded : Element | None
            Element with a BED file or interval list restricting calling regions.
        germline_resource : Element | None
            Element with a germline resource VCF for filtering.
        panel_of_normals : Element | None
            Element with a panel of normals VCF.
        alleles : Element | FileSource | None
            Known variants supplied via .vcf or .file and a matching .index.
        realigned_out : bool
            Write one realigned BAM named after the first tumor BAM alongside the VCF.
        f1r2_tar_gz : bool
            If to output a file for F1R2 metrics (for orientation model).
        index_off : bool
            If True, do not create an index for the output VCF file. By default,
            an index will be created.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the directory of the
            tumor BAM file and extension ``vcf.gz``. Force calling and realignment
            use a per-call subdirectory unless a folder is explicitly supplied.
        par : ParType | None
            Use disable_read_filter="NotDuplicateReadFilter" to include duplicates.
            Supports max_reads_per_alignment_start
            (50, zero disables downsampling) and pcr_indel_model (CONSERVATIVE,
            HOSTILE, AGGRESSIVE or NONE).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that executes Mutect2 when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> mutect_element = gatk.mutect2(
        ...     mapped_tumor, genome, marked_normal=mapped_normal
        ... )
        """

        def validate_input(marked_tumor):
            if marked_tumor is None:
                return marked_tumor
            if isinstance(marked_tumor, (Element, Source)):
                marked_tumor = {marked_tumor.tag.root: marked_tumor}
            elif isinstance(marked_tumor, Mapping):
                for element in marked_tumor.values():
                    GATK.check_mapped(element)
            else:
                raise ValueError(
                    f"marked_tumor argument must be an Element with a bam file or a mapping thereof, was {type(marked_tumor)}"  # noqa: E501
                )
            return marked_tumor

        marked_tumor = validate_input(marked_tumor)
        marked_normal = validate_input(marked_normal)
        root = next(iter(marked_tumor))
        input_bams_tumor = {name: item.bam for name, item in marked_tumor.items()}
        pres = tuple(marked_tumor.values())
        inputs = tuple(input_bams_tumor.values())
        input_bams_normal = None
        suffix = ""
        if marked_normal:
            input_bams_normal = {name: item.bam for name, item in marked_normal.items()}
            pres += tuple(marked_normal.values())
            inputs += tuple(input_bams_normal.values())
            suffix = f"_against_{','.join([m.tag.default_name for m in marked_normal.values()])}"  # noqa: E501
        if bam_indices is None:
            indexes: dict[str, Element] = {}
        elif isinstance(bam_indices, Element):
            indexes = {bam_indices.tag.root: bam_indices}
        elif isinstance(bam_indices, Mapping):
            if not all(isinstance(index, Element) for index in bam_indices.values()):
                raise TypeError("Every BAM index must be an Element.")
            indexes = dict(bam_indices)
        else:
            raise TypeError(
                "bam_indices must be an Element, a mapping of Elements, or None."
            )
        required_index_names = set(input_bams_tumor)
        if input_bams_normal:
            required_index_names.update(input_bams_normal)
        if bam_indices is not None:
            missing_indexes = sorted(required_index_names - set(indexes))
            if missing_indexes:
                raise ValueError(
                    f"BAM index Elements are missing for samples: {missing_indexes}."
                )
            selected_indexes = tuple(
                indexes[name] for name in sorted(required_index_names)
            )
            mismatched_indexes = [
                (name, indexes[name].tag.root)
                for name in sorted(required_index_names)
                if indexes[name].tag.root != name
            ]
            if mismatched_indexes:
                raise ValueError(
                    "BAM index tags must match their sample names: "
                    f"{mismatched_indexes}."
                )
            pres += selected_indexes
            inputs += tuple(index.file for index in selected_indexes)
        resolved_tag = ElementTag(
            root=root,
            level=marked_tumor[root].tag.level + 1 if marked_tumor else 1,
            stage=Stage.CALL,
            method=Method.GATK,
            state=State.RAW,
            omics=marked_tumor[root].tag.omics if marked_tumor else None,
        ).resolve(tag)

        allele_path = None
        if alleles is not None:
            allele_path, allele_index = self._allele_files(alleles)
            inputs += (allele_path.resolve(), allele_index.resolve())
            pres += (alleles,)
        tumor_str = ",".join(m.tag.default_name for m in marked_tumor.values())
        key = Element.generate_key(
            resolved_tag,
            self.version_name,
            "Mutect2",
            on=f"{tumor_str}{suffix}",
            normal_samples=tuple(input_bams_normal) if input_bams_normal else None,
            realigned_out=realigned_out or None,
            allele_path=allele_path,
            alleles=alleles.key if alleles is not None else None,
        )
        folder = marked_tumor[root].bam.parent
        if alleles is not None or realigned_out:
            # Distinct keys must also own distinct VCF, stats and BAM paths.
            folder = folder / f"mutect2-{stable_hash(key)[:16]}"
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=folder, ext="vcf.gz"), out
        )
        output = resolved_out.file
        output_index = self._vcf_index(output)
        f1r2 = output.with_suffix(".f1r2.tar.gz") if f1r2_tar_gz else None
        runner = self.mutect2_bam(
            alleles=allele_path,
            realigned_out=realigned_out,
            reference=reference.fasta,
            input_bams_tumor=input_bams_tumor,
            output_vcf=output,
            input_bams_normal=input_bams_normal,
            targets_padded_bed=targets_padded.bed if targets_padded else None,
            germline_resource=(
                germline_resource.snp
                if isinstance(germline_resource, Element)
                else germline_resource
            ),
            panel_of_normals=(
                panel_of_normals.pon
                if isinstance(panel_of_normals, Element)
                else panel_of_normals
            ),
            f1r2_tar_gz=f1r2,
            index_off=index_off,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "Mutect2")
        pres += tuple(
            x
            for x in [targets_padded, germline_resource, panel_of_normals]
            if isinstance(x, Element)
        )
        artifacts = ArtifactSet(output, primary_name="vcf")
        artifacts = artifacts.with_extra(
            "stats", output.with_suffix(output.suffix + ".stats")
        )
        if realigned_out:
            artifacts = artifacts.with_extra("realigned_bam", self._realigned_bam(output, input_bams_tumor[root]))
        if f1r2:
            artifacts = artifacts.with_extra("f1r2", f1r2)
        if not index_off:
            artifacts = artifacts.with_extra("index", output_index)
            if output_index.suffix == ".tbi":
                artifacts = artifacts.with_extra("tbi", output_index)
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            artifacts=artifacts,
            inputs=inputs,
            pres=pres,
        )

    ###########################################################################
    # Mutation Count
    ###########################################################################

    @element
    def create_candidate_vcf(
        self,
        candidate_table: Element,
        reference: Genome,
        *,
        targets: FileSource | None = None,
        tag: TagType | None = None,
        out: OutType | None = None,
    ) -> VcfElement:
        """Create a sites-only VCF and tabix index for the discovery manifest.

        Parameters
        ----------
        candidate_table : Element
            Normalized candidate TSV also used for annotation.
        reference : Genome
            Indexed FASTA reference.
        targets : FileSource or None
            Optional BED restricting full allele spans.
        tag : TagType or None
            Element tag overrides.
        out : OutType or None
            Output location overrides.

        Returns
        -------
        VcfElement
            Indexed BGZF resource for Mutect2.
        """
        table = candidate_table.file
        fasta = Path(reference.fasta).resolve()
        bed = targets.file if targets is not None else None
        resolved = candidate_table.tag.bump(method=Method.GATK).resolve(tag)
        path = (
            OutSpec.from_tag(resolved)
            .resolve(OutSpec(folder=table.parent, stem=table.stem, ext="vcf.gz"), out)
            .file
        )
        if not path.name.endswith(".vcf.gz"):
            raise ValueError("Candidate resource requires .vcf.gz")
        return VcfElement(
            Element.generate_key(
                resolved,
                self.version_name,
                "candidate_vcf",
                on=candidate_table.key,
                reference=fasta,
                targets=bed,
            ),
            candidate_resource(table, fasta, path, bed),
            tag=resolved,
            artifacts=ArtifactSet(
                path, primary_name="vcf", index=self._vcf_index(path)
            ),
            inputs=(table, fasta, Path(str(fasta) + ".fai")) + ((bed,) if bed else ()),
            pres=(candidate_table, targets)
            if targets is not None
            else (candidate_table,),
        )

    @element
    def mutationcount(
        self,
        mutation_table: Element,
        mutect_elements: Sequence[Element],
        *,
        block: str | int,
        discovery: Sequence[Element] = (),
        min_fragment_depth: int | None = None,
        meta_columns: list[str] | None = None,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """Build mutation counts and AF and FRAG_VAF matrices from VCFs.

        Parameters
        ----------
        mutation_table : Element
            Candidate mutation table.
        mutect_elements : Sequence[Element]
            Mutect2 VCF elements, one per sample.
        block : str or int
            Block used to name the outputs.
        min_fragment_depth : int or None
            Optional calibrated minimum for fragment percentages.
        discovery : sequence of Element
            Normalized discovery VCFs matched by sample header.
        meta_columns : list[str] or None
            Additional candidate columns to include in all three outputs.
        tag : TagType or None
            Element tag override.
        out : OutType or None
            Output specification override.
        par : ParType or None
            Reserved parameter overlay.
        cfg : CfgType or None
            Reserved runtime configuration overlay.

        Returns
        -------
        Element
            Deferred mutation counts, event evidence and VAF matrices.
        """
        from mmalignments.services.io import safe_name

        resolved_tag = mutation_table.tag.bump(
            stage=Stage.QUANT, method=Method.GATK, state=State.COUNT, omics=Omics.DNA
        ).resolve(tag)
        stem = f"{safe_name(block)}"
        matrix_stem = f"{stem}_vaf_matrix"
        counts_stem = FileSpec(f"{stem}_mutation_counts", "tsv")

        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(
                folder=mutation_table.file.parent,
                stem=matrix_stem,
                ext="tsv",
                additional_output={
                    "evidence": FileSpec(f"{stem}_events", "tsv"),
                    "counts": counts_stem,
                    "frag_vaf_matrix": FileSpec(f"{stem}_frag_vaf_matrix", "tsv"),
                },
            ),
            out,
        )
        determinants = (
            "stage_evidence_qc_v3",
            f"min_fragment_depth={min_fragment_depth}",
            *dict.fromkeys(meta_columns or ()),
        )
        key = Element.generate_key(
            resolved_tag,
            self.version_name,
            f"mutationcount_{safe_name(block)}",
        )
        pres = (mutation_table, *mutect_elements, *discovery)
        artifacts = ArtifactSet.from_outspec(resolved_out)

        runner = self.count_vaf_from_vcf(
            [el.file for el in mutect_elements],
            mutation_table.file,
            matrix_path=artifacts.primary.resolve(),
            counts_path=artifacts["counts"].resolve(),
            discovery_paths=[el.file for el in discovery],
            min_fragment_depth=min_fragment_depth,
            evidence_path=artifacts["evidence"].resolve(),
            compact=True,
            frag_matrix_path=artifacts["frag_vaf_matrix"].resolve(),
            meta_columns=meta_columns,
        )

        return Element(
            key,
            runner,
            tag=resolved_tag,
            artifacts=artifacts,
            determinants=determinants,
            inputs=(mutation_table.file,),
            pres=pres,
        )

    def count_vaf_from_vcf(
        self,
        mutect_paths: Sequence[Path],
        mutation_table: Path,
        matrix_path: Path,
        counts_path: Path,
        *,
        discovery_paths: Sequence[Path] = (),
        min_fragment_depth: int | None = None,
        evidence_path: Path | None = None,
        compact: bool = False,
        frag_matrix_path: Path | None = None,
        meta_columns: list[str] | None = None,
    ) -> Runnable:
        """Write candidate-by-sample VAF and long-form counts from Mutect2 VCFs.

        Supply one VCF per sample. Candidates require block, mutation_id,
        chrom, pos, ref, and alt columns. Matching uses chrom, pos, ref, and
        each individual ALT allele. Filtered calls retain their measurements.
        force_pass reflects site PASS. Optional called_<sample> flags are
        reported separately as historical_call. Read counts use AD. Both
        matrices and counts use percentages. af_percent is Mutect2 AF and
        vaf_percent is pre-split FRAG_VAF (ALT FAD / total FAD). Missing
        measurements and undefined fragment frequencies are blank.

        Parameters
        ----------
        mutect_paths : Sequence[Path]
            Mutect2 VCF paths, one per sample.
        mutation_table : Path
            Candidate mutation table.
        matrix_path : Path
            Destination for the AF matrix.
        counts_path : Path
            Destination for the long-form counts.
        min_fragment_depth : int or None
            Preserve counts below this depth but suppress fragment percentages.
        discovery_paths : sequence of Path
            Optional discovery VCFs.
        evidence_path : Path or None
            All emitted alleles from both stages.
        compact : bool
            Use the workflow reporting schema. Standalone callers retain all
            raw measurements by default.
        frag_matrix_path : Path or None
            Destination for the fragment VAF matrix. Defaults to a sibling of
            matrix_path with a frag_vaf_matrix suffix in the filename stem.
        meta_columns : list[str] or None
            Additional columns from the candidate table, in output order.

        Returns
        -------
        Runnable
            Deferred writer for matrices, counts and optional event evidence.
        """
        if min_fragment_depth is not None and min_fragment_depth < 1:
            raise ValueError("Minimum fragment depth must be positive")
        if frag_matrix_path is None:
            prefix = matrix_path.stem.removesuffix("vaf_matrix")
            if prefix == matrix_path.stem:
                prefix += "_"
            frag_matrix_path = matrix_path.with_name(
                f"{prefix}frag_vaf_matrix{matrix_path.suffix}"
            )
        output_paths = (matrix_path, counts_path, frag_matrix_path) + (
            (evidence_path,) if evidence_path is not None else ()
        )
        if len({path.resolve() for path in output_paths}) != len(output_paths):
            raise ValueError("Matrix, counts and evidence paths must differ.")

        metadata = tuple(meta_columns or ())

        def call() -> None:
            allele_columns = ["chrom", "pos", "ref", "alt"]
            variant_columns = ["block", "mutation_id", *allele_columns]
            import pandas as pd

            count_columns = [
                "sample",
                *_CALL_HISTORY,
                *_MEASURES,
                *("discovery_" + name for name in _MEASURES),
            ]
            collisions = set(metadata).intersection(count_columns)
            if collisions:
                raise ValueError(
                    "Metadata columns conflict with count columns: "
                    f"{sorted(collisions)}"
                )
            output_columns = list(dict.fromkeys([*variant_columns, *metadata]))
            read_options = (
                {} if mutation_table.suffix == ".parquet" else {"dtype": {"chrom": str}}
            )
            candidates = read_frame(mutation_table, **read_options).reset_index(
                drop=True
            )
            missing = set(output_columns) - set(candidates.columns)
            if missing:
                raise ValueError(
                    f"Candidate table {mutation_table} is missing columns: "
                    f"{sorted(missing)}"
                )
            candidate_keys = list(
                candidates[allele_columns]
                .astype({"chrom": str, "pos": int})
                .itertuples(index=False, name=None)
            )
            wanted = set(candidate_keys)
            matrix = candidates[output_columns].copy()
            frag_matrix = matrix.copy()
            counts = []

            events = []

            def load(path: Path, stage: str) -> tuple[str, dict[Allele, Metrics]]:
                vcf = read_vcf(path)
                if len(vcf.columns) != 10:
                    raise ValueError(f"Expected one Mutect2 sample in {path}")
                sample = vcf.columns[9]
                observed = _candidate_allele_metrics(
                    vcf, sample, None, path, min_fragment_depth
                )
                if evidence_path is not None:
                    for key, data in observed.items():
                        events.append(
                            [
                                stage,
                                sample,
                                *key,
                                key in wanted,
                                *(
                                    data.get(name)
                                    for name in _MEASURES
                                    if name not in {"representation", "related_events"}
                                ),
                            ]
                        )
                return sample, observed

            previous = {}
            for path in discovery_paths:
                name, records = load(path, "discovery")
                if name in previous:
                    raise ValueError(f"Duplicate discovery sample {name}")
                previous[name] = records
            for vcf_path in mutect_paths:
                sample, observations = load(vcf_path, "force")
                if sample in matrix.columns:
                    raise ValueError(
                        f"Duplicate or reserved sample name {sample!r} in {vcf_path}"
                    )
                if discovery_paths and sample not in previous:
                    raise ValueError(f"No discovery VCF for {sample}")
                prior = previous.pop(sample, {})
                sample_counts = candidates[output_columns].copy()
                sample_counts["sample"] = sample
                called_column = f"called_{sample}"
                metrics = pd.DataFrame(
                    [
                        {
                            **reconcile(key, observations),
                            **{
                                "discovery_" + name: value
                                for name, value in reconcile(key, prior).items()
                            },
                            "historical_call": key in prior
                            if discovery_paths
                            else None,
                        }
                        for key in candidate_keys
                    ],
                    columns=count_columns[1:],
                ).convert_dtypes()
                if not discovery_paths and called_column in candidates:
                    metrics["historical_call"] = candidates[called_column]
                metrics["discovery_emitted"] = [
                    key in prior if discovery_paths else None for key in candidate_keys
                ]
                metrics["force_emitted"] = [
                    key in observations for key in candidate_keys
                ]
                metrics["discovery_pass"] = metrics["discovery_called_by_mutect"]
                metrics["discovery_filter"] = metrics["discovery_mutect_filter"]
                metrics["force_pass"] = metrics["called_by_mutect"]
                metrics["force_filter"] = metrics["mutect_filter"]
                metrics["force_allele_pass"] = metrics["allele_pass"]
                matrix[sample] = metrics["af_percent"]
                frag_matrix[sample] = metrics["vaf_percent"]
                counts.append(
                    sample_counts.join(metrics)[output_columns + count_columns]
                )
            if previous:
                raise ValueError(f"No force VCF for {sorted(previous)}")
            if evidence_path is not None:
                write_frame(
                    pd.DataFrame(
                        events,
                        columns=[
                            "stage",
                            "sample",
                            *allele_columns,
                            "requested_exact",
                            *(
                                name
                                for name in _MEASURES
                                if name not in {"representation", "related_events"}
                            ),
                        ],
                    ),
                    evidence_path,
                    index=False,
                )
            count_table = (
                pd.concat(counts, ignore_index=True)
                if counts
                else pd.DataFrame(columns=output_columns + count_columns)
            )
            write_frame(matrix, matrix_path, index=False)
            write_frame(frag_matrix, frag_matrix_path, index=False)
            if compact:
                count_table = _compact_counts(count_table)
            write_frame(count_table, counts_path, index=False)

        return Runnable(
            call,
            display=CallSpec(
                path=(
                    "gatk",
                    "count_vaf_from_vcf",
                ),
            ).render(),
        )

    @element
    def assess_measurements(
        self,
        counts: Element,
        *,
        block: str | int,
        fold: float = 3.0,
        delta_pp: float = 0.1,
        tag: TagType | None = None,
        out: OutType | None = None,
    ) -> Element:
        """Check candidate measurements and retain a separate warning table.

        Parameters
        ----------
        counts : Element
            Mutation counts and matrices.
        block : str or int
            Report prefix.
        fold : float
            Minimum fold discrepancy for a frequency warning.
        delta_pp : float
            Minimum absolute difference in percentage points for that warning.
        tag : TagType or None
            Identity overrides.
        out : OutType or None
            Output location overrides.

        Returns
        -------
        Element
            Detailed QC, warnings and read frequency matrix.
        """
        from math import isfinite

        from mmalignments.services.io import safe_name

        if not (isfinite(fold) and fold > 1 and isfinite(delta_pp) and delta_pp > 0):
            raise ValueError(
                "Require fold > 1 and a positive percentage point difference"
            )
        source = counts.artifacts["counts"].resolve()
        name = safe_name(block)
        resolved = counts.tag.bump(flag="measurement_qc").resolve(tag)
        spec = OutSpec(
            folder=source.parent,
            stem=f"{name}_measurement_qc",
            ext="tsv",
            additional_output={
                "warnings": FileSpec(f"{name}_qc_warnings", "tsv"),
                "read_matrix": FileSpec(f"{name}_read_vaf_matrix", "tsv"),
            },
        ).resolve(out)
        files = ArtifactSet.from_outspec(spec)
        runner = self.measurement_qc_runner(
            source,
            files.primary.resolve(),
            files["warnings"].resolve(),
            files["read_matrix"].resolve(),
            fold,
            delta_pp,
        )
        return Element(
            Element.generate_key(resolved, self.version_name, f"measurement_qc_{name}"),
            runner,
            tag=resolved,
            artifacts=files,
            inputs=(source,),
            pres=(counts,),
            determinants=(f"fold={fold}", f"delta_pp={delta_pp}"),
        )

    def measurement_qc_runner(
        self,
        source: Path,
        output: Path,
        warnings_path: Path,
        matrix: Path,
        fold: float,
        delta_pp: float,
    ) -> Runnable:
        """Prepare per-measurement consistency checks.

        Parameters
        ----------
        source : Path
            Counts TSV.
        output : Path
            Complete QC table.
        warnings_path : Path
            Measurements with warnings.
        matrix : Path
            Read percentages by sample.
        fold : float
            Minimum ratio.
        delta_pp : float
            Minimum difference in percentage points.

        Returns
        -------
        Runnable
            Deferred TSV writer.
        """

        def run() -> None:
            import pandas as pd

            data = _report_frame(source)
            rows = [_quality(row, fold, delta_pp) for row in data.to_dict("records")]
            keys = list(_quality({"ref": "", "alt": ""}, fold, delta_pp))
            frame = data.join(pd.DataFrame(rows, columns=keys))
            write_frame(frame, output, index=False)
            write_frame(
                frame.loc[frame["qc_warnings"].ne("")], warnings_path, index=False
            )
            metadata = list(data.columns[: data.columns.get_loc("sample")])
            wide = (
                data[metadata]
                .drop_duplicates("mutation_id")
                .set_index("mutation_id", drop=False)
            )
            for sample, group in data.groupby("sample", sort=False):
                if sample in metadata or group["mutation_id"].duplicated().any():
                    raise ValueError(f"Ambiguous measurement matrix for {sample}")
                wide[sample] = group.set_index("mutation_id")["read_vaf_percent"]
            write_frame(wide.reset_index(drop=True), matrix, index=False)

        return Runnable(run, display=f"Assess mutation measurements in {source}")

    @element
    def assessment_report(
        self,
        evaluation: Element,
        *,
        block: str | int,
        mutect_elements: Sequence[Element] = (),
        rules: AssessmentRules = AssessmentRules(),
        tag: TagType | None = None,
        out: OutType | None = None,
    ) -> Element:
        """Add a reviewed reporting branch without replacing cached analyses.

        Parameters
        ----------
        evaluation : Element
            Existing evaluation containing both rounds of Mutect2 evidence.
        block : str or int
            Sample group used as the filename prefix.
        mutect_elements : sequence of Element
            Normalized force calls for optional STR annotations.
        rules : AssessmentRules
            Reporting thresholds.
        tag : TagType or None
            Identity overrides.
        out : OutType or None
            Output location overrides.

        Returns
        -------
        Element
            Revised results and a printable customer guide.
        """
        from mmalignments.services.io import safe_name

        name = safe_name(block)
        source = evaluation.file.resolve()
        paths = tuple(el.file.resolve() for el in mutect_elements)
        resolved = evaluation.tag.bump(flag="assessment_report").resolve(tag)
        files = ArtifactSet.from_outspec(
            OutSpec(
                folder=source.parent / "assessment",
                stem=f"{name}_variant_evaluation",
                ext="tsv",
                additional_output={
                    "selected": FileSpec(f"{name}_mutation_counts_selected", "tsv"),
                    "summary": FileSpec(f"{name}_variant_summary", "tsv"),
                    "workbook": FileSpec(f"{name}_mutations", "xlsx"),
                    "plots": FileSpec(f"{name}_report", "html"),
                    "methods": FileSpec(f"{name}_assessment_rules", "html"),
                },
            ).resolve(out)
        )
        if set(files.files).intersection((source, *paths)):
            raise ValueError("Reviewed output must differ from the existing evaluation")
        return Element(
            Element.generate_key(
                resolved, self.version_name, f"assessment_report_{name}"
            ),
            self.assessment_report_runner(source, files, str(block), paths, rules),
            tag=resolved,
            artifacts=files,
            pres=(evaluation, *mutect_elements),
            inputs=(source, *paths),
            determinants=("support_review_v2", repr(rules)),
        )

    def assessment_report_runner(
        self,
        source: Path,
        files: ArtifactSet,
        block: str,
        paths: Sequence[Path],
        rules: AssessmentRules,
    ) -> Runnable:
        """Prepare customer results from the existing evaluation and caller annotations.

        Parameters
        ----------
        source : Path
            Existing evaluation TSV.
        files : ArtifactSet
            Output tables, workbook and HTML files.
        block : str
            Group label.
        paths : sequence of Path
            Normalized Mutect2 files for short indel context.
        rules : AssessmentRules
            Thresholds shared by evaluation and documentation.

        Returns
        -------
        Runnable
            Deferred reporting step.
        """
        from mmalignments.services.dependencies import depends

        @depends(
            _review_table,
            _review_measurement,
            _agreement,
            _repeat_flags,
            _methods_notes,
            _write_methods,
        )
        def run() -> None:
            frame = _review_table(_report_frame(source), rules, paths)
            for column in ("hgvs_g", "hgvs_c", "hgvs_p"):
                if column not in frame:
                    frame[column] = None
            frame["fragment_vaf_percent"] = frame["vaf_percent"]
            frame["mutect_af_percent"] = frame["af_percent"]
            selected = frame.reindex(
                columns=[
                    "sample",
                    *_CALL_HISTORY,
                    "chrom",
                    "pos",
                    "ref",
                    "alt",
                    "hgvs_g",
                    "hgvs_c",
                    "hgvs_p",
                    "predicted_effect",
                    "ref_count",
                    "alt_count",
                    "depth",
                    "ref_fragment_count",
                    "alt_fragment_count",
                    "fragment_depth",
                    "read_vaf_percent",
                    "fragment_vaf_percent",
                    "mutect_af_percent",
                    "confident",
                    "assessment",
                    "frequency_reliable",
                    "frequency_assessment",
                    "reason",
                ]
            ).copy()
            for column in (
                "read_vaf_percent",
                "fragment_vaf_percent",
                "mutect_af_percent",
            ):
                selected[column] = selected[column].map(
                    lambda x: float(f"{x:.6g}"), na_action="ignore"
                )
            summary = _variant_summary(frame, None)
            summary = summary.drop(
                columns=[c for c in summary if c.startswith("parental_")]
            )
            notes = _methods_notes(rules)
            write_frame(_evaluation_columns(frame), files.primary.resolve(), index=False)
            write_frame(selected, files["selected"].resolve(), index=False)
            write_frame(summary, files["summary"].resolve(), index=False)
            _write_methods(files["methods"].resolve(), block, frame, notes)
            _customer_reports(
                frame,
                selected,
                summary,
                files,
                rules.snv.depth,
                rules.snv.fragments,
                rules.standard_percent,
                guide=notes,
            )

        return Runnable(run, display=f"Review sequencing support for {block}")

    @element
    def evaluate_variants(
        self,
        qc: Element,
        *,
        block: str | int,
        parental_sample: str | None = None,
        min_depth: int = 100,
        min_alt: int = 20,
        min_percent: float = 5.0,
        tag: TagType | None = None,
        out: OutType | None = None,
    ) -> Element:
        """Summarize sequencing support using configurable review thresholds.

        Parameters
        ----------
        qc : Element
            Output of assess_measurements.
        block : str or int
            Report prefix.
        parental_sample : str or None
            Biological baseline, if known.
        min_depth : int
            Minimum informative fragments for strong support.
        min_alt : int
            Minimum supporting fragments for strong support.
        min_percent : float
            Minimum fragment percentage for strong support. These review
            defaults have no calibrated diagnostic or detection-limit meaning.
        tag : TagType or None
            Identity overrides.
        out : OutType or None
            Output location overrides.

        Returns
        -------
        Element
            Per-sample evaluations, selected columns and per-variant summary.
        """
        from mmalignments.services.io import safe_name

        if min_depth < 1 or min_alt < 1 or not 0 < min_percent <= 100:
            raise ValueError("Invalid sequencing support thresholds")
        name = safe_name(block)
        source = qc.file.resolve()
        resolved = qc.tag.bump(flag="variant_evaluation").resolve(tag)
        files = ArtifactSet.from_outspec(
            OutSpec(
                folder=source.parent,
                stem=f"{name}_variant_evaluation",
                ext="tsv",
                additional_output={
                    "selected": FileSpec(f"{name}_mutation_counts_selected", "tsv"),
                    "summary": FileSpec(f"{name}_variant_summary", "tsv"),
                    "workbook": FileSpec(f"{name}_mutations", "xlsx"),
                    "plots": FileSpec(f"{name}_report", "html"),
                },
            ).resolve(out)
        )
        runner = self.variant_evaluation_runner(
            source, files, parental_sample, min_depth, min_alt, min_percent
        )
        return Element(
            Element.generate_key(
                resolved, self.version_name, f"variant_evaluation_{name}"
            ),
            runner,
            tag=resolved,
            artifacts=files,
            pres=(qc,),
            inputs=(source,),
            determinants=(
                f"baseline={parental_sample}",
                f"depth={min_depth}",
                f"alt={min_alt}",
                f"percent={min_percent}",
            ),
        )

    def variant_evaluation_runner(
        self,
        source: Path,
        files: ArtifactSet,
        parental_sample: str | None,
        min_depth: int,
        min_alt: int,
        min_percent: float,
    ) -> Runnable:
        """Prepare customer tables and a technical assessment.

        Parameters
        ----------
        source : Path
            QC table.
        files : ArtifactSet
            Declared report paths.
        parental_sample : str or None
            Optional baseline sample ID.
        min_depth : int
            Fragment depth review threshold.
        min_alt : int
            Supporting fragment review threshold.
        min_percent : float
            Frequency review threshold in percent.

        Returns
        -------
        Runnable
            Deferred report writer.
        """

        def run() -> None:
            import pandas as pd

            data = _report_frame(source)
            if (
                parental_sample
                and len(data)
                and parental_sample not in set(data["sample"])
            ):
                raise ValueError(f"Unknown baseline sample {parental_sample}")
            decisions = [
                _assessment(row, min_depth, min_alt, min_percent)
                for row in data.to_dict("records")
            ]
            frame = data.join(
                pd.DataFrame(
                    decisions,
                    columns=[
                        "evidence_status",
                        "quantification_status",
                        "confident",
                        "reason",
                    ],
                )
            ).copy()
            frame["predicted_effect"] = frame.get(
                "vep_consequence", pd.Series(index=frame.index, dtype=str)
            ).map(_predicted_effect)
            frame["fragment_vaf_percent"] = frame["vaf_percent"]
            frame["mutect_af_percent"] = frame["af_percent"]
            selected = frame.reindex(
                columns=[
                    "sample",
                    *_CALL_HISTORY,
                    "chrom",
                    "pos",
                    "ref",
                    "alt",
                    "hgvs_g",
                    "hgvs_c",
                    "hgvs_p",
                    "predicted_effect",
                    "ref_count",
                    "alt_count",
                    "depth",
                    "ref_fragment_count",
                    "alt_fragment_count",
                    "fragment_depth",
                    "read_vaf_percent",
                    "fragment_vaf_percent",
                    "mutect_af_percent",
                    "confident",
                    "assessment",
                    "reason",
                ]
            ).copy()
            selected["assessment"] = frame["evidence_status"].map(
                {
                    "strong_support": "Strong sequencing support",
                    "limited_support": "Needs confirmation",
                    "conflicting_support": "Conflicting evidence",
                    "no_alt_support": "No supporting fragments",
                    "unevaluated": "Unable to assess",
                }
            )
            summary = _variant_summary(frame, parental_sample)
            for column in ("read_vaf_percent", "fragment_vaf_percent", "mutect_af_percent"):
                selected[column] = selected[column].map(
                    lambda value: float(f"{value:.6g}") if pd.notna(value) else None
                )
            write_frame(frame, files.primary.resolve(), index=False)
            write_frame(selected, files["selected"].resolve(), index=False)
            write_frame(summary, files["summary"].resolve(), index=False)
            _customer_reports(
                frame, selected, summary, files, min_depth, min_alt, min_percent
            )

        return Runnable(run, display=f"Evaluate variants from {source}")

    ###########################################################################
    # Pileup Summaries
    ###########################################################################

    @subroutine
    def get_pileup_summaries(
        self,
        input_bam: Path | str,
        variant_sites: Path | str,
        output_table: Path | str,
        *,
        intervals: Path | str | None = None,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Get pileup summaries for contamination estimation.

        Creates a zero-argument callable that calculates allele counts at
        common variant sites for contamination estimation.

        Parameters
        ----------
        input_bam : Path | str
            Input BAM file.
        variant_sites : Path | str
            VCF of common variant sites (e.g., gnomAD).
        output_table : Path | str
            Output pileup table.
        intervals : Path | str | None
            BED file or interval list restricting regions.
        par : ParType | None
            Additional GATK parameters (e.g., Par()).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes GetPileupSummaries.

        Examples
        --------
        >>> gatk = GATK()
        >>> pileup = gatk.get_pileup_summaries(
        ...     input_bam="tumor.bam",
        ...     variant_sites="common_variants.vcf.gz",
        ...     output_table="tumor_pileup.table",
        ... )
        >>> pileup()
        """
        # gatk GetPileupSummaries -I input.bam -V sites.vcf -O output.table
        subcommand = "GetPileupSummaries"
        arguments = [
            subcommand,
            "-I",
            self.strabs(input_bam),
            "-V",
            self.strabs(variant_sites),
            "-O",
            self.strabs(output_table),
        ]
        if intervals:
            arguments.extend(["-L", self.strabs(intervals)])

        in_paths = [input_bam, variant_sites]
        if intervals:
            in_paths.append(intervals)
        return arguments, subcommand, in_paths, [output_table], None, None, None

    @element
    def pilesum(
        self,
        mapped: MappedElement,
        known_variants: Element | Path | str,
        targets_padded: Element | Path | str,
        *,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """High-level function for pileup summaries for contamination estimation.

        Creates an Element that calculates allele counts at common variant
        sites for contamination estimation.

        Parameters
        ----------
        mapped : MappedElement
            MappedElement containing the BAM file and name.
        known_variants : Element | Path | str
            Element or file with VCF of common variant sites (e.g., gnomAD).
        targets_padded : Element | Path | str
            Element or file with a BED file or interval list restricting regions.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the directory of the
            input BAM and extension ``table``.
        par : ParType | None
            Additional GATK parameters (e.g., Par()).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that executes GetPileupSummaries when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> pileup_element = gatk.pilesum(mapped, known_variants, targets_padded)
        """
        input_bam = Path(mapped.bam)
        resolved_tag = mapped.tag.bump(
            stage=Stage.CALL, method=Method.GATK, state=State.PILE
        ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=input_bam.parent, ext="table"), out
        )
        output_table = resolved_out.file
        variant_sites = (
            known_variants.vcf
            if isinstance(known_variants, Element)
            else Path(known_variants)
        )
        intervals = (
            targets_padded.bed
            if isinstance(targets_padded, Element)
            else Path(targets_padded)
        )

        runner = self.get_pileup_summaries(
            input_bam=input_bam,
            variant_sites=variant_sites,
            output_table=output_table,
            intervals=intervals,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "GetPileupSummaries")
        pres = (mapped,)
        if isinstance(known_variants, Element):
            pres += (known_variants,)
        if isinstance(targets_padded, Element):
            pres += (targets_padded,)
        key = Element.generate_key(
            resolved_tag, self.version_name, "GetPileupSummaries", input=mapped.bam.stem
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=(input_bam, variant_sites, intervals),
            artifacts=ArtifactSet(output_table.absolute(), primary_name="pileup"),
            pres=pres,
        )

    ###########################################################################
    # Contamination
    ###########################################################################

    @subroutine
    def calculate_contamination(
        self,
        tumor_pileup: Path | str,
        output_table: Path | str,
        *,
        normal_pileup: Path | str | None = None,
        output_segments: Path | str | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Calculate contamination from pileup summaries.

        Creates a zero-argument callable that estimates cross-sample
        contamination from pileup tables.

        Parameters
        ----------
        tumor_pileup : Path | str
            Tumor pileup table from GetPileupSummaries.
        output_table : Path | str
            Output contamination table.
        normal_pileup : Path | str | None
            Normal pileup table (optional).
        output_segments : Path | str | None
            Output tumor segmentation table (optional).
        par : ParType | None
            Additional GATK parameters (e.g., Par()).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes CalculateContamination.

        Examples
        --------
        >>> gatk = GATK()
        >>> contamination = gatk.calculate_contamination(
        ...     tumor_pileup="tumor_pileup.table",
        ...     output_table="contamination.table",
        ... )
        >>> contamination()
        """
        # gatk CalculateContamination -I tumor_pileup -O contamination.table
        subcommand = "CalculateContamination"
        arguments = [
            subcommand,
            "-I",
            self.strabs(tumor_pileup),
            "-O",
            self.strabs(output_table),
        ]
        if normal_pileup:
            arguments.extend(["-matched", self.strabs(normal_pileup)])
        if output_segments:
            arguments.extend(["--tumor-segmentation", self.strabs(output_segments)])

        in_paths = [tumor_pileup]
        if normal_pileup:
            in_paths.append(normal_pileup)
        out_paths = [output_table]
        if output_segments:
            out_paths.append(output_segments)
        return arguments, subcommand, in_paths, out_paths, None, None, None

    @element
    def contamination(
        self,
        tumor_pileup: Element,
        *,
        normal_pileup: Element | None = None,
        output_segments: Path | str | None = None,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """High-level function for contamination estimation.

        Creates an Element that estimates cross-sample contamination from
        pileup tables.

        Parameters
        ----------
        tumor_pileup : Element
            Element containing the tumor pileup table from GetPileupSummaries.
        normal_pileup : Element | None
            Element containing the normal pileup table (optional).
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the directory of the
            tumor pileup table and extension ``table``.
        output_segments : Path | str | None
            Output tumor segmentation table (optional).
        par : ParType | None
            Additional GATK parameters (e.g., Par()).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that executes CalculateContamination when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> contamination_element = gatk.contamination(tumor_pileup)
        """
        tumor_table = tumor_pileup.pileup
        normal_table = normal_pileup.pileup if normal_pileup else None
        resolved_tag = tumor_pileup.tag.bump(
            root=f"{tumor_pileup.name}.contamination",
            stage=Stage.CALL,
            method=Method.GATK,
            state=State.MODEL,
        ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=tumor_table.parent, ext="table"), out
        )
        output_table = resolved_out.file.absolute()

        runner = self.calculate_contamination(
            tumor_pileup=tumor_table,
            output_table=output_table,
            normal_pileup=normal_table,
            output_segments=output_segments,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "CalculateContamination")
        pres = [tumor_pileup]
        inputs = [tumor_table]
        if normal_pileup:
            pres.append(normal_pileup)
            inputs.append(normal_table)
        params_str = tumor_pileup.key
        if normal_pileup:
            params_str += f"_vs_{normal_pileup.key}"
        key = Element.generate_key(
            resolved_tag, self.version_name, "CalculateContamination", params=params_str
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=tuple(inputs),
            artifacts=ArtifactSet(output_table, primary_name="contamination"),
            pres=tuple(pres),
        )

    ###########################################################################
    # Filter Mutect Calls
    ###########################################################################

    @subroutine
    def filter_mutect_calls(
        self,
        reference: Path | str,
        input_vcf: Path | str,
        output_vcf: Path | str,
        *,
        contamination: Path | str | None = None,
        orientation: Path | str | None = None,
        tumor_segmentation: Path | str | None = None,
        stats: Path | str | None = None,
        index_off: bool = False,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Filter Mutect2 calls using contamination and orientation models.

        Creates a zero-argument callable that applies GATK filtering to
        Mutect2 VCF output.

        Parameters
        ----------
        reference : Path | str
            Reference genome FASTA file.
        input_vcf : Path | str
            Unfiltered Mutect2 VCF.
        output_vcf : Path | str
            Filtered output VCF.
        contamination : Path | str | None
            Contamination table from CalculateContamination.
        orientation : Path | str | None
            Read orientation model from LearnReadOrientationModel.
        tumor_segmentation : Path | str | None
            Tumor segmentation table from CalculateContamination.
        stats : Path | str | None
            Stats file from Mutect2.
        index_off : bool
            If True, do not create an index for the output VCF file. By default,
            an index will be created.
        par : ParType | None
            Supports unique_alt_read_count (0), min_median_read_position (1),
            min_median_base_quality (20) and min_median_mapping_quality (-1, the GATK 4.7 default).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes FilterMutectCalls.

        Examples
        --------
        >>> gatk = GATK()
        >>> filter_calls = gatk.filter_mutect_calls(
        ...     reference="genome.fa",
        ...     input_vcf="unfiltered.vcf.gz",
        ...     output_vcf="filtered.vcf.gz",
        ... )
        >>> filter_calls()
        """
        # Build command: gatk FilterMutectCalls -R ref.fa -V input.vcf -O output.vcf
        subcommand = "FilterMutectCalls"
        arguments = [
            subcommand,
            "-R",
            self.strabs(reference),
            "-V",
            self.strabs(input_vcf),
            "-O",
            self.strabs(output_vcf),
        ]
        if contamination:
            arguments.extend(["--contamination-table", self.strabs(contamination)])
        if orientation is not None:
            warnings.warn(
                "orientation models are discouraged for amplicon sequencing. "
                "Did you do an AmpliconSeq?",
                stacklevel=3,
            )
            arguments.extend(["--orientation-bias-artifact-priors", self.strabs(orientation)])
        if tumor_segmentation:
            arguments.extend(["--tumor-segmentation", self.strabs(tumor_segmentation)])
        if stats:
            arguments.extend(["--stats", self.strabs(stats)])
        in_paths = [reference, input_vcf]
        if contamination:
            in_paths.append(contamination)
        if orientation:
            in_paths.append(orientation)
        if tumor_segmentation:
            in_paths.append(tumor_segmentation)
        post = self.index_feature_file(output_vcf, cfg=cfg) if not index_off else None
        return arguments, subcommand, in_paths, [output_vcf], None, None, post

    @element
    def filter(
        self,
        mutect_element: Element,
        reference: Genome,
        *,
        contamination: Element | None = None,
        orientation: Element | None = None,
        tumor_segmentation: Element | None = None,
        tag: TagType | None = None,
        out: OutType | None = None,
        index_off: bool = False,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """High-level function for filtering Mutect2 calls.

        Creates an Element that applies GATK filtering to Mutect2 VCF output.

        Parameters
        ----------
        mutect_element : Element
            Element containing the unfiltered Mutect2 VCF.
        contamination : Element | None
            Element containing the contamination table from CalculateContamination.
        orientation : Element | None
            Element containing the read orientation model from LearnReadOrientationModel
        tumor_segmentation : Element | None
            Element containing the tumor segmentation table from CalculateContamination.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the directory of the
            input VCF and extension ``vcf.gz``.
        index_off : bool
            If True, do not create an index for the output VCF file. By default,
            an index will be created.
        par : ParType | None
            Supports unique_alt_read_count (0), min_median_read_position (1),
            min_median_base_quality (20) and min_median_mapping_quality (-1, the GATK 4.7 default).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that executes FilterMutectCalls when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> filter_element = gatk.filter(mutect_element)
        """
        input_vcf = mutect_element.vcf
        stats = mutect_element.artifacts["stats"].resolve()
        resolved_tag = mutect_element.tag.bump(state=State.FILTER).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=input_vcf.parent, ext="vcf.gz"), out
        )
        output_vcf = resolved_out.file.absolute()

        runner = self.filter_mutect_calls(
            reference=reference.fasta,
            input_vcf=input_vcf,
            output_vcf=output_vcf,
            contamination=(contamination.contamination if contamination else None),
            orientation=orientation.orientation if orientation else None,
            tumor_segmentation=(
                tumor_segmentation.segments if tumor_segmentation else None
            ),
            stats=stats,
            index_off=index_off,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "FilterMutectCalls")
        pres = [mutect_element]
        inputs = [input_vcf]
        if contamination:
            pres.append(contamination)
            inputs.append(contamination.contamination)
        if orientation:
            pres.append(orientation)
            inputs.append(orientation.orientation)
        if tumor_segmentation:
            pres.append(tumor_segmentation)
            inputs.append(tumor_segmentation.segments)

        con = contamination.key if contamination else None
        ori = orientation.key if orientation else None
        seg = tumor_segmentation.key if tumor_segmentation else None
        key = Element.generate_key(
            resolved_tag,
            self.version_name,
            "FilterMutectCalls",
            on=mutect_element.key,
            contamination=con,
            orientation=ori,
            segmentation=seg,
        )
        artifacts = ArtifactSet(output_vcf, primary_name="vcf")
        if not index_off:
            artifacts = artifacts.with_extra("index", self._vcf_index(output_vcf))
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=tuple(inputs),
            artifacts=artifacts,
            pres=tuple(pres),
        )

    ###########################################################################
    # BQSR
    ###########################################################################

    @subroutine
    def basecalibrate_bam(
        self,
        reference: Path | str,
        sequence_dictionary: Path | str,
        input_bams: list[Path | str],
        output_table: Path | str,
        known_sites: Path | str | list[Path | str] | None = None,
        intervals: Path | str | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Run GATK BaseRecalibrator on BAM file(s).

        Creates a zero-argument callable that computes a BQSR recalibration
        table from one or more input BAMs.

        Parameters
        ----------
        reference : Path | str
            Reference genome FASTA file.
        sequence_dictionary: Path | str
            Reference sequence dictionary file (e.g., .dict from Picard).
        input_bams : list[Path | str]
            List of input BAM files.
        output_table : Path | str
            Output recalibration table file.
        known_sites : Path | str | list[Path | str] | None
            Known variant sites for BQSR. Can be a single VCF or a list.
        intervals : Path | str | None
            BED file or interval list restricting regions.
        par : ParType | None
            Additional GATK parameters (e.g., Par()).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes BaseRecalibrator.

        Examples
        --------
        >>> gatk = GATK()
        >>> recal = gatk.basecalibrate_bam(
        ...     reference="genome.fa",
        ...     input_bams=["sample.bam"],
        ...     output_table="recal.table",
        ... )
        >>> recal()
        """
        # gatk BaseRecalibrator -R ref.fa -I input.bam --known-sites sites.vcf -O recal.table  # noqa: E501
        subcommand = "BaseRecalibrator"
        arguments = [
            subcommand,
            "-R",
            self.strabs(reference),
            "--sequence-dictionary",
            self.strabs(sequence_dictionary),
        ]
        for bam in input_bams:
            arguments.extend(["-I", self.strabs(bam)])

        in_paths = [reference, *input_bams]
        if sequence_dictionary:
            in_paths.append(sequence_dictionary)

        if known_sites:
            if isinstance(known_sites, (list, tuple)):
                for ks in known_sites:
                    arguments.extend(["--known-sites", self.strabs(ks)])
                    in_paths.append(ks)
            else:
                arguments.extend(["--known-sites", self.strabs(known_sites)])
                in_paths.append(known_sites)
        if intervals:
            arguments.extend(["-L", self.strabs(intervals)])
            in_paths.append(intervals)

        arguments.extend(["-O", self.strabs(output_table)])
        return arguments, subcommand, in_paths, [output_table], None, None, None

    @element
    def modelbsqr(
        self,
        mapped: MappedElement | list[MappedElement],
        reference: Genome,
        refdict_element: Element | None = None,
        *,
        known_sites: Path | str | list[Path | str] | Element | None = None,
        intervals: Path | str | Element | None = None,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
        pre: list[Element] | None = None,
    ) -> Element:
        """High-level function for GATK BaseRecalibrator.

        Creates an Element that computes a BQSR recalibration model and outputs
        a corresponding table from one or more input BAMs.

        Parameters
        ----------
        mapped : MappedElement | list[MappedElement]
            MappedElement(s) containing the BAM file(s) to recalibrate.
        reference : Genome
            Reference genome object containing the FASTA file.
        refdict_element : Element | None
            Optional Element containing the reference sequence dictionary. If not
            provided, the sequence dictionary will be inferred from the reference
            FASTA file.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the directory of the
            first input BAM and extension ``table``.
        known_sites : Path | str | list[Path | str] | Element | None
            Known variant sites for BQSR. Can be a single VCF or a list.
        intervals : Path | str | Element | None
            BED file or interval list restricting regions.
        par : ParType | None
            Additional GATK parameters (e.g., Par()).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that executes BaseRecalibrator when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> recal_element = gatk.modelbsqr(mapped, genome)
        """
        mapped_list = list(mapped) if isinstance(mapped, (list, tuple)) else [mapped]
        input_bams = [m.bam for m in mapped_list]
        first_bam = input_bams[0]
        resolved_tag = (
            mapped_list[0]
            .tag.bump(
                stage=Stage.CALL,
                method=Method.GATK,
                state=State.MODEL,
                flag="bsqr",
            )
            .resolve(tag)
        )
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=first_bam.parent, ext="table"), out
        )
        output_table = resolved_out.file

        if isinstance(intervals, Element) and intervals.files:
            intervals = next(iter(intervals.files))

        known_sites = (
            list(known_sites.artifacts.values())
            if isinstance(known_sites, Element)
            else known_sites
        )
        runner = self.basecalibrate_bam(
            reference=reference.fasta if hasattr(reference, "fasta") else reference,
            sequence_dictionary=(
                refdict_element.dict
                if isinstance(refdict_element, Element)
                else refdict_element
            ),
            input_bams=tuple(input_bams),
            output_table=output_table,
            known_sites=known_sites,
            intervals=intervals,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "BaseRecalibrator")
        key = Element.generate_key(
            resolved_tag, self.version_name, "BaseRecalibrator", first=first_bam.stem
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=tuple(input_bams),
            artifacts=ArtifactSet(output_table.absolute(), primary_name="bsqr_table"),
            pres=tuple(mapped_list),
        )

    @subroutine
    def apply_bqsr_on_bam(
        self,
        reference: Path | str,
        input_bam: Path | str,
        recal_table: Path | str,
        output_bam: Path | str,
        *,
        index_off: bool = False,
        intervals: Path | str | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Run GATK ApplyBQSR on a BAM file.

        Creates a zero-argument callable that applies a pre-computed BQSR
        recalibration table to a BAM file.

        Parameters
        ----------
        reference : Path | str
            Reference genome FASTA file.
        input_bam : Path | str
            Input BAM file.
        recal_table : Path | str
            Recalibration table from BaseRecalibrator.
        output_bam : Path | str
            Output recalibrated BAM file.
        index_off : bool
            If True, do not create BAM index after recalibration. Default is
            False.
        intervals : Path | str | None
            BED file or interval list restricting regions.
        par : ParType | None
            Additional GATK parameters (e.g., Par()).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes ApplyBQSR.

        Examples
        --------
        >>> gatk = GATK()
        >>> apply = gatk.apply_bqsr_on_bam(
        ...     reference="genome.fa",
        ...     input_bam="sample.bam",
        ...     recal_table="recal.table",
        ...     output_bam="recalibrated.bam",
        ... )
        >>> apply()
        """
        # gatk ApplyBQSR -R ref.fa -I input.bam --bqsr-recal-file recal.table -O output.bam  # noqa: E501
        subcommand = "ApplyBQSR"
        arguments = [
            subcommand,
            "-R",
            self.strabs(reference),
            "-I",
            self.strabs(input_bam),
            "--bqsr-recal-file",
            self.strabs(recal_table),
            "-O",
            self.strabs(output_bam),
        ]
        if intervals:
            arguments.extend(["-L", self.strabs(intervals)])

        in_paths = [reference, input_bam, recal_table]
        if intervals:
            in_paths.append(intervals)

        post = None if index_off else GATK.index_by_sam(output_bam)
        return arguments, subcommand, in_paths, [output_bam], None, None, post

    @element
    def applybsqr(
        self,
        mapped: MappedElement,
        bsqrmodel: Element,
        reference: Genome,
        *,
        intervals: Path | str | Element | None = None,
        index_off: bool = False,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
        pre: list[Element] | None = None,
    ) -> MappedElement:
        """High-level function for Base Quality Score Recalibration (BQSR).

        Creates an Element that applies a pre-computed BQSR recalibration
        table to the input BAM.

        Parameters
        ----------
        mapped : MappedElement
            Input MappedElement containing the BAM file to recalibrate.
        bsqrmodel : Element
            Element with the BSQR model table.
        reference : Genome
            Reference genome object containing the FASTA file.
        intervals : Path | str | None
            BED file or interval list restricting regions.
        index_off : bool
            If True, do not create BAM index after recalibration. Default is
            False.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the directory of the
            input BAM and extension ``bam``.
        par : ParType | None
            Additional GATK parameters (e.g., Par()).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that executes BQSR when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> bsqr_element = gatk.bsqr(mapped, genome)
        """
        pres = [mapped, bsqrmodel] + (pre or [])
        resolved_tag = mapped.tag.bump(
            method=Method.GATK, state=State.RECAL, flag="bsqr"
        ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=mapped.bam.parent, ext="bam"), out
        )
        output = resolved_out.file
        if isinstance(intervals, Element):
            intervals = intervals.bed

        bsqr_runner = self.apply_bqsr_on_bam(
            reference=reference.fasta,
            input_bam=mapped.bam,
            recal_table=bsqrmodel.bsqr_table,
            output_bam=output,
            intervals=intervals,
            index_off=index_off,
            par=par,
            cfg=cfg,
        )
        artifacts = ArtifactSet(output.absolute(), primary_name="bam")
        if not index_off:
            artifacts = artifacts.with_extra(
                "bai", output.with_suffix(output.suffix + ".bai")
            )
        determinants = self.signature_determinants(par, "ApplyBQSR")
        key = Element.generate_key(
            resolved_tag,
            self.version_name,
            "ApplyBQSR",
            input=f"{mapped.bam.stem}",
            bsqr=f"{bsqrmodel.key}",
        )
        return MappedElement(
            key,
            bsqr_runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=(mapped.bam, bsqrmodel.bsqr_table),
            artifacts=artifacts,
            pres=tuple(pres),
        )

    def bsqr(
        self,
        mapped: MappedElement,
        reference: Genome,
        *,
        refdict_element: Element | None = None,
        tag: TagType | SpecValues[TagType] | None = None,
        out: OutType | SpecValues[OutType] | None = None,
        known_sites: Path | str | list[Path | str] | Element | None = None,
        intervals: Path | str | Element | None = None,
        index_off: bool = False,
        par: ParType | SpecValues[ParType] | None = None,
        cfg: CfgType | SpecValues[CfgType] | None = None,
        pre: list[Element] | None = None,
    ) -> MappedElement:
        """High-level function for Base Quality Score Recalibration (BQSR).

        Creates an Element that first computes the BQSR recalibration table
        and then applies it to the input BAM.

        Parameters
        ----------
        mapped : MappedElement
            Input MappedElement containing the BAM file to recalibrate.
        reference : Genome
            Reference genome object containing the FASTA file.
        refdict_element : Element | None
            Optional Element containing the reference sequence dictionary. If
            not provided, the sequence dictionary will be inferred from the
            reference FASTA file.
        tag : TagType | SpecValues[TagType] | None
            Tag override, either for both steps or per step using
            ``SpecValues``. For per-step overrides, declare
            ``valid_steps=("modelbsqr", "applybsqr")`` and put values in the
            ``values`` mapping.
        out : OutType | SpecValues[OutType] | None
            Output specification override, either for both steps or per step
            using ``SpecValues``. Use per-step values if a non-default ``out``
            is needed, since the model table and the BAM have different
            extensions.
        known_sites : Path | str | list[Path | str] | Element | None
            Known variant sites for BQSR. Can be a single VCF or a list.
        intervals : Path | str | Element | None
            BED file or interval list restricting regions.
        index_off : bool
            If True, do not create BAM index after recalibration. Default is
            False.
        par : ParType | SpecValues[ParType] | None
            Additional GATK parameters (e.g., Par()), either for both steps or
            per step using ``SpecValues``.
        cfg : CfgType | SpecValues[CfgType] | None
            Configuration for running the command, either for both steps or per
            step using ``SpecValues``.

        Returns
        -------
        Element
            An Element that executes BQSR when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> bsqr_element = gatk.bsqr(mapped, genome)
        """
        model = self.modelbsqr(  # type: ignore[reportCallIssue]
            mapped=mapped,
            reference=reference,
            refdict_element=refdict_element,
            tag=pick_spec(tag, "modelbsqr"),
            out=pick_spec(out, "modelbsqr"),
            known_sites=known_sites,
            intervals=intervals,
            par=pick_spec(par, "modelbsqr"),
            cfg=pick_spec(cfg, "modelbsqr"),
            pre=pre,
        )
        recalibrated = self.applybsqr(  # type: ignore[reportCallIssue]
            mapped=mapped,
            bsqrmodel=model,
            reference=reference,
            intervals=intervals,
            index_off=index_off,
            tag=pick_spec(tag, "applybsqr"),
            out=pick_spec(out, "applybsqr"),
            par=pick_spec(par, "applybsqr"),
            cfg=pick_spec(cfg, "applybsqr"),
            pre=pre,
        )
        return recalibrated

    ###########################################################################
    # Panel of Normals
    ###########################################################################

    @subroutine
    def create_panel_of_normals(
        self,
        input_vcfs: list[Path | str],
        output_pon: Path | str,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Create a Panel of Normals using GATK CreateSomaticPanelOfNormals.

        Creates a zero-argument callable that builds a panel of normals VCF
        from multiple normal sample VCFs.

        Parameters
        ----------
        input_vcfs : list[Path | str]
            List of normal sample VCF files from Mutect2 tumor-only calls.
        output_pon : Path | str
            Output VCF file for the panel of normals.
        par : ParType | None
            Additional GATK parameters (e.g., Par()).
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes CreateSomaticPanelOfNormals.

        Examples
        --------
        >>> gatk = GATK()
        >>> pon = gatk.create_panel_of_normals(
        ...     input_vcfs=["normal1.vcf.gz", "normal2.vcf.gz"],
        ...     output_pon="pon.vcf.gz",
        ... )
        >>> pon()
        """
        # gatk CreateSomaticPanelOfNormals -vcfs n1.vcf -vcfs n2.vcf -O pon.vcf.gz
        subcommand = "CreateSomaticPanelOfNormals"
        arguments = [subcommand]
        input_vcfs = sorted(input_vcfs, key=str)
        for vcf in input_vcfs:
            arguments.extend(["-V", self.strabs(vcf)])
        arguments.extend(["-O", self.strabs(output_pon)])
        return arguments, subcommand, [*input_vcfs], [output_pon], None, None, None

    @element
    def pons(
        self,
        all_normals: list[MappedElement],
        reference: Genome,
        *,
        index_off: bool = False,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | SpecValues[ParType] | None = None,
        cfg: CfgType | SpecValues[CfgType] | None = None,
    ) -> Element:
        """High-level function for building a Panel of Normals.

        Creates an Element that first calls each normal through Mutect2 in
        tumor-only mode, then combines the results into a panel of normals.

        Parameters
        ----------
        all_normals : list[Element]
            List of normal Elements. Each must have a 'bam' artifact and a
            'name' attribute.
        reference : Genome
            Reference genome to use for the analysis.
        index_off : bool
            If True, do not create BAM index after recalibration. Default is
            False.
        tag : TagType | None
            Partial or full Element tag override for the panel of normals.
        out : OutType | None
            Output specification override for the panel of normals. Defaults to
            ``cache/PoNs`` and extension ``vcf.gz``. The per-normal Mutect2
            calls are written to the same folder.
        par : ParType | SpecValues[ParType] | None
            Additional GATK parameters. For per-step overrides, declare
            ``valid_steps=("mutect2", "pon")`` and put values in the
            ``values`` mapping.
        cfg : CfgType | SpecValues[CfgType] | None
            Configuration for running the commands, optionally overridden
            per step using the same ``valid_steps`` and ``values`` pattern.

        Returns
        -------
        Element
            Element representing the panel of normals.

        Raises
        ------
        ValueError
            If any normal Element is missing a 'bam' artifact.

        Examples
        --------
        >>> gatk = GATK()
        >>> pon_element = gatk.pons(all_normals, genome)
        """
        all_normals = sorted(
            all_normals, key=lambda e: e.name
        )  # we need sorting for the name
        resolved_tag = ElementTag(
            root=f"{reference.name}",
            level=all_normals[0].tag.level + 1,
            stage=Stage.PREP,
            method=Method.GATK,
            state=State.MODEL,
            omics=all_normals[0].tag.omics,
            flag="PoN",
        ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=Path("cache/PoNs"), ext="vcf.gz"), out
        )
        output = resolved_out.file
        par_mutect2 = pick_spec(par, "mutect2")
        par_pon = pick_spec(par, "pon")
        pres_pon = []
        for normal in all_normals:
            GATK.check_mapped(normal)
            called = self.mutect2(
                marked_tumor=normal,
                reference=reference,
                index_off=index_off,
                out=OutSpec(
                    folder=output.parent,
                    stem=f"{normal.name}.mutect2",
                    ext="vcf.gz",
                ),
                par=par_mutect2,
                cfg=pick_spec(cfg, "mutect2"),
            )
            pres_pon.append(called)
        pres_pon = sorted(pres_pon, key=lambda e: e.name)
        input_vcfs = [e.vcf for e in pres_pon]
        runner = self.create_panel_of_normals(
            input_vcfs=input_vcfs,
            output_pon=output,
            par=par_pon,
            cfg=pick_spec(cfg, "pon"),
        )
        determinants = self.signature_determinants(par_pon, "CreateSomaticPanelOfNormals")
        key = Element.generate_key(
            resolved_tag,
            self.version_name,
            "CreateSomaticPanelOfNormals",
            ref=f"{reference.name}",
            fromf=f"{','.join(sorted([n.name for n in all_normals]))}",
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=tuple(input_vcfs),
            artifacts=ArtifactSet(output.absolute(), primary_name="pon"),
            pres=tuple(pres_pon),
        )

    ###########################################################################
    # Sequence Dictionary
    ###########################################################################

    @subroutine
    def create_sequence_dictionary(
        self,
        reference: Path | str,
        output_dict: Path | str,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Create a reference sequence dictionary using GATK CreateSequenceDictionary.

        Creates a zero-argument callable that generates a .dict file from a
        reference FASTA file.

        Parameters
        ----------
        reference : Path | str
            Reference genome FASTA file.
        output_dict : Path | str
            Output .dict file path.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes CreateSequenceDictionary.

        Examples
        --------
        >>> gatk = GATK()
        >>> create_dict = gatk.create_sequence_dictionary("genome.fa", "genome.dict")
        >>> create_dict()
        """
        # Build command: gatk CreateSequenceDictionary -R ref.fa -O ref.dict
        subcommand = "CreateSequenceDictionary"
        arguments = [
            subcommand,
            "-R",
            self.strabs(reference),
            "-O",
            self.strabs(output_dict),
        ]
        return arguments, subcommand, [reference], [output_dict], None, None, None

    @element
    def seqdict(
        self,
        reference: Genome,
        *,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """High-level function to create a reference sequence dictionary.

        Creates an Element that generates a .dict file from a reference FASTA
        using GATK CreateSequenceDictionary.

        Parameters
        ----------
        reference : Genome
            Reference genome object containing the FASTA file.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the FASTA folder, ext
            ``dict``.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that creates the sequence dictionary when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> dict_element = gatk.sequence_dict(genome)
        """
        resolved_tag = ElementTag(
            root=reference.name,
            level=1,
            stage=Stage.PREP,
            method=Method.GATK,
            state=State.RAW,
            omics=Omics.DNA,
        ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=reference.fasta.parent, ext="dict"), out
        )
        output_dict = resolved_out.file
        runner = self.create_sequence_dictionary(
            reference=reference.fasta,
            output_dict=output_dict,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "CreateSequenceDictionary")
        key = Element.generate_key(
            resolved_tag,
            self.version_name,
            "CreateSequenceDictionary",
            ref=reference.name,
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=(reference.fasta,),
            artifacts=ArtifactSet(output_dict.absolute(), primary_name="dict"),
            pres=(),
        )

    ###########################################################################
    # BED to Interval List
    ###########################################################################

    @subroutine
    def bed_to_interval_list(
        self,
        input_bed: Path | str,
        output_interval_list: Path | str,
        sequence_dict: Path | str,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Convert a BED file to Picard interval_list format.

        Creates a zero-argument callable that converts a BED file to the
        interval_list format required by Picard tools like CollectHsMetrics.

        Parameters
        ----------
        input_bed : Path | str
            Input BED file to convert.
        output_interval_list : Path | str
            Output interval_list file.
        sequence_dict : Path | str
            Reference sequence dictionary (.dict file).
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes BedToIntervalList.

        Examples
        --------
        >>> gatk = GATK()
        >>> converter = gatk.bed_to_interval_list(
               ...     sequence_dict="genome.dict",
        ... )
        >>> converter()
        """
        # Build command: gatk BedToIntervalList -I bed -O interval_list -SD dict
        subcommand = "BedToIntervalList"
        arguments = [
            subcommand,
            "-I",
            self.strabs(input_bed),
            "-O",
            self.strabs(output_interval_list),
            "-SD",
            self.strabs(sequence_dict),
        ]
        return (
            arguments,
            subcommand,
            [input_bed, sequence_dict],
            [output_interval_list],
            None,
            None,
            None,
        )

    @element
    def bed2interval(
        self,
        bed_element: Element | FileSource,
        sequence_dict: Element | FileSource,
        *,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """High-level function to convert a BED file to Picard interval_list format.

        Creates an Element that converts a BED file to the interval_list
        format required by Picard tools like CollectHsMetrics.

        Parameters
        ----------
        bed_element : Element | FileSource
            BED file or Element containing the BED file to convert.
        sequence_dict : Element | FileSource
            Element containing the reference sequence dictionary (.dict file).
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the BED folder, ext
            ``intervals``.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that converts the BED to interval_list when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> interval_element = gatk.bed2interval(bed_element, dict_element)
        """
        input_bed = bed_element.artifacts.primary.resolve()
        root = bed_element.tag.root
        resolved_tag = ElementTag(
            root=root,
            level=bed_element.tag.level + 1,
            stage=Stage.PREP,
            method=Method.GATK,
            state=State.RAW,
            omics=bed_element.tag.omics,
        ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=input_bed.parent, stem=input_bed.stem, ext="intervals"),
            out,
        )
        output_interval_list = resolved_out.file

        runner = self.bed_to_interval_list(
            input_bed=input_bed,
            output_interval_list=output_interval_list,
            sequence_dict=sequence_dict.dict,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "BedToIntervalList")
        pres = [bed_element]
        pres.append(sequence_dict)
        key = Element.generate_key(
            resolved_tag,
            self.version_name,
            "BedToIntervalList",
            sdict=f"{sequence_dict.key}",
            input=f"{input_bed.stem}",
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=(input_bed,),
            artifacts=ArtifactSet(output_interval_list, primary_name="intervals"),
            pres=tuple(pres),
        )

    ###########################################################################
    # Alignment Summary Metrics
    ###########################################################################

    @subroutine
    def alignment_summary_metrics(
        self,
        reference: Path | str,
        input_bam: Path | str,
        output_metrics: Path | str,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Collect alignment summary metrics using Picard CollectAlignmentSummaryMetrics

        Creates a zero-argument callable that collects comprehensive alignment
        metrics including mapping rates, quality scores, and mismatch rates.

        Parameters
        ----------
        reference : Path | str
            Reference genome FASTA file.
        input_bam : Path | str
            Input BAM file.
        output_metrics : Path | str
            Output metrics file.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes CollectAlignmentSummaryMetrics.

        Examples
        --------
        >>> gatk = GATK()
        >>> metrics = gatk.alignment_summary_metrics(
        ...     reference="genome.fa",
        ...     input_bam="sample.bam",
        ...     output_metrics="qc/alignment_summary.txt",
        ... )
        >>> metrics()
        """
        # gatk CollectAlignmentSummaryMetrics -R ref.fa -I input.bam -O metrics.txt
        subcommand = "CollectAlignmentSummaryMetrics"
        arguments = [
            subcommand,
            "-R",
            self.strabs(reference),
            "-I",
            self.strabs(input_bam),
            "-O",
            self.strabs(output_metrics),
        ]
        return (
            arguments,
            subcommand,
            [reference, input_bam],
            [output_metrics],
            None,
            None,
            None,
        )

    @element
    def alignmetrics(
        self,
        mapped: MappedElement,
        reference: Genome,
        *,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """High-level function for alignment summary metrics.

        Creates an Element that collects alignment summary metrics including
        mapping rates, quality scores, and mismatch rates.

        Parameters
        ----------
        mapped : MappedElement
            MappedElement containing the BAM file.
        reference : Genome
            Reference genome object.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to ``<bam folder>/qc/picard``,
            ext ``txt``.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that executes CollectAlignmentSummaryMetrics when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> metrics_elem = gatk.alignment_summary(mapped, genome)
        """
        input_bam = mapped.bam
        resolved_tag = mapped.tag.bump(
            method=Method.PICARD, state=State.STAT, flag="alignsummary"
        ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=input_bam.parent / "qc" / "picard", ext="txt"), out
        )
        output_metrics = resolved_out.file

        runner = self.alignment_summary_metrics(
            reference=reference.fasta,
            input_bam=input_bam,
            output_metrics=output_metrics,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "CollectAlignmentSummaryMetrics")
        key = Element.generate_key(
            resolved_tag, self.version_name, "CollectAlignmentSummaryMetrics"
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=(input_bam, reference.fasta),
            artifacts=ArtifactSet(output_metrics, primary_name="metrics"),
            pres=(mapped,),
        )

    ###########################################################################
    # Insert Size Metrics
    ###########################################################################

    @subroutine
    def insert_size_metrics(
        self,
        input_bam: Path | str,
        output_metrics: Path | str,
        output_histogram: Path | str,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Collect insert size metrics using Picard CollectInsertSizeMetrics.

        Creates a zero-argument callable that collects insert size distribution
        metrics for paired-end sequencing data.

        Parameters
        ----------
        input_bam : Path | str
            Input BAM file.
        output_metrics : Path | str
            Output metrics file.
        output_histogram : Path | str
            Output histogram PDF file.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes CollectInsertSizeMetrics.

        Examples
        --------
        >>> gatk = GATK()
        >>> metrics = gatk.insert_size_metrics(
        ...     input_bam="sample.bam",
        ...     output_metrics="qc/insert_size.txt",
        ...     output_histogram="qc/insert_size.pdf",
        ... )
        >>> metrics()
        """
        # gatk CollectInsertSizeMetrics -I input.bam -O metrics.txt -H histogram.pdf
        subcommand = "CollectInsertSizeMetrics"
        arguments = [
            subcommand,
            "-I",
            self.strabs(input_bam),
            "-O",
            self.strabs(output_metrics),
            "-H",
            self.strabs(output_histogram),
        ]
        return (
            arguments,
            subcommand,
            [input_bam],
            [output_metrics, output_histogram],
            None,
            None,
            None,
        )

    @element
    def insertmetrics(
        self,
        mapped: MappedElement,
        *,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
        output_histogram_name: Path | str | None = None,
    ) -> Element:
        """High-level function for insert size metrics.

        Creates an Element that collects insert size distribution metrics
        for paired-end sequencing data.

        Parameters
        ----------
        mapped : MappedElement
            MappedElement containing the BAM file.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to ``<bam folder>/qc/picard``,
            ext ``txt``.
        output_histogram_name : str | None
            Output histogram PDF name. If not provided, the metrics file with
            suffix ``.hist.pdf`` is used.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that executes CollectInsertSizeMetrics when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> metrics_elem = gatk.insertsize(mapped)
        """
        input_bam = mapped.bam
        resolved_tag = mapped.tag.bump(
            stage=Stage.QC, method=Method.PICARD, state=State.STAT, flag="insize"
        ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=input_bam.parent / "qc" / "picard", ext="txt"), out
        )
        output_metrics = resolved_out.file
        output_histogram = (
            output_metrics.parent / output_histogram_name
            if output_histogram_name
            else output_metrics.with_suffix(".hist.pdf")
        )

        runner = self.insert_size_metrics(
            input_bam=input_bam,
            output_metrics=output_metrics,
            output_histogram=output_histogram,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "CollectInsertSizeMetrics")
        key = Element.generate_key(
            resolved_tag, self.version_name, "CollectInsertSizeMetrics"
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=(input_bam,),
            artifacts=ArtifactSet(
                output_metrics, primary_name="metrics", histogram=output_histogram
            ),
            pres=(mapped,),
        )

    ###########################################################################
    # HS Metrics
    ###########################################################################

    @subroutine
    def hs_metrics(
        self,
        reference: Path | str,
        input_bam: Path | str,
        output_metrics: Path | str,
        bait_intervals: Path | str,
        target_intervals: Path | str,
        per_target_coverage: Path | str | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Collect hybrid selection (HS) metrics using Picard CollectHsMetrics.

        Creates a zero-argument callable that collects metrics for targeted
        sequencing including on-target rate, coverage uniformity, and fold
        enrichment.

        Parameters
        ----------
        reference : Path | str
            Reference genome FASTA file.
        input_bam : Path | str
            Input BAM file.
        output_metrics : Path | str
            Output metrics file.
        bait_intervals : Path | str
            Interval list of bait regions.
        target_intervals : Path | str
            Interval list of target regions.
        per_target_coverage : Path | str | None
            Optional output file for per-target coverage.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes CollectHsMetrics.

        Examples
        --------
        >>> gatk = GATK()
        >>> metrics = gatk.hs_metrics(
        ...     reference="genome.fa",
        ...     input_bam="sample.bam",
        ...     output_metrics="qc/hs_metrics.txt",
        ...     bait_intervals="targets.interval_list",
        ...     target_intervals="targets.interval_list",
        ... )
        >>> metrics()
        """
        # gatk CollectHsMetrics -R ref.fa -I bam -O metrics --BAIT_INTERVALS baits --TARGET_INTERVALS targets  # noqa: E501
        subcommand = "CollectHsMetrics"
        arguments = [
            subcommand,
            "-R",
            self.strabs(reference),
            "-I",
            self.strabs(input_bam),
            "-O",
            self.strabs(output_metrics),
            "--BAIT_INTERVALS",
            self.strabs(bait_intervals),
            "--TARGET_INTERVALS",
            self.strabs(target_intervals),
        ]
        in_paths = [
            reference,
            input_bam,
            bait_intervals,
            target_intervals,
        ]

        if per_target_coverage:
            arguments.extend(
                ["--PER_TARGET_COVERAGE", self.strabs(per_target_coverage)]
            )
            in_paths.append(per_target_coverage)

        return arguments, subcommand, in_paths, [output_metrics], None, None, None

    @element
    def hs(
        self,
        mapped: MappedElement,
        reference: Genome,
        baits: Element | Path | str,
        targets: Element | Path | str,
        *,
        tag: TagType | None = None,
        out: OutType | None = None,
        per_target_coverage: Path | str | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """High-level function for hybrid selection metrics.

        Creates an Element that collects metrics for targeted sequencing
        including on-target rate, coverage uniformity, and fold enrichment.

        Parameters
        ----------
        mapped : MappedElement
            MappedElement containing the BAM file.
        reference : Genome
            Reference genome object.
        baits : Element | Path | str
            Element or file with interval list of bait regions.
        targets : Element | Path | str
            Element or file with interval list of target regions.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the directory of the
            input BAM and extension ``txt``.
        per_target_coverage : Path | str | None
            Optional output file for per-target coverage.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that executes CollectHsMetrics when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> metrics_elem = gatk.hs(mapped, genome, bait_element, target_element)
        """
        input_bam = mapped.bam
        resolved_tag = mapped.tag.bump(
            stage=Stage.QC, method=Method.PICARD, state=State.STAT, flag="hs"
        ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=input_bam.parent / "qc" / "picard", ext="txt"), out
        )
        output_metrics = resolved_out.file.absolute()

        bait_path = Path(
            baits.intervals if isinstance(baits, Element) else baits
        ).absolute()
        target_path = Path(
            targets.intervals if isinstance(targets, Element) else targets
        ).absolute()

        runner = self.hs_metrics(
            reference=reference.fasta,
            input_bam=input_bam,
            output_metrics=output_metrics,
            bait_intervals=bait_path,
            target_intervals=target_path,
            per_target_coverage=per_target_coverage,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "CollectHsMetrics")
        pres: list[Element] = [mapped]
        if isinstance(baits, Element):
            pres.append(baits)
        if isinstance(targets, Element) and targets != baits:
            pres.append(targets)

        artifacts = ArtifactSet(output_metrics, primary_name="metrics")
        if per_target_coverage:
            artifacts = artifacts.with_extra(
                "per_target_coverage", Path(per_target_coverage).absolute()
            )

        key = Element.generate_key(
            resolved_tag, self.version_name, "CollectHsMetrics", input=input_bam.stem
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=(input_bam, reference.fasta, bait_path, target_path),
            artifacts=artifacts,
            pres=tuple(pres),
        )

    ###########################################################################
    # Index Feature File
    ###########################################################################

    @element
    def indexfeature(
        self,
        element: Element | str | Path,
        filetype: str = "vcf",
        *,
        tag: TagType | None = None,
        out: OutType | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """High-level function to index a feature file (e.g., VCF).

        Creates an Element that indexes a feature file using GATK IndexFeatureFile.

        Parameters
        ----------
        element : Element | str | Path
            Element or file to index.
        filetype : str
            Type of the feature file (e.g., "vcf", "bed", "intervals").
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override. Defaults to the input folder and stem
            with ext ``idx``.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that indexes the feature file when run.
        """
        if isinstance(element, Element):
            input_path = getattr(element, filetype, None)
            if not isinstance(input_path, Path):
                raise ValueError(
                    f"Element {element} does not have a '{filetype}' artifact of type Path: {input_path}"  # noqa: E501
                )
            resolved_tag = element.tag.bump(
                stage=Stage.PREP, method=Method.GATK, state=State.INDEX
            ).resolve(tag)
            pres = (element,)
        else:
            input_path = Path(element)
            pres = ()
            resolved_tag = ElementTag(
                root=input_path.stem,
                level=1,
                stage=Stage.PREP,
                method=Method.GATK,
                state=State.INDEX,
                omics=Omics.DNA,
            ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=input_path.parent, stem=input_path.stem, ext="idx"), out
        )
        output_index = resolved_out.file
        runner = self.index_feature_file(input_path, par, cfg)
        determinants = self.signature_determinants(par, "IndexFeatureFile")
        key = Element.generate_key(
            resolved_tag, self.version_name, "IndexFeatureFile", input=input_path.stem
        )
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=(input_path,),
            artifacts=ArtifactSet(output_index, primary_name="idx"),
            pres=pres,
        )

    @subroutine
    def index_feature_file(
        self,
        input_path: str | Path,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """
        Create a callable that indexes a feature file using GATK IndexFeatureFile.

        Parameters
        ----------
        input_path : str | Path
            The file to be indexed.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            A zero-argument callable that executes the indexing command.
        """

        subcommand = "IndexFeatureFile"
        arguments = [
            subcommand,
            "-I",
            self.strabs(input_path),
        ]
        return arguments, subcommand, [input_path], [], None, None, None

    ###########################################################################
    # Callable Loci
    ###########################################################################

    @subroutine
    def callable_loci(
        self,
        reference_fasta: Path | str,
        input_bam: Path | str,
        output_bed: Path | str,
        output_summary: Path | str,
        target_bed: Path | str,
        min_depth: int = 10,
        min_mapping_quality: int = 20,
        min_base_quality: int = 20,
        output_json: Path | str | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> SubroutineIn:
        """Collect callable loci regions using GATK CallableLoci.

        Creates a zero-argument callable that identifies regions in the
        categories CALLABLE/NO_COVERAGE/LOW_COVERAGE etc. Used to determine
        whether a SNP is in a callable region to filter artifacts.

        Parameters
        ----------
        reference_fasta : Path | str
            Reference genome FASTA file.
        input_bam : Path | str
            Input BAM file.
        output_bed : Path | str
            Output BED file with callable loci categories.
        output_summary : Path | str
            Output summary file with callable loci statistics.
        target_bed : Path | str
            BED file with target regions to evaluate.
        min_depth : int
            Minimum depth to consider a locus callable (default: 10).
        min_mapping_quality : int
            Minimum mapping quality to consider a read (default: 20).
        min_base_quality : int
            Minimum base quality to consider a read (default: 20).
        output_json : Path | str | None
            Optional output JSON file with callable bases summary.
        par : ParType | None
            Additional GATK parameters.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Callable[[], CompletedProcess]
            Zero-argument callable that executes CallableLoci.

        Examples
        --------
        >>> gatk = GATK()
        >>> loci = gatk.callable_loci(
        ...     reference_fasta="genome.fa",
        ...     input_bam="sample.bam",
        ...     output_bed="callable_loci.bed",
        ...     output_summary="callable_loci_summary.txt",
        ...     target_bed="targets.bed",
        ... )
        >>> loci()
        """
        # gatk CallableLoci -R ref -I bam -L target -summary summary -o bed
        subcommand = "CallableLoci"
        arguments = [
            subcommand,
            "-R",
            self.strabs(reference_fasta),
            "-I",
            self.strabs(input_bam),
            "-L",
            self.strabs(target_bed),
            # "--min-depth",
            # str(min_depth),
            # "--min-mapping-quality",
            # str(min_mapping_quality),
            # "--min-base-quality",
            # str(min_base_quality),
            "--summary",
            self.strabs(output_summary),
            "-O",
            self.strabs(output_bed),
        ]
        output_summary = Path(output_summary)
        in_paths = [reference_fasta, input_bam, target_bed]
        out_paths = [output_bed, output_summary]
        if output_json:
            out_paths.append(output_json)

        def _post():
            callable_bases, callable_mb = self.extract_callable_mb(output_summary)
            ret = {
                "method": "CallableLoci",
                "min_dp": str(min_depth),
                "min_mq": str(min_mapping_quality),
                "min_bq": str(min_base_quality),
                "callable_bases": str(callable_bases),
                "callable_mb": str(callable_mb),
            }
            if output_json:
                with open(output_json, "w") as f:
                    json.dump(ret, f, indent=2)
            return ret

        return arguments, subcommand, in_paths, out_paths, None, None, _post

    @element
    def loci(
        self,
        mapped: MappedElement,
        reference: Genome,
        *,
        tag: TagType | None = None,
        out: OutType | None = None,
        output_name_bed: str | None = None,
        output_name_json: str | None = None,
        targets: Element | Path | str | None = None,
        par: ParType | None = None,
        cfg: CfgType | None = None,
    ) -> Element:
        """High-level function to collect callable loci regions.

        Creates an Element that identifies CALLABLE/NO_COVERAGE/LOW_COVERAGE
        regions to determine whether SNPs are in callable regions.

        Parameters
        ----------
        mapped : MappedElement
            MappedElement containing the BAM file.
        reference : Genome
            Reference genome object.
        tag : TagType | None
            Partial or full Element tag override.
        out : OutType | None
            Output specification override for the summary file. Defaults to the
            BAM folder, ext ``txt``.
        output_name_bed : str | None
            Output BED file name. Defaults to the summary name with ``.bed``.
        output_name_json : str | None
            Output JSON file name. Defaults to the summary name with ``.json``.
        targets : Element | Path | str | None
            Optional Element or file with target regions to evaluate.
        par : ParType | None
            Additional GATK parameters. Defaults to min_depth=5,
            min_mapping_quality=20 and min_base_quality=20.
        cfg : CfgType | None
            Configuration for running the command.

        Returns
        -------
        Element
            An Element that executes CallableLoci when run.

        Examples
        --------
        >>> gatk = GATK()
        >>> loci_element = gatk.loci(mapped, genome)
        """
        par = par or ParType(
            min_depth=5,
            min_mapping_quality=20,
            min_base_quality=20,
        )
        input_bam = mapped.bam
        resolved_tag = mapped.tag.bump(
            stage=Stage.CALL, method=Method.GATK, state=State.LOCI
        ).resolve(tag)
        resolved_out = OutSpec.from_tag(resolved_tag).resolve(
            OutSpec(folder=input_bam.parent, ext="txt"), out
        )
        output_summary = resolved_out.file
        output_bed = output_summary.parent / (
            output_name_bed or output_summary.with_suffix(".bed").name
        )
        output_json = output_summary.parent / (
            output_name_json or output_summary.with_suffix(".json").name
        )
        target_bed = targets.bed if isinstance(targets, Element) else targets

        inputs = [input_bam, reference.fasta]
        pres: list[Element] = [mapped]
        if isinstance(targets, Element):
            pres.append(targets)
            inputs.append(targets.bed)

        runner = self.callable_loci(
            reference_fasta=reference.fasta,
            input_bam=input_bam,
            output_bed=output_bed,
            output_summary=output_summary,
            target_bed=target_bed,
            # min_depth=min_depth,
            # min_mapping_quality=min_mapping_quality,
            # min_base_quality=min_base_quality,
            output_json=output_json,
            par=par,
            cfg=cfg,
        )
        determinants = self.signature_determinants(par, "CallableLoci")
        targ = {Path(target_bed).stem} if target_bed else None
        key = Element.generate_key(
            resolved_tag, self.version_name, "CallableLoci", targets=targ
        )  # noqa: E501
        return Element(
            key,
            runner,
            tag=resolved_tag,
            determinants=determinants,
            inputs=tuple(inputs),
            artifacts=ArtifactSet(
                output_summary,
                primary_name="summary",
                bed=output_bed,
                callable=output_json,
            ),
            pres=tuple(pres),
        )

    @staticmethod
    def extract_callable_mb(summary_file: Path) -> tuple[int, float]:
        callable_bases = 0

        with open(summary_file) as f:
            for line in f:
                if "CALLABLE" in line:
                    callable_bases = int(line.split("CALLABLE")[1].strip())
                    break

        callable_mb = callable_bases / 1000000
        return callable_bases, callable_mb
