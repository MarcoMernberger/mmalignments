"""Sites-only resources and conservative reconciliation of normalized alleles."""

from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path
from typing import TypeAlias

from mmalignments.models.specs import Runnable
from mmalignments.services.io import read_frame

Allele: TypeAlias = tuple[str, int, str, str]
Metrics: TypeAlias = dict[str, str | int | float | None]


def candidate_resource(
    table: Path, fasta: Path, output: Path, bed: Path | None
) -> Runnable:
    """Build a sorted, indexed sites-only resource from normalized candidates.

    Parameters
    ----------
    table : Path
        Candidate TSV shared with annotation.
    fasta : Path
        Indexed reference defining contig order and REF bases.
    output : Path
        BGZF VCF destination.
    bed : Path or None
        Optional zero-based, half-open target intervals.

    Returns
    -------
    Runnable
        Deferred resource writer.
    """

    def write() -> None:
        import pysam

        intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
        if bed is not None:
            with bed.open() as handle:
                for line in handle:
                    if not line.strip() or line.startswith(("#", "track ", "browser ")):
                        continue
                    contig, start, end = line.split()[:3]
                    intervals[contig].append((int(start), int(end)))
        sites: dict[tuple[int, int], set[tuple[str, str]]] = defaultdict(set)
        frame = read_frame(table, dtype={"chrom": str}, keep_default_na=False)
        with pysam.FastaFile(str(fasta)) as reference:
            header = pysam.VariantHeader()
            order = {name: i for i, name in enumerate(reference.references)}
            for name, length in zip(reference.references, reference.lengths):
                header.contigs.add(name, length=length)
            for chrom, pos, ref, alt in frame[
                ["chrom", "pos", "ref", "alt"]
            ].itertuples(index=False, name=None):
                if (
                    chrom not in order
                    or not isinstance(pos, int)
                    or pos < 1
                    or ref == alt
                    or not all(re.fullmatch("[ACGT]+", str(a)) for a in (ref, alt))
                ):
                    raise ValueError(f"Invalid candidate {chrom}:{pos} {ref}>{alt}")
                left = pos - 1
                right = left + len(ref)
                if reference.fetch(chrom, left, right).upper() != ref:
                    raise ValueError(f"Reference mismatch at {chrom}:{pos} for {ref}")
                if bed is not None and not any(
                    a <= left and right <= b for a, b in intervals[chrom]
                ):
                    raise ValueError(
                        f"Candidate outside targets at {chrom}:{pos}-{right}"
                    )
                sites[order[chrom], left].add((ref, alt))
            output.parent.mkdir(parents=True, exist_ok=True)
            with pysam.VariantFile(str(output), "wz", header=header) as vcf:
                for (idx, left), variants in sorted(sites.items()):
                    # REF validation guarantees a common prefix at the same start.
                    ref = max((r for r, _ in variants), key=len)
                    alts = {a + ref[len(r) :] for r, a in variants}
                    vcf.write(
                        vcf.new_record(
                            contig=reference.references[idx],
                            start=left,
                            stop=left + len(ref),
                            alleles=(ref, *sorted(alts)),
                        )
                    )
        pysam.tabix_index(str(output), preset="vcf", force=True)

    return Runnable(write, display=f"candidate sites from {table}")


def _trim(key: Allele) -> Allele:
    """Remove redundant padding while retaining an anchor."""
    chrom, pos, ref, alt = key
    while min(len(ref), len(alt)) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while min(len(ref), len(alt)) > 1 and ref[0] == alt[0]:
        pos += 1
        ref, alt = ref[1:], alt[1:]
    return chrom, pos, ref, alt


def reconcile(key: Allele, observed: dict[Allele, Metrics]) -> Metrics:
    """Match a normalized request or identify a possible decomposition.

    Parameters
    ----------
    key : Allele
        Requested contig, one-based position, REF and ALT.
    observed : dict
        Single-sample allele metrics, including additional emissions.

    Returns
    -------
    Metrics
        Exact or padded measurements, or an unquantified representation state.
    """
    if key in observed:
        return dict(observed[key], representation="exact")
    chrom, pos, ref, alt = key
    end = pos + len(ref)
    nearby = sorted(
        k for k in observed if k[0] == chrom and k[1] < end and k[1] + len(k[2]) > pos
    )
    if not nearby:
        return {"representation": "missing", "measurement_state": "unevaluated"}
    matches = [k for k in nearby if _trim(k) == _trim(key)]
    if len(matches) == 1:
        return dict(observed[matches[0]], representation="equivalent")
    result: Metrics = {
        "representation": "unresolved",
        "measurement_state": "unevaluated",
        "related_events": ",".join(f"{c}:{p}:{r}>{a}" for c, p, r, a in nearby),
    }
    cursor = 0
    sequence = ""
    phases = set()
    for event in nearby:
        _, start, before, after = event
        offset = start - pos
        if offset < cursor or not ref.startswith(before, offset):
            return result
        sequence += ref[cursor:offset] + after
        cursor = offset + len(before)
        evidence = observed[event]
        phases.add((evidence.get("PID"), evidence.get("PS"), evidence.get("PGT")))
    if len(nearby) > 1 and sequence + ref[cursor:] == alt:
        result["representation"] = "components_unresolved"
        if len(phases) == 1:
            pid, ps, pgt = phases.pop()
            if (pid not in {None, "."} or ps not in {None, "."}) and pgt in {
                "0|1",
                "1|0",
            }:
                result["representation"] = "phased_components"
    return result


def allele_filter(info: dict[str, str], index: int, count: int) -> str:
    """Resolve the one-based ALT status before or after bcftools splitting.

    Parameters
    ----------
    info : dict
        VCF INFO fields.
    index : int
        One-based ALT index in the current record.
    count : int
        Number of current alternatives.

    Returns
    -------
    str
        Allele status or UNRESOLVED for ambiguous assignments.
    """
    statuses = info.get("AS_FilterStatus", ".").split("|")
    if len(statuses) == count:
        return statuses[index - 1]
    if statuses == ["."]:
        return "."
    original = info.get("ORIGINAL_RECORD", "").split("|")
    if count == 1 and len(original) == 5 and original[-1].isdecimal():
        original_index = int(original[-1])
        if len(original[3].split(",")) == len(statuses) and 1 <= original_index <= len(
            statuses
        ):
            return statuses[original_index - 1]
    return "UNRESOLVED"


def _manual_candidates(path: Path | None) -> dict[Allele, list[str]]:
    """Read one-based normalized targets and retain distinct reasons."""
    import csv

    targets: dict[Allele, list[str]] = {}
    if path is None:
        return targets
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = {"chrom", "pos", "ref", "alt", "reason"}
        if set(reader.fieldnames or ()) != columns or len(reader.fieldnames or ()) != 5:
            raise ValueError(f"Expected chrom, pos, ref, alt, reason columns in {path}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Malformed row in {path} line {reader.line_num}")
            chrom, pos, ref, alt, reason = (
                row[k].strip() for k in ("chrom", "pos", "ref", "alt", "reason")
            )
            ref, alt = ref.upper(), alt.upper()
            if (
                not chrom
                or not pos.isdecimal()
                or int(pos) < 1
                or not reason
                or ref == alt
                or not all(re.fullmatch("[ACGT]+", a) for a in (ref, alt))
            ):
                raise ValueError(f"Invalid candidate in {path} line {reader.line_num}")
            key = _trim((chrom, int(pos), ref, alt))
            reasons = targets.setdefault(key, [])
            if reason not in reasons:
                reasons.append(reason)
    return targets


def _selection_rows(
    paths: dict[str, Path], block: str, manual: Path | None
) -> list[dict[str, object]]:
    """Audit allele eligibility and same-sample phase groups across discovery calls."""
    import json

    from mmalignments.services.io import read_vcf

    targets = _manual_candidates(manual)
    calls: dict[Allele, dict[str, str]] = defaultdict(dict)
    statuses: dict[Allele, dict[str, str]] = defaultdict(dict)
    groups: dict[tuple[str, str, str, str], dict[Allele, str]] = defaultdict(dict)
    for sample, path in paths.items():
        frame = read_vcf(path)
        if list(frame.columns[9:]) != [sample]:
            raise ValueError(f"Expected only sample {sample!r} in {path}")
        for chrom, pos, _, ref, alts, _, filters, info, fmt, values in frame.itertuples(
            index=False, name=None
        ):
            fields = dict(zip(fmt.split(":"), values.split(":")))
            annotations = dict(
                part.split("=", 1) for part in info.split(";") if "=" in part
            )
            alternatives = alts.split(",")
            for index, alt in enumerate(alternatives, 1):
                if alt == "*":
                    continue
                key = (chrom, pos, ref.upper(), alt.upper())
                if not re.fullmatch("[ACGT]+", key[3]) or sample in calls[key]:
                    raise ValueError(f"Unsupported or duplicate allele {key} in {path}")
                calls[key][sample] = filters
                statuses[key][sample] = allele_filter(
                    annotations, index, len(alternatives)
                )
                pid, ps, pgt = (fields.get(name, ".") for name in ("PID", "PS", "PGT"))
                if (pid, ps) == (".", ".") or "|" not in pgt:
                    continue
                original = annotations.get("ORIGINAL_RECORD", "").split("|")
                number = str(index)
                if (
                    len(original) == 5
                    and original[-1].isdecimal()
                    and len(alternatives) == 1
                ):
                    number = original[-1]
                if pgt in {f"0|{number}", f"{number}|0"}:
                    groups[sample, chrom, pid, ps][key] = pgt

    def label(key: Allele) -> str:
        return f"{key[0]}:{key[1]}:{key[2]}>{key[3]}"

    links: dict[Allele, list[dict[str, str]]] = defaultdict(list)
    for (sample, _, pid, ps), members in groups.items():
        for key, pgt in members.items():
            for other, other_pgt in members.items():
                if key != other:
                    links[key].append(
                        dict(
                            sample=sample,
                            variant=label(other),
                            PID=pid,
                            PS=ps,
                            PGT=pgt,
                            relationship="same_phase"
                            if pgt.startswith("0|") == other_pgt.startswith("0|")
                            else "opposite_phase",
                        )
                    )
    rows = []
    for key in sorted(calls.keys() | targets.keys()):
        chrom, pos, ref, alt = key
        passing = [
            s
            for s, f in calls[key].items()
            if f == "PASS" and statuses[key][s] in {"PASS", "SITE", "."}
        ]
        origin = (
            ("both" if passing else "manual")
            if key in targets
            else ("discovery_pass" if passing else "excluded")
        )
        rows.append(
            dict(
                block=block,
                mutation_id=label(key),
                chrom=chrom,
                pos=pos,
                ref=ref,
                alt=alt,
                called_samples=json.dumps(list(calls[key])),
                filters_by_sample=json.dumps(calls[key], sort_keys=True),
                allele_filters_by_sample=json.dumps(statuses[key], sort_keys=True),
                passing_samples=json.dumps(passing),
                candidate_origin=origin,
                manual_reasons=json.dumps(targets.get(key, [])),
                phase_relationships=json.dumps(links[key]),
                **{f"called_{sample}": sample in calls[key] for sample in paths},
            )
        )
    return rows
