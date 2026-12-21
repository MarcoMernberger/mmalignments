"""Paired Mutect2 PCR indel model comparisons for tumor-only amplicon blocks."""

from __future__ import annotations

import json
from pathlib import Path
from typing import TYPE_CHECKING, Mapping

from mmalignments.models.artifacts import ArtifactSet
from mmalignments.models.elements import (
    Element,
    FileSource,
    MappedElement,
    TableElement,
    VcfElement,
    element,
)
from mmalignments.models.overlay import Out, Par, Tag
from mmalignments.models.specs import Runnable
from mmalignments.services.io import read_frame, safe_name, write_frame

if TYPE_CHECKING:
    import pandas as pd

    from mmalignments.models.aligners.bcftools import BCFtools
    from mmalignments.models.callers.gatk import GATK
    from mmalignments.models.genome import EnsemblGenome

_MODELS = ("NONE", "CONSERVATIVE", "AGGRESSIVE")
_ID = ["mutation_id", "chrom", "pos", "ref", "alt"]
_META = ["candidate_origin", "manual_reasons", "passing_by_model"]


def _union_runner(inputs: dict[str, Path], block: str, output: Path) -> Runnable:
    """Combine the three selected manifests without counting manual sites as PASS."""

    def run() -> None:
        import pandas as pd

        records: dict[str, dict[str, object]] = {}
        passing: dict[str, dict[str, list[str]]] = {}
        for model, path in inputs.items():
            frame = read_frame(path, dtype=str, keep_default_na=False)
            for row in frame.to_dict("records"):
                name = row["mutation_id"]
                records[name] = {col: row[col] for col in _ID}
                records[name]["manual_reasons"] = row["manual_reasons"]
                passing.setdefault(name, {})[model] = json.loads(row["passing_samples"])
        for name, row in records.items():
            manual = bool(json.loads(str(row["manual_reasons"])))
            discovered = any(passing[name].values())
            row["candidate_origin"] = (
                ("both" if discovered else "manual") if manual else "discovery_pass"
            )
            row["passing_by_model"] = json.dumps(
                {m: passing[name].get(m, []) for m in _MODELS}
            )
            row["block"] = block
        result = pd.DataFrame.from_records(
            list(records.values()), columns=["block", *_ID, *_META]
        )
        write_frame(result, output, index=False)

    return Runnable(run, display=f"Shared PCR model candidates for {block}")


@element
def _union(
    manifests: dict[str, TableElement], block: str, folder: Path
) -> TableElement:
    """Create one shared target list with discovery provenance."""
    paths = {m: e.file for m, e in manifests.items()}
    path = folder / "shared_candidates.tsv"
    tag = manifests["CONSERVATIVE"].tag.bump(root=f"pcr_{safe_name(block)}")
    return TableElement(
        Element.generate_key(tag, "pcr", "union"),
        _union_runner(paths, block, path),
        tag=tag,
        artifacts=ArtifactSet(path, primary_name="tsv"),
        inputs=tuple(paths.values()),
        pres=tuple(manifests.values()),
        determinants=(block, *_MODELS),
    )


def _calls(
    gatk: GATK,
    bcf: BCFtools,
    reference: EnsemblGenome,
    targets: FileSource,
    bams: Mapping[str, MappedElement],
    indices: Mapping[str, Element],
    model: str,
    folder: Path,
    prefix: str,
    sites: VcfElement | None = None,
) -> list[VcfElement]:
    """Build a model arm with the production orientation policy for each stage."""
    stage = "discovery" if sites is None else "force"
    tag = Tag(flag=f"{prefix}_{model}_{stage}")
    calls = []
    for sample, bam in bams.items():
        out = Out(folder=folder / model / stage / safe_name(sample))
        raw = gatk.mutect2(
            bam,
            reference,
            bam_indices=indices[sample],
            targets_padded=targets,
            alleles=sites,
            f1r2_tar_gz=False,
            tag=tag,
            out=out,
            par=Par(
                max_reads_per_alignment_start=0,
                disable_read_filter="NotDuplicateReadFilter",
                pcr_indel_model=model,
            ),
        )
        # Barcode-based mate swapping fixes the orientation for this assay.
        filtered = gatk.filter(raw, reference, tag=tag, out=out)
        calls.append(bcf.normalize(filtered, reference, tag=tag, out=out))
    return calls


def compare_pcr_models(
    gatk: GATK,
    bcf: BCFtools,
    reference: EnsemblGenome,
    targets: FileSource,
    bams: Mapping[str, MappedElement],
    indices: Mapping[str, Element],
    *,
    block: str | int,
    outdir: Path,
    manual: Path | None = None,
) -> TableElement:
    """Compare three PCR models on a shared blockwise candidate set.

    Parameters
    ----------
    gatk : GATK
        Configured GATK wrapper.
    bcf : BCFtools
        Wrapper used to normalize each filtered call set.
    reference : EnsemblGenome
        Indexed reference used across all models.
    targets : FileSource
        Amplicon BED.
    bams : mapping
        Tumor-only mapped samples for one block, keyed by sample name.
    indices : mapping
        BAM index elements keyed by sample name.
    block : str or int
        Block identifier shared across models.
    outdir : Path
        Comparison root. Each block receives its own subdirectory.
    manual : Path or None
        Optional TSV of additional variants shared across models.

    Returns
    -------
    TableElement
        Paired measurements with summary TSV and offline HTML diagnostics.
    """
    from mmalignments.models.aligners.pysam import Pysam

    if not bams or any(
        name != bam.tag.root or name not in indices or indices[name].tag.root != name
        for name, bam in bams.items()
    ):
        raise ValueError(
            "Provide matching mapped samples and BAM indices for the block"
        )
    prefix = f"pcr_{safe_name(block)}"
    folder = Path(outdir) / prefix
    discovery = {}
    manifests = {}
    for model in _MODELS:
        discovery[model] = _calls(
            gatk, bcf, reference, targets, bams, indices, model, folder, prefix
        )
        manifests[model] = Pysam().collect_mutations(
            discovery[model],
            samples=list(bams),
            block=f"{prefix}_{model}",
            outdir=folder / model,
            manual=manual,
        )
    shared = _union(manifests, str(block), folder)
    sites = gatk.create_candidate_vcf(shared, reference, targets=targets)
    counts = {}
    for model in _MODELS:
        forced = _calls(
            gatk, bcf, reference, targets, bams, indices, model, folder, prefix, sites
        )
        counts[model] = gatk.mutationcount(
            shared,
            forced,
            discovery=discovery[model],
            block=f"{prefix}_{model}",
            meta_columns=_META,
            tag=Tag(flag=model),
            out=Out(folder=folder / model),
        )
    return _comparison(counts, Path(reference.fasta), folder, tuple(bams))


def _phase_links(frame: pd.DataFrame) -> dict[tuple[str, str], str]:
    """Describe relative phase, invariant to swapping both haplotype labels."""
    groups: dict[tuple[str, str, str, str], dict[str, str]] = {}
    for row in frame.itertuples():
        if row.PGT in {"0|1", "1|0"} and (
            row.PID not in {"", "."} or row.PS not in {"", "."}
        ):
            groups.setdefault((row.sample, row.chrom, row.PID, row.PS), {})[
                row.mutation_id
            ] = row.PGT
    return {
        (sample, name): json.dumps(
            {
                other: "same" if pgt == value else "opposite"
                for other, value in members.items()
                if other != name
            },
            sort_keys=True,
        )
        for (sample, _, _, _), members in groups.items()
        if len(members) > 1
        for name, pgt in members.items()
    }


def _context(frame: pd.DataFrame, fasta: Path) -> dict[str, tuple[str, int, int, str]]:
    """Describe length and longest homopolymer within ten flanking bases."""
    import re

    import pysam

    lookup = {}
    with pysam.FastaFile(str(fasta)) as reference:
        for row in frame.drop_duplicates("mutation_id").itertuples():
            start = int(row.pos) - 1
            seq = reference.fetch(
                row.chrom, max(0, start - 10), start + len(row.ref) + 10
            ).upper()
            longest = max(
                (len(m[0]) for m in re.finditer(r"([ACGT])\1*", seq)), default=0
            )
            delta = len(row.alt) - len(row.ref)
            kind = "indel" if delta else "SNV" if len(row.ref) == 1 else "MNV"
            lookup[row.mutation_id] = (kind, delta, longest, seq)
    return lookup


def _paired(
    paths: dict[str, Path], fasta: Path, samples: tuple[str, ...]
) -> pd.DataFrame:
    """Align allele and sample identities and compute paired deviations."""
    import pandas as pd

    frames = []
    keys = ["sample", "mutation_id"]
    for model, path in paths.items():
        frame = read_frame(path, dtype=str, keep_default_na=False)
        if frame.duplicated(keys).any():
            raise ValueError(f"Duplicate sample and allele in {path}")
        frame["model"] = model
        frame["discovery_pass"] = [
            r.sample in json.loads(r.passing_by_model)[model]
            for r in frame.itertuples()
        ]
        links = _phase_links(frame)
        frame["phase_links"] = [
            links.get((r.sample, r.mutation_id), "") for r in frame.itertuples()
        ]
        frames.append(frame)
    data = pd.concat(frames, ignore_index=True)
    expected = len(samples) * data.mutation_id.nunique() * len(_MODELS)
    if len(data) != expected or not set(data["sample"]).issubset(samples):
        raise ValueError("PCR model arms must contain identical sample and allele sets")
    context = _context(data, fasta)
    for i, name in enumerate(
        ("variant_class", "length_change", "max_homopolymer", "reference_window")
    ):
        data[name] = [context[key][i] for key in data.mutation_id]
    for name in ("vaf_percent", "TLOD", "fragment_depth", "alt_fragment_count"):
        data[name] = pd.to_numeric(
            data[name].replace({"": None, ".": None}), errors="raise"
        ).astype(float)
    ref = data.loc[
        data.model == "CONSERVATIVE", keys + ["vaf_percent", "TLOD", "phase_links"]
    ]
    data = data.merge(
        ref, on=keys, suffixes=("", "_conservative"), validate="many_to_one"
    )
    data["delta_vaf_pp"] = data.vaf_percent - data.vaf_percent_conservative
    data["delta_tlod"] = data.TLOD - data.TLOD_conservative
    # A missing partner is not evidence that the relative phase flipped.
    changes = []
    for current, baseline in zip(data.phase_links, data.phase_links_conservative):
        left, right = json.loads(current or "{}"), json.loads(baseline or "{}")
        shared = left.keys() & right.keys()
        changes.append(any(left[k] != right[k] for k in shared) if shared else None)
    data["phase_changed"] = pd.array(changes, dtype="boolean")
    data["pass_sample_count"] = data.groupby(
        ["model", "mutation_id"]
    ).discovery_pass.transform("sum")
    return data


def _plots(data: pd.DataFrame, summary: pd.DataFrame, output: Path) -> None:
    """Render a standalone, interactive diagnostic report."""
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    fig = make_subplots(
        rows=3,
        cols=2,
        subplot_titles=(
            "Discovery PASS by class",
            "Force evaluation by model",
            "Paired fragment VAF",
            "Indel discovery by reference context",
            "Discovery PASS by indel size",
            "Change in forced TLOD",
        ),
        vertical_spacing=0.12,
    )
    for model, color in zip(_MODELS, ("#27689a", "#17826d", "#b54a21")):
        subset = data[data.model == model]
        stats = summary[summary.model == model]
        style = dict(name=model, legendgroup=model, marker_color=color)
        fig.add_trace(
            go.Bar(
                x=["SNV", "MNV", "indel"],
                y=[stats[k].sum() for k in ("pass_snv", "pass_mnv", "pass_indel")],
                **style,
            ),
            1,
            1,
        )
        fig.add_trace(
            go.Bar(
                x=["Missing", "Unresolved", "No depth estimate", "Measured"],
                y=[
                    stats[k].sum()
                    for k in ("missing", "unresolved", "no_estimate", "measured")
                ],
                showlegend=False,
                **style,
            ),
            1,
            2,
        )
        measured = subset.dropna(subset=["vaf_percent_conservative", "vaf_percent"])
        fig.add_trace(
            go.Scatter(
                x=measured.vaf_percent_conservative,
                y=measured.vaf_percent,
                mode="markers",
                text=measured["sample"] + " " + measured.mutation_id,
                showlegend=False,
                **style,
            ),
            2,
            1,
        )
        indels = subset[
            (subset.variant_class == "indel") & (subset.discovery_pass.eq(True))
        ]
        freq = indels.max_homopolymer.value_counts().sort_index()
        fig.add_trace(
            go.Bar(x=freq.index, y=freq.values, showlegend=False, **style), 2, 2
        )
        lengths = indels.length_change.value_counts().sort_index()
        fig.add_trace(
            go.Bar(x=lengths.index, y=lengths.values, showlegend=False, **style), 3, 1
        )
        scores = subset.dropna(subset=["delta_tlod"])
        fig.add_trace(
            go.Scatter(
                x=scores.TLOD_conservative,
                y=scores.delta_tlod,
                mode="markers",
                text=scores["sample"] + " " + scores.mutation_id,
                showlegend=False,
                **style,
            ),
            3,
            2,
        )
    fig.update_xaxes(title_text="ALT minus REF length (bp)", row=3, col=1)
    fig.update_xaxes(title_text="CONSERVATIVE TLOD", row=3, col=2)
    fig.update_yaxes(title_text="Model minus CONSERVATIVE", row=3, col=2)
    fig.update_xaxes(title_text="CONSERVATIVE fragment VAF (%)", row=2, col=1)
    fig.update_yaxes(title_text="Model fragment VAF (%)", row=2, col=1)
    fig.update_xaxes(title_text="Longest homopolymer in REF ± 10 bp", row=2, col=2)
    fig.update_layout(
        title="PCR indel model comparison · sample–allele observations"
        if len(data)
        else "No selected candidates",
        template="plotly_white",
        height=1150,
        barmode="group",
    )
    fig.write_html(str(output), include_plotlyjs=True, auto_open=False)


def _report_runner(
    paths: dict[str, Path],
    fasta: Path,
    samples: tuple[str, ...],
    output: Path,
    summary: Path,
    html: Path,
) -> Runnable:
    """Write all paired observations, per-sample summary and offline plots."""

    def run() -> None:
        import pandas as pd

        data = _paired(paths, fasta, samples)
        rows = []
        for model in _MODELS:
            for sample in samples:
                part = data[(data.model == model) & (data["sample"] == sample)]
                passed = part.loc[part.discovery_pass.eq(True)]
                rows.append(
                    dict(
                        model=model,
                        sample=sample,
                        candidates=len(part),
                        pass_snv=(passed.variant_class == "SNV").sum(),
                        pass_mnv=(passed.variant_class == "MNV").sum(),
                        pass_indel=(passed.variant_class == "indel").sum(),
                        missing=(part.representation == "missing").sum(),
                        unresolved=(
                            ~part.representation.isin(
                                ["missing", "exact", "equivalent"]
                            )
                        ).sum(),
                        no_estimate=(
                            part.representation.isin(["exact", "equivalent"])
                            & part.vaf_percent.isna()
                        ).sum(),
                        measured=part.vaf_percent.count(),
                        phase_comparable=part.phase_changed.count(),
                        phase_changed=part.phase_changed.sum(),
                        paired_tlod=part.delta_tlod.count(),
                        paired=part.delta_vaf_pp.count(),
                        median_abs_delta_pp=part.delta_vaf_pp.dropna().abs().median(),
                    )
                )
        stats = pd.DataFrame(rows)
        write_frame(data, output, index=False)
        write_frame(stats, summary, index=False)
        _plots(data, stats, html)

    return Runnable(run, display="Compare PCR indel model arms")


@element
def _comparison(
    counts: dict[str, Element], fasta: Path, folder: Path, samples: tuple[str, ...]
) -> TableElement:
    """Register comparison outputs and count-table dependencies."""
    paths = {m: c.counts.resolve() for m, c in counts.items()}
    tag = counts["CONSERVATIVE"].tag.bump(flag="comparison")
    output = folder / "paired.tsv"
    summary = folder / "summary.tsv"
    html = folder / "diagnostics.html"
    return TableElement(
        Element.generate_key(tag, "pcr", "comparison"),
        _report_runner(paths, fasta, samples, output, summary, html),
        tag=tag,
        artifacts=ArtifactSet(output, primary_name="tsv", summary=summary, html=html),
        inputs=(*paths.values(), fasta, Path(str(fasta) + ".fai")),
        pres=tuple(counts.values()),
        determinants=(*_MODELS, *samples),
    )
