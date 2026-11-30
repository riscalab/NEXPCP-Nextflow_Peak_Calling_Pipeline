#!/usr/bin/env python3
"""Apply consistent label wrapping and larger text to deepTools plots."""

from __future__ import annotations

import importlib
import gzip
import json
import os
import re
import sys
import textwrap


SUPPORTED_TOOLS = {"plotHeatmap", "plotProfile", "plotEnrichment"}
LABEL_OPTIONS = {
    "--samplesLabel", "--regionsLabel", "--labels", "--regionLabels",
    "-z", "-l",
}
SINGLE_TEXT_OPTIONS = {
    "--plotTitle", "-T", "--xAxisLabel", "-x", "--yAxisLabel", "-y",
    "--startLabel", "--endLabel", "--refPointLabel",
}
WRAP_WIDTH = 14
FONT_SCALE = 2


def wrap_text(value: str, *, filename: bool = False) -> str:
    """Wrap a label or caption while keeping BED and signal names readable."""
    value = value.strip()
    if filename:
        value = os.path.basename(value)
        value = re.sub(
            r"\.(?:bigwig|bw|bam|cram|broadpeak|narrowpeak|bed)(?:\.gz)?$",
            "",
            value,
            flags=re.IGNORECASE,
        )
    value = value.replace("_", " ")
    wrapped_lines = []
    for line in value.splitlines() or [value]:
        wrapped_lines.extend(textwrap.wrap(
            line,
            width=WRAP_WIDTH,
            break_long_words=True,
            break_on_hyphens=False,
        ) or [""])
    return "\n".join(wrapped_lines)


def _option_values(arguments: list[str], options: set[str]) -> list[str]:
    for index, argument in enumerate(arguments):
        if argument in options:
            values = []
            for value in arguments[index + 1:]:
                if value.startswith("-"):
                    break
                values.append(value)
            return values
    return []


def _matrix_header_labels(arguments: list[str]) -> tuple[list[str], list[str]]:
    """Read only the small metadata header; do not load the full matrix."""
    matrix_path = None
    for index, argument in enumerate(arguments):
        if argument in {"-m", "--matrixFile"} and index + 1 < len(arguments):
            matrix_path = arguments[index + 1]
            break
    if not matrix_path:
        return [], []

    try:
        with open(matrix_path, "rb") as probe:
            compressed = probe.read(2) == b"\x1f\x8b"
        opener = gzip.open if compressed else open
        with opener(matrix_path, "rt", encoding="utf-8") as handle:
            header = handle.readline().strip()
        if not header.startswith("@"):
            return [], []
        metadata = json.loads(header[1:])
        return metadata.get("sample_labels", []), metadata.get("group_labels", [])
    except (OSError, ValueError, TypeError):
        return [], []


def _add_default_matrix_labels(arguments: list[str]) -> list[str]:
    """Wrap labels stored in computeMatrix when CLI labels were omitted."""
    result = list(arguments)
    sample_labels, group_labels = _matrix_header_labels(result)
    if sample_labels and not any(x in result for x in ("--samplesLabel",)):
        result.extend(["--samplesLabel", *[wrap_text(str(x), filename=True) for x in sample_labels]])
    if group_labels and not any(x in result for x in ("--regionsLabel", "-z")):
        result.extend(["--regionsLabel", *[wrap_text(str(x), filename=True) for x in group_labels]])
    return result


def _enrichment_table_label(value: str) -> str:
    """Keep table identifiers single-line and retain underscores for downstream R."""
    value = os.path.basename(value)
    value = re.sub(r"\.(?:bam|cram|bed|broadpeak|narrowpeak)(?:\.gz)?$", "", value,
                   flags=re.IGNORECASE)
    return re.sub(r"[\r\n\t]+", " ", value).strip()


def _add_default_enrichment_labels(arguments: list[str]) -> list[str]:
    """Never send display wrapping to plotEnrichment's unquoted TSV writer."""
    result = list(arguments)
    bam_files = _option_values(result, {"--bamfiles", "-b"})
    bed_files = _option_values(result, {"--BED"})
    if bam_files and not any(x in result for x in ("--labels", "-l")):
        result.extend(["--labels", *[_enrichment_table_label(x) for x in bam_files]])
    if bed_files and "--regionLabels" not in result:
        result.extend(["--regionLabels", *[_enrichment_table_label(x) for x in bed_files]])
    # Explicit user labels also need to be safe for the raw counts table.
    in_labels = False
    for index, value in enumerate(result):
        if value.startswith("-"):
            in_labels = value in {"--labels", "-l", "--regionLabels"}
        elif in_labels:
            result[index] = re.sub(r"[\r\n\t]+", " ", value)
    return result


def _wrap_enrichment_display(value: str, width: int = 24) -> str:
    """Shorten only the displayed preparation suffix, keeping biological labels."""
    value = re.sub(r"_new_sorted(?=\s|$)", "", value)
    value = re.sub(r"\.(?:bed|broadpeak|narrowpeak|bam)$", "", value, flags=re.I)
    value = value.replace("_", " ")
    return "\n".join(textwrap.fill(line, width=width, break_long_words=True,
                                     break_on_hyphens=False) for line in value.splitlines())


def _format_enrichment_figure(figure) -> None:
    """Lay out enrichment bars after wrapping, without the global font doubling."""
    if getattr(figure, "_pipeline_enrichment_formatted", False):
        return
    columns = rows = 1
    most_bars = 1
    for axis in figure.axes:
        labels = [tick.get_text() for tick in axis.get_xticklabels()]
        most_bars = max(most_bars, len(labels))
        axis.set_xticks(axis.get_xticks())
        axis.set_xticklabels([_wrap_enrichment_display(x) for x in labels],
                             rotation=60, ha="right", va="top",
                             rotation_mode="anchor", fontsize=10)
        axis.tick_params(axis="y", labelsize=10)
        # Put the sample name above its panel instead of in a long rotated y label.
        ylabel = axis.get_ylabel()
        if ylabel.startswith("% alignments in ") and not axis.get_title():
            axis.set_title(_wrap_enrichment_display(ylabel[len("% alignments in "):], 42),
                           fontsize=12, pad=12)
            axis.set_ylabel("Alignments overlapping regions (%)", fontsize=11)
        else:
            axis.set_ylabel(_wrap_enrichment_display(ylabel, 42), fontsize=11)
            axis.set_title(_wrap_enrichment_display(axis.get_title(), 42), fontsize=12)
        axis.set_xlabel(_wrap_enrichment_display(axis.get_xlabel()), fontsize=11)
        if axis.get_subplotspec() is not None:
            grid = axis.get_subplotspec().get_gridspec()
            columns, rows = max(columns, grid.ncols), max(rows, grid.nrows)
    if figure._suptitle is not None:
        figure._suptitle.set_text(_wrap_enrichment_display(figure._suptitle.get_text(), 80))
        figure._suptitle.set_fontsize(13)
    width, height = figure.get_size_inches()
    figure.set_size_inches(max(width, columns * max(6, 2 + 0.7 * most_bars)),
                           max(height, rows * 7), forward=True)
    figure.tight_layout(pad=1.5, w_pad=2, h_pad=3)
    figure._pipeline_enrichment_formatted = True


def wrap_label_arguments(arguments: list[str]) -> list[str]:
    """Wrap sample, region, axis, and title labels without changing their counts."""
    result = []
    index = 0
    while index < len(arguments):
        argument = arguments[index]
        result.append(argument)
        index += 1
        if argument in LABEL_OPTIONS:
            while index < len(arguments) and not arguments[index].startswith("-"):
                result.append(wrap_text(arguments[index], filename=True))
                index += 1
        elif argument in SINGLE_TEXT_OPTIONS and index < len(arguments):
            result.append(wrap_text(arguments[index]))
            index += 1
    return result


def double_matplotlib_text(tool: str) -> None:
    """Double every text artist once, immediately before a figure is saved."""
    from matplotlib.figure import Figure
    from matplotlib.text import Text

    original_savefig = Figure.savefig

    def savefig_with_larger_text(self, *args, **kwargs):
        if tool == "plotEnrichment":
            _format_enrichment_figure(self)
            kwargs.setdefault("bbox_inches", "tight")
            kwargs.setdefault("pad_inches", 0.2)
            return original_savefig(self, *args, **kwargs)
        if tool == "plotHeatmap":
            for axis in self.axes:
                legend = axis.get_legend()
                if legend is None:
                    continue

                # DeepTools puts the summary-profile legend inside its last
                # (far-right) profile panel. Reserve part of that panel for it.
                position = axis.get_position()
                plot_width = position.width * 0.58
                axis.set_position([position.x0, position.y0, plot_width, position.height])
                legend.set_bbox_to_anchor((1.04, 1.0), transform=axis.transAxes)
                legend.set_in_layout(True)
                break

        if not getattr(self, "_pipeline_deeptools_text_doubled", False):
            for artist in self.findobj(match=Text):
                # Also catch names generated inside deepTools, including BED
                # headings in scale-regions (TSS-to-TES) heatmaps. Preserve
                # numeric tick labels and Matplotlib math expressions.
                label = artist.get_text()
                if len(label) > WRAP_WIDTH and "$" not in label and re.search(r"[A-Za-z_]", label):
                    artist.set_text(wrap_text(label))
                try:
                    artist.set_fontsize(float(artist.get_fontsize()) * FONT_SCALE)
                except (TypeError, ValueError):
                    continue
            self._pipeline_deeptools_text_doubled = True
        return original_savefig(self, *args, **kwargs)

    Figure.savefig = savefig_with_larger_text


def main() -> None:
    if len(sys.argv) < 2 or sys.argv[1] not in SUPPORTED_TOOLS:
        raise SystemExit(
            "Usage: deeptools_plot_text.py "
            "{plotHeatmap|plotProfile|plotEnrichment} [deepTools options]"
        )

    tool = sys.argv[1]
    arguments = sys.argv[2:]
    if tool in {"plotHeatmap", "plotProfile"}:
        arguments = _add_default_matrix_labels(arguments)
    elif tool == "plotEnrichment":
        arguments = _add_default_enrichment_labels(arguments)
    # Enrichment labels are also table keys; wrap their text artists, not CLI inputs.
    if tool != "plotEnrichment":
        arguments = wrap_label_arguments(arguments)
    sys.argv = [tool, *arguments]
    double_matplotlib_text(tool)
    module = importlib.import_module(f"deeptools.{tool}")
    module.main()


if __name__ == "__main__":
    main()
