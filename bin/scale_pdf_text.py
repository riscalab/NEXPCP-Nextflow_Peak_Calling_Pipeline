#!/usr/bin/env python3
"""Enlarge editable PDF plot text modestly relative to each page's dimensions.

The target median font size is proportional to the shorter page dimension,
clamped to a practical point-size range. Font hierarchy is retained subject to
an upscaling and maximum-font cap. Rasterized or outlined text cannot be changed.
"""
from __future__ import annotations
import argparse
import statistics
import sys
from pathlib import Path

try:
    from pypdf import PdfReader, PdfWriter, overwrite_configuration
    from pypdf.generic import ContentStream, FloatObject
except ImportError as exc:
    raise SystemExit("Missing dependency pypdf. Install with: python -m pip install pypdf") from exc


# A proportional target needs a practical point-size range. Treating 10% of a
# page dimension literally produces fonts around 60 points on letter-sized
# pages, which makes plot labels overlap and run off the page.
MIN_MEDIAN_FONT_PT = 7.5
MAX_MEDIAN_FONT_PT = 10.0
MAX_UPSCALE = 2.0
MAX_FONT_PT = 24.0


def scale_page_text(page, reader, fraction):
    contents = page.get_contents()
    if contents is None:
        return 0
    stream = ContentStream(contents, reader)
    sizes = []
    for operands, operator in stream.operations:
        if operator == b"Tf" and len(operands) >= 2:
            try:
                size = float(operands[1])
            except (TypeError, ValueError):
                continue
            if size > 0:
                sizes.append(size)
    if not sizes:
        return 0

    page_short_side = min(float(page.mediabox.width), float(page.mediabox.height))
    target = fraction * page_short_side
    target = min(MAX_MEDIAN_FONT_PT, max(MIN_MEDIAN_FONT_PT, target))
    median_size = statistics.median(sizes)
    # Enlarge small labels modestly, but never shrink text that is already
    # large enough. The cap limits collisions because PDF text positions are
    # fixed when only the Tf (font size) operator is edited.
    scale = min(MAX_UPSCALE, max(1.0, target / median_size))
    for operands, operator in stream.operations:
        if operator == b"Tf" and len(operands) >= 2:
            try:
                size = float(operands[1])
            except (TypeError, ValueError):
                continue
            if size > 0:
                operands[1] = FloatObject(str(min(MAX_FONT_PT, size * scale)))
    page.replace_contents(stream)
    return len(sizes)


def process_pdf(source, destination, fraction):
    # Dense vector plots may contain far more operations than pypdf's safe
    # default. Keep a bounded, higher budget for these trusted lab outputs.
    overwrite_configuration(stream_parsing_work_maximum_count=50_000_000)
    reader = PdfReader(str(source))
    if reader.is_encrypted and not reader.decrypt(""):
        raise ValueError("encrypted PDF could not be opened")

    # Clone first so each page belongs to the writer before replace_contents.
    writer = PdfWriter(clone_from=reader)
    changed = 0
    for page in writer.pages:
        changed += scale_page_text(page, writer, fraction) > 0
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("wb") as output_file:
        writer.write(output_file)
    return changed


def main():
    parser = argparse.ArgumentParser(
        description="Scale editable PDF text relative to page size; write a separate output tree."
    )
    parser.add_argument("input", type=Path, help="PDF file or directory to scan recursively")
    parser.add_argument("--fraction", type=float, default=0.015,
                        help=("target median font size as a fraction of the shorter page dimension "
                              "(default 0.015; final target is clamped to 7.5-10 pt and enlarged by at most 2x)"))
    parser.add_argument("--output", type=Path, help="output directory")
    parser.add_argument("--exclude", type=Path, action="append", default=[],
                        help="directory to exclude from recursive scanning; may be repeated")
    args = parser.parse_args()
    if not 0 < args.fraction <= 1:
        parser.error("--fraction must be greater than 0 and at most 1")

    source = args.input.expanduser().resolve()
    if args.output:
        output_root = args.output.expanduser().resolve()
    elif source.is_dir():
        output_root = source.with_name(source.name + "_text_scaled")
    else:
        output_root = source.parent / (source.stem + "_text_scaled")

    if source.is_file():
        if source.suffix.lower() != ".pdf":
            parser.error(f"input file is not a PDF: {source}")
        pdfs = [source]
    elif source.is_dir():
        pdfs = []
        excluded_roots = [output_root] + [item.expanduser().resolve() for item in args.exclude]
        for path in source.rglob("*"):
            if not path.is_file() or path.suffix.lower() != ".pdf":
                continue
            relative_parts = path.relative_to(source).parts
            if any(part in {"work", ".nextflow"} for part in relative_parts[:-1]):
                continue
            if any(path == root or root in path.parents for root in excluded_roots):
                continue
            pdfs.append(path)
        pdfs.sort()
    else:
        parser.error(f"input path does not exist: {source}")
    if not pdfs:
        print(f"No PDFs found under {source}", file=sys.stderr)
        return 1

    scaled = no_text = skipped = failed = 0
    for pdf_path in pdfs:
        relative = Path(pdf_path.name) if source.is_file() else pdf_path.relative_to(source)
        output_path = output_root / relative
        try:
            changed_pages = process_pdf(pdf_path, output_path, args.fraction)
        except Exception as exc:
            # Preserve every input in the output tree even if one PDF is not
            # parseable/scalable. Report the exception but don't fail the batch.
            try:
                import shutil
                output_path.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(pdf_path, output_path)
            except Exception as copy_exc:
                failed += 1
                print(f"ERROR {pdf_path}: {exc}; unchanged copy also failed: {copy_exc}", file=sys.stderr)
                continue
            skipped += 1
            print(f"WARNING {pdf_path}: left unchanged ({exc})", file=sys.stderr)
            continue
        if changed_pages:
            scaled += 1
            print(f"Scaled {pdf_path} -> {output_path} ({changed_pages} page(s))")
        else:
            no_text += 1
            print(f"No editable text; copied unchanged: {pdf_path} -> {output_path}")
    print(f"Finished: {scaled} scaled, {no_text} without editable text, {skipped} left unchanged after errors, {failed} failed. Output: {output_root}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
