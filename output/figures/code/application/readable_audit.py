#!/usr/bin/env python3
"""Create typography-only audit copies of the four application PDFs.

The original plotting code was located in:

* ``TIMSS2011_grade8.R`` (TIMSS heatmap and country bars)
* ``CRYSTAL_eco_final.R`` in the legacy OneDrive ecology directory
  (species memberships and spatial parameter support)

Those exploratory scripts depend on helper functions retained in an old R
session. A fresh raw-data rerun can therefore change the fitted matrices. To
keep the manuscript results exactly fixed, this audit builder treats the four
current manuscript PDFs as the authoritative plot-data snapshots. It removes
only their text operators, preserves every graphical mark, and redraws the
same labels with larger publication-scale type. The ecology membership figure
is also stretched vertically to provide enough line spacing for 122 species.

No manuscript file or currently referenced PDF is overwritten.
"""

from __future__ import annotations

import io
import math
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Literal

from pypdf import PdfReader, PdfWriter, Transformation
from pypdf.generic import ContentStream
from reportlab.lib.colors import HexColor, white
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfgen import canvas


MANUSCRIPT_DIR = Path("output/figures/published")
PROGRAM_DIR = Path(".")
OUTPUT_DIR = PROGRAM_DIR / "output" / "figures" / "generated" / "application_typography"


@dataclass(frozen=True)
class FigureSpec:
    source_name: str
    output_name: str
    kind: Literal["timss_theta", "timss_country", "eco_membership", "eco_spatial"]
    y_scale: float = 1.0
    side_margin: float = 0.0
    top_margin: float = 0.0
    page_width: float | None = None
    content_x_scale: float = 1.0
    content_x_shift: float = 0.0
    label_right: float | None = None


@dataclass
class TextObject:
    text: str
    matrix: tuple[float, float, float, float, float, float]
    font_resource: str

    @property
    def original_size(self) -> float:
        a, b, _, _, _, _ = self.matrix
        return math.hypot(a, b)


# ---------------------------------------------------------------------------
# TIMSS HEATMAP MANUAL ADJUSTMENTS
# ---------------------------------------------------------------------------
# Increase ROW_HEIGHT_SCALE to make every heatmap row taller (1.20 = 20%).
# COLUMN_WIDTH_SCALE controls horizontal cell width; 1.00 keeps the source
# width. X_SHIFT moves the heatmap and its column text left/right if needed.
# LABEL_RIGHT_EDGE is the right edge of the category-label column: increase it
# for more label room, but keep it left of the heatmap (which begins near 306).
# PAGE_WIDTH controls the final PDF canvas/crop width.
TIMSS_ROW_HEIGHT_SCALE = 1.20
TIMSS_COLUMN_WIDTH_SCALE = 1.00
TIMSS_HEATMAP_X_SHIFT = 0.0
TIMSS_LABEL_RIGHT_EDGE = 295.0
TIMSS_PAGE_WIDTH = 720.0

# These four values control text size independently. With the current geometry,
# keep COLUMN_LABEL_FONT_SIZE at or below 21 pt so "Attribute 1" remains inside
# its 100-pt cell, and CATEGORY_LABEL_FONT_SIZE at or below 20 pt so the longest
# category stays inside the 295-pt label area. The cell values remain unchanged.
TIMSS_TITLE_FONT_SIZE = 32.0
TIMSS_COLUMN_LABEL_FONT_SIZE = 20.5
TIMSS_CATEGORY_LABEL_FONT_SIZE = 20.0
TIMSS_CELL_VALUE_FONT_SIZE = 13.5

# TIMSS country chart: increase this canvas width if the right-side legend is
# too close to the page edge. The source width is 576 pt; this adds 44 pt of
# right-side space without stretching the bars or changing their values.
TIMSS_COUNTRY_PAGE_WIDTH = 620.0

# ---------------------------------------------------------------------------
# ECOLOGY SPECIES HEATMAP MANUAL ADJUSTMENTS
# ---------------------------------------------------------------------------
# These values deliberately optimize text-to-canvas ratio: LaTeX displays the
# PDF at a fixed width, so increasing the canvas together with the font does not
# improve effective readability. CELL_WIDTH must remain wider than the rendered
# The attribute axis uses one shared title and large 1-4 cell labels.
ECOLOGY_PAGE_HEIGHT = 855.0
ECOLOGY_ROW_HEIGHT = 12.55
ECOLOGY_CELL_WIDTH = 80.0
ECOLOGY_LABEL_COLUMN_WIDTH = 117.0
ECOLOGY_LABEL_TO_HEATMAP_GAP = 4.0
ECOLOGY_OUTER_MARGIN = 4.0
ECOLOGY_PANEL_COLUMN_GAP = 4.0
ECOLOGY_PANEL_ROW_GAP = 6.0
ECOLOGY_BOTTOM_HEATMAP_Y = 44.0
ECOLOGY_SPECIES_FONT_SIZE = 13.4
ECOLOGY_ATTRIBUTE_FONT_SIZE = 22.0
ECOLOGY_ATTRIBUTE_TITLE_FONT_SIZE = 16.0
ECOLOGY_TITLE_FONT_SIZE = 28.0
ECOLOGY_LEGEND_FONT_SIZE = 16.0
ECOLOGY_UPPER_ATTRIBUTE_Y_CUTOFF = 200.0


SPECS = (
    FigureSpec(
        "TIMSS Theta Slides.pdf",
        "TIMSS_item_parameters_readable_audit.pdf",
        "timss_theta",
        y_scale=TIMSS_ROW_HEIGHT_SCALE,
        top_margin=14.0,
        page_width=TIMSS_PAGE_WIDTH,
        content_x_scale=TIMSS_COLUMN_WIDTH_SCALE,
        content_x_shift=TIMSS_HEATMAP_X_SHIFT,
        label_right=TIMSS_LABEL_RIGHT_EDGE,
    ),
    FigureSpec(
        "TIMSS Country.pdf",
        "TIMSS_country_attributes_readable_audit.pdf",
        "timss_country",
        page_width=TIMSS_COUNTRY_PAGE_WIDTH,
    ),
    FigureSpec(
        "eco_A_fin.pdf",
        "ecology_species_memberships_readable_audit.pdf",
        "eco_membership",
    ),
    FigureSpec(
        "eco_theta_all.pdf",
        "ecology_spatial_support_readable_audit.pdf",
        "eco_spatial",
        top_margin=20.0,
    ),
)


def operand_text(value: object) -> str:
    """Decode a pypdf text-showing operand without changing its characters."""

    if hasattr(value, "get_original_bytes"):
        raw = value.get_original_bytes()
        try:
            return raw.decode("latin-1")
        except UnicodeDecodeError:
            pass
    return str(value)


def parse_text_objects(reader: PdfReader, page_index: int = 0) -> list[TextObject]:
    page = reader.pages[page_index]
    stream = ContentStream(page.get_contents(), reader)
    objects: list[TextObject] = []
    in_text = False
    matrix: tuple[float, float, float, float, float, float] | None = None
    font_resource = "/F2"
    fragments: list[str] = []

    for operands, operator in stream.operations:
        if operator == b"BT":
            in_text = True
            matrix = None
            fragments = []
            font_resource = "/F2"
        elif in_text and operator == b"Tf":
            font_resource = str(operands[0])
        elif in_text and operator == b"Tm":
            matrix = tuple(float(value) for value in operands)  # type: ignore[assignment]
        elif in_text and operator == b"Tj":
            fragments.append(operand_text(operands[0]))
        elif in_text and operator == b"TJ":
            fragments.extend(
                operand_text(value)
                for value in operands[0]
                if not isinstance(value, (int, float))
            )
        elif operator == b"ET" and in_text:
            if matrix is not None and fragments:
                objects.append(
                    TextObject("".join(fragments), matrix, font_resource)
                )
            in_text = False

    return objects


def remove_text_layer(document: PdfReader | PdfWriter, page_index: int = 0) -> None:
    """Drop BT...ET blocks while preserving every non-text graphics operator."""

    page = document.pages[page_index]
    original = ContentStream(page.get_contents(), document)
    filtered = ContentStream(None, document)
    in_text = False
    operations = []

    for operands, operator in original.operations:
        if operator == b"BT":
            in_text = True
            continue
        if operator == b"ET" and in_text:
            in_text = False
            continue
        if not in_text:
            operations.append((operands, operator))

    filtered.operations = operations
    page.replace_contents(filtered)


def display_text(spec: FigureSpec, text: str) -> str:
    """Apply figure-specific presentation edits to displayed labels."""

    if spec.kind == "timss_theta" and "\\" in text and "(M0" in text:
        concise = re.sub(r"\s*\(T\)", "", text)
        concise = re.sub(r"\s*\(M0[^)]*\).*$", "", concise)
        return "\\".join(part.strip().lower().capitalize() for part in concise.split("\\"))

    if text.startswith("Attribute") and text[-1:].isdigit() and " " not in text:
        return f"Attribute {text[-1]}"
    return text


def is_ecology_species_name(text: str) -> bool:
    """Return whether text is a two-part scientific name in this figure."""

    parts = text.split()
    return (
        text != "Overlapping Clusters"
        and len(parts) == 2
        and all(part.isalpha() for part in parts)
    )


def ecology_species_abbreviations(
    text_objects: Iterable[TextObject],
) -> dict[str, str]:
    """Abbreviate genera while disambiguating duplicate abbreviated names."""

    species = [obj.text for obj in text_objects if is_ecology_species_name(obj.text)]
    normalized = {
        name: (name.split()[0].capitalize(), name.split()[1].lower())
        for name in species
    }
    initial_labels = {
        name: f"{genus[0]}. {epithet}"
        for name, (genus, epithet) in normalized.items()
    }
    label_counts = Counter(initial_labels.values())
    genera = sorted({genus for genus, _ in normalized.values()})
    unique_prefix_lengths = {
        genus: next(
            length
            for length in range(3, len(genus) + 1)
            if sum(other.startswith(genus[:length]) for other in genera) == 1
        )
        for genus in genera
    }

    abbreviations = {}
    for name, (genus, epithet) in normalized.items():
        initial_label = initial_labels[name]
        if label_counts[initial_label] == 1:
            abbreviations[name] = initial_label
        else:
            prefix = genus[: unique_prefix_lengths[genus]]
            abbreviations[name] = f"{prefix}. {epithet}"
    return abbreviations


def classify_style(
    spec: FigureSpec, text_object: TextObject
) -> tuple[float, Literal["left", "center", "right"], str, str]:
    """Return size, alignment, font name, and color for one original label."""

    text = text_object.text
    size = text_object.original_size
    x = text_object.matrix[4]
    bold = "F3" in text_object.font_resource
    font = "Helvetica-Bold" if bold else "Helvetica"
    color = "#222222"

    if spec.kind == "timss_theta":
        if text == "Theta":
            return TIMSS_TITLE_FONT_SIZE, "center", "Helvetica-Bold", "#111111"
        if text.startswith("Attribute") or text == "Intercept":
            return TIMSS_COLUMN_LABEL_FONT_SIZE, "center", "Helvetica", color
        if size >= 11.5 and x < 300:
            return TIMSS_CATEGORY_LABEL_FONT_SIZE, "right", "Helvetica", "#333333"
        return TIMSS_CELL_VALUE_FONT_SIZE, "center", "Helvetica", "#111111"

    if spec.kind == "timss_country":
        if text == "Attributes across Countries":
            return 24.0, "center", "Helvetica-Bold", "#111111"
        if text == "Proportion":
            return 18.0, "center", "Helvetica-Bold", "#111111"
        if text == "Country":
            return 17.0, "left", "Helvetica-Bold", "#111111"
        if text.startswith("Attribute"):
            return 16.0, "center", "Helvetica", color
        if text.endswith("%"):
            return 15.0, "right", "Helvetica", color
        return 14.0, "left", "Helvetica", "#111111"

    if spec.kind == "eco_membership":
        if text == "Overlapping Clusters":
            return ECOLOGY_TITLE_FONT_SIZE, "center", "Helvetica-Bold", "#111111"
        if text.startswith("Attribute"):
            return ECOLOGY_ATTRIBUTE_FONT_SIZE, "center", "Helvetica", color
        if text in {"0", "1"}:
            return ECOLOGY_LEGEND_FONT_SIZE, "center", "Helvetica", "#111111"
        return ECOLOGY_SPECIES_FONT_SIZE, "right", "Helvetica-Oblique", "#333333"

    if text == "Observed Location":
        return 28.0, "center", "Helvetica-Bold", "#111111"
    if text.startswith("Attribute"):
        return 22.0, "center", "Helvetica-Bold", "#111111"
    if text == "Theta":
        return 15.0, "left", "Helvetica-Bold", "#111111"
    return 13.5, "center", "Helvetica", "#111111"


def hex_rgb(hex_color: str) -> tuple[float, float, float]:
    value = hex_color.removeprefix("#")
    return tuple(int(value[index : index + 2], 16) / 255 for index in (0, 2, 4))


def build_text_overlay(
    spec: FigureSpec,
    text_objects: Iterable[TextObject],
    width: float,
    height: float,
) -> bytes:
    """Redraw original labels at larger sizes, retaining their anchor points."""

    text_objects = list(text_objects)
    species_abbreviations = (
        ecology_species_abbreviations(text_objects)
        if spec.kind == "eco_membership"
        else {}
    )

    buffer = io.BytesIO()
    pdf = canvas.Canvas(buffer, pagesize=(width, height), pageCompression=1)

    if spec.kind == "eco_spatial":
        # The original 90 pt color key cannot accommodate legible labels at the
        # manuscript's narrow inclusion width. Replace only the key with a wider
        # version using the same turbo color progression and numeric endpoints.
        pdf.setFillColor(white)
        pdf.rect(150, 0, 276, 45, stroke=0, fill=1)
        bar_x, bar_y, bar_width, bar_height = 208.0, 19.0, 160.0, 11.0
        gradient_colors = [
            HexColor(value)
            for value in (
                "#30123B",
                "#466BE3",
                "#35ABF8",
                "#1AE4B6",
                "#A4FC3C",
                "#F9BA38",
                "#E1440D",
                "#7A0403",
            )
        ]
        pdf.saveState()
        clip = pdf.beginPath()
        clip.rect(bar_x, bar_y, bar_width, bar_height)
        pdf.clipPath(clip, stroke=0, fill=0)
        pdf.linearGradient(
            bar_x,
            bar_y,
            bar_x + bar_width,
            bar_y,
            gradient_colors,
            positions=[index / 7 for index in range(8)],
            extend=True,
        )
        pdf.restoreState()
        pdf.setFillColorRGB(*hex_rgb("#111111"))
        pdf.setFont("Helvetica-Bold", 15)
        title = "Theta"
        pdf.drawCentredString(width / 2, 34, title)
        pdf.setFont("Helvetica", 13.5)
        for value in (2.5, 5.0, 7.5, 10.0):
            tick_x = bar_x + bar_width * (value / 10.0)
            pdf.drawCentredString(tick_x, 4, f"{value:.1f}")

    for text_object in text_objects:
        if (
            spec.kind == "eco_membership"
            and text_object.text.startswith("Attribute")
            and text_object.matrix[5] > ECOLOGY_UPPER_ATTRIBUTE_Y_CUTOFF
        ):
            continue
        if spec.kind == "eco_spatial" and text_object.text in {
            "Theta",
            "2.5",
            "5.0",
            "7.5",
            "10.0",
        }:
            continue
        text = display_text(spec, text_object.text)
        text = species_abbreviations.get(text_object.text, text)
        new_size, alignment, font_name, color = classify_style(spec, text_object)
        a, b, c, d, x, y = text_object.matrix
        old_size = max(text_object.original_size, 1e-9)
        ux, uy = a / old_size, b / old_size
        vx, vy = c / old_size, d / old_size

        # y_scale stretches row spacing/graphics, while text keeps its point size.
        x0, y0 = x + spec.side_margin, y * spec.y_scale
        old_width = pdfmetrics.stringWidth(text_object.text, "Helvetica", old_size)
        new_width = pdfmetrics.stringWidth(text, font_name, new_size)
        anchor_fraction = {"left": 0.0, "center": 0.5, "right": 1.0}[alignment]
        shift = anchor_fraction * (old_width - new_width)
        x0 += ux * shift
        y0 += uy * shift

        if spec.kind == "timss_theta":
            is_category_label = "\\" in text_object.text and "(M0" in text_object.text
            if is_category_label and spec.label_right is not None:
                x0 = spec.label_right - new_width
            elif not is_category_label:
                original_anchor_x = x + anchor_fraction * old_width
                mapped_anchor_x = (
                    original_anchor_x * spec.content_x_scale + spec.content_x_shift
                )
                current_anchor_x = x0 + anchor_fraction * new_width
                x0 += mapped_anchor_x - current_anchor_x

        pdf.saveState()
        pdf.setFillColorRGB(*hex_rgb(color))
        pdf.transform(ux, uy, vx, vy, x0, y0)
        pdf.setFont(font_name, new_size)
        pdf.drawString(0, 0, text)
        pdf.restoreState()

    pdf.showPage()
    pdf.save()
    return buffer.getvalue()


def build_ecology_membership_figure(spec: FigureSpec) -> Path:
    """Reflow the four species heatmaps with compact gaps and taller rows."""

    source = MANUSCRIPT_DIR / spec.source_name
    output = OUTPUT_DIR / spec.output_name
    reader = PdfReader(source)
    page = reader.pages[0]
    text_objects = parse_text_objects(reader)
    abbreviations = ecology_species_abbreviations(text_objects)

    panels: list[list[TextObject]] = [[], [], [], []]
    for text_object in text_objects:
        if not is_ecology_species_name(text_object.text):
            continue
        x, y = text_object.matrix[4], text_object.matrix[5]
        panel_column = 0 if x < 504 else 1
        panel_row = 0 if y > 417 else 1
        panels[panel_row * 2 + panel_column].append(text_object)
    for panel in panels:
        panel.sort(key=lambda item: item.matrix[5], reverse=True)

    images = [image_file.image.convert("RGB") for image_file in page.images]
    panel_counts = [len(panel) for panel in panels]
    if len(images) != 4 or panel_counts != [31, 31, 30, 30]:
        raise ValueError(
            f"Unexpected ecology panel structure: images={len(images)}, "
            f"species={panel_counts}"
        )

    heatmap_width = 4 * ECOLOGY_CELL_WIDTH
    panel_group_width = ECOLOGY_LABEL_COLUMN_WIDTH + heatmap_width
    page_width = (
        2 * ECOLOGY_OUTER_MARGIN
        + 2 * panel_group_width
        + ECOLOGY_PANEL_COLUMN_GAP
    )
    bottom_panel_height = 30 * ECOLOGY_ROW_HEIGHT
    top_panel_height = 31 * ECOLOGY_ROW_HEIGHT
    top_heatmap_y = (
        ECOLOGY_BOTTOM_HEATMAP_Y
        + bottom_panel_height
        + ECOLOGY_PANEL_ROW_GAP
    )
    page_height = ECOLOGY_PAGE_HEIGHT

    buffer = io.BytesIO()
    pdf = canvas.Canvas(buffer, pagesize=(page_width, page_height))
    pdf.setTitle(f"Readable audit copy - {spec.source_name}")
    pdf.setCreator("readable_audit.py")

    species_font = "Helvetica-Oblique"
    species_ascent, species_descent = pdfmetrics.getAscentDescent(
        species_font, ECOLOGY_SPECIES_FONT_SIZE
    )
    panel_positions = (
        (ECOLOGY_OUTER_MARGIN, top_heatmap_y),
        (
            ECOLOGY_OUTER_MARGIN + panel_group_width + ECOLOGY_PANEL_COLUMN_GAP,
            top_heatmap_y,
        ),
        (ECOLOGY_OUTER_MARGIN, ECOLOGY_BOTTOM_HEATMAP_Y),
        (
            ECOLOGY_OUTER_MARGIN + panel_group_width + ECOLOGY_PANEL_COLUMN_GAP,
            ECOLOGY_BOTTOM_HEATMAP_Y,
        ),
    )

    for panel_index, ((group_x, heatmap_y), panel, image) in enumerate(
        zip(panel_positions, panels, images)
    ):
        heatmap_x = group_x + ECOLOGY_LABEL_COLUMN_WIDTH
        label_right = heatmap_x - ECOLOGY_LABEL_TO_HEATMAP_GAP
        row_count = len(panel)

        for row_index, text_object in enumerate(panel):
            cell_y = heatmap_y + (row_count - row_index - 1) * ECOLOGY_ROW_HEIGHT
            for attribute_index in range(4):
                red, green, blue = image.getpixel((attribute_index, row_index))
                pdf.setFillColorRGB(red / 255, green / 255, blue / 255)
                pdf.rect(
                    heatmap_x + attribute_index * ECOLOGY_CELL_WIDTH,
                    cell_y,
                    ECOLOGY_CELL_WIDTH,
                    ECOLOGY_ROW_HEIGHT,
                    stroke=0,
                    fill=1,
                )

            baseline = (
                cell_y
                + ECOLOGY_ROW_HEIGHT / 2
                - (species_ascent + species_descent) / 2
            )
            pdf.setFillColor(HexColor("#333333"))
            pdf.setFont(species_font, ECOLOGY_SPECIES_FONT_SIZE)
            pdf.drawRightString(
                label_right,
                baseline,
                abbreviations[text_object.text],
            )

        if panel_index >= 2:
            pdf.setFillColor(HexColor("#222222"))
            pdf.setFont("Helvetica", ECOLOGY_ATTRIBUTE_FONT_SIZE)
            for attribute_index in range(4):
                pdf.drawCentredString(
                    heatmap_x + (attribute_index + 0.5) * ECOLOGY_CELL_WIDTH,
                    21.5,
                    str(attribute_index + 1),
                )
            pdf.setFont("Helvetica", ECOLOGY_ATTRIBUTE_TITLE_FONT_SIZE)
            pdf.drawCentredString(
                heatmap_x + heatmap_width / 2,
                3.5,
                "Attribute",
            )

    pdf.setFillColor(HexColor("#111111"))
    pdf.setFont("Helvetica-Bold", ECOLOGY_TITLE_FONT_SIZE)
    pdf.drawCentredString(
        page_width / 2,
        page_height - 31.0,
        "Overlapping Clusters",
    )

    legend_square = 14.0
    legend_y = page_height - 34.0
    legend_gap = 4.0
    item_gap = 12.0
    label_zero_width = pdfmetrics.stringWidth("0", "Helvetica", ECOLOGY_LEGEND_FONT_SIZE)
    label_one_width = pdfmetrics.stringWidth("1", "Helvetica", ECOLOGY_LEGEND_FONT_SIZE)
    legend_width = (
        2 * legend_square
        + 2 * legend_gap
        + item_gap
        + label_zero_width
        + label_one_width
    )
    legend_x = page_width - ECOLOGY_OUTER_MARGIN - legend_width
    pdf.setFont("Helvetica", ECOLOGY_LEGEND_FONT_SIZE)
    pdf.setFillColorRGB(211 / 255, 211 / 255, 211 / 255)
    pdf.rect(legend_x, legend_y, legend_square, legend_square, stroke=0, fill=1)
    pdf.setFillColor(HexColor("#222222"))
    pdf.drawString(legend_x + legend_square + legend_gap, legend_y + 1.0, "0")
    second_x = legend_x + legend_square + legend_gap + label_zero_width + item_gap
    pdf.setFillColorRGB(163 / 255, 0, 0)
    pdf.rect(second_x, legend_y, legend_square, legend_square, stroke=0, fill=1)
    pdf.setFillColor(HexColor("#222222"))
    pdf.drawString(second_x + legend_square + legend_gap, legend_y + 1.0, "1")

    pdf.showPage()
    pdf.save()
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    output.write_bytes(buffer.getvalue())
    return output


def build_figure(spec: FigureSpec) -> Path:
    if spec.kind == "eco_membership":
        return build_ecology_membership_figure(spec)

    source = MANUSCRIPT_DIR / spec.source_name
    output = OUTPUT_DIR / spec.output_name
    reader = PdfReader(source)
    text_objects = parse_text_objects(reader)
    writer = PdfWriter(clone_from=reader)
    remove_text_layer(writer)
    page = writer.pages[0]

    original_width = float(page.mediabox.width)
    original_height = float(page.mediabox.height)
    new_width = spec.page_width or original_width + 2 * spec.side_margin
    new_height = original_height * spec.y_scale + spec.top_margin

    if (
        spec.y_scale != 1.0
        or spec.side_margin != 0.0
        or spec.content_x_scale != 1.0
        or spec.content_x_shift != 0.0
    ):
        page.add_transformation(
            Transformation()
            .scale(sx=spec.content_x_scale, sy=spec.y_scale)
            .translate(tx=spec.side_margin + spec.content_x_shift, ty=0.0)
        )
    page.mediabox.upper_right = (new_width, new_height)
    page.cropbox.upper_right = (new_width, new_height)

    overlay_bytes = build_text_overlay(
        spec,
        text_objects,
        width=new_width,
        height=new_height,
    )
    overlay_page = PdfReader(io.BytesIO(overlay_bytes)).pages[0]
    page.merge_page(overlay_page)

    writer.add_metadata(
        {
            "/Title": f"Readable audit copy - {spec.source_name}",
            "/Creator": "readable_audit.py",
            "/Subject": "Typography-only audit; manuscript source PDF unchanged",
        }
    )
    with output.open("wb") as stream:
        writer.write(stream)
    return output


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    outputs = [build_figure(spec) for spec in SPECS]
    for output in outputs:
        print(output)


if __name__ == "__main__":
    main()
