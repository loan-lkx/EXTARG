"""ARG 邻域结构 SVG 绘制，仅做格式化与图形布局。"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from xml.etree import ElementTree as ET

SVG_NS = "http://www.w3.org/2000/svg"

CATEGORY_ORDER: tuple[str, ...] = ("ARG", "MGE", "MRG", "DOMAIN", "TAX")
CATEGORY_STYLE: dict[str, tuple[str, str]] = {
    "ARG": ("#d62728", "ARG locus"),
    "MGE": ("#1f77b4", "MGE element"),
    "MRG": ("#2ca02c", "MRG helper gene"),
    "DOMAIN": ("#9467bd", "protein domain"),
    "TAX": ("#ff7f0e", "taxonomy marker"),
}

_ROW_HEIGHT = 30
_GROUP_GAP = 34
_LEFT = 150
_RIGHT = 950


@dataclass(frozen=True)
class TrackSegment:
    """SVG 轨道上的一段功能元件。"""

    label: str
    category: str
    start: int
    end: int
    contig_id: str = ""


def _enum_value(value: Any) -> str:
    """读取枚举 value，普通值转为字符串。"""
    return str(getattr(value, "value", value))


def _safe_id(value: str) -> str:
    """生成 XML id 友好的 contig 标识。"""
    return "".join(char if char.isalnum() or char in "-_." else "_" for char in value)


def build_tracks(
    arg_hits: Any = (),
    mge_hits: Any = (),
    mrg_hits: Any = (),
    domain_hits: Any = (),
    tax_hits: Any = (),
    profiles: Any = (),
) -> tuple[TrackSegment, ...]:
    """把五类命中与 evidence 画像转为可视化轨道区段。"""
    tracks: list[TrackSegment] = []
    for hit in arg_hits:
        start, end = sorted((hit.query_start, hit.query_end))
        tracks.append(
            TrackSegment(
                label=f"{hit.arg_family}/{hit.allele}",
                category="ARG",
                start=start,
                end=end,
                contig_id=hit.probe_id,
            )
        )
    for hit in mge_hits:
        tracks.append(
            TrackSegment(
                label=_enum_value(hit.mge_type),
                category="MGE",
                start=hit.start,
                end=hit.end,
                contig_id=hit.contig_id,
            )
        )
    for hit in mrg_hits:
        tracks.append(
            TrackSegment(
                label=_enum_value(hit.mrg_type),
                category="MRG",
                start=hit.start,
                end=hit.end,
                contig_id=hit.contig_id,
            )
        )
    for hit in domain_hits:
        tracks.append(
            TrackSegment(
                label=hit.domain_id,
                category="DOMAIN",
                start=hit.start,
                end=hit.end,
                contig_id=hit.contig_id,
            )
        )
    for hit in tax_hits:
        label = hit.species or hit.replicon or hit.accession
        tracks.append(
            TrackSegment(
                label=label,
                category="TAX",
                start=0,
                end=0,
                contig_id=hit.accession,
            )
        )
    for profile in profiles:
        if profile.tax is not None and (profile.tax.best_species or profile.tax.best_genus):
            tracks.append(
                TrackSegment(
                    label=profile.tax.best_species or profile.tax.best_genus or "",
                    category="TAX",
                    start=0,
                    end=0,
                    contig_id=profile.contig_id,
                )
            )
    return tuple(tracks)


def _element(parent: ET.Element, tag: str, **attributes: object) -> ET.Element:
    """创建 SVG 子元素并把属性统一转为字符串。"""
    return ET.SubElement(
        parent, tag, {key: str(value) for key, value in attributes.items()}
    )


def render_neighborhood_svg(
    segments: tuple[TrackSegment, ...],
    output: Path,
    *,
    sample: str = "",
    profiles: Any = (),
) -> None:
    """写出确定性 SVG；不修改输入数据，不计算任何证据分数。"""
    ET.register_namespace("", SVG_NS)
    score_by_contig = {
        profile.contig_id: profile.score.composite for profile in profiles
    }
    grouped: dict[str, list[TrackSegment]] = defaultdict(list)
    for segment in segments:
        grouped[segment.contig_id or "unknown"].append(segment)
    contig_ids = sorted(grouped) or ["unknown"]

    group_height = 42 + len(CATEGORY_ORDER) * _ROW_HEIGHT + _GROUP_GAP
    height = 96 + group_height * len(contig_ids)
    root = ET.Element(
        f"{{{SVG_NS}}}svg",
        {
            "version": "1.1",
            "width": "1000",
            "height": str(height),
            "viewBox": f"0 0 1000 {height}",
        },
    )
    title = _element(root, "text", x=20, y=28, font_size=18, font_weight="bold")
    title.text = f"EXTARG neighborhood | sample={sample or 'NA'}"

    legend = _element(root, "g", id="legend")
    for index, category in enumerate(CATEGORY_ORDER):
        color, label = CATEGORY_STYLE[category]
        x = 20 + index * 190
        _element(
            legend,
            "rect",
            x=x,
            y=44,
            width=14,
            height=14,
            fill=color,
            stroke="#333333",
        )
        text = _element(legend, "text", x=x + 20, y=56, font_size=12)
        text.text = label

    max_end = max(
        (segment.end for segment in segments if segment.end > 0),
        default=100,
    )
    scale = (_RIGHT - _LEFT) / max(1, max_end)

    for group_index, contig_id in enumerate(contig_ids):
        top = 88 + group_index * group_height
        group = _element(
            root, "g", id=f"contig-{_safe_id(contig_id)}"
        )
        score = score_by_contig.get(contig_id)
        score_text = "NA" if score is None else f"{score:.3f}"
        label = _element(
            group, "text", x=20, y=top, font_size=14, font_weight="bold"
        )
        label.text = f"{contig_id}  synteny_score={score_text}"
        _element(
            group,
            "line",
            x1=_LEFT,
            y1=top + 14,
            x2=_RIGHT,
            y2=top + 14,
            stroke="#777777",
            stroke_width=1,
        )
        for row_index, category in enumerate(CATEGORY_ORDER):
            row_y = top + 34 + row_index * _ROW_HEIGHT
            color, _ = CATEGORY_STYLE[category]
            row_label = _element(
                group, "text", x=20, y=row_y + 13, font_size=11, fill="#333333"
            )
            row_label.text = category
            _element(
                group,
                "line",
                x1=_LEFT,
                y1=row_y + 11,
                x2=_RIGHT,
                y2=row_y + 11,
                stroke="#dddddd",
                stroke_width=1,
            )
            for segment in grouped[contig_id]:
                if segment.category != category:
                    continue
                if segment.end > segment.start:
                    x = _LEFT + segment.start * scale
                    width = max(3, (segment.end - segment.start) * scale)
                else:
                    x = _LEFT
                    width = 180
                rect = _element(
                    group,
                    "rect",
                    x=f"{x:.2f}",
                    y=row_y,
                    width=f"{width:.2f}",
                    height=20,
                    fill=color,
                    stroke="#222222",
                    stroke_width=1,
                    rx=3,
                )
                tooltip = _element(rect, "title")
                tooltip.text = (
                    f"{contig_id} {category} {segment.label} "
                    f"{segment.start}-{segment.end}"
                )
                text = _element(
                    group,
                    "text",
                    x=f"{x + 4:.2f}",
                    y=row_y + 14,
                    font_size=10,
                    fill="#111111",
                )
                text.text = segment.label[:28]

    destination = Path(output)
    destination.parent.mkdir(parents=True, exist_ok=True)
    ET.ElementTree(root).write(
        destination, encoding="utf-8", xml_declaration=True
    )


__all__ = [
    "SVG_NS",
    "CATEGORY_ORDER",
    "CATEGORY_STYLE",
    "TrackSegment",
    "build_tracks",
    "render_neighborhood_svg",
]
