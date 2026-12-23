"""Common document frames for standalone frequency graphics and offline reports."""

from html import escape

from ffa_methods.report_schema import PlotEligibilityError


def validate_svg_discharge_unit(unit: str) -> None:
    """Require the supplied unit to be representable in the SVG XML document."""
    if any(
        not (0x20 <= ord(char) <= 0xD7FF or 0xE000 <= ord(char) <= 0xFFFD or 0x10000 <= ord(char) <= 0x10FFFF)
        for char in unit
    ):
        msg = "discharge unit contains a character forbidden in SVG XML"
        raise PlotEligibilityError(msg)


def svg_header(*, heading: str, summary: str, fit_label: str, height: int) -> list[str]:
    """Start a labelled SVG, leaving its content group open for axes and data."""
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 {height}" role="img" aria-labelledby="title desc">',
        f'<title id="title">{escape(heading)} — independent, not native-qualified</title>',
        f'<desc id="desc">{escape(summary)}</desc>',
        f'<rect width="1000" height="{height}" fill="white"/>',
        '<g font-family="sans-serif" font-size="13" fill="#202c39">',
        f'<text x="110" y="28" font-size="18" font-weight="bold">{escape(heading)}</text>',
        f'<text x="110" y="47">{escape(fit_label)}</text>',
    ]


def html_header(*, heading: str, summary: str, svg: str, quantile_table: bool) -> str:
    """Keep point tables responsive and protect long quantile values in print."""
    if quantile_table:
        title, font, width = heading, 15, 1150
        cells = "th,td{border:1px solid #aaa;padding:.3rem}"
        layout = (
            ".quantile-table{overflow-x:auto}.quantile-table th{overflow-wrap:normal}"
            ".quantile-table td:is(:nth-child(3),:nth-child(4),:nth-child(5),"
            ":nth-child(6),:nth-child(7),:last-child){white-space:nowrap}"
            "h2{break-after:avoid-page}"
        )
        print_layout = ".quantile-table{overflow:visible;font-size:11px}"
    else:
        title, font, width = "FFA frequency report", 16, 1050
        cells = "th,td{padding:.4rem;border:1px solid #aaa}td{text-align:right}"
        layout = (
            "h2{break-after:avoid-page}code{overflow-wrap:anywhere}"
            "@media screen and (max-width:650px){table{table-layout:fixed}td,th{padding:.2rem;font-size:.83rem}}"
        )
        print_layout = ""
    return (
        '<!doctype html>\n<html lang="en"><meta charset="utf-8">'
        f"<title>{escape(title)}</title>"
        f"<style>body{{font:{font}px/1.5 system-ui,sans-serif;max-width:{width}px;margin:2rem auto;padding:0 1rem}}"
        "svg{width:100%;height:auto}table{border-collapse:collapse;width:100%}"
        f"{cells}"
        "td,th{overflow-wrap:anywhere}pre{white-space:pre-wrap;overflow-wrap:anywhere;font-size:.85rem}"
        f"{layout}"
        "@media print{body{margin:0}tr,svg{break-inside:avoid}thead{display:table-header-group}"
        f"{print_layout}}}</style>"
        f"<main><h1>{escape(heading)}</h1><p><strong>Not an adopted engineering estimate.</strong> "
        f"{escape(summary)}</p><h2>Frequency plot</h2>{svg}"
    )
