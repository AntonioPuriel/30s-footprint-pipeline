"""Minimal styled .xlsx writer, standard library only (Python >= 3.6).

The supplementary workbook of the report: one sheet per table, header row in
the olive of the report, IBM Plex Sans for the cells and Literata for titles
(Excel uses them when they are installed, else its default font), first row
frozen, a filter on every column. Numbers are written as numbers.
"""

import re
import zipfile
from xml.sax.saxutils import escape

# Palette of the report (paleta.md)
FG, MUTED, LINE, ACCENT, ACCENT_SOFT, RUST, BG = "1D2419", "5D6757", "D8DDCD", "5B6E2C", "E6EBD6", "A3552F", "F3F5EF"

_ILLEGAL = re.compile("[\x00-\x08\x0b\x0c\x0e-\x1f]")
_NUMBER = re.compile(r"^-?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")

# Cell styles (index in cellXfs)
BODY, HEADER, TITLE, NOTE, SECTION, BODY_WRAP = 0, 1, 2, 3, 4, 5


def _col(n):
    s = ""
    while n:
        n, r = divmod(n - 1, 26)
        s = chr(65 + r) + s
    return s


def _cell(ref, value, style):
    if value is None or value == "":
        return '<c r="%s" s="%d"/>' % (ref, style) if style else ""
    if isinstance(value, (int, float)) or (isinstance(value, str) and _NUMBER.match(value) and len(value) < 16):
        return '<c r="%s" s="%d"><v>%s</v></c>' % (ref, style, value)
    text = escape(_ILLEGAL.sub("", str(value)))
    return '<c r="%s" s="%d" t="inlineStr"><is><t xml:space="preserve">%s</t></is></c>' % (ref, style, text)


class Workbook:
    def __init__(self):
        self.sheets = []   # (name, xml, tab colour)

    def _name(self, name):
        name = re.sub(r"[\[\]:*?/\\]", "-", name)[:31]
        used = {s[0] for s in self.sheets}
        base, i = name, 2
        while name in used:
            name = (base[:28] + "-%d" % i)
            i += 1
        return name

    def add_table(self, name, header, rows, tab=ACCENT):
        """A table: header row styled, frozen, with a filter."""
        ncol = max([len(header)] + [len(r) for r in rows[:1]])
        widths = []
        for j in range(ncol):
            vals = [header[j] if j < len(header) else ""] + [r[j] if j < len(r) else "" for r in rows[:300]]
            widths.append(min(45, max(8, max(len(str(v)) for v in vals) + 2)))
        out = ['<row r="1">' + "".join(_cell("%s1" % _col(j + 1), h, HEADER) for j, h in enumerate(header)) + "</row>"]
        for i, r in enumerate(rows, start=2):
            out.append('<row r="%d">' % i + "".join(_cell("%s%d" % (_col(j + 1), i), v, BODY)
                                                    for j, v in enumerate(r)) + "</row>")
        last = "%s%d" % (_col(ncol), max(1, len(rows) + 1))
        xml = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            '<sheetPr><tabColor rgb="FF%s"/></sheetPr>' % tab +
            '<dimension ref="A1:%s"/>' % last +
            '<sheetViews><sheetView workbookViewId="0" showGridLines="0">'
            '<pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/>'
            '<selection pane="bottomLeft" activeCell="A2" sqref="A2"/></sheetView></sheetViews>'
            '<sheetFormatPr defaultRowHeight="15"/>'
            "<cols>" + "".join('<col min="%d" max="%d" width="%d" customWidth="1"/>' % (j + 1, j + 1, w)
                               for j, w in enumerate(widths)) + "</cols>"
            "<sheetData>" + "".join(out) + "</sheetData>"
            '<autoFilter ref="A1:%s"/>' % last +
            "</worksheet>")
        self.sheets.append((self._name(name), xml, tab))

    def add_cover(self, name, title, subtitle, blocks, widths=(28, 70, 70)):
        """A cover sheet: title, subtitle, then blocks of (section heading, rows)."""
        out, r = [], 1
        out.append('<row r="1" ht="28" customHeight="1">%s</row>' % _cell("A1", title, TITLE)); r = 2
        out.append('<row r="2">%s</row>' % _cell("A2", subtitle, NOTE)); r = 4
        for heading, rows in blocks:
            out.append('<row r="%d">' % r + "".join(_cell("%s%d" % (_col(j + 1), r), h, SECTION)
                                                    for j, h in enumerate(heading)) + "</row>")
            r += 1
            for row in rows:
                out.append('<row r="%d">' % r + "".join(_cell("%s%d" % (_col(j + 1), r), v, BODY_WRAP)
                                                        for j, v in enumerate(row)) + "</row>")
                r += 1
            r += 1
        xml = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            '<sheetPr><tabColor rgb="FF%s"/></sheetPr>' % RUST +
            '<sheetViews><sheetView workbookViewId="0" showGridLines="0" tabSelected="1"/></sheetViews>'
            '<sheetFormatPr defaultRowHeight="15"/>'
            "<cols>" + "".join('<col min="%d" max="%d" width="%d" customWidth="1"/>' % (j + 1, j + 1, w)
                               for j, w in enumerate(widths)) + "</cols>"
            "<sheetData>" + "".join(out) + "</sheetData></worksheet>")
        self.sheets.insert(0, (self._name(name), xml, RUST))

    def save(self, path):
        styles = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            '<fonts count="5">'
            '<font><sz val="10"/><color rgb="FF%s"/><name val="IBM Plex Sans"/><family val="2"/></font>' % FG +
            '<font><b/><sz val="10"/><color rgb="FFFFFFFF"/><name val="IBM Plex Sans"/><family val="2"/></font>'
            '<font><b/><sz val="18"/><color rgb="FF%s"/><name val="Literata"/><family val="1"/></font>' % ACCENT +
            '<font><i/><sz val="10"/><color rgb="FF%s"/><name val="IBM Plex Sans"/><family val="2"/></font>' % MUTED +
            '<font><b/><sz val="11"/><color rgb="FF%s"/><name val="Literata"/><family val="1"/></font>' % FG +
            "</fonts>"
            '<fills count="4"><fill><patternFill patternType="none"/></fill>'
            '<fill><patternFill patternType="gray125"/></fill>'
            '<fill><patternFill patternType="solid"><fgColor rgb="FF%s"/><bgColor indexed="64"/></patternFill></fill>' % ACCENT +
            '<fill><patternFill patternType="solid"><fgColor rgb="FF%s"/><bgColor indexed="64"/></patternFill></fill>' % ACCENT_SOFT +
            "</fills>"
            '<borders count="2"><border><left/><right/><top/><bottom/><diagonal/></border>'
            '<border><left/><right/><top/><bottom style="thin"><color rgb="FF%s"/></bottom><diagonal/></border></borders>' % LINE +
            '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
            '<cellXfs count="6">'
            '<xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0" applyBorder="1"/>'
            '<xf numFmtId="0" fontId="1" fillId="2" borderId="0" xfId="0" applyFont="1" applyFill="1">'
            '<alignment vertical="center"/></xf>'
            '<xf numFmtId="0" fontId="2" fillId="0" borderId="0" xfId="0" applyFont="1"/>'
            '<xf numFmtId="0" fontId="3" fillId="0" borderId="0" xfId="0" applyFont="1"/>'
            '<xf numFmtId="0" fontId="4" fillId="3" borderId="0" xfId="0" applyFont="1" applyFill="1"/>'
            '<xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0" applyBorder="1" applyAlignment="1">'
            '<alignment wrapText="1" vertical="top"/></xf>'
            "</cellXfs>"
            '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>'
            "</styleSheet>")
        n = len(self.sheets)
        content_types = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            '<Override PartName="/xl/workbook.xml" '
            'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
            '<Override PartName="/xl/styles.xml" '
            'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>' +
            "".join('<Override PartName="/xl/worksheets/sheet%d.xml" '
                    'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>' % (i + 1)
                    for i in range(n)) + "</Types>")
        rels = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/'
            'officeDocument" Target="xl/workbook.xml"/></Relationships>')
        wb = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
            '<bookViews><workbookView activeTab="0"/></bookViews><sheets>' +
            "".join('<sheet name="%s" sheetId="%d" r:id="rId%d"/>' % (escape(s[0], {'"': "&quot;"}), i + 1, i + 1)
                    for i, s in enumerate(self.sheets)) + "</sheets></workbook>")
        # one hidden filter range per sheet with a filter (Excel expects it)
        names = []
        for i, s in enumerate(self.sheets):
            m = re.search(r'<autoFilter ref="([A-Z]+1):([A-Z]+\d+)"/>', s[1])
            if m:
                a, b = m.group(1), m.group(2)
                ca, cb = re.match(r"([A-Z]+)", a).group(1), re.match(r"([A-Z]+)(\d+)", b)
                names.append('<definedName name="_xlnm._FilterDatabase" localSheetId="%d" hidden="1">'
                             "'%s'!$%s$1:$%s$%s</definedName>" % (i, s[0].replace("'", "''"), ca, cb.group(1), cb.group(2)))
        if names:
            wb = wb.replace("</sheets></workbook>", "</sheets><definedNames>%s</definedNames></workbook>"
                            % "".join(names))
        wb_rels = (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">' +
            "".join('<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org/officeDocument/2006/'
                    'relationships/worksheet" Target="worksheets/sheet%d.xml"/>' % (i + 1, i + 1) for i in range(n)) +
            '<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/'
            'styles" Target="styles.xml"/></Relationships>' % (n + 1))
        with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr("[Content_Types].xml", content_types)
            z.writestr("_rels/.rels", rels)
            z.writestr("xl/workbook.xml", wb)
            z.writestr("xl/_rels/workbook.xml.rels", wb_rels)
            z.writestr("xl/styles.xml", styles)
            for i, s in enumerate(self.sheets):
                z.writestr("xl/worksheets/sheet%d.xml" % (i + 1), s[1])
