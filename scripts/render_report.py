"""Render report JSON written by Solar Pro 4 into an A4 DOCX. Does not generate prose.

Example: python scripts/render_report.py --root . --input solar.json --output report/final.docx --verify-pages
The optional layout check uses installed Microsoft Word on Windows and enforces 20 pages.
"""
import argparse
import json
import math
import os
import posixpath
import struct
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path, PureWindowsPath
from urllib.parse import quote, urlsplit
from xml.sax.saxutils import escape, quoteattr

try:  # Optional: only used to confirm a figure decodes.
    from PIL import Image
except ImportError:
    Image = None

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
REL = "http://schemas.openxmlformats.org/package/2006/relationships"
TYPES = "http://schemas.openxmlformats.org/package/2006/content-types"
DRAW = "http://schemas.openxmlformats.org/drawingml/2006"
NS = f'xmlns:w="{W}" xmlns:r="{R}"'


def label(value):
    if not isinstance(value, str) or not value.strip():
        raise ValueError("Expected nonempty text")
    return value


def items(owner, key, required=False):
    values = owner[key] if required else owner.get(key, [])
    if not isinstance(values, list):
        raise ValueError(f"{key} must be a list")
    return values


def fields(value, required, optional=()):
    if not isinstance(value, dict) or not set(required) <= value.keys() or value.keys() - set(required) - set(optional):
        raise ValueError(f"Expected fields {required}, optional {optional}; received {list(value) if isinstance(value, dict) else type(value)}")


def local_file(root, rel):
    label(rel)
    if Path(rel).is_absolute() or PureWindowsPath(rel).drive or "\\" in rel or ".." in Path(rel).parts:
        raise ValueError("Expected a repository-relative path with forward slashes: " + rel)
    resolved = (root / rel).resolve(strict=True)
    if not resolved.is_relative_to(root) or not resolved.is_file():
        raise ValueError("Expected a file inside the repository: " + rel)
    return resolved


def text_run(s, extra=""):
    parts = ['<w:t xml:space="preserve">' + escape(line) + '</w:t>' for line in label(s).splitlines()]
    return "<w:r>" + ("<w:rPr>"+extra+"</w:rPr>" if extra else "") + "<w:br/>".join(parts) + "</w:r>"


def paragraph(s, style="Normal"):
    return f'<w:p><w:pPr><w:pStyle w:val="{style}"/></w:pPr>{text_run(s)}</w:p>'


def relationships(entries):
    body = []
    for identifier, kind, target, external in entries:
        mode = ' TargetMode="External"' if external else ""
        body.append(f'<Relationship Id={quoteattr(identifier)} Type="{R}/{kind}" Target={quoteattr(target)}{mode}/>')
    return f'<Relationships xmlns="{REL}">{"".join(body)}</Relationships>'


def styles():
    fonts = '<w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:eastAsia="맑은 고딕" w:cs="Calibri"/>'
    base = fonts + '<w:sz w:val="22"/><w:szCs w:val="22"/><w:lang w:val="ko-KR" w:eastAsia="ko-KR"/>'
    out = [f'<w:styles {NS}><w:docDefaults><w:rPrDefault><w:rPr>{base}</w:rPr></w:rPrDefault></w:docDefaults>',
           '<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/>'
           '<w:pPr><w:spacing w:after="90" w:line="285" w:lineRule="auto"/></w:pPr>'
           f'<w:rPr>{base}</w:rPr></w:style>']
    for name, size, bold, spacing in [("Title",36,True,100),("Heading1",28,True,150),("Caption",22,False,40)]:
        out.append(f'<w:style w:type="paragraph" w:styleId="{name}"><w:name w:val="{name}"/>'
                   '<w:basedOn w:val="Normal"/><w:next w:val="Normal"/><w:pPr>'
                   + ('<w:keepNext/>' if bold else '')
                   + f'<w:spacing w:before="{spacing}" w:after="70"/></w:pPr><w:rPr>'
                   + ('<w:b/>' if bold else '') + f'<w:sz w:val="{size}"/><w:szCs w:val="{size}"/>'
                   + '</w:rPr></w:style>')
    return "".join(out) + "</w:styles>"


def image_size(path):
    """Return (width, height, format) for a PNG or JPEG figure.

    Reads the headers directly rather than through Pillow. Rendering the
    report is part of grading, so it must not depend on a package the grading
    machine may be unable to install.
    """
    data = path.read_bytes()
    if data[:8] == b"\x89PNG\r\n\x1a\n":
        if data[12:16] != b"IHDR":
            raise ValueError("Damaged PNG header: " + str(path))
        width, height = struct.unpack(">II", data[16:24])
        return width, height, "PNG"
    if data[:2] == b"\xff\xd8":
        offset = 2
        while offset + 9 < len(data):
            if data[offset] != 0xFF:
                raise ValueError("Damaged JPEG header: " + str(path))
            marker = data[offset+1]
            if marker == 0x01 or 0xD0 <= marker <= 0xD9:
                offset += 2
                continue
            length = struct.unpack(">H", data[offset+2:offset+4])[0]
            if 0xC0 <= marker <= 0xCF and marker not in {0xC4, 0xC8, 0xCC}:
                height, width = struct.unpack(">HH", data[offset+5:offset+9])
                return width, height, "JPEG"
            offset += 2 + length
        raise ValueError("No JPEG frame header: " + str(path))
    raise ValueError("Expected a PNG or JPEG figure: " + str(path))


def column_widths(headers, rows, total=9450, floor_width=620):
    """Share a table's width out by each column's median cell length.

    Equal division gives a one-word column the same room as a column of
    sentences. The median divides rather than the mean because a single long
    cell drags a mean upward and starves every other column.
    """
    columns = len(headers)
    if total - floor_width*columns <= 0:
        even = total//columns
        return [even]*(columns-1) + [total - even*(columns-1)]
    weights = []
    for index in range(columns):
        lengths = sorted(len(str(row[index])) for row in rows
                         if isinstance(row, list) and len(row) == columns)
        middle = lengths[len(lengths)//2] if lengths else 1
        # The heading needs room of its own: a column of short numbers under a
        # long heading would otherwise be squeezed until the heading wrapped.
        weights.append(max(middle, len(str(headers[index])), 1))
    budget, mass = total - floor_width*columns, sum(weights)
    widths = [floor_width + round(budget*weight/mass) for weight in weights]
    widths[-1] += total - sum(widths)
    return widths


def render(payload, root, output, page_check=False):
    fields(payload, ("title","summary","sections"), ("sources",))
    sections = items(payload, "sections", True)
    if not sections:
        raise ValueError("At least one report section is required")
    body = [paragraph(payload["title"], "Title"), paragraph(payload["summary"])]
    rels = [("rStyle", "styles", "styles.xml", False), ("rFoot", "footer", "footer1.xml", False)]
    media = {}

    def sources(owner):
        for source in items(owner, "sources"):
            source = label(source)
            url = urlsplit(source)
            if url.scheme:
                if url.scheme.lower() != "https" or not url.hostname or url.username or url.password:
                    raise ValueError("External sources must be HTTPS URLs: " + source)
                target = source
            else:
                file = local_file(root, source)
                target = quote(Path(os.path.relpath(file, output.parent)).as_posix(), safe="/")
            rid = f"r{len(rels)+1}"
            rels.append((rid,"hyperlink",target,True))
            shown = text_run(source, '<w:color w:val="175A75"/><w:u w:val="single"/>')
            body.append(f'<w:p><w:hyperlink r:id="{rid}">{shown}</w:hyperlink></w:p>')

    def figure(fig):
        fields(fig, ("path","caption"), ("sources",))
        asset = local_file(root, fig["path"])
        width, height, fmt = image_size(asset)
        size = (width, height)
        if Image is not None:  # Confirm the bytes decode when Pillow is present.
            with Image.open(asset) as img:
                img.verify()
        if fmt not in {"PNG","JPEG"}:
            raise ValueError("Expected a PNG or JPEG figure: " + str(asset))
        i = len(media)+1
        name = f'media/figure{i}.' + ("png" if fmt=="PNG" else "jpeg")
        media[name] = asset
        rid = f"r{len(rels)+1}"
        rels.append((rid,"image",name,False))
        # Fit inside A4 content width and leave room for a caption on the same page.
        # Hold figures below the text column and cap their height too: a full
        # width figure costs most of a page, and a tall one on its own pushes
        # the following text over a page break.
        scale = min(5.30 * 914400/size[0], 3.40 * 914400/size[1])
        cx, cy = (round(s*scale) for s in size)
        body.append(f'''<w:p><w:pPr><w:keepNext/><w:jc w:val="center"/></w:pPr><w:r><w:drawing>
<wp:inline xmlns:wp="{DRAW}/wordprocessingDrawing" xmlns:a="{DRAW}/main" xmlns:pic="{DRAW}/picture">
<wp:extent cx="{cx}" cy="{cy}"/><wp:docPr id="{i}" name="Figure {i}" descr={quoteattr(label(fig['caption']))}/>
<a:graphic><a:graphicData uri="{DRAW}/picture"><pic:pic><pic:nvPicPr><pic:cNvPr id="{i}" name="Figure {i}"/>
<pic:cNvPicPr/></pic:nvPicPr><pic:blipFill><a:blip r:embed="{rid}"/><a:stretch><a:fillRect/></a:stretch>
</pic:blipFill><pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm>
<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic></a:graphicData></a:graphic>
</wp:inline></w:drawing></w:r></w:p>''')
        body.append(paragraph(fig["caption"], "Caption"))
        sources(fig)

    def table(tab):
        fields(tab, ("caption","headers","rows"), ("sources",))
        headers = [label(x) for x in items(tab, "headers", True)]
        rows = items(tab, "rows", True)
        if not headers or not rows:
            raise ValueError("Tables require column headings and at least one data row")
        body.append(paragraph(tab["caption"], "Caption"))
        widths = column_widths(headers, rows)
        borders = "".join(f'<w:{side} w:val="single" w:sz="4" w:color="BED0D7"/>' for side in
                          ("top","left","bottom","right","insideH","insideV"))
        body.append('<w:tbl><w:tblPr><w:tblW w:w="9450" w:type="dxa"/><w:tblBorders>'+borders+
                    '</w:tblBorders></w:tblPr><w:tblGrid>'
                    + "".join(f'<w:gridCol w:w="{w}"/>' for w in widths) + '</w:tblGrid>')
        for idx, row in enumerate([headers,*rows]):
            if not isinstance(row,list) or len(row)!=len(headers):
                raise ValueError("Table row width differs from its headers")
            body.append('<w:tr><w:trPr><w:cantSplit/>'+('<w:tblHeader/>' if idx==0 else '')+'</w:trPr>')
            for column, value in enumerate(row):
                if type(value) not in (str,int,float) or isinstance(value,float) and not math.isfinite(value):
                    raise ValueError("Table cells must be strings or finite numbers")
                shade = '<w:shd w:val="clear" w:fill="E4EFF0"/>' if idx==0 else ''
                body.append(f'<w:tc><w:tcPr><w:tcW w:w="{widths[column]}" w:type="dxa"/>{shade}</w:tcPr>'
                            '<w:p>'+ (text_run(str(value), '<w:b/>' if idx==0 else '') if str(value).strip() else '')
                            +'</w:p></w:tc>')
            body.append('</w:tr>')
        body.append('</w:tbl>')
        sources(tab)

    for sec in sections:
        fields(sec, ("heading","paragraphs"), ("tables","figures","sources"))
        body.append(paragraph(sec["heading"], "Heading1"))
        for p in items(sec, "paragraphs", True):
            body.append(paragraph(p))
        for tab in items(sec, "tables"):
            table(tab)
        for fig in items(sec, "figures"):
            figure(fig)
        sources(sec)
    sources(payload)
    body.append('<w:sectPr><w:footerReference w:type="default" r:id="rFoot"/><w:pgSz w:w="11906" w:h="16838"/>'
                '<w:pgMar w:top="1134" w:right="1134" w:bottom="1134" w:left="1134" w:header="500" w:footer="500" w:gutter="0"/></w:sectPr>')
    overrides = {"document":"document.main","styles":"styles","footer1":"footer"}
    content_types = f'<Types xmlns="{TYPES}"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Default Extension="png" ContentType="image/png"/><Default Extension="jpeg" ContentType="image/jpeg"/>'
    content_types += "".join(f'<Override PartName="/word/{part}.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.{kind}+xml"/>' for part,kind in overrides.items()) + "</Types>"
    xml = {"[Content_Types].xml":content_types, "_rels/.rels":relationships([("rDoc","officeDocument","word/document.xml",False)]),
           "word/document.xml":f'<w:document {NS}><w:body>{"".join(body)}</w:body></w:document>',
           "word/_rels/document.xml.rels":relationships(rels), "word/styles.xml":styles(),
           "word/footer1.xml":f'<w:ftr {NS}><w:p><w:pPr><w:jc w:val="center"/></w:pPr><w:fldSimple w:instr=" PAGE "><w:r><w:t>1</w:t></w:r></w:fldSimple></w:p></w:ftr>'}
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=output.parent, suffix=".docx", delete=False) as tmp:
        temporary = Path(tmp.name)
    try:
        with zipfile.ZipFile(temporary,"w",zipfile.ZIP_DEFLATED) as doc:
            for path, s in xml.items():
                ET.fromstring(s)
                doc.writestr(path,s.encode("utf-8"))
            for path, source in media.items():
                doc.write(source, "word/" + path)
        with zipfile.ZipFile(temporary) as doc:
            if doc.testzip() or any(posixpath.join("word",target) not in doc.namelist()
                                    for _,_,target,external in rels if not external):
                raise ValueError("DOCX package or internal relationship validation failed")
        pages = word_page_count(temporary) if page_check else None
        if pages is not None and not 1 <= pages <= 20:
            raise ValueError(f"Report layout spans {pages} pages; maximum is 20")
        os.replace(temporary,output)
    finally:
        temporary.unlink(missing_ok=True)
    return {"docx":str(output), "sections":len(sections), "figures":len(media), "body_pt":11, "pages":pages}


def word_page_count(path):
    if os.name != "nt":
        raise ValueError("--verify-pages requires installed Microsoft Word on Windows")
    command = """$ErrorActionPreference='Stop'
$word=New-Object -ComObject Word.Application
$word.Visible=$false
$word.DisplayAlerts=0
try {
  $doc=$word.Documents.Open($env:SOLAR_DOCX_LAYOUT_PATH,$false,$true)
  try { $doc.Repaginate(); Write-Output ($doc.ComputeStatistics(2)) }
  finally { $doc.Close(0) }
} finally { $word.Quit() }
"""
    r = subprocess.run(["powershell","-NoProfile","-NonInteractive","-Command",command],
                       env={**os.environ,"SOLAR_DOCX_LAYOUT_PATH":str(path)},capture_output=True,
                       timeout=90,check=False)
    if r.returncode:
        raise RuntimeError("Word pagination failed: " + r.stderr.decode(errors="replace")[:350])
    return int(r.stdout.strip())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--verify-pages", action="store_true")
    args = parser.parse_args()
    if args.output.suffix.lower() != ".docx":
        parser.error("--output must be a .docx path")
    data = json.loads(args.input.read_text(encoding="utf-8-sig"))
    print(json.dumps(render(data,args.root.resolve(),args.output.resolve(),args.verify_pages),ensure_ascii=False))


if __name__ == "__main__":
    main()
