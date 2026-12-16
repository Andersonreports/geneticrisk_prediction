"""Text extraction from uploaded MRI report files (txt/md/csv/json, docx, pdf) + multipart form parsing."""
from __future__ import annotations

import io
import re
import zipfile
from email.parser import BytesParser
from email.policy import default

MAX_BYTES = 15 * 1024 * 1024
TEXT_EXT = (".txt", ".md", ".csv", ".tsv", ".json", ".rtf", ".log", ".text")
SCAN_EXT = (".dcm", ".nii", ".gz")
PICTURE_EXT = (".png", ".jpg", ".jpeg", ".tif", ".tiff", ".bmp", ".webp")
_OCR = None


def _ocr(data: bytes) -> str:
    """Local OCR (rapidocr) - reads text from a screenshot/photo of a report. Nothing leaves this machine."""
    global _OCR
    try:
        from rapidocr_onnxruntime import RapidOCR
        import numpy as np
        from PIL import Image
    except ImportError:
        raise UploadError("Reading images needs: pip install rapidocr-onnxruntime pillow")
    if _OCR is None:
        _OCR = RapidOCR(det_limit_side_len=1500, box_thresh=0.3)
    try:
        im = Image.open(io.BytesIO(data)).convert("RGB")
    except Exception:
        raise UploadError("Could not open this image.")
    from PIL import ImageOps

    def run(img):
        pad = Image.new("RGB", (img.width + 80, img.height + 80), "white")  # margin: text touching the edge is missed
        pad.paste(img, (40, 40))
        res, _ = _OCR(np.array(pad))
        if not res:
            return ""
        res = sorted(res, key=lambda r: (round(r[0][0][1] / 12), r[0][0][0]))  # top-to-bottom, left-to-right
        return "\n".join(r[1] for r in res if r[2] >= 0.4)

    best = ""
    variants = [im, ImageOps.invert(im), im.resize((im.width * 2, im.height * 2))] if max(im.size) < 1800 else [im, ImageOps.invert(im)]
    for v in variants:  # normal, light-on-dark, enlarged: keep whichever reads the most words
        txt = run(v)
        if len(re.findall(r"[A-Za-z]{3,}", txt)) > len(re.findall(r"[A-Za-z]{3,}", best)):
            best = txt
        if len(re.findall(r"[A-Za-z]{3,}", best)) >= 8:
            break
    return best


class UploadError(Exception):
    pass


class NoTextImage(UploadError):
    """Image/scan accepted, but no report text could be read from it."""


def extract_text(filename: str, data: bytes) -> str:
    name = (filename or "").lower()
    if len(data) > MAX_BYTES:
        raise UploadError("File is larger than 15 MB.")
    if name.endswith(SCAN_EXT):
        raise NoTextImage("MRI scan file accepted, but it cannot be displayed or analysed here.")
    if name.endswith(PICTURE_EXT):
        text = _ocr(data).strip()
        if len(re.findall(r"[A-Za-z]{3,}", text)) < 4:
            raise NoTextImage("Image accepted as an MRI scan picture.")
        return text
    if name.endswith(".docx"):
        try:
            with zipfile.ZipFile(io.BytesIO(data)) as z:
                xml = z.read("word/document.xml").decode("utf-8", "replace")
        except Exception:
            raise UploadError("Could not read this .docx file.")
        xml = re.sub(r"</w:p>", "\n", xml)
        text = re.sub(r"<[^>]+>", "", xml)
        return text.replace("&amp;", "&").replace("&lt;", "<").replace("&gt;", ">").strip()
    if name.endswith(".pdf"):
        try:
            from pypdf import PdfReader
        except ImportError:
            raise UploadError("PDF support needs the 'pypdf' package: pip install pypdf")
        try:
            reader = PdfReader(io.BytesIO(data))
            text = "\n".join((p.extract_text() or "") for p in reader.pages).strip()
        except Exception:
            raise UploadError("Could not read this PDF (encrypted or damaged).")
        if not text:
            raise UploadError("No text found in this PDF - it looks like a scanned image. Paste the findings instead.")
        return text
    if name.endswith(TEXT_EXT) or not name:
        text = data.decode("utf-8", "replace") if b"\x00" not in data[:2000] else ""
        if not text:
            raise UploadError("File does not look like text.")
        if name.endswith(".rtf"):
            text = re.sub(r"\\[a-z]+-?\d* ?|[{}]", "", text)
        return text.strip()
    raise UploadError("Unsupported file type. Use .pdf, .docx, .txt or a report image.")


def parse_multipart(content_type: str, body: bytes) -> tuple[dict, dict]:
    """Returns (fields, files) where files[name] = (filename, bytes)."""
    msg = BytesParser(policy=default).parsebytes(b"Content-Type: " + content_type.encode() + b"\r\n\r\n" + body)
    fields, files = {}, {}
    for part in msg.iter_parts() if msg.is_multipart() else []:
        name = part.get_param("name", header="content-disposition")
        fn = part.get_filename()
        payload = part.get_payload(decode=True) or b""
        if fn:
            files[name] = (fn, payload)
        else:
            fields[name] = payload.decode("utf-8", "replace")
    return fields, files
