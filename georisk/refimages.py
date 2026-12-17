"""Example MRI images for the findings in a result, from Wikimedia Commons (openly licensed only).

Only a search phrase such as "lissencephaly MRI" is ever sent online - never patient text or images. Thumbnails are
downloaded once into data/refimages/ and shown from disk afterwards, so viewing a result does not contact anyone.
Licences kept: CC0, public domain, CC BY, CC BY-SA (shown with author and link). NC / ND / unknown are skipped.
These are teaching illustrations of the named finding, not images of the patient's gene or disorder.
"""
import base64
import hashlib
import html
import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

DIR = Path(__file__).resolve().parent.parent / "data" / "refimages"
INDEX = DIR / "index.json"
UA = {"User-Agent": "georisk-research-tool/1.0 (open-licence image lookup)"}
API = "https://commons.wikimedia.org/w/api.php"
OK_LICENCE = re.compile(r"^(CC0|Public domain|PD\b|CC BY(?!-N)(?!.*-ND)|CC BY-SA(?!.*-ND))", re.I)
NOT_MRI = re.compile(r"diagram|drawing|illustration|schema|histolog|autopsy|specimen|ultrasound|x-?ray|radiograph|\bct\b|"
                     r"photo|pathology|chart|graph|map|logo|infographic", re.I)
IMAGING = re.compile(r"mri|\bmr\b|t1|t2|flair|axial|sagittal|coronal|scan|imaging|magnetic", re.I)

# key: (label, regex on the finding text, search phrases, regex the file title must match)
FINDINGS = {
    "lissencephaly": ("Lissencephaly / pachygyria", r"lissenceph|pachygyri|agyri|smooth brain", ["lissencephaly MRI", "pachygyria MRI"], r"lissenceph|pachygyri|agyri"),
    "polymicrogyria": ("Polymicrogyria", r"polymicrogyri", ["polymicrogyria MRI"], r"polymicrogyri"),
    "callosum": ("Corpus callosum abnormality", r"corpus callosum|callosal", ["agenesis of the corpus callosum MRI", "corpus callosum MRI"], r"callos"),
    "hydrocephalus": ("Hydrocephalus / ventriculomegaly", r"hydroceph|ventriculomegal|dilat\w* (?:lateral |third )?ventric|enlarged ventric", ["hydrocephalus MRI", "ventriculomegaly MRI"], r"hydroceph|ventriculomegal|ventric"),
    "cerebellum": ("Cerebellar / posterior fossa malformation", r"cerebellar (?:hypoplasia|vermis|dysplasia)|dandy|vermian|molar tooth|pontocerebell", ["Dandy-Walker malformation MRI", "cerebellar hypoplasia MRI", "molar tooth sign MRI"], r"dandy|cerebell|molar|joubert|vermi"),
    "chiari": ("Chiari malformation", r"chiari", ["Chiari malformation MRI"], r"chiari"),
    "heterotopia": ("Periventricular nodular heterotopia", r"heterotop", ["periventricular nodular heterotopia MRI"], r"heterotop"),
    "holoprosencephaly": ("Holoprosencephaly", r"holoprosenceph", ["holoprosencephaly MRI"], r"holoprosenceph"),
    "schizencephaly": ("Schizencephaly", r"schizenceph", ["schizencephaly MRI"], r"schizenceph"),
    "tuber": ("Tuberous sclerosis (tubers)", r"tuber(?:s|ous)?\b|subependymal", ["tuberous sclerosis MRI"], r"tubero|tuber"),
    "whitematter": ("White matter disease / leukodystrophy", r"leukodystroph|hypomyelinat|demyelinat|white matter", ["leukodystrophy MRI", "hypomyelination MRI"], r"leuko|myelin|white matter"),
    "atrophy": ("Cerebral atrophy", r"atroph", ["cerebral atrophy MRI"], r"atroph"),
    "dysplasia": ("Focal cortical dysplasia", r"cortical dysplasia", ["focal cortical dysplasia MRI"], r"dysplasia"),
    "microcephaly": ("Microcephaly", r"microcephal", ["microcephaly MRI"], r"microceph"),
}


def _api(**p):
    p.update(format="json", action="query")
    with urllib.request.urlopen(urllib.request.Request(API + "?" + urllib.parse.urlencode(p), headers=UA), timeout=40) as r:
        return json.loads(r.read())


def _load():
    try:
        return json.loads(INDEX.read_text(encoding="utf-8"))
    except Exception:
        return {}


def _fetch(key, max_images=3):
    label, _, phrases, title_re = FINDINGS[key]
    out, seen = [], set()
    for phrase in phrases:
        d = _api(generator="search", gsrsearch=f"{phrase} filetype:bitmap", gsrnamespace=6, gsrlimit=12, prop="imageinfo",
                 iiprop="url|extmetadata|mime", iiurlwidth=320)
        for p in sorted(d.get("query", {}).get("pages", {}).values(), key=lambda x: x.get("index", 99)):
            ii = (p.get("imageinfo") or [{}])[0]
            m = ii.get("extmetadata", {})
            lic = (m.get("LicenseShortName", {}).get("value") or "").strip()
            title = p["title"].replace("File:", "")
            desc = re.sub(r"<[^>]+>", " ", m.get("ImageDescription", {}).get("value", ""))
            if p["title"] in seen or not ii.get("thumburl") or not OK_LICENCE.match(lic):
                continue
            # relevant if the finding is in the file name, or the description names it AND says it is an MR image
            relevant = re.search(title_re, title, re.I) or (
                re.search(title_re, desc, re.I) and re.search(r"\bMRI\b|magnetic resonance|\bT1|\bT2|FLAIR", desc))
            if not relevant or NOT_MRI.search(title) or not (IMAGING.search(title + " " + desc) or " MRI" in phrase):
                continue
            seen.add(p["title"])
            try:
                time.sleep(0.4)
                with urllib.request.urlopen(urllib.request.Request(ii["thumburl"], headers=UA), timeout=40) as r:
                    data, mime = r.read(), r.headers.get_content_type()
            except Exception:
                continue
            if not mime.startswith("image/") or len(data) < 2000:
                continue
            DIR.mkdir(parents=True, exist_ok=True)
            fn = hashlib.sha1(p["title"].encode()).hexdigest()[:12] + ".jpg"
            try:  # store a small JPEG (first frame, <=260 px wide) so result pages stay light
                import io
                from PIL import Image
                im0 = Image.open(io.BytesIO(data)).convert("RGB")
                im0.thumbnail((260, 260))
                im0.save(DIR / fn, "JPEG", quality=72)
            except Exception:
                continue
            mime = "image/jpeg"
            out.append(dict(title=title, file=fn, mime=mime, licence=lic, desc=" ".join(desc.split())[:160],
                            author=re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", m.get("Artist", {}).get("value", "unknown"))).strip()[:60],
                            page=ii.get("descriptionurl", "")))
            if len(out) >= max_images:
                return out
        time.sleep(0.4)
    return out


def images_for(text: str, max_features: int = 3, budget: list | None = None) -> list:
    """[(label, [image dicts])] for the findings named in text. Looks online only for findings not yet cached;
    budget=[n] limits how many new findings may be fetched in one page view (it is decremented)."""
    idx, found = _load(), []
    for key, (label, rx, *_r) in FINDINGS.items():
        if not re.search(rx, text or "", re.I):
            continue
        if key not in idx:
            if budget is not None:
                if budget[0] <= 0:
                    continue
                budget[0] -= 1
            try:
                idx[key] = _fetch(key)
                DIR.mkdir(parents=True, exist_ok=True)
                INDEX.write_text(json.dumps(idx, indent=1), encoding="utf-8")
            except Exception:
                continue  # offline or Commons unavailable: skip quietly, retry next time
        if idx.get(key):
            found.append((label, idx[key]))
        if len(found) >= max_features:
            break
    return found


def thumbs_html(found: list, width: int = 120, limit: int = 3) -> str:
    """Small inline thumbnails (with licence caption) for one gene card."""
    e, cells = html.escape, []
    for label, imgs in found[:1]:
        for im in imgs[:limit]:
            try:
                b64 = base64.b64encode((DIR / im["file"]).read_bytes()).decode()
            except OSError:
                continue
            cells.append(f"<figure style='margin:0;width:{width}px' title='{e(im.get('desc', ''))}'>"
                         f"<a href='{e(im['page'])}' target=_blank rel='noopener noreferrer'>"
                         f"<img src='data:{e(im['mime'])};base64,{b64}' style='width:{width}px;border:1px solid #ccc;background:#000'></a>"
                         f"<figcaption style='font-size:10px;line-height:1.25'>{e(im['author'][:28])}, {e(im['licence'])}</figcaption></figure>")
        if cells:
            return (f"<div style='margin:4px 0'><small><i>Example MRI - {e(label)} (typical pattern, not this patient):</i></small>"
                    f"<div style='display:flex;gap:8px;flex-wrap:wrap'>{''.join(cells)}</div></div>")
    return ""


def gallery_html(found: list) -> str:
    if not found:
        return ""
    e = html.escape
    parts = ["<div class=g><b>Example MRI images for the findings above</b> "
             "<small>(openly licensed teaching images from Wikimedia Commons - illustrations of the finding, not of this patient or gene)</small>"]
    shown = set()
    for label, imgs in found:
        imgs = [i for i in imgs if i["file"] not in shown]  # the same picture can match several findings
        shown.update(i["file"] for i in imgs)
        parts.append(f"<br><i>{e(label)}</i><div style='display:flex;gap:10px;flex-wrap:wrap;margin:4px 0 8px'>")
        for im in imgs:
            try:
                b64 = base64.b64encode((DIR / im["file"]).read_bytes()).decode()
            except OSError:
                continue
            parts.append(f"<figure style='margin:0;width:170px' title='{e(im.get('desc', ''))}'><a href='{e(im['page'])}' target=_blank rel='noopener noreferrer'>"
                         f"<img src='data:{e(im['mime'])};base64,{b64}' style='width:170px;border:1px solid #ccc;background:#000'></a>"
                         f"<figcaption style='font-size:11px;line-height:1.3'>{e(im['title'][:50])}<br>{e(im['author'])}, {e(im['licence'])}</figcaption></figure>")
        parts.append("</div>")
    parts.append("</div>")
    return "".join(parts)
