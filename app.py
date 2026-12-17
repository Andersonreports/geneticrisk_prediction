"""Genetic risk tool.   CLI:  python app.py --history "..." --mri "..."      Web UI:  python app.py --serve"""
import argparse
import html
import json
import sys
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from urllib.parse import parse_qs

from georisk import InternalDB, format_report, load_kb, predict, refimages
import base64
from georisk.files import NoTextImage, UploadError, extract_text, parse_multipart
from georisk.vision import VisionError, describe_scan

HERE = Path(__file__).parent
DEFAULT_DB = HERE / "data" / "internal_db.csv"

PAGE = """<!doctype html><meta charset=utf-8><title>Genetic Risk Predictor</title>
<style>body{font:15px system-ui;max-width:900px;margin:2em auto;padding:0 1em;color:#1a2433}
h1{color:#0b9384}textarea{width:100%%;height:110px;font:inherit;padding:8px}button{background:#0b9384;color:#fff;border:0;padding:10px 22px;font-size:15px;border-radius:6px;cursor:pointer}
.g{border:1px solid #cfe3df;border-left:5px solid #0b9384;border-radius:6px;padding:10px 14px;margin:10px 0;background:#f3faf8}
.tag{background:#f59e0b;color:#fff;border-radius:10px;padding:1px 8px;font-size:12px}.w{color:#b45309}small{color:#667}</style>
<h1>History + MRI &rarr; Genetic Risk</h1>
<form method=post enctype="multipart/form-data"><b>Clinical history</b><textarea name=history>%(h)s</textarea>
<b>MRI report / findings</b> <small>(optional - leave blank for a history-only prediction; add a radiology report to sharpen the result)</small><textarea name=mri>%(m)s</textarea>
<p><b>or upload MRI report / findings</b> <small>(.pdf, .docx, .txt or a screenshot/photo of the report - text is read and added above. <b>Paste an image with Ctrl+V</b> or drag it here. A picture of an MRI <i>scan</i> (no report text) can be described by Claude - see the box below.)</small><br>
<input type=file id=f name=mri_file accept=".pdf,.docx,.txt,.md,.csv,.json,.rtf,image/*"> <span id=pv></span><br>
<label><input type=checkbox name=consent value=yes> <b>Send this scan picture to the Claude API to draft findings.</b>
<small>The image leaves this computer and goes to Anthropic. I confirm it has no patient name, ID or date. Needs ANTHROPIC_API_KEY. Text reports are never sent.</small></label></p>
<p><button>Predict genetic risk</button></form>%(out)s
<script>
const f=document.getElementById("f"),pv=document.getElementById("pv");
function take(file){if(!file)return;const dt=new DataTransfer();dt.items.add(file);f.files=dt.files;show();}
function show(){pv.innerHTML="";const x=f.files[0];if(!x)return;
 if(x.type.startsWith("image/")){const i=document.createElement("img");i.src=URL.createObjectURL(x);i.style.cssText="height:60px;vertical-align:middle;border:1px solid #ccc;margin-left:8px";pv.appendChild(i);}
 pv.appendChild(document.createTextNode(" "+(x.name||"pasted image")+" ready"));}
f.addEventListener("change",show);
document.addEventListener("paste",e=>{for(const it of e.clipboardData.items){if(it.type.startsWith("image/")){e.preventDefault();
 const b=it.getAsFile();take(new File([b],"pasted-image."+(it.type.split("/")[1]||"png"),{type:it.type}));return;}}});
document.addEventListener("dragover",e=>e.preventDefault());
document.addEventListener("drop",e=>{if(e.dataTransfer.files.length){e.preventDefault();take(e.dataTransfer.files[0]);}});
</script>"""


REF_MRI_SITES = [
    ("OpenNeuro (open brain-MRI datasets)", "https://openneuro.org/"),
    ("IXI (healthy adult MRI)", "https://brain-development.org/ixi-dataset/"),
    ("MedPix (NIH teaching cases)", "https://medpix.nlm.nih.gov/"),
    ("Radiopaedia", "https://radiopaedia.org/"),
    ("NITRC", "https://www.nitrc.org/"),
]


def render(res):
    BUDGET = [3]  # at most 3 new findings are looked up online per page view; cached ones are free
    o = [f"<h2>Genetic risk: {res['genetic_risk_tier']} <small>(mode: {res['mode']}, top score {res['top_score']:.2f})</small></h2>",
         f"<div class=g><b>Reliability of this ranking: {html.escape(res['reliability']['level'])}</b><br>{html.escape(res['reliability']['text'])}"
         + (f"<br><b>Second opinion (Phen2Gene, run locally):</b> {html.escape(res['second_opinion']['text'])}" if res.get("second_opinion", {}).get("available") else "")
         + "</div>",
         "<p><b>History terms:</b> " + (html.escape(", ".join(p["label"] for p in res["phenotypes"])) or "none") + "<br>"
         "<b>MRI findings:</b> " + (html.escape(", ".join(m["label"] for m in res["mri_features"])) or "none") + "</p>"]
    for i, r in enumerate(res["ranked_genes"], 1):
        e = html.escape
        o.append(f"<div class=g><b>{i}. {e(r['gene'])}</b> - {e(r['disorder'])}{(' (' + e(r['inheritance']) + ')') if r['inheritance'] else ''} "
                 f"&nbsp;score <b>{r['score']:.2f}</b> <span class=tag>{e(r['evidence'])}</span>"
                 + (f" <span class=tag style='background:#2563eb'>Phen2Gene #{r['phen2gene_rank']}</span>" if r.get("phen2gene_rank") else "") + "<br>"
                 f"HPO terms matched: {e('; '.join(r['matched_phenotypes']) or '-')}<br>MRI match: {e('; '.join(r['matched_mri']) or '-')}<br>"
                 f"<i>Online MRI reference:</i> {e(r['online_mri_reference'])}<br>"
                 + refimages.thumbs_html(refimages.images_for(" ".join(r["matched_mri"]) + " " + r["online_mri_reference"], 1, BUDGET))
                 + "<i>Find MRI images / papers:</i> " + " &middot; ".join(
                     f"<a href='{e(u)}' target=_blank rel='noopener noreferrer'>{e(n)}</a>" for n, u in r.get("mri_links", {}).items()) + "<br>"
                 + ("<i>NeuroimaGene:</i> " + e(f"{r['neuroimagene']['n']} imaging associations - " + "; ".join(
                     f"{a['nidp']} (z={a['z']})" for a in r['neuroimagene']['top'][:3])) + "<br>" if r.get("neuroimagene") else "")
                 + ("<i>Gene-disease evidence:</i> " + e("; ".join(f"{i['source']}: {i['disorder'][:50]} [{i['level']}]" for i in r["gene_evidence"]["items"][:3])) + "<br>" if r.get("gene_evidence") else "")
                 + "".join(f"<i>DBDB:</i> {e(d['disorder'])} {e(d['url'])}<br>" for d in r.get("dbdb") or [])
                 + f"<small>See: {e(', '.join(r['reference_sources']))}"
                 + (f" | Internal: {r['internal_cases']} case(s) {e(', '.join(r['internal_case_ids']))}" if r["internal_cases"] else "") + "</small></div>")
    o += [f"<p class=w>&#9888; {html.escape(w)}</p>" for w in res["warnings"]]
    try:  # examples for the patient's own MRI findings (each gene card shows its own thumbnails above)
        o.append(refimages.gallery_html(refimages.images_for(" ".join(m["label"] for m in res["mri_features"]), 3, BUDGET)))
    except Exception:
        pass
    o.append("<p><small><b>Reference MRI collections</b> (not linked to genes; for comparing a scan with normal or published brains): "
             + " &middot; ".join(f"<a href='{u}' target=_blank rel='noopener noreferrer'>{n}</a>" for n, u in REF_MRI_SITES) + "</small></p>")
    o.append(f"<p><small>{html.escape(res['disclaimer'])}</small></p>")
    return "".join(o)


REPORT_CSS = ("body{font:14px system-ui;max-width:900px;margin:2em auto;padding:0 1em;color:#1a2433}h1{color:#0b9384}"
              ".g{border:1px solid #cfe3df;border-left:5px solid #0b9384;border-radius:6px;padding:10px 14px;margin:10px 0;"
              "background:#f3faf8;break-inside:avoid}.tag{background:#f59e0b;color:#fff;border-radius:10px;padding:1px 8px;font-size:12px}"
              ".w{color:#b45309}small{color:#667}a{color:#0b6b8f}")


def report_html(res, history="", mri="", body=None):
    """A self-contained report (images embedded) that can be saved, emailed or printed to PDF."""
    import datetime
    body = body if body is not None else render(res)
    inp = (f"<h2>Input</h2><p><b>Clinical history:</b> {html.escape(history) or 'none'}</p>"
           f"<p><b>MRI report / findings:</b> {html.escape(mri) or 'none'}</p>")
    return (f"<!doctype html><meta charset=utf-8><title>Genetic risk report</title><style>{REPORT_CSS}</style>"
            f"<h1>Genetic risk report</h1><p><small>Generated {datetime.datetime.now():%Y-%m-%d %H:%M}. "
            f"<b>Contains patient-derived information - store and share it as patient data.</b></small></p>{inp}{body}")


def report_files(res, history="", mri="", body=None) -> list:
    """Write the HTML report, a plain-text copy and the raw JSON to a temp folder; return the paths."""
    import datetime
    import tempfile
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    d = Path(tempfile.mkdtemp(prefix="georisk_"))
    out = []
    for name, text in ((f"georisk_report_{stamp}.html", report_html(res, history, mri, body)),
                       (f"georisk_report_{stamp}.txt", format_report(res)),
                       (f"georisk_result_{stamp}.json", json.dumps(res, indent=1, default=str))):
        (d / name).write_text(text, encoding="utf-8")
        out.append(str(d / name))
    return out


def download_bar(res, history="", mri="", body=None) -> str:
    """Download links that carry the files inside the page itself (no server storage)."""
    def link(label, name, mime, text):
        return (f"<a download='{name}' href='data:{mime};charset=utf-8;base64,{base64.b64encode(text.encode()).decode()}' "
                f"style='background:#0b9384;color:#fff;padding:6px 12px;border-radius:5px;text-decoration:none;margin-right:6px'>{label}</a>")
    return ("<p>" + link("Download report (HTML)", "georisk_report.html", "text/html", report_html(res, history, mri, body))
            + link("Text", "georisk_report.txt", "text/plain", format_report(res))
            + link("JSON", "georisk_result.json", "application/json", json.dumps(res, indent=1, default=str))
            + "<br><small>The files contain patient-derived information - store and share them as patient data. "
              "Open the HTML file in a browser and use Print &rarr; Save as PDF for a PDF.</small></p>")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--history", default="")
    ap.add_argument("--mri", default="", help="MRI report text")
    ap.add_argument("--history-file")
    ap.add_argument("--mri-file")
    ap.add_argument("--internal-db", default=str(DEFAULT_DB))
    ap.add_argument("--kb", help="extra genes JSON to extend the seed KB")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--out", help="save the result to a file: .html (report), .json or .txt")
    ap.add_argument("--serve", action="store_true")
    ap.add_argument("--port", type=int, default=8765)
    a = ap.parse_args()
    db, genes = InternalDB.load(a.internal_db), load_kb(a.kb)

    if a.serve:
        class H(BaseHTTPRequestHandler):
            def _send(self, body):
                b = body.encode()
                self.send_response(200); self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Content-Length", str(len(b))); self.end_headers(); self.wfile.write(b)

            def do_GET(self):
                self._send(PAGE % dict(h="", m="", out=""))

            def do_POST(self):
                body = self.rfile.read(int(self.headers.get("Content-Length", 0)))
                ctype = self.headers.get("Content-Type", "")
                files = {}
                if ctype.startswith("multipart/"):
                    q, files = parse_multipart(ctype, body)
                else:
                    q = {k: v[0] for k, v in parse_qs(body.decode()).items()}
                h, m = q.get("history", ""), q.get("mri", "")
                note, scan_only = "", False
                up = files.get("mri_file")
                if up and up[0]:
                    try:
                        txt = extract_text(up[0], up[1])
                        m = (m.strip() + "\n\n" + txt).strip()
                        note = f"<p><small>Read {len(txt)} characters from <b>{html.escape(up[0])}</b> and added them to the MRI box.</small></p>"
                    except NoTextImage as ex:
                        ext = up[0].lower().rsplit(".", 1)[-1]
                        img = ""
                        if ext in ("png", "jpg", "jpeg", "bmp", "webp", "tif", "tiff"):
                            mime = "jpeg" if ext == "jpg" else ext
                            img = f"<br><img src='data:image/{mime};base64,{base64.b64encode(up[1]).decode()}' style='max-height:260px;border:1px solid #ccc;margin-top:6px'>"
                        head = f"<p><b>MRI scan picture:</b> {html.escape(up[0])}{img}<br>"
                        if not img:
                            note = head + "<small class=w>This file type cannot be displayed or analysed - paste the radiology findings instead.</small></p>"
                        elif q.get("consent") != "yes":
                            note = (head + "<small class=w>Not analysed: tick the consent box to have Claude describe the scan, "
                                    "or type/paste the radiologist's findings. The gene ranking below uses only your typed text.</small></p>")
                        else:
                            try:
                                found = describe_scan(up[1])
                                m = (m.strip() + "\n\nScan picture findings (AI draft):\n" + found).strip()
                                note = (head + "<small><b>Findings drafted by Claude vision</b> (sent to the Anthropic API) and added to the MRI box. "
                                        "This is an AI draft, not a radiologist's read - verify before relying on it.</small></p>")
                            except VisionError as ve:
                                note = head + f"<small class=w>&#9888; {html.escape(str(ve))} The ranking uses only your typed text.</small></p>"
                        scan_only = True
                    except UploadError as ex:
                        note = f"<p class=w>&#9888; {html.escape(str(ex))}</p>"
                if not (h.strip() or m.strip()):
                    return self._send(PAGE % dict(h="", m="", out=note + "<p class=w>Enter a clinical history or MRI findings as text - the picture alone cannot be used for prediction.</p>"))
                res = predict(h, m, internal=db, genes=genes)
                body = render(res)
                self._send(PAGE % dict(h=html.escape(h), m=html.escape(m), out=download_bar(res, h, m, body) + note + body))

            def log_message(self, *x):
                pass
        print(f"Open http://127.0.0.1:{a.port}  (Ctrl+C to stop; runs locally. Only scan pictures you explicitly tick 'send to Claude' for leave this computer)")
        HTTPServer(("127.0.0.1", a.port), H).serve_forever()
        return

    h = Path(a.history_file).read_text(encoding="utf-8") if a.history_file else a.history
    m = extract_text(a.mri_file, Path(a.mri_file).read_bytes()) if a.mri_file else a.mri
    if not (h or m):
        sys.exit("Provide --history and/or --mri (or --serve).")
    res = predict(h, m, internal=db, genes=genes)
    print(json.dumps(res, indent=2) if a.json else format_report(res))
    if a.out:
        ext = a.out.lower().rsplit(".", 1)[-1]
        text = report_html(res, h, m) if ext in ("html", "htm") else json.dumps(res, indent=1, default=str) if ext == "json" else format_report(res)
        Path(a.out).write_text(text, encoding="utf-8")
        print(f"\nSaved to {a.out}")


if __name__ == "__main__":
    main()


