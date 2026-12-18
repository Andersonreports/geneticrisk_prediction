"""Gradio front end for the genetic risk tool (same engine as app.py).

Run:   python gradio_app.py            ->  http://127.0.0.1:7860
Login: set GEORISK_USER and GEORISK_PASS first to require a password.

Privacy: runs on this computer only. Gradio's usage analytics are switched off,
share links are never created, and a scan picture is sent to the Claude API only
when the consent box is ticked.
"""
import os

os.environ["GRADIO_ANALYTICS_ENABLED"] = "False"  # must be set before importing gradio

import html
from pathlib import Path

import gradio as gr

from app import DEFAULT_DB, render, report_files
from georisk import InternalDB, load_kb, predict
from georisk.engine import get_hpo
from georisk.claude_terms import ClaudeTermsError, suggest_hpo, strip_identifiers
from georisk.gene_check import check_genes, parse_genes, render_gene_check
from georisk.files import NoTextImage, UploadError, extract_text
from georisk.vision import VisionError, describe_scan

DB = InternalDB.load(str(DEFAULT_DB))
GENES = load_kb(None)
IMG_EXT = ("png", "jpg", "jpeg", "bmp", "webp", "tif", "tiff")

CSS = """
.g{border:1px solid #cfe3df;border-left:5px solid #0b9384;border-radius:6px;padding:10px 14px;margin:10px 0;background:#f3faf8;color:#1a2433}
.tag{background:#f59e0b;color:#fff;border-radius:10px;padding:1px 8px;font-size:12px}
.w{color:#b45309}
"""

# Ctrl+V anywhere on the page (outside text boxes) drops a copied image into the image box.
PASTE_JS = """
<script>
// Always use the light theme, whatever the OS/browser prefers
if (new URLSearchParams(location.search).get("__theme") !== "light") {
  var u = new URL(location.href); u.searchParams.set("__theme", "light"); location.replace(u.toString());
}
document.addEventListener("paste", function (e) {
  var t = e.target, tag = (t && t.tagName || "").toLowerCase();
  if (tag === "textarea" || (tag === "input" && t.type !== "file")) return;   // normal text paste
  var items = (e.clipboardData && e.clipboardData.items) || [];
  for (var i = 0; i < items.length; i++) {
    if (items[i].type.indexOf("image/") === 0) {
      var blob = items[i].getAsFile();
      var inp = document.querySelector("#scan_image input[type=file]");
      if (!blob || !inp) return;
      e.preventDefault();
      var dt = new DataTransfer();
      dt.items.add(new File([blob], "pasted-image." + (items[i].type.split("/")[1] || "png"), {type: items[i].type}));
      inp.files = dt.files;
      inp.dispatchEvent(new Event("change", {bubbles: true}));
      return;
    }
  }
});
</script>
"""

EXAMPLE_HISTORY = ("3-year-old girl with global developmental delay and absent speech. Seizures began at 8 months "
                   "with infantile spasms. Marked hypotonia since birth. Microcephaly. Feeding difficulties.")


def _read(path):
    p = Path(path)
    return p.name, p.read_bytes()


def _handle_upload(path, consent):
    """Return (text_to_add, note_html). Text reports are read locally; only a scan picture can go to Claude."""
    name, data = _read(path)
    try:
        txt = extract_text(name, data)
        return txt, f"<p><small>Read {len(txt)} characters from <b>{html.escape(name)}</b> and added them to the MRI findings.</small></p>"
    except UploadError as ex:
        if not isinstance(ex, NoTextImage):
            return "", f"<p class=w>&#9888; {html.escape(str(ex))}</p>"
        ext = name.lower().rsplit(".", 1)[-1]
        head = f"<p><b>MRI scan picture:</b> {html.escape(name)}<br>"
        if ext not in IMG_EXT:
            return "", head + "<small class=w>This file type cannot be analysed - paste the radiology findings instead.</small></p>"
        if not consent:
            return "", (head + "<small class=w>Not analysed: tick the consent box to have Claude describe the scan, or type/paste "
                        "the radiologist's findings. The ranking uses only your typed text.</small></p>")
        try:
            found = describe_scan(data)
            return ("Scan picture findings (AI draft):\n" + found,
                    head + "<small><b>Findings drafted by Claude vision</b> (sent to the Anthropic API) and added to the MRI findings. "
                           "This is an AI draft, not a radiologist's read - verify before relying on it.</small></p>")
        except VisionError as ve:
            return "", head + f"<small class=w>&#9888; {html.escape(str(ve))} The ranking uses only your typed text.</small></p>"


def analyze(history, mri_text, report_file, scan_image, consent, check_text="", ai_terms=False):
    history, mri_text = (history or "").strip(), (mri_text or "").strip()
    notes = []
    for path in (report_file, scan_image):
        if path:
            add, note = _handle_upload(path, consent)
            notes.append(note)
            if add:
                mri_text = (mri_text + "\n\n" + add).strip()
    if not (history or mri_text):
        return mri_text, "".join(notes) + "<p class=w>Enter a clinical history or MRI findings as text - a picture alone cannot be used for prediction.</p>", None
    extra = None
    if ai_terms and history:
        try:
            sug = suggest_hpo(history, get_hpo())
            extra = [t["id"] for t in sug]
            notes.append("<p><small><b>Extra terms suggested by Claude</b> (history text, identifiers stripped, was sent to the Anthropic API; "
                         "each term was checked against the local HPO file). AI suggestions - review before relying on them: "
                         + html.escape("; ".join(f"{t['label']} ({t['id']}) <- \"{t['finding']}\"" for t in sug)) + "</small></p>")
        except ClaudeTermsError as ex:
            notes.append(f"<p class=w>&#9888; {html.escape(str(ex))} Local term matching was used.</p>")
    res = predict(history, mri_text, internal=DB, genes=GENES, hpo_ids=extra)
    body = render(res)
    wanted = parse_genes(check_text)
    if wanted:
        body = render_gene_check(check_genes(history, mri_text, wanted, internal=DB, genes=GENES, hpo_ids=extra)) + body
    return mri_text, "".join(notes) + body, report_files(res, history, mri_text, body)


with gr.Blocks(title="Genetic Risk Predictor") as demo:
    gr.Markdown("# History + MRI → Genetic Risk\nRanks candidate genes from the clinical history and, optionally, an MRI. "
                "A prioritised shortlist to guide testing - **not a diagnosis**.")
    history = gr.Textbox(label="Clinical history", lines=6, placeholder=EXAMPLE_HISTORY)
    mri_text = gr.Textbox(label="MRI report / findings (optional)", lines=4,
                          info="Leave blank for a history-only prediction. Add a radiology report to sharpen the result.")
    with gr.Row():
        report_file = gr.File(label="Upload MRI report (pdf, docx, txt, or a picture of the report)", type="filepath",
                              file_types=[".pdf", ".docx", ".txt", ".md", ".csv", ".json", ".rtf", "image"])
        scan_image = gr.Image(label="Paste or upload an image (press Ctrl+V anywhere on this page)", type="filepath",
                              sources=["upload", "clipboard"], height=240, elem_id="scan_image")
    consent = gr.Checkbox(label="Send a scan picture (an image with no report text) to the Claude API to draft findings",
                          info="The image leaves this computer and goes to Anthropic. I confirm it has no patient name, ID or date. "
                               "Needs ANTHROPIC_API_KEY. Report text is never sent.")
    ai_terms = gr.Checkbox(label="Also ask Claude to map any clinical wording the tool does not recognise to HPO terms",
                           info="Sends the clinical history text to Anthropic (names, dates and ID numbers are stripped first, but check it yourself). "
                                "Off by default. Needs ANTHROPIC_API_KEY. Ranking still runs on this computer.")
    check = gr.Textbox(label="Genes already reported for this patient (optional)", lines=2,
                       info="Paste gene symbols (comma, space or new line separated). The result shows where each one ranks for this history and why.")
    go = gr.Button("Predict genetic risk", variant="primary")
    files = gr.File(label="Download this result (HTML report, text, JSON) - contains patient-derived information; "
                          "open the HTML and use Print > Save as PDF for a PDF", file_count="multiple", interactive=False)
    out = gr.HTML()
    go.click(analyze, [history, mri_text, report_file, scan_image, consent, check, ai_terms], [mri_text, out, files])


if __name__ == "__main__":
    user, pw = os.environ.get("GEORISK_USER"), os.environ.get("GEORISK_PASS")
    demo.launch(server_name="127.0.0.1", server_port=int(os.environ.get("GEORISK_PORT", "7860")),
                share=False, css=CSS, head=PASTE_JS, auth=(user, pw) if user and pw else None, inbrowser=os.environ.get("GEORISK_OPEN") == "1")
