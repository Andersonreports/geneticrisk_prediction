"""Optional: let Claude map free-text clinical wording to HPO terms the local matcher missed.

PRIVACY: this sends the clinical history text (after a best-effort identifier strip) to the Anthropic API.  It runs only
when the user ticks the consent box.  Credentials come from ANTHROPIC_API_KEY (or `ant auth login`).
Claude is only allowed to choose terms that exist in the local hp.obo: every returned ID/name is checked against it and
anything else is dropped, so it cannot invent terms.  The suggestions are shown to the user and merged with the local matches.
"""
from __future__ import annotations

import json
import re

MODEL = "claude-sonnet-5-5"

PROMPT = """You are a clinical geneticist coding a patient's history with Human Phenotype Ontology (HPO) terms.
List every distinct clinical finding in the text below (symptoms, signs, EEG/imaging/lab findings, ultrasound findings,
behaviours), expanding abbreviations (GTCS, DSH, pACC ...). For each, give the single most specific HPO term that is
actually supported by the text, using the official HPO label and ID. Do not code negated findings ("no seizures"), family
history, or diagnoses/conditions that are not findings. If no HPO term fits exactly, give the closest broader HPO term.
Return ONLY a JSON array, no prose: [{"finding": "<words from the text>", "hpo_id": "HP:0000000", "hpo_label": "<official label>"}]

TEXT:
"""

_ID_PATTERNS = [
    (re.compile(r"\b(?:Miss|Mrs|Mr|Ms|Dr|Master|Baby)\.?\s+[A-Z][\w'-]*(?:\s+[A-Z][\w'-]*){0,2}"), "the patient"),
    (re.compile(r"\b\d{1,2}[/-]\d{1,2}[/-]\d{2,4}\b"), "[date]"),
    (re.compile(r"\b\d{4}-\d{2}-\d{2}\b"), "[date]"),
    (re.compile(r"\b[A-Z]{0,4}[-/]?\d{6,}\b"), "[id]"),
    (re.compile(r"[\w.+-]+@[\w-]+\.[\w.]+"), "[email]"),
    (re.compile(r"\b\d{10}\b"), "[phone]"),
]


class ClaudeTermsError(Exception):
    pass


def strip_identifiers(text: str) -> str:
    """Best-effort removal of titled names, dates, long ID numbers, emails and phone numbers. Not a guarantee."""
    for pat, rep in _ID_PATTERNS:
        text = pat.sub(rep, text)
    return text


def _validate(items, hpo) -> list[dict]:
    out, seen = [], set()
    for it in items if isinstance(items, list) else []:
        if not isinstance(it, dict):
            continue
        hid = str(it.get("hpo_id", "")).strip()
        hid = hpo.alt.get(hid, hid)
        if hid not in hpo.names:                       # fall back to the label if the ID was wrong
            hid = hpo.find_by_name(str(it.get("hpo_label", ""))) or ""
        if hid not in hpo.names or "HP:0000118" not in hpo.anc.get(hid, ()) or hid in seen:
            continue                                   # not a real phenotype term -> dropped
        seen.add(hid)
        out.append(dict(id=hid, label=hpo.names[hid], finding=str(it.get("finding", ""))[:80]))
    return out


def suggest_hpo(history: str, hpo, client=None) -> list[dict]:
    """Return [{id, label, finding}] validated against the local ontology."""
    try:
        import anthropic
    except ImportError:
        raise ClaudeTermsError("Install the Claude SDK: pip install anthropic")
    text = strip_identifiers(history)
    try:
        client = client or anthropic.Anthropic()
        resp = client.messages.create(model=MODEL, max_tokens=3000,
                                      messages=[{"role": "user", "content": PROMPT + text}])
    except anthropic.AuthenticationError:
        raise ClaudeTermsError("Claude credentials missing or invalid. Set ANTHROPIC_API_KEY and restart the tool.")
    except anthropic.RateLimitError:
        raise ClaudeTermsError("Claude API rate limit reached - try again shortly.")
    except anthropic.APIConnectionError:
        raise ClaudeTermsError("Could not reach the Claude API (network).")
    except anthropic.APIStatusError as e:
        raise ClaudeTermsError(f"Claude API error ({e.status_code}): {e.message}")
    except Exception as e:
        if "authentication method" in str(e):
            raise ClaudeTermsError("No Claude credentials found. Set ANTHROPIC_API_KEY, then restart the tool.")
        raise ClaudeTermsError(f"Claude API call failed: {e}")
    raw = "".join(b.text for b in resp.content if getattr(b, "type", "") == "text")
    m = re.search(r"\[.*\]", raw, re.S)
    try:
        items = json.loads(m.group(0)) if m else []
    except json.JSONDecodeError:
        raise ClaudeTermsError("Claude returned an unreadable answer - the local terms were used instead.")
    return _validate(items, hpo)
