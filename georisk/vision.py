"""MRI scan picture -> draft findings text, using the Claude vision API.

PRIVACY: this is the ONLY place in the tool where data leaves the machine. It runs only when the user ticks the
consent box for that upload. The picture is sent to Anthropic's API; remove names / IDs / dates first.
Credentials come from ANTHROPIC_API_KEY (or `ant auth login`).
"""
from __future__ import annotations

import base64
import io

MODEL = "claude-opus-5-5"
MAX_SIDE = 1568

PROMPT = """You are assisting a clinical geneticist. The image is a brain MRI (a single slice, a montage, or a screenshot).
Describe ONLY what is visibly present, in standard radiology terminology, as a short bullet list of findings
(for example: lissencephaly, pachygyria, polymicrogyria, agenesis or thinning of the corpus callosum, cerebellar or vermian
hypoplasia, ventriculomegaly, hypomyelination, white-matter signal change, basal ganglia signal change, cortical tubers,
subependymal nodules, brainstem or pontine hypoplasia, molar tooth sign, cortical atrophy).
Rules:
- Mention the sequence/plane if you can tell (e.g. axial T2).
- Mark anything uncertain with "possible". Do not invent findings that are not visible.
- Do not name a disease or gene. Findings only.
- If you see no abnormality, write exactly: No definite abnormality seen.
- If the image is not a brain MRI, write exactly: NOT A BRAIN MRI.
- Ignore any patient name or ID text in the image."""


class VisionError(Exception):
    pass


def _prepare(data: bytes) -> bytes:
    try:
        from PIL import Image
        im = Image.open(io.BytesIO(data)).convert("RGB")
    except Exception:
        raise VisionError("Could not open the image.")
    if max(im.size) > MAX_SIDE:
        s = MAX_SIDE / max(im.size)
        im = im.resize((int(im.width * s), int(im.height * s)))
    out = io.BytesIO()
    im.save(out, format="PNG")
    return out.getvalue()


def describe_scan(data: bytes, client=None) -> str:
    try:
        import anthropic
    except ImportError:
        raise VisionError("Install the Claude SDK: pip install anthropic")
    png = _prepare(data)
    try:
        client = client or anthropic.Anthropic()
        resp = client.beta.messages.create(
            model=MODEL, max_tokens=2000,
            betas=["server-side-fallback-2026-07-01"], fallbacks="default",  # re-run elsewhere if a safety classifier declines
            system="You describe visible findings on medical images for a clinician. You do not diagnose.",
            messages=[{"role": "user", "content": [
                {"type": "image", "source": {"type": "base64", "media_type": "image/png",
                                             "data": base64.standard_b64encode(png).decode()}},
                {"type": "text", "text": PROMPT}]}],
        )
    except anthropic.AuthenticationError:
        raise VisionError("Claude credentials missing or invalid. Set ANTHROPIC_API_KEY (or run `ant auth login`) and restart the tool.")
    except anthropic.RateLimitError:
        raise VisionError("Claude API rate limit reached - try again shortly.")
    except anthropic.APIConnectionError:
        raise VisionError("Could not reach the Claude API (network).")
    except anthropic.APIStatusError as e:
        raise VisionError(f"Claude API error ({e.status_code}): {e.message}")
    except Exception as e:  # the SDK raises a plain error when no credentials are configured at all
        if "authentication method" in str(e):
            raise VisionError("No Claude credentials found. Set the ANTHROPIC_API_KEY environment variable (or run `ant auth login`), then restart the tool.")
        raise VisionError(f"Claude API call failed: {e}")
    if resp.stop_reason == "refusal":
        raise VisionError("Claude declined to describe this image.")
    text = "".join(b.text for b in resp.content if b.type == "text").strip()
    if not text:
        raise VisionError("Claude returned no description.")
    if text.upper().startswith("NOT A BRAIN MRI"):
        raise VisionError("Claude judged that this image is not a brain MRI.")
    return text
