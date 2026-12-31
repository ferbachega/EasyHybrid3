""" MkDocs hook: a picture alone in its paragraph becomes a figure, with its text as the caption
    (the same rule as docs/manual/build_manual.py, which makes the PDF). """
import re


def on_page_content(html, **_kwargs):
    def figure(m):
        alt = re.search(r'alt="([^"]*)"', m.group(1))
        caption = "<figcaption>{}</figcaption>".format(alt.group(1)) if alt and alt.group(1) else ""
        return "<figure>{}{}</figure>".format(m.group(1), caption)
    return re.sub(r"<p>\s*(<img [^>]*>)\s*</p>", figure, html)
