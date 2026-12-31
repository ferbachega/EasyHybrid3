#!/usr/bin/env python3
"""
sync_manual.py
==============

Fills manual/ (the pages of the web manual) from the chapters of docs/manual, which stay the
only place where the text is edited:

    python3 sync_manual.py ../EasyHybrid3_dev/docs/manual
    mkdocs serve                 # look at it on http://127.0.0.1:8000
    mkdocs gh-deploy             # publish it (branch gh-pages)

  - index.md, installation.md and feneb.md are written by hand here and are never touched.
  - 08-builder.md becomes builder.md, so an address does not change when chapters are renumbered.
  - Only the figures used by the pages are copied.
  - SKIP and CUTS leave out what is not public yet (docking, control server, remote machines).
    A cut that no longer matches the text stops the script: check the chapter and update it.
"""
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "manual")
BY_HAND = {"index.md", "installation.md", "feneb.md"}
SKIP = {"README.md", "32-docking.md"}

# (chapter, regular expression, replacement); "." matches line ends too
CUTS = [
    ("01-main-window.md", r"\]\(README\.md\)", "](index.md)"),
    ("14-external-programs.md", r"\*\*Jobs on remote machines\.\*\*.*?\n\n", ""),
    ("15-process-manager.md", r"Scripts and AI assistants get the same numbers.*?\n\n", ""),
    # fields of the NEB window that come after 3.4.0: delete these two cuts when they are released
    ("20-reaction-paths.md", r"\| \*\*Number of CPUs\*\* \|[^\n]*\n", ""),
    ("20-reaction-paths.md", r"\| \*\*Reaction Coordinate Atoms\*\* \|[^\n]*\n", ""),
    ("33-metadynamics.md", r"The same run can be started from the control server\n.*?\(\[section 33\.6\]",
     "The same method can be run\nfrom the example scripts ([section 33.6]"),
    ("33-metadynamics.md", r" In the control server, `atoms=picking`.*?do the same\.", ""),
    ("33-metadynamics.md", r"## 33\.7 From the control server.*?(?=## 33\.8)", ""),
    ("33-metadynamics.md", r"## 33\.8", "## 33.7"),
    ("33-metadynamics.md", r"## 33\.9", "## 33.8"),
    ("33-metadynamics.md", r" The same numbers are\navailable from the control server.*?`<run>/analysis`\.", ""),
    ("33-metadynamics.md", r"- The runs can be sent to a remote machine.*?in the project\.\n?", ""),
    ("D-tutorial-mbar.md", r"The full equations and the comparison with WHAM are on.*?\n\n", ""),
    ("D-tutorial-mbar.md", r"## D\.5 The same analysis.*?(?=The result is written)", "## D.5 The output file\n\n"),
    ("E-tutorial-metadynamics.md", r", or `ehctl load`", ""),
    ("E-tutorial-metadynamics.md", r"The check against unbiased MD is on.*?: over the",
     "Checked against unbiased MD, over the"),
    ("E-tutorial-metadynamics.md", r" \(the check in the report\)", ""),
    ("E-tutorial-metadynamics.md", r"## 4\. The same from the command line.*?(?=Each run writes)",
     "## E.4 The output files\n\n"),
    ("E-tutorial-metadynamics.md", r"## 5\. Exercises", "## E.5 Exercises"),
    ("E-tutorial-metadynamics.md", r"## 6\. Pitfalls", "## E.6 Pitfalls"),
    ("E-tutorial-metadynamics.md", r"\[MBAR tutorial\]\(tutorial_mbar\.html\) and the "
     r"\[metadynamics page\]\(metadynamics\.html\)",
     "[MBAR tutorial](D-tutorial-mbar.md) and [chapter 33](33-metadynamics.md)"),
]


def public_name(name):
    return re.sub(r"^(\d\d|[A-Z])-", "", name)


def main(source):
    chapters = sorted(f for f in os.listdir(source)
                      if re.match(r"(\d\d|[A-Z])-.*\.md$", f) and f not in SKIP)
    if not chapters:
        sys.exit("no chapters in " + source)
    pages, figures = {}, set()
    for name in chapters:
        with open(os.path.join(source, name), encoding="utf-8") as f:
            text = re.sub(r"^\s*<!--.*?-->\s*", "", f.read(), count=1, flags=re.S)
        for chapter, pattern, new in CUTS:
            if chapter == name:
                text, n = re.subn(pattern, lambda _m: new, text, flags=re.S)
                if n != 1:
                    sys.exit("{}: cut found {} times: {}".format(name, n, pattern))
        for figure in re.findall(r'(?:\]\(|src=")(figures/[^)"\s]+)', text):
            figures.add(figure)
        text = re.sub(r"\]\(((?:\d\d|[A-Z])-[\w-]+\.md)", lambda m: "](" + public_name(m.group(1)), text)
        if public_name(name) in pages or public_name(name) in BY_HAND:
            sys.exit("two pages would be called " + public_name(name))
        pages[public_name(name)] = text

    for old in os.listdir(OUT):
        if old.endswith(".md") and old not in BY_HAND:
            os.remove(os.path.join(OUT, old))
    shutil.rmtree(os.path.join(OUT, "figures"), ignore_errors=True)
    for name, text in pages.items():
        with open(os.path.join(OUT, name), "w", encoding="utf-8") as f:
            f.write(text)
    for figure in sorted(figures):
        target = os.path.join(OUT, figure)
        os.makedirs(os.path.dirname(target), exist_ok=True)
        shutil.copyfile(os.path.join(source, figure), target)

    with open(os.path.join(HERE, "mkdocs.yml"), encoding="utf-8") as f:
        nav = f.read()
    missing = [n for n in pages if not re.search(r"[ :-]\s*" + re.escape(n) + r"\s*$", nav, re.M)]
    print("{} chapters, {} figures".format(len(pages), len(figures)))
    if missing:
        sys.exit("not in the nav of mkdocs.yml: " + ", ".join(missing))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
