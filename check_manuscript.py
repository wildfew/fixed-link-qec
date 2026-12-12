"""Check the structure of Manuscript.md, including local figures and citation order."""
from pathlib import Path
import re
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check():
    raw = (ROOT / "Manuscript.md").read_text(encoding="utf-8")
    body, bib = raw.split("\n## References\n")
    main, appendices = body.split("\n## Appendix A. ", 1)
    sections = re.findall(r"^## ([IV]+)\. ", main, re.M)
    require(sections == "I II III IV V VI".split(), "Main section order")
    letters = re.findall(r"^## Appendix ([A-Z])\. ", body, re.M)
    require(letters == list("ABCDEFGHIJKLMNO"), "Appendix order")
    sub = re.findall(r"^### ([IV]+\.[A-Z]|[A-Z]\.\d+)\. ", body, re.M)
    require(len(set(sub)) == len(sub), "Duplicate subsection")
    for prefix in [*sections, *letters]:
        for kind in ("number", "letter"):
            ends = [s.split(".")[1] for s in sub if s.startswith(prefix + ".")
                    and s.split(".")[1].isdigit() == (kind == "number")]
            expected = [str(i + 1) if kind == "number" else chr(65 + i)
                        for i in range(len(ends))]
            require(ends == expected, f"Subsection order after {prefix}")
    blocks = list(re.finditer(r"^\$\$\n(.+?)\n\$\$$", body, re.M | re.S))
    tags = re.findall(r"\\tag\{([^{}]+)\}", body)
    require(len(tags) == len(set(tags)), "Duplicate equation number")
    for prefix in ["", *letters]:
        ns = [int(t[len(prefix):]) for t in tags
              if re.fullmatch(prefix + r"\d+", t)]
        require(ns == list(range(1, len(ns)+1)), f"Equation numbering in {prefix!r}")
    for m in blocks:
        expr = re.sub(r"\\(?:tag|end)\{[^{}]+\}", "", m.group(1)).rstrip()
        if r"\boxed" in expr:
            expr = re.sub(r"(?:\\quad|\\ |\\,|\s)*\}$", "", expr).rstrip()
        require(expr.endswith((".", ",")), "Check display ending near " + expr[-60:])
    prose = re.sub(r"^\$\$\n(.+?)\n\$\$$|\$[^$\n]+\$", " ", body, flags=re.M | re.S)
    require("$" not in prose, "Unpaired math delimiters")
    rows = [int(x) for x in re.findall(r"^\[(\d+)\] ", bib, re.M)]
    require(rows == list(range(1, len(rows)+1)), "Bibliography order")
    urls = re.findall(r"^\[\d+\].*?\]\((https://[^)]+)\)", bib, re.M)
    require(len(set(urls)) == len(rows), "Duplicate or missing primary reference links")
    first_seen = []
    for group in re.findall(r"\[(\d+[^\]\n]*)\]", prose):
        for part in group.split(","):
            part = part.strip()
            if not re.fullmatch(r"\d+(?:–\d+)?", part):
                break  # qualifier such as a theorem number in a cited paper
            nums = list(map(int, part.split("–")))
            for n in range(nums[0], nums[-1]+1):
                if n not in first_seen:
                    first_seen.append(n)
    require(rows == first_seen, "Missing or out-of-sequence citation")
    # External theorem, equation and appendix locators belong to their cited work.
    local = re.sub(r"\[\d+[^\]]*\]", "", prose)
    local = re.sub(r"(?:Lemma [A-Z]\.\d+ and )?Appendix [A-Z]\.\d+ of Ref\.", "", local)
    local = re.sub(r"(?:Lemma|Proposition|Theorem|Eq\.) (?:[A-Z]\.\d+|\(\d+\)) of Ref\.", "", local)
    anchors = set(sub + sections + letters)
    for key in re.findall(r"\b(?:Sec(?:tion)?s?\.?|Appendix|Appendices) "
                          r"([IV]+\.[A-Z]|[A-Z]\.\d+|[IV]+|[A-Z])\b", local):
        require(key in anchors, f"Missing section {key}")
    for key in re.findall(r"\b[A-O]\.\d+\b", local):
        if key not in anchors:
            require(re.search(r"\*\*(?:Lemma|Corollary|Proposition|Theorem) "
                              + re.escape(key) + r"\b", body), f"Missing label {key}")
    for label in re.findall(r"\(([A-Z]?\d+)\)", local):
        require(label in tags, f"Missing equation {label}")
    kinds = r"(Theorem|Lemma|Proposition|Corollary) ([A-Z]\.\d+|\d+)\b(?!\.\d)"
    decl = re.findall(r"^\*\*" + kinds, body, re.M)
    require(len(set(decl)) == len(decl), "Duplicate theorem label")
    for item in re.findall(r"\b" + kinds, local):
        require(item in decl, f"Missing result {item}")
    figures = re.findall(r"^!\[.+?\]\((figures/figure\d+\.svg)\)", body, re.M)
    require(figures == [f"figures/figure{i}.svg" for i in range(1, 5)], "Figure order")
    for i, path in enumerate(figures, 1):
        svg = ET.parse(ROOT / path).getroot()
        require(svg.tag.endswith("}svg") and svg.get("viewBox"), path)
        require(body.count(f"**FIG. {i}. ") == 1 and f"Fig. {i}" in body, path)
    for roman in ("I", "II", "III", "IV"):
        require(body.count(f"**TABLE {roman}. ") == 1 and
                re.search(r"\bTable " + roman + r"\b", body), "Table " + roman)
    print(f"Manuscript checked: {len(sections)} sections, {len(letters)} appendices, "
          f"{len(blocks)} displays, {len(tags)} labels, {len(rows)} references, "
          f"{len(figures)} figures.")


if __name__ == "__main__":
    check()
