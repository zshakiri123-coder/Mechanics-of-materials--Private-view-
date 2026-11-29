"""Build the complete problem inventory of the supplied textbook PDF text.

    pdftotext <book.pdf> raw.txt ; python tools/book_inventory.py raw.txt
Writes data/book_inventory.json: every worked EXAMPLE and every end-of-chapter
PROBLEM with id, chapter, text, answer key (if printed), type classification.
"""
import json, os, re, sys

FIG = re.compile(r"cen72367_ch\d+\.qxd[^\n]*\n")


def clean(s):
    s = FIG.sub("", s)
    s = s.replace("!", "=").replace("–", "-")
    return re.sub(r"\s+", " ", s).strip()


def classify(pid, text, section):
    t = text.lower()
    if pid.endswith("C"):
        return "conceptual"
    if "design and essay" in section.lower() or re.search(r"\b(write an essay|research|investigate the history|prepare a report|search the web|internet)\b", t):
        return "design/essay"
    if re.search(r"\b(ees|equation solver|computer|spreadsheet|plot|tabulate|investigate the effect|vary)\b", t):
        return "parametric/computer"
    if re.search(r"\b(show that|derive|prove|obtain a relation|develop a relation|explain|discuss why|verify that)\b", t) \
            and not re.search(r"\d+(\.\d+)? ?(m|kg|kpa|pa|n|s|ft|psi|lbf|°c|°f|k)\b", t):
        return "derivation"
    return "numerical"


def main(raw_path, out="data/book_inventory.json"):
    raw = open(raw_path, encoding="utf-8", errors="ignore").read()
    lines = raw.split("\n")
    # ---- examples
    examples = []
    for i, l in enumerate(lines):
        m = re.match(r"^EXAMPLE (\d+)–(\d+)\s*$", l)
        if m:
            examples.append({"id": f"Ex {m.group(1)}-{m.group(2)}", "chapter": int(m.group(1)), "line": i})
    seen = set(); ex2 = []
    for e in examples:
        if e["id"] not in seen:
            seen.add(e["id"]); ex2.append(e)
    for k, e in enumerate(ex2):
        nxt = ex2[k + 1]["line"] if k + 1 < len(ex2) else e["line"] + 300
        blk = "\n".join(lines[e["line"]:min(nxt, e["line"] + 300)])
        sol = blk.find("SOLUTION")
        e["text"] = clean(blk[:sol if sol > 0 else 1500])[:1500]
        e["kind"] = "example"
    # ---- problems
    text = FIG.sub("", raw)
    pat = re.compile(r"(\d{1,2})–(\d{1,3})([CE]?)\s+(?=[A-Z\"“(])")
    bad_prefix = re.compile(r"(Fig\.|FIGURE P?|Figs\.|Prob\.|Probs\.|Problem|Eq\.|Eqs\.|Example|EXAMPLE|Table|Chap\.|Sec\.|"
                            r"Section|and|to|P|\(|in|of|Answer|from)\s*$")
    cand = []
    for m in pat.finditer(text):
        pre = text[max(0, m.start() - 12):m.start()]
        if bad_prefix.search(pre) or "■" in text[m.start():m.start() + 12]:
            continue
        cand.append((m.start(), int(m.group(1)), int(m.group(2)), m.group(3)))
    # problem region of each chapter: the '<ch>-1' occurrence followed by the largest number of distinct
    # problem ids of that chapter (two-column layout => ids are NOT monotonic in the text stream)
    from collections import defaultdict
    per = defaultdict(list)
    for c in cand:
        per[c[1]].append(c)
    problems = []
    allpos = sorted(c[0] for c in cand)
    for ch, lst in per.items():
        best, bscore = None, -1
        for pos, _, n, _ in lst:
            if n != 1:
                continue
            ids = {(x[2]) for x in lst if pos <= x[0] < pos + 400000}
            if len(ids) > bscore:
                best, bscore = pos, len(ids)
        if best is None:
            continue
        seen_n = set()
        for pos, _, n, suf in lst:
            if pos < best or pos > best + 400000 or n in seen_n:
                continue
            seen_n.add(n)
            problems.append({"id": f"{ch}-{n}{suf}", "chapter": ch, "num": n, "pos": pos})
    import bisect
    by_ch = {}
    for p in problems:
        by_ch.setdefault(p["chapter"], []).append(p)
    for ch, lst in by_ch.items():
        lst.sort(key=lambda q: q["num"])
        for k, p in enumerate(lst):
            i_ = bisect.bisect_right(allpos, p["pos"])
            end = allpos[i_] if i_ < len(allpos) else p["pos"] + 2500
            txt = text[p["pos"]:min(end, p["pos"] + 3000)]
            back = text[max(0, p["pos"] - 4000):p["pos"]]
            sec = ""
            for hdr in ("Design and Essay Problems", "Review Problems"):
                if hdr in back:
                    sec = hdr; break
            p["section"] = sec
            c = clean(txt)
            c = re.sub(r"^\d+-\d+[CE]?\s*", "", c)
            ans = re.search(r"Answers?: ?(.{1,140}?)(?=( [A-Z][a-z]+ [a-z]| FIGURE|$|\d+-\d+[CE]? ))", c)
            p["answer"] = ans.group(1).strip() if ans else ""
            body = c[:ans.end()] if ans else c
            p["text"] = body[:1400]
            p["kind"] = "problem"
            p["type"] = classify(p["id"], p["text"], sec)
    allp = [p for ch in sorted(by_ch) for p in by_ch[ch]]
    os.makedirs(os.path.dirname(out), exist_ok=True)
    json.dump({"examples": ex2, "problems": allp}, open(out, "w"), indent=1, ensure_ascii=False)
    from collections import Counter
    print("examples:", len(ex2), "problems:", len(allp))
    for ch in sorted(by_ch):
        lst = by_ch[ch]
        cnt = Counter(p["type"] for p in lst)
        print(ch, "max#", lst[-1]["num"], "found", len(lst), "answered", sum(bool(p["answer"]) for p in lst), dict(cnt))


if __name__ == "__main__":
    main(*sys.argv[1:])
