"""Run the textbook verification corpus and summarise."""
from __future__ import annotations
import time
import traceback


def evaluate(case):
    if case.status != "TEST" or case.run is None:
        return {"id": case.id, "status": case.status, "details": case.note}
    t0 = time.time()
    try:
        got = case.run()
    except Exception as e:  # noqa
        return {"id": case.id, "status": "FAIL", "details": f"exception: {e!r}",
                "trace": traceback.format_exc(limit=3)}
    rows, ok = [], True
    if case.ref is not None:
        try:
            refv = case.ref()
        except Exception as e:  # noqa
            return {"id": case.id, "status": "FAIL", "details": f"reference calc exception: {e!r}", "got": got}
        for k, rv in refv.items():
            v = got.get(k)
            if isinstance(rv, str):
                good = str(v) == rv
                err = 0.0 if good else 1.0
            else:
                err = (abs(v - rv) / abs(rv) if abs(rv) > 1e-9 else abs(v - rv)) if v is not None else float("inf")
                good = err <= case.tol
            ok &= good
            rows.append((k, v, rv, err, good, "independent"))
    for k, exp in case.expect.items():
        v = got.get(k)
        if isinstance(exp, str):
            good = str(v) == exp
            err = 0.0 if good else 1.0
        else:
            err = (abs(v - exp) / abs(exp) if abs(exp) > 1e-9 else abs(v - exp)) if v is not None else float("inf")
            good = err <= case.tol
        ok &= good
        rows.append((k, v, exp, err, good, "book"))
    st = "PASS" if ok else "FAIL"
    if not ok and case.note.upper().startswith(("ENGINE ≠ BOOK", "BOOK ERROR", "BOOK ERRATUM")):
        # only rows compared against the book may fail; independent checks must still pass
        if all(r[4] for r in rows if r[5] != "book"):
            st = "BOOKERR"
    return {"id": case.id, "status": st, "rows": rows, "time": time.time() - t0, "got": got}


def main(filter_ch=None):
    from . import all_cases
    res = []
    for c in all_cases():
        if filter_ch and c.chapter not in filter_ch:
            continue
        r = evaluate(c)
        r["case"] = c
        res.append(r)
        mark = r["status"]
        detail = ""
        if "rows" in r:
            detail = "; ".join(f"{k}={v:.5g} (book {e}, err {er*100:.2f}%)" if isinstance(v, (int, float))
                               else f"{k}={v} (book {e})" for k, v, e, er, g, *src in r["rows"])
        else:
            detail = r.get("details", "")
        print(f"[{mark:5}] {c.id:12} ch{c.chapter:<3} {c.family[:38]:38} {detail}")
    n = len(res); p = sum(r["status"] == "PASS" for r in res); f = sum(r["status"] == "FAIL" for r in res); b = sum(r["status"] == "BOOKERR" for r in res)
    print(f"\nTOTAL {n}  PASS {p}  FAIL {f}  BOOKERR {b}  other {n - p - f - b}")
    return res


if __name__ == "__main__":
    import sys
    chs = [int(a) for a in sys.argv[1:]] or None
    main(chs)
