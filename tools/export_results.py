"""Run the whole verification corpus against the book inventory and export
  * app/results.json  — for the in-app verification table
  * dist/HydroHub_Kitap_Dogrulama.xlsx — the Excel workbook (also copied into the app)

    python tools/export_results.py
"""
import json, os, sys, time
from collections import Counter, defaultdict

ROOT = os.path.join(os.path.dirname(__file__), "..")
sys.path.insert(0, ROOT)
from hydrohub.bookcases import all_cases          # noqa: E402
from hydrohub.bookcases.runner import evaluate    # noqa: E402

TITLES = {1: "Giriş ve temel kavramlar", 2: "Akışkan özellikleri", 3: "Basınç ve akışkan statiği",
          4: "Akışkan kinematiği", 5: "Kütle, Bernoulli ve enerji", 6: "Momentum analizi",
          7: "Boyut analizi ve modelleme", 8: "Borularda akış", 9: "Diferansiyel analiz",
          10: "Navier–Stokes yaklaşık çözümleri", 11: "Cisimler üzerinde akış: sürükleme ve kaldırma",
          12: "Sıkıştırılabilir akış", 13: "Açık kanal akışı", 14: "Turbomakineler", 15: "HAD (CFD)"}
TYPE_TR = {"numerical": "sayısal", "conceptual": "kavramsal", "parametric/computer": "parametrik/bilgisayar",
           "derivation": "türetme", "design/essay": "tasarım/deneme", "example": "çözümlü örnek"}
STATUS_TR = {"PASS": "UYUMLU", "FAIL": "UYUMSUZ", "BOOKERR": "KİTAP FARKI (açıklamalı)", "RFI": "VERİ EKSİK (şekil/tablo)", "PENDING": "SIRADA",
             "CONCEPTUAL": "KAVRAMSAL (sayısal cevap yok)", "DESIGN": "TASARIM/DENEME (açık uçlu)", "ARTEFACT": "SORU DEĞİL (envanter artığı)"}


def num(v):
    try:
        f = float(v)
        return f if f == f and abs(f) != float("inf") else None
    except Exception:
        return None


def _row(x):
    conv = lambda v: num(v) if isinstance(v, (int, float)) or type(v).__module__ == "numpy" else (
        None if v is None else str(v))
    e = x[3]
    return [x[0], conv(x[1]), conv(x[2]), None if e is None else num(e) if isinstance(e, (int, float)) or
            type(e).__module__ == "numpy" else None, bool(x[4]), *(x[5:6])]


def _eval_chapter(ch, out, only=None):
    """Worker: evaluate the TEST cases of one chapter (or the listed ids) and dump the results. Each case gets a
    120-s alarm; a case that overruns is reported on stderr and left for the parent to retry in a fresh process."""
    import signal

    class _TO(BaseException):          # not caught by evaluate()'s `except Exception`
        pass

    def _alarm(*_):
        raise _TO()
    signal.signal(signal.SIGALRM, _alarm)
    res = {}
    for c in all_cases():
        if c.status != "TEST" or (only is not None and c.id not in only) or (only is None and c.chapter != ch):
            continue
        signal.alarm(120)
        try:
            r = evaluate(c)
            res[c.id] = {"status": r["status"], "details": r.get("details", ""), "rows": [_row(x) for x in r.get("rows", [])]}
        except _TO:
            print(f"timeout: {c.id}", file=sys.stderr, flush=True)
        finally:
            signal.alarm(0)
        json.dump(res, open(out, "w"))
    json.dump(res, open(out, "w"))


def _eval_all():
    import subprocess, tempfile
    ev, want = {}, {c.id: c.chapter for c in all_cases() if c.status == "TEST"}
    with tempfile.TemporaryDirectory() as d:
        for ch in range(1, 16):
            out = os.path.join(d, f"{ch}.json")
            try:
                subprocess.run([sys.executable, __file__, "--eval", str(ch), out], check=True, timeout=1800)
            except subprocess.TimeoutExpired:
                print(f"chapter {ch}: worker timed out", file=sys.stderr)
            if os.path.exists(out):
                ev.update(json.load(open(out)))
        for attempt, seed in enumerate(("11", "23", "37")):          # retry overrun cases in fresh processes
            miss = [i for i in want if i not in ev]
            if not miss:
                break
            out = os.path.join(d, f"retry{attempt}.json")
            env = dict(os.environ, PYTHONHASHSEED=seed)
            try:
                subprocess.run([sys.executable, __file__, "--eval", "0", out, ",".join(miss)], env=env, timeout=1800)
            except subprocess.TimeoutExpired:
                pass
            if os.path.exists(out):
                ev.update(json.load(open(out)))
    return ev


def main():
    t0 = time.time()
    inv = json.load(open(os.path.join(ROOT, "data", "book_inventory.json")))
    cases = {c.id: c for c in all_cases()}
    EV = _eval_all()
    rows = []
    seen = set()

    def _err(err):
        try:
            err = float(err)
        except (TypeError, ValueError):
            return None
        return None if err != err or err == float("inf") else round(err * 100, 4)

    def add(item_id, ch, kind, typ, text, answer):
        c = cases.get(item_id)
        rec = {"id": item_id, "ch": ch, "kind": kind, "type": typ, "text": (text or "")[:420], "answer": answer or ""}
        if c is None:
            if typ == "conceptual":
                st = "CONCEPTUAL"
            elif typ == "design/essay":
                st = "DESIGN"
            else:
                st = "PENDING"
            rec.update(status=st, family="", engine="", vals=[], note="")
        else:
            seen.add(item_id)
            r = EV[c.id] if c.id in EV else evaluate(c)
            st = r["status"]
            vals = []
            for row in r.get("rows", []):
                k, v, e, err, good, *src = row
                src = src[0] if src else "book"
                vals.append({"q": k, "engine": num(v) if num(v) is not None else (str(v) if v is not None else None),
                             "ref": num(e) if num(e) is not None else (str(e) if e is not None else None), "src": src,
                             "err": _err(err),
                             "ok": bool(good)})
            rec.update(status=st, family=c.family, engine=c.engine, vals=vals, note=c.note)
            if st == "FAIL" and not vals:
                rec["note"] = (rec["note"] + " " + r.get("details", "")).strip()
        rows.append(rec)

    for e in inv["examples"]:
        add(e["id"], e["chapter"], "örnek", "example", e.get("text", ""), "")
    for p in inv["problems"]:
        add(f"Prob {p['id']}", p["chapter"], "problem", p["type"], p.get("text", ""), p.get("answer", ""))
    for cid, c in cases.items():            # cases not matched to an inventory id (e.g. renumbered)
        if cid not in seen and cid not in {r["id"] for r in rows}:
            add(cid, c.chapter, "örnek" if c.kind == "example" else "problem", "numerical", "", "")

    # ---------------- summary
    summ = []
    for ch in range(1, 16):
        rr = [r for r in rows if r["ch"] == ch]
        cnt = Counter(r["status"] for r in rr)
        summ.append({"ch": ch, "title": TITLES[ch], "examples": sum(r["kind"] == "örnek" for r in rr),
                     "problems": sum(r["kind"] == "problem" for r in rr),
                     "answered": sum(bool(r["answer"]) for r in rr),
                     **{k: cnt.get(k, 0) for k in ("PASS", "FAIL", "BOOKERR", "RFI", "PENDING", "CONCEPTUAL", "DESIGN", "ARTEFACT")}})
    tot = Counter(r["status"] for r in rows)
    meta = {"generated": time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime()), "total": len(rows),
            "status": dict(tot), "book": "Çengel & Cimbala, Fluid Mechanics: Fundamentals and Applications "
                                          "(kullanıcının PDF'i; metin 1. baskı içeriği)",
            "status_tr": STATUS_TR, "type_tr": TYPE_TR}
    os.makedirs(os.path.join(ROOT, "app"), exist_ok=True)
    json.dump({"meta": meta, "summary": summ, "rows": rows}, open(os.path.join(ROOT, "app", "results.json"), "w"),
              ensure_ascii=False, separators=(",", ":"))
    write_xlsx(rows, summ, meta)
    write_xlsx(rows, summ, meta, store=True)
    print(f"{len(rows)} items, {dict(tot)} in {time.time() - t0:.0f}s")


def write_xlsx(rows, summ, meta, store=False):
    """store=True: App Store edition — no book question text (copyright), file HydroHub_Dogrulama_store.xlsx."""
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill, Alignment
    from openpyxl.utils import get_column_letter
    wb = Workbook()
    hdr = Font(bold=True, color="FFFFFF"); fill = PatternFill("solid", fgColor="1F4E78")
    colors = {"PASS": "C6EFCE", "FAIL": "FFC7CE", "BOOKERR": "F8CBAD", "RFI": "FFEB9C", "PENDING": "DDEBF7", "CONCEPTUAL": "EDEDED",
              "DESIGN": "EDEDED", "ARTEFACT": "F2F2F2"}

    def header(ws, cols, widths):
        ws.append(cols)
        for i, w in enumerate(widths, 1):
            c = ws.cell(row=1, column=i); c.font = hdr; c.fill = fill
            c.alignment = Alignment(wrap_text=True, vertical="center")
            ws.column_dimensions[get_column_letter(i)].width = w
        ws.freeze_panes = "A2"

    ws = wb.active; ws.title = "Özet"
    header(ws, ["Bölüm", "Başlık", "Çözümlü örnek", "Problem", "Cevap anahtarlı", "UYUMLU", "UYUMSUZ", "KİTAP FARKI",
                "VERİ EKSİK", "SIRADA", "KAVRAMSAL", "TASARIM/DENEME", "SORU DEĞİL"], [8, 42, 12, 10, 12, 10, 10, 11, 11, 10, 11, 14, 11])
    for s in summ:
        ws.append([s["ch"], s["title"], s["examples"], s["problems"], s["answered"], s["PASS"], s["FAIL"], s["BOOKERR"],
                   s["RFI"], s["PENDING"], s["CONCEPTUAL"], s["DESIGN"], s["ARTEFACT"]])
    n = len(summ) + 1
    ws.append(["Σ", "Toplam"] + [f"=SUM({get_column_letter(c)}2:{get_column_letter(c)}{n})" for c in range(3, 14)])
    for c in ws[n + 1]:
        c.font = Font(bold=True)
    ws.append([])
    ws.append(["Kaynak", meta["book"]]); ws.append(["Üretim", meta["generated"]])
    ws.append(["Durumlar", "; ".join(f"{k} = {v}" for k, v in STATUS_TR.items())])

    ws2 = wb.create_sheet("Tüm Sorular")
    header(ws2, ["Kimlik", "Bölüm", "Tür", "Soru tipi", "Durum", "Problem ailesi", "Motor", "Büyüklük",
                 "Motor sonucu", "Karşılaştırılan değer", "Karşılaştırma kaynağı", "Hata %", "Kitap cevap anahtarı",
                 "Not"] + ([] if store else ["Soru metni (kısaltılmış)"]),
           [13, 7, 9, 18, 22, 34, 24, 12, 15, 15, 20, 9, 26, 40, 70])
    for r in rows:
        base = [r["id"], r["ch"], r["kind"], TYPE_TR.get(r["type"], r["type"]), STATUS_TR.get(r["status"], r["status"]),
                r["family"], r["engine"]]
        tail = [r["answer"], r["note"]] + ([] if store else [r["text"][:300]])
        vals = r["vals"] or [None]
        for v in vals:
            if v is None:
                ws2.append(base + [None, None, None, None, None] + tail)
            else:
                ws2.append(base + [v["q"], v["engine"], v["ref"],
                                   "kitap cevabı" if v["src"] == "book" else "bağımsız el hesabı", v["err"]] + tail)
            ws2.cell(row=ws2.max_row, column=5).fill = PatternFill("solid", fgColor=colors.get(r["status"], "FFFFFF"))
    ws2.auto_filter.ref = ws2.dimensions

    ws3 = wb.create_sheet("Motorlar")
    header(ws3, ["Motor", "Kapsam"], [34, 110])
    for e in [("UEE — Evrensel denklem motoru", "Her denklem kümesi; ileri/ters çözüm; 60+ şablon; kullanıcı denklemi"),
              ("HSE — Hidrostatik", "Her çokgen düzlem yüzey, kısmi ıslanma, tabakalı sıvı, eğrisel yüzey, manometre, yüzme"),
              ("PNE — Boru şebekesi", "Seri/paralel/dallı/çevrimli, pompa, vana; Newton-GGA; kütle/enerji kapanışı"),
              ("CVE — Kontrol hacmi momentumu", "3-B çok portlu doğrusal ve açısal momentum"),
              ("OCE — Açık kanal", "Her kesit, normal/kritik derinlik, sıçrama, GVF, kapak, savak, eşik"),
              ("TME — Turbomakine", "Eğriler, çalışma noktası, benzerlik, özgül hız, Euler, ölçekleme"),
              ("CFE — Sıkıştırılabilir akış", "İzantropik, şoklar, Prandtl-Meyer, Rayleigh, Fanno, lüleler"),
              ("FFE — Akış alanı (sembolik)", "İvme, çevrinti, kartezyen+silindirik şekil değiştirme, ψ, φ, NS basınç"),
              ("DAE — Boyut analizi", "Buckingham Pi, benzerlik"),
              ("EFE — Dış akış", "Düz levha, sınır tabakası, C_D(Re), çökelme hızı"),
              ("VDE — Viskoz cihazlar (yeni)", "Newtonian/Bingham/Herschel-Bulkley disk, silindir, film"),
              ("TKE — Tank boşaltma (yeni)", "Basınçlı/açık tank, kayıplı ODE çözümü"),
              ("WHE — Su darbesi", "Karakteristikler yöntemi, denge bacası"),
              ("HYE — Hidroloji", "Rasyonel, SCS-CN, birim hidrograf, Muskingum, seviye-havuz, Gumbel"),
              ("CFDE — HAD", "FV kanal ağ çalışması, kapak sürümlü boşluk (Ghia)")]:
        ws3.append(list(e))
    out = os.path.join(ROOT, "dist", "HydroHub_Dogrulama_store.xlsx" if store else "HydroHub_Kitap_Dogrulama.xlsx")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    wb.save(out)


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--store-xlsx":      # rebuild the store workbook from app/results.json
        d = json.load(open(os.path.join(ROOT, "app", "results.json"), encoding="utf-8"))
        write_xlsx(d["rows"], d["summary"], d["meta"], store=True)
    elif len(sys.argv) > 1 and sys.argv[1] == "--eval":
        _eval_chapter(int(sys.argv[2]), sys.argv[3], set(sys.argv[4].split(",")) if len(sys.argv) > 4 else None)
    else:
        main()
