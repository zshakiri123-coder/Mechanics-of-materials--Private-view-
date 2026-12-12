#!/usr/bin/env python3
"""Fill HydroHub's App Store Connect record, reusing the account data already entered for STRUCTURA.

Runs on Codemagic with the team's App Store Connect API key (env APP_STORE_CONNECT_ISSUER_ID,
APP_STORE_CONNECT_KEY_IDENTIFIER, APP_STORE_CONNECT_PRIVATE_KEY). Every section is independent and
idempotent: a failure is logged and the next section still runs. Safe to re-run.

Copied from STRUCTURA: App Review contact, support/marketing/privacy-policy URLs, copyright, age-rating
answers, content-rights answer, price, territories (China mainland left out).
Written for HydroHub: name/subtitle/description/keywords/promo text (tr + en-US), review notes
(no sign-in), categories, screenshots (iPhone 6.7" + iPad 12.9"), internal TestFlight group, build.
"""
import hashlib, json, os, sys, time, traceback
import jwt, requests

API = "https://api.appstoreconnect.apple.com"
BUNDLE = "com.zahiruddinshakiri.hydrohub"
SOURCE_NAME = os.environ.get("SOURCE_APP", "STRUCTURA")
HERE = os.path.dirname(os.path.abspath(__file__))
SHOTS = os.path.join(HERE, "screenshots")
SKIP_TERRITORIES = {"CHN"}  # China mainland needs extra security/AIGC filings

TEXT = {
    "tr": dict(
        subtitle="Akışkanlar mekaniği hesapları",
        promo="Boru akışı, pompalar, açık kanal, sıkıştırılabilir akış ve daha fazlası: adım adım "
              "çözüm gösteren, internetsiz çalışan mühendislik hesap motoru.",
        keywords="akışkanlar,hidrolik,boru,pompa,Bernoulli,Reynolds,kanal,türbin,debi,basınç,Darcy,lüle",
        description="""HydroHub, akışkanlar mekaniği ve hidrolik hesaplarını telefonunuzda, internet bağlantısı olmadan yapan bir mühendislik hesap motorudur. İnşaat, makine ve çevre mühendisliği öğrencileri ve uygulamadaki mühendisler için hazırlandı.

ADIM ADIM ÇÖZÜM
Her hesapta genel formül, sayıların yerine konmuş hâli ve birimiyle sonuç tablo olarak gösterilir. Bilinmeyeni boş bırakın; motor denklemi ileri ya da ters yönde kendisi çözer.

KAPSANAN KONULAR
• Akışkan özellikleri, viskozite, yüzey gerilimi
• Hidrostatik, manometreler, batık yüzeylere etkiyen kuvvetler, kaldırma kuvveti
• Bernoulli ve enerji denklemi, momentum denklemi
• Boyut analizi ve benzerlik
• Borularda akış: Darcy–Weisbach, Colebrook, yerel kayıplar, boru ağları
• Dış akış: sürükleme ve kaldırma, sınır tabakası
• Sıkıştırılabilir akış: lüleler, normal ve eğik şok
• Açık kanal akışı: Manning, kritik akış, hidrolik sıçrama
• Pompalar ve türbinler: işletme noktası, NPSH, benzerlik yasaları

DOĞRULANMIŞ MOTORLAR
Motorlar, standart bir lisans akışkanlar mekaniği ders kitabının 1832 maddesiyle sınandı: 1207 sayısal soru kitabın cevabıyla ya da bağımsız el hesabıyla karşılaştırıldı, uyuşmayan sonuç yok. Doğrulama tablosu uygulamada görülebilir ve Excel olarak dışa aktarılabilir.

ÖZELLİKLER
• SI ve İngiliz birimleri; değerleri birimiyle yazabilirsiniz (ör. 5 cm, 0.2 ft3/s)
• Kendi denklemlerinizi ekleyebileceğiniz evrensel denklem çözücü
• Grafik ve hızlı sonuç görünümü
• 10 dil: Türkçe, İngilizce, Farsça, Arapça, Fransızca, Almanca, İspanyolca ve diğerleri
• Hesaplar tamamen cihazda yapılır: hesap açma yok, veri toplama yok, reklam yok""",
        whats_new="İlk sürüm.",
    ),
    "en": dict(
        subtitle="Fluid mechanics calculator",
        promo="Pipe flow, pumps, open channels, compressible flow and more: an offline engineering "
              "solver that shows every step of the solution.",
        keywords="fluid,hydraulics,pipe,pump,Bernoulli,Reynolds,channel,turbine,flow,pressure,Darcy,nozzle",
        description="""HydroHub is an engineering calculator for fluid mechanics and hydraulics that runs entirely on your device, with no internet connection. It is built for civil, mechanical and environmental engineering students and practising engineers.

STEP-BY-STEP SOLUTIONS
Every calculation shows the general formula, the numbers substituted into it and the result with units. Leave the unknown blank: the engine solves the equation forward or in reverse.

TOPICS
• Fluid properties, viscosity, surface tension
• Hydrostatics, manometers, forces on submerged surfaces, buoyancy
• Bernoulli and energy equations, momentum equation
• Dimensional analysis and similarity
• Pipe flow: Darcy–Weisbach, Colebrook, minor losses, pipe networks
• External flow: drag and lift, boundary layers
• Compressible flow: nozzles, normal and oblique shocks
• Open-channel flow: Manning, critical flow, hydraulic jump
• Pumps and turbines: operating point, NPSH, affinity laws

VERIFIED ENGINES
The engines were tested against 1832 items of a standard undergraduate fluid mechanics textbook: 1207 numerical problems were checked against the book's answer or an independent hand calculation, with no mismatches. The verification table is in the app and can be exported to Excel.

FEATURES
• SI and US customary units; type values with their units (e.g. 5 cm, 0.2 ft3/s)
• Universal equation solver where you can add your own equations
• Graph and quick-result views
• 10 languages: English, Turkish, Persian, Arabic, French, German, Spanish and more
• Everything runs on the device: no account, no data collection, no ads""",
        whats_new="First release.",
    ),
}
sys.path.insert(0, HERE)
from listing_i18n import EXTRA, FALLBACK_NAME, LOCALES  # noqa: E402
TEXT.update(EXTRA)

REVIEW_NOTES = (
    "HydroHub needs no account or sign-in. All calculations run on the device in a bundled Python "
    "engine (Pyodide/WebAssembly shipped inside the app); the app makes no network requests and "
    "collects no data. To test: on the first screen wait about 5 seconds until the green 'engine "
    "ready' badge appears, then tap 'Solve' (Çöz) - sample inputs are pre-filled and the step-by-step "
    "solution appears below. The menu button (top left) lists all chapters; 'Book problems' shows "
    "the verification table. The language button switches between 10 languages."
)

# ----------------------------------------------------------------------------- HTTP helpers
_tok = {"t": None, "exp": 0}


def private_key():
    """The key may be given as PEM text, '@file:<path>', '@env:<VAR>', with literal \\n, or base64."""
    import base64, textwrap
    k = os.environ["APP_STORE_CONNECT_PRIVATE_KEY"].strip()
    for _ in range(3):
        if k.startswith("@file:"):
            k = open(os.path.expanduser(k[6:])).read().strip()
        elif k.startswith("@env:"):
            k = os.environ[k[5:]].strip()
    k = k.replace("\\n", "\n").strip().strip('"').strip("'")
    if "BEGIN" not in k:
        try:
            dec = base64.b64decode(k, validate=True).decode()
            if "BEGIN" in dec:
                k = dec
        except Exception:
            pass
    if "BEGIN" not in k:
        body = "".join(k.split())
        k = "-----BEGIN PRIVATE KEY-----\n" + "\n".join(textwrap.wrap(body, 64)) + "\n-----END PRIVATE KEY-----"
    elif "\n" not in k.strip():  # single line PEM: re-wrap the body
        body = k.split("-----")[2].replace(" ", "")
        k = "-----BEGIN PRIVATE KEY-----\n" + "\n".join(textwrap.wrap(body, 64)) + "\n-----END PRIVATE KEY-----"
    return k


def token():
    if time.time() > _tok["exp"] - 60:
        now = int(time.time())
        _tok["t"] = jwt.encode(
            {"iss": os.environ["APP_STORE_CONNECT_ISSUER_ID"], "iat": now, "exp": now + 1100,
             "aud": "appstoreconnect-v1"},
            private_key(), algorithm="ES256",
            headers={"kid": os.environ["APP_STORE_CONNECT_KEY_IDENTIFIER"], "typ": "JWT"})
        _tok["exp"] = now + 1100
    return _tok["t"]


class ApiError(Exception):
    pass


def call(method, path, body=None, params=None, ok=(200, 201, 204)):
    url = path if path.startswith("http") else API + path
    r = requests.request(method, url, params=params, json=body, timeout=60,
                         headers={"Authorization": "Bearer " + token()})
    if r.status_code not in ok:
        try:
            errs = r.json().get("errors", [])
            msg = "; ".join(f"{e.get('code')}: {e.get('detail')}" for e in errs)
        except Exception:
            msg = r.text[:500]
        raise ApiError(f"{method} {path} -> {r.status_code} {msg}")
    return r.json() if r.content else {}


def get(path, **params):
    return call("GET", path, params=params or None)


def get_all(path, **params):
    params.setdefault("limit", 200)
    out, nxt = [], path
    while nxt:
        j = call("GET", nxt, params=params if nxt == path else None)
        out += j.get("data", [])
        nxt = j.get("links", {}).get("next")
    return out


RESULTS = []


def section(name):
    def deco(fn):
        def run(*a, **k):
            print(f"\n=== {name}")
            try:
                fn(*a, **k)
                RESULTS.append((name, "OK"))
            except Exception as e:  # keep going with the other sections
                traceback.print_exc() if not isinstance(e, ApiError) else print("  ERROR", e)
                RESULTS.append((name, f"FAILED: {e}"))
        return run
    return deco


def mask(s):
    if not s:
        return s
    s = str(s)
    return s[:2] + "…" + s[-2:] if len(s) > 5 else "…"


def lang_of(locale):
    p = locale.split("-")[0].lower()
    return p if p in TEXT else "en"


# ----------------------------------------------------------------------------- lookup
def find_apps():
    apps = get_all("/v1/apps")
    for a in apps:
        print("  app", a["id"], a["attributes"]["bundleId"], "|", a["attributes"]["name"])
    hh = next((a for a in apps if a["attributes"]["bundleId"] == BUNDLE), None)
    if not hh:
        sys.exit(f"No App Store Connect app with bundle id {BUNDLE}")
    src = next((a for a in apps if SOURCE_NAME.lower() in a["attributes"]["name"].lower()), None)
    src = src or next((a for a in apps if a["id"] != hh["id"]), None)
    print("  HydroHub:", hh["id"], "| source:", src and src["attributes"]["name"])
    return hh, src


def latest_version(app_id, editable=False):
    vs = get_all(f"/v1/apps/{app_id}/appStoreVersions", **{"filter[platform]": "IOS"})
    if editable:
        vs = [v for v in vs if v["attributes"]["appStoreState"] in (
            "PREPARE_FOR_SUBMISSION", "DEVELOPER_REJECTED", "REJECTED", "METADATA_REJECTED", "INVALID_BINARY")]
    vs.sort(key=lambda v: v["attributes"].get("createdDate") or "", reverse=True)
    return vs[0] if vs else None


def app_info(app_id, editable=False):
    infos = get_all(f"/v1/apps/{app_id}/appInfos")
    if editable:
        ed = [i for i in infos if (i["attributes"].get("appStoreState") or i["attributes"].get("state"))
              not in ("READY_FOR_SALE", "READY_FOR_DISTRIBUTION")]
        infos = ed or infos
    return infos[0] if infos else None


# ----------------------------------------------------------------------------- sections
@section("App Review contact + notes (no sign-in)")
def review_detail(src_ver, hh_ver):
    attrs = {}
    if src_ver:
        try:
            s = get(f"/v1/appStoreVersions/{src_ver['id']}/appStoreReviewDetail")["data"]["attributes"]
            for k in ("contactFirstName", "contactLastName", "contactPhone", "contactEmail"):
                if s.get(k):
                    attrs[k] = s[k]
            print("  copied from source:", {k: mask(v) for k, v in attrs.items()})
        except ApiError as e:
            print("  source has no review detail:", e)
    attrs.update(demoAccountRequired=False, demoAccountName=None, demoAccountPassword=None,
                 notes=REVIEW_NOTES)
    cur = call("GET", f"/v1/appStoreVersions/{hh_ver['id']}/appStoreReviewDetail", ok=(200, 404))
    if cur.get("data"):
        call("PATCH", f"/v1/appStoreReviewDetails/{cur['data']['id']}",
             {"data": {"type": "appStoreReviewDetails", "id": cur["data"]["id"], "attributes": attrs}})
    else:
        call("POST", "/v1/appStoreReviewDetails",
             {"data": {"type": "appStoreReviewDetails", "attributes": attrs,
                       "relationships": {"appStoreVersion": {"data": {"type": "appStoreVersions", "id": hh_ver["id"]}}}}})
    print("  sign-in required: no; notes written")


@section("Version: copyright")
def version_attrs(src_ver, hh_ver):
    cp = src_ver and src_ver["attributes"].get("copyright")
    cp = cp or f"{time.gmtime().tm_year} Zahiruddin Shakiri"
    call("PATCH", f"/v1/appStoreVersions/{hh_ver['id']}",
         {"data": {"type": "appStoreVersions", "id": hh_ver["id"], "attributes": {"copyright": cp}}})
    print("  copyright:", cp)


def src_version_urls(src_ver):
    urls = {}
    if not src_ver:
        return urls
    for loc in get_all(f"/v1/appStoreVersions/{src_ver['id']}/appStoreVersionLocalizations"):
        a = loc["attributes"]
        urls[lang_of(a["locale"])] = urls.get(lang_of(a["locale"])) or {
            "supportUrl": a.get("supportUrl"), "marketingUrl": a.get("marketingUrl")}
    return urls


@section("Version localizations: description, keywords, promo text, URLs")
def version_locs(src_ver, hh_ver, state):
    urls = src_version_urls(src_ver)
    any_url = next((u for u in urls.values() if u.get("supportUrl")), {})
    locs = get_all(f"/v1/appStoreVersions/{hh_ver['id']}/appStoreVersionLocalizations")
    have = {l["attributes"]["locale"]: l for l in locs}
    print("  existing locales:", list(have))
    for want in LOCALES:
        if not any(lang_of(k) == lang_of(want) for k in have):
            try:
                j = call("POST", "/v1/appStoreVersionLocalizations",
                         {"data": {"type": "appStoreVersionLocalizations", "attributes": {"locale": want},
                                   "relationships": {"appStoreVersion": {"data": {"type": "appStoreVersions", "id": hh_ver["id"]}}}}})
                have[want] = j["data"]
                print("  created locale", want)
            except ApiError as e:
                print("  could not add locale", want, "-", str(e)[:160])
    state["version_locs"] = have
    for locale, l in have.items():
        lg = lang_of(locale)
        t = TEXT[lg]
        u = urls.get(lg) or any_url
        attrs = {"description": t["description"], "keywords": t["keywords"], "promotionalText": t["promo"]}
        if u.get("supportUrl"):
            attrs["supportUrl"] = u["supportUrl"]
        if u.get("marketingUrl"):
            attrs["marketingUrl"] = u["marketingUrl"]
        call("PATCH", f"/v1/appStoreVersionLocalizations/{l['id']}",
             {"data": {"type": "appStoreVersionLocalizations", "id": l["id"], "attributes": attrs}})
        print(f"  {locale}: text written, supportUrl={'yes' if attrs.get('supportUrl') else 'MISSING'}")


@section("App info: subtitle, privacy policy URL, categories")
def app_info_sec(src, hh):
    si = app_info(src["id"]) if src else None
    hi = app_info(hh["id"], editable=True)
    pp = {}
    if si:
        for l in get_all(f"/v1/appInfos/{si['id']}/appInfoLocalizations"):
            a = l["attributes"]
            pp.setdefault(lang_of(a["locale"]), {k: a.get(k) for k in ("privacyPolicyUrl", "privacyChoicesUrl")})
    any_pp = next((p for p in pp.values() if p.get("privacyPolicyUrl")), {})
    locs = get_all(f"/v1/appInfos/{hi['id']}/appInfoLocalizations")
    have = {l["attributes"]["locale"]: l for l in locs}
    for want in LOCALES:
        if not any(lang_of(k) == lang_of(want) for k in have):
            for nm in ("HydroHub", FALLBACK_NAME[lang_of(want)]):
                try:
                    j = call("POST", "/v1/appInfoLocalizations",
                             {"data": {"type": "appInfoLocalizations", "attributes": {"locale": want, "name": nm},
                                       "relationships": {"appInfo": {"data": {"type": "appInfos", "id": hi["id"]}}}}})
                    have[want] = j["data"]
                    print(f"  created {want} name: {nm}")
                    break
                except ApiError as e:
                    print(f"  name '{nm}' not available in {want}:", str(e)[:120])
    for locale, l in have.items():
        lg = lang_of(locale)
        p = pp.get(lg) or any_pp
        attrs = {"subtitle": TEXT[lg]["subtitle"]}
        for k in ("privacyPolicyUrl", "privacyChoicesUrl"):
            if p.get(k):
                attrs[k] = p[k]
        call("PATCH", f"/v1/appInfoLocalizations/{l['id']}",
             {"data": {"type": "appInfoLocalizations", "id": l["id"], "attributes": attrs}})
        print(f"  {locale}: subtitle written, privacyPolicyUrl={'yes' if attrs.get('privacyPolicyUrl') else 'MISSING'}")
    call("PATCH", f"/v1/appInfos/{hi['id']}",
         {"data": {"type": "appInfos", "id": hi["id"], "relationships": {
             "primaryCategory": {"data": {"type": "appCategories", "id": "EDUCATION"}},
             "secondaryCategory": {"data": {"type": "appCategories", "id": "REFERENCE"}}}}})
    print("  categories: Education / Reference")


BOOL_RATING = {"gambling", "unrestrictedWebAccess", "lootBox", "messagingAndChat", "parentalControls",
               "ageAssurance", "userGeneratedContent", "advertising", "healthOrWellnessTopics",
               "gamblingAndContests", "seventeenPlus", "datingAndRelationships", "sharedLocation"}
SKIP_RATING = {"kidsAgeBand", "developerAgeRatingInfoUrl", "ageRatingOverride", "ageRatingOverrideV2",
               "koreaAgeRatingOverride", "gracRatingClassificationNumber"}


@section("Age rating (copied from source)")
def age_rating(src, hh):
    hi = app_info(hh["id"], editable=True)
    hd = get(f"/v1/appInfos/{hi['id']}/ageRatingDeclaration")["data"]
    sattrs = {}
    if src:
        try:
            si = app_info(src["id"])
            sattrs = get(f"/v1/appInfos/{si['id']}/ageRatingDeclaration")["data"]["attributes"]
        except ApiError as e:
            print("  source age rating not readable:", e)
    attrs = {}
    for k, v in hd["attributes"].items():
        if k in SKIP_RATING:
            continue
        sv = sattrs.get(k)
        if sv is not None:
            attrs[k] = sv
        elif v is None:
            attrs[k] = False if k in BOOL_RATING else "NONE"
    import re
    for _ in range(4):
        try:
            call("PATCH", f"/v1/ageRatingDeclarations/{hd['id']}",
                 {"data": {"type": "ageRatingDeclarations", "id": hd["id"], "attributes": attrs}})
            break
        except ApiError as e:
            fix = re.findall(r"attribute '(\w+)'\. Expected a (\w+)", str(e))
            if not fix:
                raise
            for k, typ in fix:
                attrs[k] = False if typ == "BOOLEAN" else "NONE"
            print("  retry with", fix)
    print("  answers:", ", ".join(f"{k}={v}" for k, v in sorted(attrs.items())))


@section("Content rights (copied from source)")
def content_rights(src, hh):
    v = src and src["attributes"].get("contentRightsDeclaration")
    v = v or "DOES_NOT_USE_THIRD_PARTY_CONTENT"
    call("PATCH", f"/v1/apps/{hh['id']}", {"data": {"type": "apps", "id": hh["id"],
                                                    "attributes": {"contentRightsDeclaration": v}}})
    print("  contentRightsDeclaration:", v)


def current_price(app_id):
    cur = call("GET", f"/v1/apps/{app_id}/appPriceSchedule", ok=(200, 404))
    if not cur.get("data"):
        return None
    mp = get(f"/v1/appPriceSchedules/{cur['data']['id']}/manualPrices", include="appPricePoint,territory")
    print("  (schedule has", len(mp.get("data", [])), "manual price(s))")
    pts = {i["id"]: i for i in mp.get("included", []) if i["type"] == "appPricePoints"}
    for p in mp.get("data", []):
        if p["attributes"].get("endDate") is None:
            pid = p["relationships"]["appPricePoint"]["data"]["id"]
            terr = (p["relationships"].get("territory") or {}).get("data") or {}
            if pid in pts:
                return pts[pid]["attributes"]["customerPrice"], terr.get("id")
    return None


@section("Price")
def price(src, hh):
    want = os.environ.get("PRICE_USD", "").strip()
    if want:
        now = current_price(hh["id"])
        print("  current price:", now, "| wanted USD", want)
        if now and float(now[0]) == float(want) and now[1] in (None, "USA"):
            print("  already", want, "USD")
            return
        set_price(hh, "USA", want)
        print("  price now:", current_price(hh["id"]))
        return
    cur = call("GET", f"/v1/apps/{hh['id']}/appPriceSchedule", ok=(200, 404))
    if cur.get("data"):
        try:
            mp = get(f"/v1/appPriceSchedules/{cur['data']['id']}/manualPrices", include="appPricePoint")
            if mp.get("data"):
                print("  HydroHub already has a price schedule; left unchanged")
                return
        except ApiError:
            pass
    base, src_price = "USA", "0.0"
    if src:
        try:
            ss = get(f"/v1/apps/{src['id']}/appPriceSchedule", include="baseTerritory")
            base = ss["data"]["relationships"]["baseTerritory"]["data"]["id"]
            mp = get(f"/v1/appPriceSchedules/{ss['data']['id']}/manualPrices",
                     include="appPricePoint,territory", **{"fields[appPricePoints]": "customerPrice,territory"})
            pts = {i["id"]: i for i in mp.get("included", []) if i["type"] == "appPricePoints"}
            for p in mp["data"]:
                if p["attributes"].get("endDate") is None:
                    pid = p["relationships"]["appPricePoint"]["data"]["id"]
                    if pid in pts:
                        src_price = pts[pid]["attributes"]["customerPrice"]
        except (ApiError, KeyError, TypeError) as e:
            print("  source price not readable, using free:", e)
    print("  source base territory", base, "price", src_price)
    set_price(hh, base, src_price)


def set_price(hh, base, src_price):
    points = get_all(f"/v1/apps/{hh['id']}/appPricePoints", **{"filter[territory]": base})
    pick = next((p for p in points if float(p["attributes"]["customerPrice"]) == float(src_price)), None)
    if not pick:
        raise ApiError(f"no price point {src_price} in {base}")
    call("POST", "/v1/appPriceSchedules", {
        "data": {"type": "appPriceSchedules", "relationships": {
            "app": {"data": {"type": "apps", "id": hh["id"]}},
            "baseTerritory": {"data": {"type": "territories", "id": base}},
            "manualPrices": {"data": [{"type": "appPrices", "id": "${p0}"}]}}},
        "included": [{"type": "appPrices", "id": "${p0}", "attributes": {"startDate": None},
                      "relationships": {"appPricePoint": {"data": {"type": "appPricePoints", "id": pick["id"]}}}}]})
    print("  price set:", src_price, base)


@section("Availability (source territories, without China mainland)")
def availability(src, hh):
    cur = call("GET", f"/v1/apps/{hh['id']}/appAvailabilityV2", ok=(200, 404))
    if cur.get("data"):
        print("  HydroHub already has availability; left unchanged")
        return
    terr, new_terr = None, True
    if src:
        try:
            sa = get(f"/v1/apps/{src['id']}/appAvailabilityV2")["data"]
            new_terr = sa["attributes"].get("availableInNewTerritories", True)
            ta = get_all(f"/v2/appAvailabilities/{sa['id']}/territoryAvailabilities", include="territory")
            terr = [t["relationships"]["territory"]["data"]["id"] for t in ta if t["attributes"].get("available")]
        except (ApiError, KeyError) as e:
            print("  source availability not readable, using all territories:", e)
    every = [t["id"] for t in get_all("/v1/territories")]
    on = set(terr or every) - SKIP_TERRITORIES
    inc = [{"type": "territoryAvailabilities", "id": f"${{t{i}}}", "attributes": {"available": t in on},
            "relationships": {"territory": {"data": {"type": "territories", "id": t}}}} for i, t in enumerate(every)]
    terr = sorted(on)
    call("POST", "/v2/appAvailabilities", {
        "data": {"type": "appAvailabilities", "attributes": {"availableInNewTerritories": bool(new_terr)},
                 "relationships": {"app": {"data": {"type": "apps", "id": hh["id"]}},
                                   "territoryAvailabilities": {"data": [{"type": i["type"], "id": i["id"]} for i in inc]}}},
        "included": inc})
    print(f"  available in {len(terr)} territories (China mainland excluded)")


DISPLAY = {"iphone": "APP_IPHONE_67", "ipad": "APP_IPAD_PRO_3GEN_129"}


@section("Screenshots")
def screenshots(state):
    for locale, l in state.get("version_locs", {}).items():
        lg = lang_of(locale)
        folder = os.path.join(SHOTS, "en-US" if lg == "en" else lg)
        if not os.path.isdir(folder):
            print(f"  {locale}: no screenshots folder, App Store falls back to the primary language")
            continue
        sets = {s["attributes"]["screenshotDisplayType"]: s
                for s in get_all(f"/v1/appStoreVersionLocalizations/{l['id']}/appScreenshotSets")}
        for dev, dtype in DISPLAY.items():
            files = sorted(f for f in os.listdir(os.path.join(folder, dev)) if f.endswith(".png"))
            s = sets.get(dtype)
            if s:
                for old in get_all(f"/v1/appScreenshotSets/{s['id']}/appScreenshots"):
                    call("DELETE", f"/v1/appScreenshots/{old['id']}")
            else:
                s = call("POST", "/v1/appScreenshotSets", {"data": {
                    "type": "appScreenshotSets", "attributes": {"screenshotDisplayType": dtype},
                    "relationships": {"appStoreVersionLocalization": {"data": {"type": "appStoreVersionLocalizations", "id": l["id"]}}}}})["data"]
            for f in files:
                path = os.path.join(folder, dev, f)
                data = open(path, "rb").read()
                r = call("POST", "/v1/appScreenshots", {"data": {
                    "type": "appScreenshots", "attributes": {"fileName": f, "fileSize": len(data)},
                    "relationships": {"appScreenshotSet": {"data": {"type": "appScreenshotSets", "id": s["id"]}}}}})["data"]
                for op in r["attributes"]["uploadOperations"]:
                    hdr = {h["name"]: h["value"] for h in op.get("requestHeaders", [])}
                    chunk = data[op["offset"]:op["offset"] + op["length"]]
                    up = requests.request(op["method"], op["url"], data=chunk, headers=hdr, timeout=120)
                    if up.status_code >= 300:
                        raise ApiError(f"upload {f}: {up.status_code}")
                call("PATCH", f"/v1/appScreenshots/{r['id']}", {"data": {
                    "type": "appScreenshots", "id": r["id"],
                    "attributes": {"uploaded": True, "sourceFileChecksum": hashlib.md5(data).hexdigest()}}})
            print(f"  {locale} {dev}: {len(files)} screenshots")


@section("TestFlight internal group")
def testflight_group(hh):
    groups = get_all(f"/v1/apps/{hh['id']}/betaGroups")
    g = next((x for x in groups if x["attributes"].get("isInternalGroup")), None)
    if not g:
        g = call("POST", "/v1/betaGroups", {"data": {
            "type": "betaGroups", "attributes": {"name": "HydroHub Ekip", "isInternalGroup": True,
                                                 "hasAccessToAllBuilds": True},
            "relationships": {"app": {"data": {"type": "apps", "id": hh["id"]}}}}})["data"]
        print("  created internal group 'HydroHub Ekip' (gets every build automatically)")
    else:
        print("  internal group exists:", g["attributes"]["name"])
    have = {t["attributes"].get("email", "").lower() for t in get_all(f"/v1/betaGroups/{g['id']}/betaTesters")}
    try:
        users = get_all("/v1/users")
    except ApiError as e:
        print("  cannot list team users with this API key:", e)
        return
    added = 0
    for u in users:
        a = u["attributes"]
        em = (a.get("username") or a.get("email") or "").lower()
        if not em or em in have:
            continue
        try:
            call("POST", "/v1/betaTesters", {"data": {
                "type": "betaTesters", "attributes": {"email": em, "firstName": a.get("firstName"),
                                                      "lastName": a.get("lastName")},
                "relationships": {"betaGroups": {"data": [{"type": "betaGroups", "id": g["id"]}]}}}})
            added += 1
        except ApiError as e:
            print("  could not add a team member:", str(e)[:200])
    print(f"  team members in group: {len(have) + added} (added {added})")


@section("Attach the latest processed build to version 1.0")
def attach_build(hh, hh_ver):
    builds = get_all("/v1/builds", **{"filter[app]": hh["id"], "sort": "-uploadedDate", "limit": 20})
    for b in builds:
        print("  build", b["attributes"]["version"], b["attributes"]["processingState"])
    ok = [b for b in builds if b["attributes"]["processingState"] == "VALID"]
    if not ok:
        print("  no processed build yet (Apple is still processing it); re-run later")
        return
    call("PATCH", f"/v1/appStoreVersions/{hh_ver['id']}/relationships/build",
         {"data": {"type": "builds", "id": ok[0]["id"]}})
    print("  attached build", ok[0]["attributes"]["version"])


@section("TestFlight check + fix")
def testflight_fix(hh, src):
    builds = get_all("/v1/builds", **{"filter[app]": hh["id"], "sort": "-uploadedDate", "limit": 10})
    valid = [b for b in builds if b["attributes"]["processingState"] == "VALID"]
    for b in builds:
        a = b["attributes"]
        st = call("GET", f"/v1/builds/{b['id']}/buildBetaDetail", ok=(200, 404)).get("data", {}).get("attributes", {})
        print("  build", a["version"], a["processingState"], "| expired", a.get("expired"),
              "| encryption", a.get("usesNonExemptEncryption"), "| internal", st.get("internalBuildState"))
    groups = get_all(f"/v1/apps/{hh['id']}/betaGroups")
    for g in groups:
        ga = g["attributes"]
        print("  group", ga["name"], "| internal", ga.get("isInternalGroup"), "| allBuilds", ga.get("hasAccessToAllBuilds"))
        gb = {b["id"] for b in get_all(f"/v1/betaGroups/{g['id']}/builds")}
        missing = [b for b in valid if b["id"] not in gb]
        if missing:
            call("POST", f"/v1/betaGroups/{g['id']}/relationships/builds",
                 {"data": [{"type": "builds", "id": b["id"]} for b in missing]})
            print("    added builds", [b["attributes"]["version"] for b in missing])
        testers = get_all(f"/v1/betaGroups/{g['id']}/betaTesters")
        # testers already testing STRUCTURA (the Apple ID used in the TestFlight app) also go into this group
        if src:
            have = {t["attributes"].get("email", "").lower() for t in testers}
            for t in get_all("/v1/betaTesters", **{"filter[apps]": src["id"]}):
                em = (t["attributes"].get("email") or "").lower()
                if em and em not in have:
                    try:
                        call("POST", f"/v1/betaGroups/{g['id']}/relationships/betaTesters",
                             {"data": [{"type": "betaTesters", "id": t["id"]}]})
                        print("    added STRUCTURA tester", mask(em))
                    except ApiError as e:
                        print("    could not add STRUCTURA tester", mask(em), str(e)[:160])
            testers = get_all(f"/v1/betaGroups/{g['id']}/betaTesters")
        for t in testers:
            ta = t["attributes"]
            print("    tester", mask(ta.get("email")), "| state", ta.get("state"), "| invite", ta.get("inviteType"))
            try:
                call("POST", "/v1/betaTesterInvitations", {"data": {"type": "betaTesterInvitations", "relationships": {
                    "app": {"data": {"type": "apps", "id": hh["id"]}},
                    "betaTester": {"data": {"type": "betaTesters", "id": t["id"]}}}}})
                print("      invitation e-mail sent again")
            except ApiError as e:
                print("      invitation:", str(e)[:160])


@section("Submit version 1.0 for App Review")
def submit_for_review(hh, hh_ver):
    subs = get_all(f"/v1/apps/{hh['id']}/reviewSubmissions", **{"filter[platform]": "IOS"})
    for x in subs:
        print("  existing submission", x["id"], x["attributes"].get("state"))
    if any(x["attributes"].get("state") in ("WAITING_FOR_REVIEW", "IN_REVIEW") for x in subs):
        print("  already waiting for / in review")
        return
    sub = next((x for x in subs if x["attributes"].get("state") == "READY_FOR_REVIEW"), None)
    if not sub:
        sub = call("POST", "/v1/reviewSubmissions", {"data": {
            "type": "reviewSubmissions", "attributes": {"platform": "IOS"},
            "relationships": {"app": {"data": {"type": "apps", "id": hh["id"]}}}}})["data"]
        print("  created submission", sub["id"])
    items = get_all(f"/v1/reviewSubmissions/{sub['id']}/items")
    if not items:
        call("POST", "/v1/reviewSubmissionItems", {"data": {
            "type": "reviewSubmissionItems",
            "relationships": {"reviewSubmission": {"data": {"type": "reviewSubmissions", "id": sub["id"]}},
                              "appStoreVersion": {"data": {"type": "appStoreVersions", "id": hh_ver["id"]}}}}})
        print("  added iOS version", hh_ver["attributes"]["versionString"])
    r = call("PATCH", f"/v1/reviewSubmissions/{sub['id']}", {"data": {
        "type": "reviewSubmissions", "id": sub["id"], "attributes": {"submitted": True}}})
    print("  SUBMITTED, state:", r["data"]["attributes"].get("state"))


def main():
    miss = [k for k in ("APP_STORE_CONNECT_ISSUER_ID", "APP_STORE_CONNECT_KEY_IDENTIFIER",
                        "APP_STORE_CONNECT_PRIVATE_KEY") if not os.environ.get(k)]
    if miss:
        sys.exit("Missing env: " + ", ".join(miss))
    for lg, t in TEXT.items():
        assert len(t["subtitle"]) <= 30 and len(t["keywords"]) <= 100 and len(t["promo"]) <= 170, lg
    raw = os.environ["APP_STORE_CONNECT_PRIVATE_KEY"]
    print("key shape: len", len(raw), "| BEGIN", "BEGIN" in raw, "| real newlines", "\n" in raw,
          "| escaped newlines", "\\n" in raw, "| prefix", raw[:6] if raw.startswith("@") else "-")
    only = set(filter(None, os.environ.get("ONLY", "").split(","))) - {"all"}
    hh, src = find_apps()
    hh_ver = latest_version(hh["id"], editable=True)
    if not hh_ver:
        sys.exit("HydroHub has no editable App Store version")
    src_ver = latest_version(src["id"]) if src else None
    print("  HydroHub version", hh_ver["attributes"]["versionString"], hh_ver["attributes"]["appStoreState"],
          "| source version", src_ver and src_ver["attributes"]["versionString"])
    state = {}
    steps = [("review", lambda: review_detail(src_ver, hh_ver)),
             ("version", lambda: version_attrs(src_ver, hh_ver)),
             ("info", lambda: app_info_sec(src, hh)),
             ("locs", lambda: version_locs(src_ver, hh_ver, state)),
             ("age", lambda: age_rating(src, hh)),
             ("rights", lambda: content_rights(src, hh)),
             ("price", lambda: price(src, hh)),
             ("avail", lambda: availability(src, hh)),
             ("shots", lambda: screenshots(state)),
             ("testflight", lambda: testflight_group(hh)),
             ("build", lambda: attach_build(hh, hh_ver)),
             ("submit", lambda: submit_for_review(hh, hh_ver)),
             ("tfcheck", lambda: testflight_fix(hh, src))]
    for key, fn in steps:
        if key in ("submit", "tfcheck") and key not in only:
            continue
        if not only or key in only or (key == "locs" and "shots" in only):
            fn()
    print("\n=== SUMMARY")
    for n, r in RESULTS:
        print(f"RESULT {r[:6]:6} | {n}" + ("" if r == "OK" else " | " + r[8:300]))


if __name__ == "__main__":
    main()
