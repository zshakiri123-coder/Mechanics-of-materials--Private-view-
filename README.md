# Fluid Mechanics & Hydraulic Engineering AI Hub — v0.1.0

Akışkanlar mekaniği ve hidrolik için **az motor – çok veri girişi** felsefesiyle yazılmış,
deterministik (MANUAL) hesap çekirdeği, kitap doğrulama külliyatı, bağımsız mühendislik
testleri, yerel web arayüzü ve PDF raporu.

## Hızlı başlangıç

```bash
pip install -r requirements.txt
python -m pytest                      # 231 hızlı test (kitap vakaları + bağımsız doğrulama)
python -m pytest -m slow              # CFD lid-driven cavity vs Ghia (1982)
python -m hydrohub.bookcases.runner   # kitap külliyatı raporu (199 vaka)
python tools/coverage_matrix.py       # docs/COVERAGE_MATRIX.md'yi yeniden üretir
python -m hydrohub.server             # http://localhost:8765  (web arayüzü)
```

## Mimari: neden 12+1 motor, 13×13 değil?

Kullanıcı tercihi: *"az motor, çok farklı biçimdeki soruları çözebilen; mümkünse birçok
bölümü tek motorla"*. Bu yüzden:

1. **UEE — Evrensel Denklem Motoru** (`engines/equation_engine.py`): EES benzeri. Herhangi bir
   denklem kümesi + herhangi bir bilinen alt küme (birimli metin: `"0.2 ft3/s"`, `"30 deg"`)
   → kalan bütün bilinmeyenler. Yapısal ayrıştırma, sembolik ters çözüm, *tearing* + Brent,
   Newton çoklu başlangıç; aşırı belirli sistemlerde tutarlılık kontrolü raporlanır. Aynı
   şablon ileri ve ters problemleri çözer (ör. boru Tip 1/2/3: Ör. 8-3, 8-4, 8-5). 60+ hazır
   şablon (`engines/relations.py`) sadece yazım kolaylığıdır; kullanıcı kendi denklemlerini
   ekleyebilir. **Bölüm 2, 3, 5, 6, 8, 10–14'ün büyük kısmını bu tek motor çözer.**
2. Yapı/geometri/alan gerektiren yerlerde **özel motorlar**:

| Motor | Kapsam |
|---|---|
| HSE `hydrostatics` | her çokgen düzlem yüzey (eğimli, tabakalı sıvı, yüzey basıncı, menteşe momenti), eğrisel yüzey, manometre zinciri, değişken yoğunluk, yüzme stabilitesi |
| PNE `pipe_network` | tek/seri/paralel/dallı/çevrimli şebeke, pompa (eğri/tablo/güç/sabit yük), vana — Newton/GGA, kütle-enerji kapanış raporu |
| CVE `cv_momentum` | 3-B çok portlu kontrol hacmi, doğrusal + açısal momentum, hareketli KH |
| OCE `open_channel` | dikdörtgen/trapez/üçgen/daire/parabol/doğal-bileşik kesit; normal & kritik derinlik, özgül enerji, sıçrama (her kesit, momentum fonksiyonu), GVF (RK45 + doğrudan adım çapraz kontrol), kapak (serbest/batık), savaklar, eşik, en iyi kesit |
| TME `turbomachinery` | eğri uydurma, sistem eğrisi, çalışma noktası, seri/paralel, benzerlik yasaları, özgül hız, Euler denklemi & hız üçgenleri, kanat açıları, türbin ölçekleme (Moody) |
| CFE `compressible` | izantropik (tüm tersler), normal/eğik şok, Prandtl–Meyer, Rayleigh, Fanno, yakınsak & yakınsak-ıraksak lüle (şok konumu) |
| FFE `flow_field` | sembolik hız alanı: ivme, çevrinti, şekil değiştirme, ψ, φ, eksik bileşen, Navier–Stokes basınç alanı, potansiyel akım süperpozisyonu |
| DAE `dimensional` | Buckingham Pi (her değişken kümesi), model–prototip benzerliği |
| EFE `external_flow` | düz levha, sınır tabakası, C_D(Re), çökelme hızı, kaldırma/sürükleme |
| WHE `transients` | su darbesi — karakteristikler yöntemi (MOC), denge bacası |
| HYE `hydrology` | rasyonel, SCS-CN, birim hidrograf, Muskingum, seviye-havuz ötelemesi, Gumbel |
| CFDE `cfd` | FV kanal akışı + ağ bağımsızlığı (p≈2), kapak sürümlü boşluk (Ghia doğrulaması), GCI |

Ortak SSOT: `core/units.py` (SI/US birim ve boyut kontrolü), `core/props.py` (su/hava/gaz/
pürüzlülük/Manning/K tabloları), `core/report.py` (Genel formül → sayısal yerine koyma → sonuç).

## Doğrulama (Verification Gate)

* **Kitap külliyatı** (`hydrohub/bookcases/`): Çengel & Cimbala'dan 199 vaka — 110 çözümlü
  örnek + 83 cevaplı problem → **193 PASS, 0 FAIL, 6 RFI**. Girdiler kitaptaki gibi
  (birimleriyle) yazıldı, beklenen değerler PDF metninden alındı.
* **Bağımsız testler** (`tests/test_verification.py`): Darcy/Fanning ayrımı, laminer/türbülans
  geçişi, Colebrook yakınsaması, boru tipi 1/2/3 tutarlılığı, çevrimli şebeke kütle/enerji
  kapanışı, pompa çalışma noktası, kritik derinlikte Fr=1 (5 kesit), sıçrama momentum + 2. yasa,
  GVF RK↔doğrudan adım, MOC'ta Joukowsky ve 2L/a periyodu, Muskingum ve seviye-havuz kütle
  dengesi, Pi gruplarının boyutsuzluğu, potansiyel akımın kapalı formla karşılaştırması,
  CFD 2. mertebe yakınsama ve Ghia (1982) karşılaştırması.
* Ayrıntı: [`docs/COVERAGE_MATRIX.md`](docs/COVERAGE_MATRIX.md), [`docs/ENGINES_AND_LIMITS.md`](docs/ENGINES_AND_LIMITS.md).

### Kitapta bulunan hata / tutarsızlıklar
* **Ör. 6-8**: kitap L = 2.40 m yazıyor; kendi formülü L = √(2·141.4/118) = **1.55 m** (karekök unutulmuş).
* **Ör. 5-7**: metin sifon çapını 4 mm veriyor, çözüm 5 mm'ye karşılık gelen debiyi (0.0753 L/s) kullanıyor.
* Grafik/tablo okumaya dayalı cevaplar (Moody, Şek. 13-38, Tablo A-13/A-16) toleransla ve notla işaretlendi.

## Web arayüzü
`python -m hydrohub.server` → modül ağacı (SVG ikonlar), dinamik veri giriş paneli (seçilen
şablon/motora göre değişir), Detailed Book / Quick / Graphic görünümleri, canlı çizimler
(kanal kesiti, kapak basınç prizması, sıçrama, GVF profili, su darbesi H(t)), 10 dil arayüz
etiketi (AR/FA sağdan sola), açık/koyu tema, yazdırma CSS'i ve sunucu tarafı PDF.

## Bilinen eksikler (dürüst durum)
Bkz. `docs/ENGINES_AND_LIMITS.md` §Known gaps. Özetle: ikinci kitap PDF'i verilmedi (RFI);
AUTO/HYBRID (AI) modları yalnızca yer tutucu; adım metinleri ve PDF etiketleri EN/TR;
cevaplı problemlerin %33'ü teste bağlandı (kalanlar aynı motorlarla eklenebilir); yerel
yönetmelik tasarım kriterleri gömülü değildir.
