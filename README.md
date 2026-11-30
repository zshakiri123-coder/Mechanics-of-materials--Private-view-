# Fluid Mechanics & Hydraulic Engineering AI Hub — v0.1.0

Akışkanlar mekaniği ve hidrolik için **az motor – çok veri girişi** felsefesiyle yazılmış,
deterministik (MANUAL) hesap çekirdeği, kitap doğrulama külliyatı, bağımsız mühendislik
testleri, yerel web arayüzü ve PDF raporu.

## Hızlı başlangıç

```bash
pip install -r requirements.txt
python -m pytest                      # 1025 test (kitap vakaları + bağımsız doğrulama)
python -m pytest -m slow              # CFD lid-driven cavity vs Ghia (1982)
python -m hydrohub.bookcases.runner   # kitap külliyatı raporu (tüm bölümler; '12' gibi bölüm no verilebilir)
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

* **Kitap külliyatı** (`hydrohub/bookcases/`): Çengel & Cimbala'nın 15 bölümündeki **1832 madde**
  (167 çözümlü örnek + 1665 problem) tek tek kataloglandı ve çözüldü:

  | Durum | Örnek | Problem | Toplam |
  |---|---|---|---|
  | PASS (motor = kitap / bağımsız referans) | 156 | 1036 | **1192** |
  | FAIL | 0 | 0 | **0** |
  | KİTAP FARKI (motor doğru, kitap tutarsız — açıklamalı) | 0 | 15 | **15** |
  | KAVRAMSAL (açıkla/çiz/türet, sayısal sonuç yok) | 11 | 481 | 492 |
  | TASARIM / yazılım alıştırması (açık uçlu; Bölüm 15 FlowLab vb.) | 0 | 112 | 112 |
  | SORU DEĞİL (PDF'ten soru numarası gibi yakalanmış metin/tablo no.) | 0 | 16 | 16 |
  | VERİ EKSİK (gerekçeli, aşağıda) | 0 | 5 | **5** |

  Sayısal olan her soru motorda çözüldü (1207): **438'i kitabın basılı sayısıyla**, 769'u kitapta sayı
  olmadığı için **bağımsız el hesabıyla** (ayrı kod yolu) karşılaştırıldı. Cevap anahtarlı 244 maddenin
  238'i çözüldü; kalan 6'sının "cevabı" iki sütunlu PDF'te komşu soruya aittir (ör. 14-21 ↔ 14-24) veya
  sayısal değildir. Şekil/tablo verileri sayfalar görüntüye çevrilerek okundu; Şek. 11-34/43/45/53 eğrileri
  piksel izleme ile sayısallaştırıldı (`engines/external_flow.FIGS`) — kitabın kendi okumalarını
  (Ör. 11-5: α ≈ 10°, C_D ≈ 0.03) aynen verir.
  Açık kalan 5 madde: 3-134 (yağ derinliği verilmemiş), 9-70/9-71/10-19 (fotoğraftan göz kararı hız
  tahmini; 9-70'te şekil etiketleri metinle çelişiyor), 11-47E ("light oil" özellikleri PDF'te yok).
  Bütün karşılaştırmalar `app/results.json` ve Excel dosyasında (Özet / Tüm Sorular / Motorlar).
* **Bağımsız testler** (`tests/test_verification.py`): Darcy/Fanning ayrımı, laminer/türbülans
  geçişi, Colebrook yakınsaması, boru tipi 1/2/3 tutarlılığı, çevrimli şebeke kütle/enerji
  kapanışı, pompa çalışma noktası, kritik derinlikte Fr=1 (5 kesit), sıçrama momentum + 2. yasa,
  GVF RK↔doğrudan adım, MOC'ta Joukowsky ve 2L/a periyodu, Muskingum ve seviye-havuz kütle
  dengesi, Pi gruplarının boyutsuzluğu, potansiyel akımın kapalı formla karşılaştırması,
  CFD 2. mertebe yakınsama ve Ghia (1982) karşılaştırması.
* Ayrıntı: [`docs/COVERAGE_MATRIX.md`](docs/COVERAGE_MATRIX.md), [`docs/ENGINES_AND_LIMITS.md`](docs/ENGINES_AND_LIMITS.md).

### Kitapta bulunan hata / tutarsızlıklar (15, hepsi açıklamalı)
* **3-48, 3-128, 3-148, 5-98, 8-37, 8-45, 10-75, 11-41, 12-60E, 12-126E**: motor sonucu fizik olarak tutarlı,
  basılı değer tutarsız (ör. 12-126E: helyum için k = 1.4 kullanılmış → 291 ft; doğrusu 241 ft).
* **3-68E**: şekildeki 5 ft kolla W = 49 400 lbm; basılı 30 900 lbm tam olarak 8 ft kola karşılık gelir.
* **10-87**: x = 25 cm'de δ* = 0.15 cm → görünür kalınlık 1.05 cm; basılı 3.75 cm hiçbir okumaya uymaz.
* **11-104**: aynı tekerlek gücüyle 115.5 km/h; basılı 133 km/h negatif yuvarlanma direnci gerektirir.
* **11-91, 11-97**: grafik okuması — sayısallaştırılmış eğri kitabın kullandığı değerden %5–16 farklı.
* **Ör. 6-8** (L = √(2·141.4/118) = 1.55 m, kitapta 2.40 m) ve **Ör. 5-7** (4 mm / 5 mm) notlarla işaretli.

## Web arayüzü
`python -m hydrohub.server` → modül ağacı (SVG ikonlar), dinamik veri giriş paneli (seçilen
şablon/motora göre değişir), Detailed Book / Quick / Graphic görünümleri, canlı çizimler
(kanal kesiti, kapak basınç prizması, sıçrama, GVF profili, su darbesi H(t)), 10 dil arayüz
etiketi (AR/FA sağdan sola), açık/koyu tema, yazdırma CSS'i ve sunucu tarafı PDF.

## Bilinen eksikler (dürüst durum)
Bkz. `docs/ENGINES_AND_LIMITS.md` §Known gaps. Özetle: ikinci kitap PDF'i verilmedi (RFI);
AUTO/HYBRID (AI) modları yalnızca yer tutucu; adım başlıkları, şablon adları ve sembol anlamları 10 dilde (i18n.json), kitap problem adları/notları Claude ile otomatik çevrilir;
RFI maddeleri (şekil/tablo verisi PDF metninde yok) kullanıcı veriyi girerse aynı motorlarla
çözülür; Bölüm 15 FlowLab şablonları yazılıma bağlıdır; yerel yönetmelik tasarım kriterleri
gömülü değildir.
