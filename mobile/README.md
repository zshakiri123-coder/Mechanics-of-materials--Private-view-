# HydroHub — iOS uygulaması (Capacitor + Codemagic)

`mobile/` klasörü, `app/` içindeki HydroHub sayfasını ve Python motorlarını (Pyodide) **tamamen çevrimdışı** çalışan
yerel bir iOS uygulamasına paketler. Derleme ve App Store'a yükleme Codemagic'te yapılır (`/codemagic.yaml`).

## Uygulamaya ne giriyor
| Dosya | İçerik |
|---|---|
| `www/index.html` | HydroHub arayüzü (10 dil, SI/US birimler). Web fontları çıkarılır: uygulama hiçbir dış sunucuya bağlanmaz. |
| `www/hydrohub.zip.wasm` | Python motorları (`hydrohub/`) |
| `www/py/` | Pyodide 0.27.7 + numpy, scipy, sympy |
| `www/results.json` | 1832 maddelik doğrulama verisi — **App Store sürümü: kitabın soru metinleri çıkarılmıştır** (telif) |
| `www/results.xlsx.wasm` | `dist/HydroHub_Dogrulama_store.xlsx` (soru metni sütunu yok) |

Kaydet/Excel düğmeleri uygulamada iOS paylaşım menüsünü açar (`@capacitor/filesystem` + `@capacitor/share`).

## Yerelde
```bash
cd mobile
npm ci
npm run build        # www/ oluşturur (Pyodide: $PYODIDE_DIR, ../app/py veya CDN / GitHub arşivi)
npx cap sync ios     # www/ → ios/App/App/public
```
Mac'te: `npx cap open ios` → Xcode'da çalıştır.

## Codemagic kurulumu (bir kez)
1. **Apple Developer Program** üyeliği (yıllık).
2. **App Store Connect** → *Apps → +* → paket kimliği `com.zahiruddinshakiri.hydrohub` (değiştirirsen
   `capacitor.config.json`, `ios/App/App.xcodeproj` ve `codemagic.yaml` içinde de değiştir).
3. **App Store Connect → Users and Access → Integrations → App Store Connect API** → *App Manager* yetkili anahtar
   oluştur; Issuer ID, Key ID ve `.p8` dosyasını al.
4. **Codemagic** → *Team settings → Integrations → Developer Portal → Manage keys* → anahtar adı `codemagic.yaml` içinde **Codemagicsamsung2026** (ekibin mevcut anahtarı).
5. **Codemagic** → *Team settings → codemagic.yaml settings → Code signing identities*:
   *iOS certificates* → **Generate certificate** (Apple Distribution); *iOS provisioning profiles* → **Fetch profiles**
   → `com.zahiruddinshakiri.hydrohub` için App Store profili.
6. **Codemagic** → *Add application* → bu GitHub deposu → *codemagic.yaml* seç.
7. *Start new build* → dal `claude/hydraulic-engineering-solvers-ids7hx` (veya main) → iş akışı **ios-appstore**.

Derleme başarılı olunca `.ipa` otomatik olarak TestFlight'a yüklenir. Mağazaya göndermek için App Store Connect'te
ekran görüntüleri, açıklama, gizlilik bilgisi ("veri toplanmıyor") ve yaş derecelendirmesini doldurup
`codemagic.yaml` içinde `submit_to_app_store: true` yap ya da App Store Connect'ten elle gönder.

## App Store notları
* Uygulama veri toplamaz, ağ bağlantısı kullanmaz → gizlilik etiketi: **Data Not Collected**.
* `ITSAppUsesNonExemptEncryption = false` (yalnızca standart sistem şifrelemesi) → her yüklemede ihracat sorusu çıkmaz.
* Kitap: Çengel & Cimbala telifli bir eserdir. Mağaza sürümünde soru metinleri yoktur; yalnızca problem numarası,
  konu, motor sonucu ve karşılaştırma vardır. Uygulama adında/açıklamasında kitabın veya yayınevinin markasını
  ürün adı gibi kullanma; "Çengel & Cimbala problemleriyle doğrulanmıştır" gibi bir atıf yeterlidir.
