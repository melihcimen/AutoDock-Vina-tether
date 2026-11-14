# Testler nasıl koşturulur

Tek komut:

```bash
bash test/run_tests.sh            # birim testler + motorlar arası flag paritesi (saniyeler)
bash test/run_tests.sh --engines  # yukarıdakiler + derlenmiş ikiliyle determinizm/regresyon
```

Çıkış kodu `0` ise **regresyon yok**. Aşağıda listelenen "açık bulgu"lar `OPEN`
olarak basılır ve suite'i düşürmez — bunlar denetimin bilerek düzeltmediği,
kayda geçirilmiş kusurlardır.

> **Terim notu.** *Birim test (unit test)* = tek bir fonksiyonu, docking
> çalıştırmadan, bilinen girdi/çıktıyla sınayan küçük program. *Regresyon testi* =
> "eskiden doğru olan şey hâlâ doğru mu" kontrolü. *Determinizm* = aynı girdi ve
> aynı `--seed` ile aynı çıktının üretilmesi.

---

## Katman 1 — Birim testler (her zaman koşar, derleme gerektirmez)

`src/lib/*_test.cpp` altındaki yedi program. Her biri kendi `main()`'ini taşır ve
gerçek kütüphane kaynaklarına karşı derlenir.

| Test | Ne yakalar |
|---|---|
| `tether_test` | Pozisyon tether enerjisi ve gradyanı: analitik gradyan vs sonlu fark |
| `dihedral_tether_test` | Dihedral tether gradyanı + `±pi` dikişi (sarma) |
| `tether_boundary_test` | **Denetimle eklendi.** Sınır/bozuk girdiler (aşağıya bakın) |
| `kabsch_test` | Bilinen dönme+ötelemenin geri kurtarılması; **yansıma tuzağı** |
| `mol2_test` | mol2 oku→yaz turu: koordinat ve bağ korunumu |
| `subgraph_match_test` | Scaffold eşleştirme + simetrik eşleşmeler arasından en düşük RMSD'li seçim |
| `smarts_test` | SMARTS ön-yüzünün aynı eşleşme grafiğini üretmesi |

**Neden bu katman eklendi:** Bu altı test dosyası (yeni eklenen hariç) depoda
vardı ama **hiçbir şey onları derlemiyordu**. `build/makefile_common` içindeki
`LIBOBJ` listesinde yok (her biri kendi `main()`'ini taşıdığı için olamaz da) ve
onları derleyen bir hedef de yoktu. Yani ölü kaynak hâlindeydiler. Hepsi
geçiyor — ama kimse koşturmuyordu.

### `tether_boundary_test` içindeki açık bulgular

İki durum kasıtlı olarak `OPEN` basar. Bunlar kusuru **sabitler**, düzeltmez:

| Etiket | Durum | Denetim bulgusu |
|---|---|---|
| **B4** | Negatif `--tether_tol` + atom tam referansın üstünde → **NaN gradyan** | C-3 |
| **B7** | İki referans atomu tek hareketli atoma çözülebilir → iki ceza toplanır | C-2 |

Bu iki satır `PASS` olmaya başlarsa bulgu düzeltilmiş demektir; o zaman bu tabloyu
ve `docs/CODE_AUDIT.md`'yi güncelleyin.

---

## Katman 2 — Motorlar arası flag paritesi (her zaman koşar)

`test/flag_parity.sh`: projenin eklediği 31 CLI flag'inin ve beş sayısal
varsayılanın üç motorda (CPU, CUDA, OpenCL) karşılaştırılması.

**Neden test:** Aynı tether özelliği üç ayrı depoda üç kez yazılmış. Bir motorda
olup diğerinde olmayan ya da farklı varsayılan taşıyan bir flag, ölçümün kayda
geçenden **başka bir koşulda** çalışmış olması demektir. Bu, projenin geçmişinde
en pahalıya çıkan hata türü.

Tasarım gereği motora özgü olanlar `CPU-only by design` / `GPU-only by design`
diye işaretlenir ve hata saymaz; liste script'in başındadır. Beklenmeyen her
sapma `UNEXPECTED` basar ve suite'i düşürür.

GPU depoları şu değişkenlerle bulunur (yoksa `SKIP`, sessizce atlanmaz):

```bash
CUDA_REPO=/yol/Vina-CUDA_v1.1 OPENCL_REPO=/yol/AutoDock-Vina-GPU-2.1 bash test/run_tests.sh
```

---

## Katman 3 — Motor seviyesi kontroller (`--engines`)

`test/engine_checks.sh`. Derlenmiş ikili gerektirir; girdisi eksikse **gerekçesini
yazarak** `SKIP` eder, asla boş geçmez.

| Kod | Ne yapar |
|---|---|
| **D1** | Aynı ikili, aynı `--seed 42`, aynı girdi → birbirinin aynısı çıktı |
| **D2** | Farklı seed'ler (42 vs 7) → **farklı** çıktı. D1'in boş bir doğru olmadığını kanıtlar |
| **R1** | Tether flag'i verilmediğinde çıktı, el değmemiş upstream v1.2.5 ikilisiyle **bayt bayt aynı** |

R1 için el değmemiş bir upstream ikilisi gerekir:

```bash
STOCK_VINA=/home/melih/OldAuto/AutoDock-Vina/build/linux/release/vina \
  bash test/run_tests.sh --engines
```

Bu yol varsayılandır; ikili yoksa R1 gerekçeli `SKIP` eder.

---

## Henüz otomatikleşmemiş kontroller

Denetim bunları gerekli gördü ama veri ya da donanım gerektirdikleri için
script'lenmedi. `docs/CODE_AUDIT.md` her birine bir bulgu numarası veriyor:

| Kontrol | Neden eklenemedi | Bulgu |
|---|---|---|
| Altın dosya (golden file): `--cluster_ligands` ve `--prepare_batch` çıktısının üç motorda bayt bayk aynı olması | CUDA/OpenCL ikilileri bu makinede derlenmiş hâlde değil; GPU gerekir | O-5 |
| Kanonik kutunun (`definitions/tight_boxes.txt`) kuraldan yeniden üretilmesi | Üreten script yok; PLB verisinin Meeko ile yeniden hazırlanması gerekir | C-5 |
| Kutu kapsama (containment) geçidi | Hiçbir script'te yok; kutu kurulumunun kendisi test edilmiyor | C-4 |
| GPU çekirdeğinde tether gradyanının sonlu farkla doğrulanması | GPU üstünde çalışan bir test koşucusu yok | O-6 |
