# Tasarım ve hipotezler — COM koşularından ÖNCE yazıldı (2026-12-01 ~11:15)

Önceki COM koşusu: yalnızca iki nominal "smoke" (bare 8 in: COM 9.507 / thru 9.578; TF 2 in: 2.489 / 3.154;
makale 2 ile tutarlı). Hiçbir tolerans örneği koşulmadı.

## Model
- Kesit: 3 diferansiyel çift, kesit_nu (düzgün olmayan ızgara, sınırlar ızgara çizgisinde, sürekli parametre).
  V1: makale 2'nin doğrulanmış düzgün çözücüsüyle Zdiff %0.1–0.25, kC−kL %1–2, Rgeom %3 (eski Wheeler
  2.5 µm adım; yeni 0.5 µm daha doğru). V1b: w ve u taramaları pürüzsüz. V2: Ishigami ile Sobol/PCE kodu doğru.
- Nominal: makale 2 "nom" yığını (a = 1.05, dolgu reçine 2.78, r = 7.5 µm), w = 115 µm ortalama,
  t = 16 µm, u = 5 µm, pitch sabit (s = 177.5, d = 345 µm nominal), h_core 100, h_pp 117.5 µm, Rq 0.12 µm.

## Girdiler (x ∈ [−1, 1]; x = ±1 tolerans sınırı) — kaynak: notlar/ajan_B_tolerans.md
| # | girdi | yarı genişlik | not |
|---|---|---|---|
| 1 | dw: aşındırma sapması (ortalama genişlik) | ±12.7 µm | standart fab ±0.5 mil; pitch sabit → s, d aynı miktar daralır |
| 2 | u: yan başına alt kesme | 5 ± 4 µm | Polar AP148: 0–10 µm |
| 3 | t: bakır kalınlığı | 16 ± 3.5 µm | IPC-4562 ince yönlü; min 11.4 µm |
| 4 | h_core | 100 ± 10 µm | IPC-4101 Class C ~±%10 (sayı hafızadan, M) |
| 5 | h_pp bağımsız pres sapması | ±%5 | |
| 6 | RC: prepreg reçine içeriği sapması | ±3 puan | → h_pp ×(1+0.033·ΔRC), Dk_pp −0.016·ΔRC, Df_pp ×(1+0.015·ΔRC) (gizli değişken: korelasyon fiziksel) |
| 7 | Dk_core lot | ±%2.5 | Megtron 7 ölçüm σ ≈ %0.5; veri sayfası tipik |
| 8 | Dk_pp lot | ±%2.5 | bağımsız |
| 9 | Df lot (tüm malzemeler ortak çarpan) | ±%15 | yayımlanmış lot dağılımı yok (varsayım) |
| 10 | Rq | 0.12 µm ±%30 | HVLP Huray faktörü ±%9 ölçüm; geniş tutuldu |
Yasalar: ana "normal3" (σ = yarı genişlik/3, ±3σ kesik), ikincil "uniform".

## Kümeler (her biri 144 LHS örneği, tohum sabit) + ek koşular
- B4: çıplak iz 4 in (802.3dj KR yapılandırması, paket A, case 1, MLSE; Include PCB = 0)
- B12: çıplak iz 12 in
- T2: Akinwale CR kanalı + alıcı tarafına 2 in iz (makale 2'deki gömme)
Her örnek: COM_thru (yalnız kurban) ve COM_xt (komşu FEXT ± TF saldırganları). Ucuz skalerler: Zdiff, eeff,
kC−kL, IL@26.56 ve 53.125 GHz.
Ek: her kümede nominal ×1, nominal yakını ×2 (x ± 1e-3; COM sayısal titreşimi), en kötü köşe ×1, en iyi köşe ×1
(köşe yönü PCE doğrusal terimlerinin işaretinden; köşe koşuları PCE'den SONRA).

## Analiz planı
- PCE derece seçimi LOO ile {1, 2, 3+ridge}; Sobol S1/ST Saltelli+Jansen (yedek analitik PCE) ve bootstrap GA.
- Gruplar: "kayıp" {Df, Rq}; "geometri+Dk" {dw, u, t, h_core, h_pp, RC, Dk_core, Dk_pp}.

## Hipotezler
- H1 (uzunluk dönüşü): B12'de kayıp grubunun ST'si ≥ 0.5 (COM_xt varyansı, normal3); B4'te geometri+Dk grubunun ST'si ≥ 0.5.
- H2 (toplamsallık): ΣS1 ≥ 0.9 (COM_xt) her kümede.
- H3: dw, COM_xt için ST sıralamasında ilk 2'de — B4 ve T2'de.
- H4 (köşe abartısı): en kötü köşe COM'u, normal3 COM dağılımının %0.1 kantilinin en az 0.5 dB altında — her kümede
  (gerçek COM koşusuyla doğrulanır).
- H5 (fab ölçümleri yeter mi): COM_xt'nin (Zdiff, IL@26.56 GHz) üzerine ikinci derece regresyonu, LOO R² ≥ 0.9 — her kümede.
- H6 (yöntem): IL@53 GHz için PCE-Sobol ile gerçek modelde doğrudan Saltelli (n ≥ 512) farkı her indekste ≤ 0.03.
Başarısız hipotezler olduğu gibi raporlanacak.

## Sapma kaydı (12:30, analizden önce)
Kaynak doğrulaması reçine içeriğinin Df etkisinin işaretini ters buldu (Isola Tachyon 100G 1078 prepreg:
67.5 → 78 % RC'de Df 0.0018 → 0.0014, yaklaşık −2.4 %/puan; 1067: −4 %/puan). Model +1.5 %/puan yerine
−2.5 %/puan oldu. O ana kadarki 76 COM koşusu (hiçbiri analiz edilmeden; yalnızca 16–19 örnekle boru hattı testi)
sonuclar/eski_df_isareti/ altına taşındı, kampanya aynı LHS ile baştan başladı. Hipotezler H1–H6 değişmedi.
Ayrıca Sobol birinci derece tahmincisi merkezlendi (ortalama ≫ sd iken merkezsiz Saltelli S1 çöküyordu);
H6 doğrudan Saltelli koşusu kampanya sonunda merkezli tahminci ve yeni Df işaretiyle yinelenecek.

## Ara analiz (14:47, n = 44/49/49; yalnız karar için, hipotez değerlendirmesi DEĞİL)
PCE LOO derece 1 seçti (66 terimli 2. derece n < 73'te yasak). COM_xt sd (normal3) B4 0.041, B12 0.12, T2 0.031 dB.
Q2: B4 0.66, B12 0.72, T2 0.86. Nominal yakını titreşim: B4 0.003, B12 0.019, T2 0 dB → B4/B12 artığı (LOO 0.05/0.11 dB)
titreşimden büyük; doğrusal olmayan/etkileşim terimi olabilir. Karar: N = 144'e tam devam (2. derece ancak n ≥ 73'te
denenebilir). H6 doğrudan Saltelli (n = 512, merkezli, yeni Df işareti) 14:47'de 2 işçiyle paralel başlatıldı.

## H6 sonucu (16:30)
Doğrudan Saltelli (n = 512, 6144 tam model) ile PCE (B4, n = 118, p = 2, Q2 = 0.9994) arasındaki en büyük fark 0.100
(Rq S1: 0.839 vs 0.740) → H6 yazıldığı haliyle BAŞARISIZ. Ayrıştırma (sonradan, keşif): aynı A/B tasarımında yedek model
ile tam modelin doğrudan tahminleri en çok 0.0067 farklı (tasarımda RMSE 0.004 dB); fark n = 512 tahmincisinin örnekleme
hatası (Rq S1 95 % GA [0.725, 0.949]). PCE değerleri 20 indeksin 18'inde doğrudan GA içinde.

## Son sonuçlar (17:10, n = 144 × 3, 200 bootstrap)
PCE: B4 derece 1 (Q2 0.78), B12 derece 2 (Q2 0.98), T2 derece 2 (Q2 0.92). COM sd (normal3): 0.042 / 0.118 / 0.028 dB.
- H1 BAŞARISIZ: B12 kayıp S_T 0.56 [0.52, 0.58] ✓; B4 geometri S_T 0.45 [0.38, 0.53] ✗.
- H2 GEÇTİ: ΣS1 0.99 / 0.96 / 0.95 (B4 doğrusal → orada kendiliğinden 1).
- H3 BAŞARISIZ: Δw S_T sırası B4'te 10., T2'de 2. (0.27 [0.21, 0.31]).
- H4 BAŞARISIZ: q0.1 % − gerçek en kötü köşe = 0.36 / 1.10 / 0.26 dB (yalnız B12 ≥ 0.5). Köşeler ortalamanın 11–13 sd altında; yalnız Δw köşeleri COM'u ≤ 0.04 dB oynatır.
- H5 BAŞARISIZ: LOO R² 0.79 / 0.38 / 0.85.
- H6 BAŞARISIZ (yazıldığı gibi): en büyük fark 0.098; aynı tasarımda ayrıştırma 0.005 → fark doğrudan tahmincinin örnekleme hatası (h6_ayrim.py).
Keşif (sonradan, makalede böyle etiketli): Manukovsky'nin %9'u Huray faktörünün sapması (Rq değil); Groiss modelinde 53 GHz'te (K−1) sapmasını %9'a
eşitleyen aralık Rq ±12.6 %. Bununla kayıp grubu 0.21–0.25, Rq S_T 0.15–0.17 → Rq baskınlığı varsayıma bağlı (aralik.py). B4'te yedek model
varyansın yalnız ~%54'ünü açıklar (kalan eşitleyici basamakları).
SONUÇ: 6 hipotezden 5'i başarısız (yalnız H2 geçti). COM–uzunluk tepe ~8 in; B4'te kayıp COM'u artırır; CTLE-sınır açıklaması reddedildi.
