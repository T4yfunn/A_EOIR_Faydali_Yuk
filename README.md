# Mini İHA için Termal Kamera Tasarımı

Bu projede, gece keşfi yapan küçük bir İHA'nın taşıyacağı termal kamerayı tasarladım. Önce kameradan ne beklendiğini yazdım, sonra lensi ve sistemi buna göre kurup sonucun tutup tutmadığını kontrol ettim.

Tek kişilik bir öğrenci projesi. Sonuçlar hesap ve simülasyona dayanıyor, üretilmiş bir kamera yok.

## Kamera ne kadar uzağı görüyor?

| Görev | İstenen | Hesaplanan |
|---|---|---|
| Aracı fark etme | 3 km | 5,37 km |
| Araç olduğunu tanıma | 1 km | 1,34 km |
| Aracın modelini ayırt etme | 0,5 km | 0,67 km |
| İnsanı fark etme | 1 km | 1,75 km |

Menziller %50 başarı olasılığı için. Kamera bunları -20 °C ile +50 °C arasında, odak ayarı yapmadan sağlıyor.

![Menzil arttıkça başarı olasılığı](05_dogrulama/sonuclar/03_Olasilik_Menzil.png)

## Neler yaptım?

- **Gereksinimler (Excel):** Görevden 12 gereksinim çıkardım. Hangisini hangi fonksiyonun karşıladığını tabloda takip ettim.
- **Sistem mimarisi (Capella):** Kameranın fonksiyonlarını ve İHA, yer istasyonu ve hedefle bağlantısını modelledim.
- **Menzil modeli (Python):** Lens, dedektör, titreşim ve havanın etkisini birleştirip menzili hesapladım.
- **Lens (Zemax):** 42 mm, F/1.0, üç lensli bir kızılötesi tasarım. Üç farklı malzeme kullandım, böylece sıcaklık değişince netlik bozulmuyor.
- **Üretim hataları (Zemax):** 200 rastgele üretim denedim, hepsi hedeflenen görüntü kalitesinin üzerinde kaldı.

## Klasörler

- `01_gereksinimler`: görev tanımı ve gereksinimler
- `02_model`: Capella modeli
- `03_menzil_modeli`: Python kodu
- `04_optik_tasarim`: Zemax dosyaları
- `05_dogrulama`: sonuçlar ve grafikler
- `06_rapor`: diyagramlar ve ekran görüntüleri

Kodu çalıştırmak için:

```
pip install numpy matplotlib
python 03_menzil_modeli/menzil_modeli.py
```

## Eksikler

- Havanın etkisi tek bir sabit değerle hesaplandı.
- Kütle, güç ve gecikme sınırlarını yazdım ama henüz kontrol etmedim.
- Hiçbir sonuç gerçek bir testle doğrulanmadı.
