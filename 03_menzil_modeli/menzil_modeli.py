# -*- coding: utf-8 -*-
"""
EOIR Faydali Yuk - Menzil Performans Modeli 
====================================================
Amac: SYS-010 ... SYS-013 (tespit / tanima / teshis menzili) gereksinimlerinin
karsilanip karsilanmadigini hesapla ve SYS-050 (stabilizasyon) icin sayisal
bir turetilmis gereksinim cikar.


  1) Sistem MTF'i = Optik (kirinim + aberasyon) x Dedektor x Titresim
  2) MRTD(f)   = sistemin her uzaysal frekansta gorebildigi en kucuk sicaklik farki
  3) Hedefin goruntudeki sicaklik farki atmosferde azalir: dT(R) = dT0 * exp(-sigma*R)
  4) dT(R) = MRTD(f) denkleminin cozumu -> o menzilde cozulebilen en yuksek frekans
  5) Hedef uzerindeki cevrim sayisi N = f * (kritik boyut / R)
  6) Johnson kriteri + TTPF egrisi -> tespit/tanima/teshis olasiligi


"""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")          # pencere acmadan dosyaya cizer
import matplotlib.pyplot as plt


def tr(x):
    """Turkce Excel icin: ondalik ayirici virgul (yoksa Excel '20.51'i tarih sanar)."""
    if isinstance(x, (float, np.floating)):
        return f"{x:.3f}".rstrip("0").rstrip(".").replace(".", ",") if x != int(x) else str(int(x))
    return str(x)

# ---------------------------------------------------------------------------
# 1. GIRDILER  (her sayinin kaynagi yaninda yazili)
# ---------------------------------------------------------------------------
DEDEKTOR = {
    "nx": 640, "ny": 512,      # piksel sayisi (yaygin sogutmasiz LWIR format)
    "piksel_um": 12.0,         # piksel araligi [um]
    "netd_K": 0.050,           # NETD @ F/1.0 [K] - sogutmasiz VOx icin tipik 50 mK
}
OPTIK = {
    "f_mm": 42.0,              # aday odak uzakligi [mm] (2. bolumde tarama yapilacak)
    "F_sayisi": 1.0,           # F/1.0 - sogutmasiz dedektor icin standart
    "lambda_um": 10.0,         # LWIR bandin merkez dalga boyu (8-12 um)
    "aberasyon_sigma_px": 0.30 # Optik aberasyonun esdeger bulaniklik sigmasi [piksel]
                               # GECICI DEGER: 5. gun Zemax MTF'i ile degistirilecek
}
TITRESIM_urad = 30.0
# Gun 5: Zemax'tan gelen gercek optik MTF (kirinim + aberasyon birlikte).
# Dosya varsa, gecici 'aberasyon_sigma_px' yerine bu kullanilir.
ZEMAX_MTF_DOSYASI = "zemax_mtf.csv"
ZEMAX_AKTIF_SUTUN = "mtf_20C"      # hangi sicaklik sutunu kullaniliyor (analizde degistirilir)
_ZEMAX = None                       # dosya okununca doldurulur           # Gorus hatti titresimi, RMS [urad] (SYS-050 icin taranacak)

ATMOSFER = {
    "sigma_per_km": 0.20,      # LWIR sonum katsayisi [1/km]. Orta enlem, ~10 km gorus,
                               # nemli kosul icin muhafazakar deger (MODTRAN sonucu degil,
                               # literaturdeki tipik aralik 0.1-0.4 /km)
}
GOZLEMCI = {                   # MRTD'deki goz/ekran katsayilari (FLIR92 tipi basit model)
    "snr_esik": 2.5,           # gozun algilama icin gereken SNR esigi
    "goz_entegrasyon_s": 0.1,  # gozun entegrasyon suresi [s]
    "kare_hizi_Hz": 30.0,      # video kare hizi [Hz]
}
HEDEFLER = {                   # kritik boyut [m] ve sicaklik farki [K] - ConOps'tan
    "Arac":  {"boyut_m": 2.3,  "dT_K": 2.0},
    "Insan": {"boyut_m": 0.75, "dT_K": 2.0},
}
# Johnson N50 degerleri (cevrim / kritik boyut) - %50 olasilik icin
N50 = {"Tespit": 0.75, "Tanima": 3.0, "Teshis": 6.0}

# Gereksinimler (Gereksinimler_v0.2.xlsx'ten): (hedef, gorev) -> en az menzil [km]
GEREKSINIMLER = {
    ("Arac", "Tespit"):  ("SYS-010", 3.0),
    ("Arac", "Tanima"):  ("SYS-011", 1.0),
    ("Arac", "Teshis"):  ("SYS-012", 0.5),
    ("Insan", "Tespit"): ("SYS-013", 1.0),
}

# ---------------------------------------------------------------------------
# 2. FIZIK FONKSIYONLARI
#    Tum uzaysal frekanslar NESNE UZAYINDA, birim: cevrim/mrad
# ---------------------------------------------------------------------------
def ifov_mrad(f_mm, piksel_um):
    """Bir pikselin gordugu aci [mrad] = piksel / odak uzakligi."""
    return piksel_um * 1e-3 / f_mm * 1e3


def mtf_kirinim(xi, f_mm, F, lam_um):
    """Dairesel acikligin kirinim MTF'i. Kesim frekansi xi_c = D / lambda."""
    D_m = f_mm / F * 1e-3
    xi_c = D_m / (lam_um * 1e-6) / 1e3            # cevrim/mrad
    v = np.clip(xi / xi_c, 0, 1)
    return (2 / np.pi) * (np.arccos(v) - v * np.sqrt(1 - v ** 2))


def mtf_gauss(xi, sigma_mrad):
    """Gauss bulaniklik MTF'i (aberasyon veya titresim icin)."""
    return np.exp(-2 * (np.pi * sigma_mrad * xi) ** 2)


def mtf_dedektor(xi, ifov):
    """Kare piksel: |sinc|. np.sinc(x) = sin(pi x)/(pi x)."""
    return np.abs(np.sinc(xi * ifov))


def zemax_oku(yol):
    """Zemax MTF tablosunu oku: frekans [cizgi/mm, goruntu uzayi] ; sicaklik sutunlari."""
    satirlar = [l.strip() for l in open(yol, encoding="utf-8-sig") if l.strip()]
    ayrac = ";" if ";" in satirlar[0] else ("\t" if "\t" in satirlar[0] else ",")
    basliklar = [b.strip() for b in satirlar[0].split(ayrac)]
    if ayrac == ",":                     # Ingilizce Excel: ondalik nokta
        veri = np.array([[float(x) for x in l.split(ayrac)] for l in satirlar[1:]])
    else:                                # Turkce Excel: ondalik virgul olabilir
        veri = np.array([[float(x.replace(",", ".")) for x in l.split(ayrac)] for l in satirlar[1:]])
    return {b: veri[:, i] for i, b in enumerate(basliklar)}


def mtf_optik_zemax(xi, f_mm):
    """
    Nesne uzayi frekansini [cevrim/mrad] goruntu uzayina [cizgi/mm] cevir ve
    Zemax tablosundan ara degerle (interpolasyon) MTF al.
    Donusum: nu [cizgi/mm] = xi [cevrim/mrad] * 1000 / f [mm]
    """
    nu = np.asarray(xi) * 1000.0 / f_mm
    tablo_nu = _ZEMAX["frekans_cizgi_mm"]
    tablo_m = _ZEMAX[ZEMAX_AKTIF_SUTUN]
    # tablonun disina (Nyquist ustu) cikilirsa son degeri kullanma, 0'a dogru dogrusal in
    m = np.interp(nu, tablo_nu, tablo_m, right=np.nan)
    disari = np.isnan(m)
    if np.any(disari):
        nu_son, m_son = tablo_nu[-1], tablo_m[-1]
        m = np.where(disari, np.maximum(m_son * (1 - (nu - nu_son) / nu_son), 0), m)
    return m


def mtf_sistem(xi, f_mm, titresim_urad, opt=OPTIK, det=DEDEKTOR, parcalar=False):
    ifov = ifov_mrad(f_mm, det["piksel_um"])
    if _ZEMAX is not None:
        m_k = mtf_optik_zemax(xi, f_mm)                 # Zemax: kirinim+aberasyon birlikte
        m_a = np.ones_like(np.asarray(xi, float))
    else:
        m_k = mtf_kirinim(xi, f_mm, opt["F_sayisi"], opt["lambda_um"])
        m_a = mtf_gauss(xi, opt["aberasyon_sigma_px"] * ifov)
    m_d = mtf_dedektor(xi, ifov)
    m_t = mtf_gauss(xi, titresim_urad * 1e-3)       # urad -> mrad
    toplam = m_k * m_a * m_d * m_t
    if parcalar:
        if _ZEMAX is not None:
            return toplam, {"Optik (Zemax, " + ZEMAX_AKTIF_SUTUN + ")": m_k, "Dedektor": m_d, "Titresim": m_t}
        return toplam, {"Kirinim": m_k, "Aberasyon": m_a, "Dedektor": m_d, "Titresim": m_t}
    return toplam


def mrtd(xi, f_mm, titresim_urad, det=DEDEKTOR, goz=GOZLEMCI):
    """
    Basitlestirilmis MRTD [K] (Lloyd / FLIR92 tipi):
        MRTD(xi) = A * NETD * (xi / xi_N) / MTF_sis(xi)
        A = pi^2 * SNR_esik / (4*sqrt(14)) / sqrt(t_goz * kare_hizi)
    - xi/xi_N: frekans arttikca hedef cubuklari kuculur, daha az piksel = daha fazla gurultu
    - 1/MTF:  sistem kontrasti dusurdukce daha buyuk sicaklik farki gerekir
    - sqrt(t*F): goz birden fazla kareyi birlestirip gurultuyu azaltir
    """
    ifov = ifov_mrad(f_mm, det["piksel_um"])
    xi_N = 1 / (2 * ifov)
    A = (np.pi ** 2 * goz["snr_esik"] / (4 * np.sqrt(14))
         / np.sqrt(goz["goz_entegrasyon_s"] * goz["kare_hizi_Hz"]))
    m = np.maximum(mtf_sistem(xi, f_mm, titresim_urad), 1e-6)
    return A * det["netd_K"] * (xi / xi_N) / m


def atmosfer_gecirgenlik(R_km):
    """Beer-Lambert: tau = exp(-sigma * R). sigma her cagrida ATMOSFER'den okunur."""
    return np.exp(-ATMOSFER["sigma_per_km"] * R_km)


def cozulen_frekans(R_km, dT0, f_mm, titresim_urad):
    """
    dT0*tau(R) = MRTD(xi) denklemini ikiye bolme (bisection) ile coz.
    MRTD frekansla artar; sonuc Nyquist frekansinda kesilir (ornekleme siniri).
    """
    dT_gorunen = dT0 * atmosfer_gecirgenlik(R_km)
    xi_N = 1 / (2 * ifov_mrad(f_mm, DEDEKTOR["piksel_um"]))
    if mrtd(xi_N, f_mm, titresim_urad) <= dT_gorunen:
        return xi_N                                  # sinirlayan: ornekleme
    lo, hi = 1e-4, xi_N
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if mrtd(mid, f_mm, titresim_urad) > dT_gorunen:
            hi = mid
        else:
            lo = mid
    return lo                                        # sinirlayan: sicaklik kontrasti


def olasilik(N, n50):
    """TTPF (Target Transfer Probability Function), Johnson/FLIR92."""
    r = N / n50
    E = 2.7 + 0.7 * r
    return r ** E / (1 + r ** E)


def menzil_hesapla(hedef, gorev, f_mm, titresim_urad, P_hedef=0.5):
    """P = P_hedef olan menzili [km] ikiye bolme ile bul."""
    h = HEDEFLER[hedef]
    def P_of_R(R):
        xi = cozulen_frekans(R, h["dT_K"], f_mm, titresim_urad)
        N = xi * (h["boyut_m"] / (R * 1e3)) * 1e3    # cevrim/mrad * mrad
        return olasilik(N, N50[gorev])
    lo, hi = 0.01, 30.0
    if P_of_R(hi) >= P_hedef:
        return hi
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if P_of_R(mid) >= P_hedef:
            lo = mid
        else:
            hi = mid
    return lo


def marjlar(hedef, gorev, R_km, f_mm, titresim_urad):
    """
    Gereksinim menzilinde iki ayri kontrol (iki bagimsiz darbogaz):
      xi_gerekli = N50 * R / h   -> hedef uzerinde N50 cevrim icin gereken frekans
      Geometrik marj  G = xi_N / xi_gerekli          (piksel sayisi yetiyor mu?)
      Sicaklik marji  T = dT_gorunen / MRTD(xi_gerekli) (kontrast yetiyor mu?)
    Ikisi de >= 1 olmali. Kucuk olan, sistemi sinirlayan etkendir.
    """
    h = HEDEFLER[hedef]
    xi_g = N50[gorev] * R_km / h["boyut_m"]          # cevrim/mrad  (h/R [mrad] = h_m/R_km)
    xi_N = 1 / (2 * ifov_mrad(f_mm, DEDEKTOR["piksel_um"]))
    G = xi_N / xi_g
    dT = h["dT_K"] * atmosfer_gecirgenlik(R_km)
    T = dT / mrtd(min(xi_g, xi_N), f_mm, titresim_urad)
    return G, T


# ---------------------------------------------------------------------------
# 3. ANALIZLER
# ---------------------------------------------------------------------------
def analiz_temel(cikti):
    f, j = OPTIK["f_mm"], TITRESIM_urad
    ifov = ifov_mrad(f, DEDEKTOR["piksel_um"])
    hfov = np.degrees(2 * np.arctan(DEDEKTOR["nx"] * DEDEKTOR["piksel_um"] * 1e-3 / 2 / f))
    print("=" * 66)
    print(f"TEMEL TASARIM: f = {f} mm, F/{OPTIK['F_sayisi']}, titresim = {j} urad RMS")
    print(f"  IFOV = {ifov:.3f} mrad | Yatay GA = {hfov:.1f} derece | "
          f"Aciklik D = {f / OPTIK['F_sayisi']:.0f} mm")
    print("-" * 66)
    print(f"{'ID':<9}{'Hedef':<7}{'Gorev':<8}{'Istenen':>8}{'Hesap':>9}{'Geo.marj':>9}{'Sic.marj':>9}  Sonuc")
    satirlar = []
    for (hedef, gorev), (rid, R_ist) in GEREKSINIMLER.items():
        R = menzil_hesapla(hedef, gorev, f, j)
        G, T = marjlar(hedef, gorev, R_ist, f, j)
        sonuc = "KARSILIYOR" if (G >= 1 and T >= 1) else "KARSILAMIYOR"
        sinir = "piksel" if G < T else "sicaklik"
        print(f"{rid:<9}{hedef:<7}{gorev:<8}{R_ist:>6.2f}km{R:>7.2f}km{G:>9.2f}{T:>9.2f}  {sonuc} (darbogaz: {sinir})")
        satirlar.append((rid, hedef, gorev, R_ist, round(R, 3), round(G, 2), round(T, 2), sinir, sonuc))
    with open(os.path.join(cikti, "menzil_sonuclari.csv"), "w", encoding="utf-8-sig") as fh:
        fh.write("ID;Hedef;Gorev;Istenen_km;Hesaplanan_km;Geometrik_marj;Sicaklik_marji;Darbogaz;Sonuc\n")
        for s in satirlar:
            fh.write(";".join(tr(x) for x in s) + "\n")


def grafik_mtf(cikti):
    f, j = OPTIK["f_mm"], TITRESIM_urad
    xi_N = 1 / (2 * ifov_mrad(f, DEDEKTOR["piksel_um"]))
    xi = np.linspace(1e-3, 1.2 * xi_N, 400)
    toplam, p = mtf_sistem(xi, f, j, parcalar=True)
    plt.figure(figsize=(8, 5))
    for ad, m in p.items():
        plt.plot(xi, m, "--", label=ad)
    plt.plot(xi, toplam, "k", lw=2.5, label="Sistem (carpim)")
    plt.axvline(xi_N, color="r", ls=":", label=f"Nyquist = {xi_N:.2f} cvr/mrad")
    plt.xlabel("Uzaysal frekans (nesne uzayi) [cevrim/mrad]")
    plt.ylabel("MTF")
    plt.title(f"MTF zinciri - f={f} mm, F/{OPTIK['F_sayisi']}, titresim={j} urad")
    plt.ylim(0, 1.05); plt.grid(alpha=.3); plt.legend()
    plt.tight_layout(); plt.savefig(os.path.join(cikti, "01_MTF_zinciri.png"), dpi=150)
    plt.close()


def grafik_mrtd(cikti):
    f, j = OPTIK["f_mm"], TITRESIM_urad
    xi_N = 1 / (2 * ifov_mrad(f, DEDEKTOR["piksel_um"]))
    xi = np.linspace(0.02, xi_N, 300)
    plt.figure(figsize=(8, 5))
    plt.semilogy(xi, mrtd(xi, f, j), "k", lw=2.5, label="MRTD (sistem)")
    for R, c in [(0.5, "C2"), (1.0, "C1"), (3.0, "C3")]:
        plt.axhline(2.0 * atmosfer_gecirgenlik(R), color=c, ls="--",
                    label=f"Hedef dT, R = {R} km")
    plt.xlabel("Uzaysal frekans [cevrim/mrad]"); plt.ylabel("Sicaklik farki [K]")
    plt.title("MRTD ve atmosfer sonrasi hedef sicaklik farki\n(kesisim = cozulebilen en yuksek frekans)")
    plt.grid(alpha=.3, which="both"); plt.legend()
    plt.tight_layout(); plt.savefig(os.path.join(cikti, "02_MRTD.png"), dpi=150)
    plt.close()


def grafik_olasilik(cikti):
    f, j = OPTIK["f_mm"], TITRESIM_urad
    R = np.linspace(0.1, 6, 200)
    plt.figure(figsize=(8, 5))
    for gorev, c in [("Tespit", "C0"), ("Tanima", "C1"), ("Teshis", "C2")]:
        P = []
        for r in R:
            xi = cozulen_frekans(r, 2.0, f, j)
            N = xi * (2.3 / (r * 1e3)) * 1e3
            P.append(olasilik(N, N50[gorev]))
        plt.plot(R, P, color=c, lw=2, label=f"Arac - {gorev}")
    for (hedef, gorev), (rid, R_ist) in GEREKSINIMLER.items():
        if hedef == "Arac":
            plt.plot(R_ist, 0.5, "kx", ms=10, mew=2)
            dy = {"SYS-010": 8, "SYS-011": 8, "SYS-012": -18}[rid]
            plt.annotate(rid, (R_ist, 0.5), textcoords="offset points", xytext=(5, dy))
    plt.axhline(0.5, color="gray", ls=":")
    plt.xlabel("Menzil [km]"); plt.ylabel("Olasilik")
    plt.title("Arac hedefi: gorev olasiligi - menzil (X = gereksinim noktasi)")
    plt.grid(alpha=.3); plt.legend()
    plt.tight_layout(); plt.savefig(os.path.join(cikti, "03_Olasilik_Menzil.png"), dpi=150)
    plt.close()


def analiz_odak_taramasi(cikti):
    """Trade study: odak uzakligi secimi. Uzun f = uzun menzil ama dar gorus alani."""
    fler = np.arange(20, 71, 2.0)
    sonuc = {k: [] for k in GEREKSINIMLER}
    for f in fler:
        for k in GEREKSINIMLER:
            sonuc[k].append(menzil_hesapla(k[0], k[1], f, TITRESIM_urad))
    # her f icin en kotu gereksinim payi
    min_pay = np.min([np.array(sonuc[k]) / GEREKSINIMLER[k][1] for k in GEREKSINIMLER], axis=0)
    f_min = fler[np.argmax(min_pay >= 1.0)] if np.any(min_pay >= 1.0) else None
    hfov = np.degrees(2 * np.arctan(DEDEKTOR["nx"] * DEDEKTOR["piksel_um"] * 1e-3 / 2 / fler))

    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    for k, c in zip(GEREKSINIMLER, ["C0", "C1", "C2", "C3"]):
        ax[0].plot(fler, np.array(sonuc[k]) / GEREKSINIMLER[k][1], color=c, lw=2,
                   label=f"{GEREKSINIMLER[k][0]} {k[0]} {k[1]}")
    ax[0].axhline(1.0, color="k", ls="--", label="Gereksinim siniri")
    if f_min:
        ax[0].axvline(f_min, color="gray", ls=":", label=f"En kucuk uygun f = {f_min:.0f} mm")
    ax[0].set_xlabel("Odak uzakligi f [mm]"); ax[0].set_ylabel("Hesaplanan / istenen menzil")
    ax[0].set_title("Odak uzakligina gore gereksinim karsilama orani")
    ax[0].grid(alpha=.3); ax[0].legend(fontsize=8)
    ax[1].plot(fler, hfov, "k", lw=2)
    ax[1].plot(fler, fler / OPTIK["F_sayisi"], "C3", lw=2, label="Aciklik D [mm]")
    ax[1].axhline(110 - 2 * 15, color="C3", ls=":", label="D icin pratik ust sinir (~80 mm, SYS-031)")
    ax[1].set_xlabel("Odak uzakligi f [mm]"); ax[1].set_ylabel("Yatay gorus alani [derece] / D [mm]")
    ax[1].set_title("Bedel: gorus alani daralir, lens buyur")
    ax[1].grid(alpha=.3); ax[1].legend(["Yatay gorus alani [derece]", "Aciklik D [mm]",
                                        "D icin pratik ust sinir (~80 mm, SYS-031)"], fontsize=8)
    plt.tight_layout(); plt.savefig(os.path.join(cikti, "04_Odak_Taramasi.png"), dpi=150)
    plt.close()
    print("-" * 66)
    print("ODAK UZAKLIGI TARAMASI (trade study)")
    print(f"  Butun gereksinimleri karsilayan en kucuk f = {f_min} mm")
    sinirlayan = min(GEREKSINIMLER, key=lambda k: np.interp(OPTIK['f_mm'], fler, np.array(sonuc[k]) / GEREKSINIMLER[k][1]))
    print(f"  Secilen f = {OPTIK['f_mm']} mm icin en zor gereksinim: "
          f"{GEREKSINIMLER[sinirlayan][0]} ({sinirlayan[0]} {sinirlayan[1]})")


def analiz_titresim(cikti):
    """
    SYS-050 icin turetilmis gereksinim.
    Titresim piksel sayisini degistirmez (geometrik marj sabit) ama MTF'i dusurur,
    MRTD'yi yukseltir ve sicaklik marjini eritir. Sinir: en kotu sicaklik marji = 1.
    """
    f = OPTIK["f_mm"]
    jler = np.arange(0, 401, 2.0)
    T_min = np.array([min(marjlar(k[0], k[1], GEREKSINIMLER[k][1], f, j)[1] for k in GEREKSINIMLER)
                      for j in jler])
    j_max = jler[T_min >= 1.0].max() if np.any(T_min >= 1.0) else None
    ifov_urad = ifov_mrad(f, DEDEKTOR["piksel_um"]) * 1e3
    j_tahsis = np.floor(j_max / 2 / 5) * 5 if j_max else None   # %100 pay birakan tahsis
    plt.figure(figsize=(8, 5))
    plt.plot(jler, T_min, "k", lw=2.5, label="En kotu sicaklik marji (4 gereksinim)")
    plt.axhline(1.0, color="r", ls="--", label="Marj = 1 (fiziksel sinir)")
    if j_max is not None:
        plt.axvline(j_max, color="C3", ls=":", label=f"Fiziksel sinir = {j_max:.0f} urad")
        plt.axvline(j_tahsis, color="C0", ls="-", label=f"Tahsis (SYS-050) = {j_tahsis:.0f} urad")
    plt.axvline(ifov_urad, color="gray", ls="-.", label=f"1 piksel IFOV = {ifov_urad:.0f} urad")
    plt.yscale("log")
    plt.xlabel("Gorus hatti titresimi, RMS [urad]")
    plt.ylabel("Sicaklik marji (dT_gorunen / MRTD)")
    plt.title(f"SYS-050 turetimi: titresim butcesi (f = {f} mm)")
    plt.grid(alpha=.3, which="both"); plt.legend(fontsize=8)
    plt.tight_layout(); plt.savefig(os.path.join(cikti, "05_Titresim_Butcesi.png"), dpi=150)
    plt.close()
    print("-" * 66)
    print("SYS-050 TURETILMIS GEREKSINIM")
    if j_max is not None:
        print(f"  Fiziksel sinir: titresim {j_max:.0f} urad RMS'i asarsa en zor gereksinim kaybedilir")
        print(f"  ({j_max / ifov_urad:.2f} piksel).")
        print(f"  Muhendislik tahsisi (fiziksel sinirin yarisi, hava/hedef belirsizligi icin pay):")
        print(f"  'SYS-050: Gorus hatti titresimi, ucus kosullarinda {j_tahsis:.0f} urad RMS'i asmayacaktir.'")
    else:
        print("  Titresim sifir olsa bile gereksinimler karsilanmiyor -> once f'yi artir.")


def analiz_duyarlilik(cikti):
    """
    Hangi varsayim sonucu en cok degistiriyor? Her parametre +/-%20 oynatilir,
    en zor gereksinimin sicaklik marjindaki degisim olculur (tornado grafigi).
    """
    f, j = OPTIK["f_mm"], TITRESIM_urad
    def T_min():
        return min(marjlar(k[0], k[1], GEREKSINIMLER[k][1], f, jj)[1]
                   for k in GEREKSINIMLER for jj in [j_aktif[0]])
    j_aktif = [j]
    taban = T_min()
    deneyler = [("NETD", DEDEKTOR, "netd_K"), ("Atmosfer sonumu", ATMOSFER, "sigma_per_km"),
                ("Aberasyon", OPTIK, "aberasyon_sigma_px"), ("Hedef dT", None, "dT")]
    sonuc = []
    for ad, sozluk, anahtar in deneyler:
        d = []
        for c in (0.8, 1.2):
            if sozluk is None:
                eski = {k: v["dT_K"] for k, v in HEDEFLER.items()}
                for k in HEDEFLER: HEDEFLER[k]["dT_K"] = eski[k] * c
                d.append((T_min() / taban - 1) * 100)
                for k in HEDEFLER: HEDEFLER[k]["dT_K"] = eski[k]
            else:
                eski = sozluk[anahtar]; sozluk[anahtar] = eski * c
                d.append((T_min() / taban - 1) * 100)
                sozluk[anahtar] = eski
        sonuc.append((ad, d[0], d[1]))
    d = []
    for c in (0.8, 1.2):
        j_aktif[0] = j * c; d.append((T_min() / taban - 1) * 100)
    j_aktif[0] = j
    sonuc.append(("Titresim", d[0], d[1]))
    sonuc.sort(key=lambda s_: abs(s_[2] - s_[1]))
    plt.figure(figsize=(8, 4))
    for i, (ad, a, b) in enumerate(sonuc):
        plt.barh(i, a, color="C0"); plt.barh(i, b, color="C3")
    plt.yticks(range(len(sonuc)), [s_[0] for s_ in sonuc])
    plt.axvline(0, color="k")
    plt.xlabel("En kotu sicaklik marjindaki degisim [%]")
    plt.title("Duyarlilik: mavi = parametre %20 dusuk, kirmizi = %20 yuksek")
    plt.grid(alpha=.3, axis="x")
    plt.tight_layout(); plt.savefig(os.path.join(cikti, "06_Duyarlilik.png"), dpi=150)
    plt.close()
    print("-" * 66)
    print(f"DUYARLILIK (en kotu sicaklik marji = {taban:.2f}, parametre +/-%20)")
    for ad, a, b in reversed(sonuc):
        print(f"  {ad:<16}: {a:+6.1f}% / {b:+6.1f}%")


def analiz_sicaklik_dogrulama(cikti):
    """
    Gun 5: Her sicaklik icin Zemax MTF'i ile tum gereksinimleri yeniden kontrol et.
    SYS-020 (-20..+50 C'de odak ayari olmadan SYS-010..013) bu tabloyla dogrulanir.
    """
    global ZEMAX_AKTIF_SUTUN
    sutunlar = [b for b in _ZEMAX if b.startswith("mtf_")]
    f, j = OPTIK["f_mm"], TITRESIM_urad
    print("-" * 66)
    print("SICAKLIK DOGRULAMASI (Zemax MTF ile) - SYS-020")
    print(f"{'Sicaklik':<13}{'ID':<9}{'Hesap':>8}{'Geo.marj':>9}{'Sic.marj':>9}  Sonuc")
    satirlar, tum_ok = [], True
    for sut in sutunlar:
        ZEMAX_AKTIF_SUTUN = sut
        for (hedef, gorev), (rid, R_ist) in GEREKSINIMLER.items():
            R = menzil_hesapla(hedef, gorev, f, j)
            G, T = marjlar(hedef, gorev, R_ist, f, j)
            ok = G >= 1 and T >= 1
            tum_ok &= ok
            print(f"{sut:<13}{rid:<9}{R:>6.2f}km{G:>9.2f}{T:>9.2f}  {'KARSILIYOR' if ok else 'KARSILAMIYOR'}")
            satirlar.append((sut, rid, round(R, 3), round(G, 2), round(T, 2), "KARSILIYOR" if ok else "KARSILAMIYOR"))
    ZEMAX_AKTIF_SUTUN = "mtf_20C" if "mtf_20C" in _ZEMAX else sutunlar[0]
    with open(os.path.join(cikti, "sicaklik_dogrulama.csv"), "w", encoding="utf-8-sig") as fh:
        fh.write("Sicaklik;ID;Hesaplanan_km;Geometrik_marj;Sicaklik_marji;Sonuc\n")
        for r in satirlar:
            fh.write(";".join(tr(x) for x in r) + "\n")
    # grafik: her sicaklikta optik MTF + en kotu sicaklik marji
    nu = np.linspace(0, 45, 200)
    plt.figure(figsize=(8, 5))
    for sut in sutunlar:
        plt.plot(_ZEMAX["frekans_cizgi_mm"], _ZEMAX[sut], "o-", label=sut)
    plt.axvline(1 / (2 * DEDEKTOR["piksel_um"] * 1e-3), color="r", ls=":", label="Nyquist 41.7 c/mm")
    plt.axhline(0.25, color="gray", ls="--", label="Hedef (uclarda) 0.25")
    plt.xlabel("Goruntu uzayi frekansi [cizgi/mm]"); plt.ylabel("Optik MTF (en kotu alan)")
    plt.title("Zemax optik MTF - sicakliga gore"); plt.grid(alpha=.3); plt.legend()
    plt.tight_layout(); plt.savefig(os.path.join(cikti, "07_Zemax_MTF_Sicaklik.png"), dpi=150)
    plt.close()
    print(f"  SYS-020 sonucu: {'KARSILANIYOR' if tum_ok else 'KARSILANMIYOR - hangi satir oldugunu tabloda gor'}")


# ---------------------------------------------------------------------------
if __name__ == "__main__":
    klasor = os.path.dirname(os.path.abspath(__file__))
    cikti = os.path.join(klasor, "sonuclar")
    os.makedirs(cikti, exist_ok=True)
    zyol = os.path.join(klasor, ZEMAX_MTF_DOSYASI)
    if os.path.exists(zyol):
        _ZEMAX = zemax_oku(zyol)
        print(f"Zemax MTF dosyasi bulundu: {ZEMAX_MTF_DOSYASI} -> gercek optik MTF kullaniliyor")
    else:
        print("Zemax MTF dosyasi yok -> gecici aberasyon varsayimi (0.30 piksel) kullaniliyor")
    analiz_temel(cikti)
    grafik_mtf(cikti)
    grafik_mrtd(cikti)
    grafik_olasilik(cikti)
    analiz_odak_taramasi(cikti)
    analiz_titresim(cikti)
    analiz_duyarlilik(cikti)
    if _ZEMAX is not None:
        analiz_sicaklik_dogrulama(cikti)
    print("=" * 66)
    print(f"Grafikler ve tablo kaydedildi: {cikti}")
