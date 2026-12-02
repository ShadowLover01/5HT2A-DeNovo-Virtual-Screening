# Nöropsikiyatrik Bozukluklar İçin Seçici 5-HT2A Reseptör Antagonistlerinin Yapay Zekâ Tabanlı De Novo Tasarımı ve Çok Hedefli Sanal Taraması

Bu depo, insan 5-HT2A reseptörünü (PDB: 6A93) hedefleyen seçici de novo antagonist adaylarının üretilmesi, makine öğrenmesi ile sınıflandırılması ve D2R (PDB: 6CM4) ile 5-HT2B (PDB: 4IB4) yan hedeflerine karşı çok hedefli seçiciliklerinin değerlendirilmesi çalışmasına ait kodları, özet verileri, görselleri ve A0 poster çıktısını içermektedir.

## Yazarlar ve Katkılar
- Esra Nur METİN — Proje ortak yürütücüsü, analiz/görselleştirme ve poster hazırlığı
- Buğrahan Alp ÖZCAN — Proje ortak yürütücüsü, analiz/görselleştirme ve poster hazırlığı

Kurum / Etkinlik: Yıldız Teknik Üniversitesi (YTÜ) Biyoteknoloji ve Genetik Kulübü — Biyoinformatik Takımı | Biovision Kongresi 2026–2027

## Çalışma Akışı ve Yöntem
1. De Novo Molekül Üretimi: İnsan 5-HT2A reseptörünün (PDB: 6A93) ortosterik bağlanma cebi temel alınarak YuelDesign ile 20, 25 ve 30 atomluk iskelet boyutlarında 60 özgün de novo molekül üretildi.
2. Kimyasal Doğrulama ve Ön Eleme: Adaylar Open Babel ile SMILES geçerlilik (55 molekül) ve kimyasal kararlılık (12 molekül) kontrollerinden geçirildi.
3. Makine Öğrenmesi ve Fizikokimyasal Filtreler: ChEMBL veri tabanından derlenen 429 doğrulanmış ligand (242 antagonist, 187 agonist) ile eğitilen ve 5-katlı çapraz doğrulamada %96,5 doğruluk sağlayan Random Forest modeli uygulandı; eş zamanlı kan–beyin bariyeri (MW <= 450 Da, TPSA <= 90 Å², LogP <= 5,0) ve korunmuş Asp3.32 amin farmakofor filtreleriyle 8 aday seçildi.
4. Çok Hedefli Moleküler Kenetlenme ve Seçicilik: Ön filtreyi geçen 8 aday ile 6 klinik referans ilaç (Mirtazapin, Risperidon, Buspiron, Ketanserin, Trazodon, Haloperidol), AutoDock Vina (exhaustiveness = 32, seed = 42) kullanılarak 5-HT2A (6A93), D2R (6CM4) ve 5-HT2B (4IB4) reseptörlerine kenetlendi. Alt tür seçiciliği ΔΔG = E(yan hedef) - E(5-HT2A) bağıntısıyla hesaplandı ve pozitif seçicilik marjı (ΔΔG > 0 kcal/mol) değerlendirildi.
5. Görselleştirme: 2B grafik ve tablolar Python (matplotlib, seaborn, pandas, numpy, scikit-learn) ve RDKit ile; 3B reseptör–ligand cep yerleşimleri PyMOL ile oluşturuldu.

## Öne Çıkan Bulgular
- Sanal Eleme Hunisi (60 -> 8 -> 1): Çok aşamalı sanal tarama sonucunda her iki yan hedefte eş zamanlı pozitif seçicilik sunan öncü molekül gen_s30_18 belirlendi.
- Nörolojik Seçicilik (D2R): +1,703 kcal/mol seçicilik marjı ile incelenen tüm klinik referansların üzerinde bir ayrım sağladı.
- Kardiyak Güvenlik (5-HT2B): +0,456 kcal/mol seçicilik marjı ile hedef dışı kardiyak risk için pozitif seçicilik penceresi gösterdi.
- KBB Uyumu ve İleri Hedef: Molekül ağırlığı (429,6 Da) ve TPSA (65,0 Å²) beyin geçişi için uygun aralıktadır; sonraki aşamada LogP < 3,70 hedefi doğrultusunda optimizasyon, moleküler dinamik (MD) simülasyonları ve deneysel (in vitro) doğrulamalar planlanmaktadır.

## Depo Yapısı
- scripts/: Veri çekme, filtreleme, Random Forest eğitimi/puanlama, kenetlenme, seçicilik analizi, grafik üretimi ve PyMOL (.pml) betikleri
- data/: Özet veri tabloları (CSV)
- figures/: Poster ve analizlerde kullanılan yüksek çözünürlüklü figürler
- poster/: Baskıya hazır A0 yatay poster PDF dosyası

## Kurulum ve Kullanım
Gerekli Python paketlerini kurmak için:
pip install -r requirements.txt

Analiz ve görselleştirme betikleri scripts/ klasörü altında yer almaktadır. (Not: Bu çalışma hesaplamalı modelleme ve sanal tarama bulgularını içerir; deneysel ve klinik doğrulama gerektirir.)
