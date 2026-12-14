[README.md](https://github.com/user-attachments/files/36323427/README.md)
# Transformacja współrzędnych LAS / LAZ

Program z oknem (i opcjonalnie z wiersza poleceń) do przeliczania chmur punktów **LAS / LAZ** z jednego układu współrzędnych na inny. Jest przeznaczony **tylko dla danych z Polski**.

Przeliczenie opiera się wyłącznie na **definicjach układów** z rejestru EPSG (biblioteka PROJ): nie są potrzebne żadne punkty dostosowania ani punkty kontrolne. Punkty o znanych współrzędnych służą w programie tylko do *sprawdzenia* wyniku.

<p align="center">
  <img src="obrazy/02_okno_po_wyborze_pliku_opis.png" alt="Okno programu z opisanymi krokami 1-6" width="760">
</p>

Wersja **1.1.0** (2026-12-11) · © 2026 Hubert Sybilski · hubert.sybilski@wat.edu.pl

> Pełna instrukcja z rysunkami: **`Instrukcja_obslugi.pdf`**. Zrzuty ekranu pochodzą z systemu Linux; w Windows okno wygląda podobnie, a ścieżki mają postać `C:\Dane\…`.

---

## Jak to działa

<p align="center">
  <img src="obrazy/20_schemat_przeliczenia.png" alt="Schemat przeliczenia: odwrócenie odwzorowania, zmiana układu odniesienia, nowe odwzorowanie" width="820">
</p>

## Co program robi

- zmienia układ współrzędnych **X, Y** wszystkich punktów (np. PL-1992 → PL-2000 strefa 7, PL-2000 → PL-1992, UTM → PL-1992),
- opcjonalnie przelicza **wysokości Z** między układami: Kronsztadt'86, PL-EVRF2007-NH, EGM96, EGM2008 oraz wysokościami nad elipsoidą,
- zapisuje w wyniku nowy opis układu (a przy niezmienianych wysokościach zachowuje zapisany układ wysokościowy),
- zachowuje wszystkie pozostałe atrybuty punktów (klasyfikacja, intensywność, czas GPS, kolory…),
- przetwarza duże pliki partiami, więc nie wymaga dużo pamięci,
- mierzy i opisuje dokładność przeliczenia (największy błąd oraz **RMSE**) i zapisuje krótki raport obok wyniku,
- pokazuje podgląd „przed i po”, położenie danych na mapie i pozwala sprawdzić wynik na własnych punktach.

## Czego program nie robi

- nie dopasowuje chmury do punktów (to nie jest transformacja „po punktach dostosowania”),
- nie obsługuje układów lokalnych bez definicji EPSG,
- nie uwzględnia epoki pomiaru: współrzędne GNSS z rozwiązań globalnych (ITRF, „WGS 84” z PPP) są traktowane tak, jakby były w ETRF2000-PL; w Polsce może to dać błąd rzędu **1 m** (dane z ASG-EUPOS RTK/RTN nie mają tego problemu),
- dla układu **PL-1965** używa transformacji z rejestru EPSG (dokładność ok. **1 m**), a nie oficjalnej transformacji GUGiK z poprawkami wielomianowymi,
- odmawia przeliczenia danych, które leżą poza Polską (prawie na pewno wybrano zły układ).

## Wymagania

| Składnik | Uwagi |
|---|---|
| Python | 3.9 lub nowszy (testowano na 3.12) |
| `laspy[lazrs]` | odczyt i zapis LAS/LAZ |
| `pyproj` | definicje układów i transformacje (PROJ) |
| `numpy` | obliczenia |
| `tkinter` | okno programu (w Windows jest w standardowej instalacji Pythona; w Linuksie: `sudo apt install python3-tk`) |

Przy pierwszym uruchomieniu okna program sam wykryje brakujące pakiety i zaproponuje ich instalację (potrzebny internet). Ręcznie:

```
python -m pip install "laspy[lazrs]" pyproj numpy
```

Wysokości przeliczane modelami (quasi-geoida GUGiK, EGM) wymagają jednorazowego pobrania plików modeli: ok. 1 MB każdy model GUGiK, ok. 3 MB EGM96 i ok. 80 MB EGM2008. W oknie zaznacz „Zezwól na pobranie modeli wysokości”.

## Uruchomienie

**Okno** — kliknij dwukrotnie plik `las_transform_gui_14.py` albo:

```
python las_transform_gui_14.py
```

W Windows zmiana nazwy na `.pyw` ukrywa czarne okno konsoli.

**Wiersz poleceń** — gdy podasz argumenty, okno się nie otwiera:

```
python las_transform_gui_14.py we.laz wy.laz --src-epsg 2180 --dst-epsg 2178 --lang pl
python las_transform_gui_14.py C:\dane\we C:\dane\wy --dst-epsg 2177     (cały folder)
python las_transform_gui_14.py we.laz wy.laz --src-vertical-epsg 9650 --dst-vertical-epsg 9651 --download-grids
python las_transform_gui_14.py --help
```

Najważniejsze opcje: `--src-epsg`, `--dst-epsg`, `--src-vertical-epsg` (9650, 9651, 3855, 5773 lub `ellipsoidal`), `--dst-vertical-epsg` (9650, 9651 lub `ellipsoidal`), `--resolution`, `--swap-in` / `--swap-out` (kolejność północ/wschód), `--download-grids`, `--allow-outside-poland`, `--lang pl`.

## Szybki start (okno)

1. **Plik wejściowy** — „Przeglądaj…”. Program pokaże liczbę punktów, zasięg i (jeśli plik go podaje) układ współrzędnych.
2. **Plik wynikowy** — nazwa jest podpowiadana (`…_EPSG2178.laz`). Zostaw zaznaczony raport o dokładności.
3. **Układy** — „z jakiego na jaki”. Domyślnie PL-1992 (2180) → PL-2000 strefa 7 (2178). Brakujący układ wpisz numerem EPSG.
4. **Wysokości** — zwykle zostaw „Nie zmieniaj wysokości”.
5. **Przelicz**.
6. Przeczytaj podsumowanie dokładności („W skrócie”) i sprawdź w „Pokaż moje dane na mapie”, że dane leżą we właściwym miejscu.

<p align="center">
  <img src="obrazy/09_podglad.png" alt="Podgląd danych przed i po przeliczeniu: PL-1992 i PL-2000 strefa 7" width="620">
</p>

## Który układ wybrać (Polska)

<p align="center">
  <img src="obrazy/21_strefy_ukladow.png" alt="Strefy PL-2000 i układ PL-1992 na tle zarysu Polski" width="520">
</p>

| Układ | EPSG |
|---|---|
| PL-1992 (jedna strefa, południk 19°E) | 2180 |
| PL-2000 strefa 5 / 6 / 7 / 8 (15° / 18° / 21° / 24°E) | 2176 / 2177 / 2178 / 2179 |
| ETRS89 / UTM 33N, 34N, 35N | 25833, 25834, 25835 |
| WGS 84 / UTM 33N, 34N, 35N | 32633, 32634, 32635 |
| WGS 84 (długość/szerokość), ETRF2000-PL (dł./szer.) | 4326, 9702 |
| PL-1965 strefa I–V (stary układ, dokładność ok. 1 m) | 3120, 2172–2175 |

## Wysokości — w skrócie

Program przelicza wysokości zawsze przez wysokość nad elipsoidą. Pomyłka między dwoma układami wysokości normalnych daje błąd centymetrów–decymetrów, ale pomylenie wysokości nad elipsoidą z normalnymi — około **30 m**. Dlatego, gdy nie masz pewności, zostaw „Nie zmieniaj wysokości” albo użyj przycisku „Pomóż mi ustalić mój układ wysokości”.

## Jaki jest błąd transformacji

Program nie dopasowuje chmury do punktów, więc nie ma „reszt dopasowania”. Błąd wynika z matematyki odwzorowań (ścisła), z zaokrąglenia liczb przy zapisie oraz - tylko przy zmianie układu odniesienia - z opublikowanej transformacji.

| Sytuacja | Błąd transformacji |
|---|---|
| PL-1992 ↔ PL-2000 (ten sam układ odniesienia), zapis co 1 mm | **RMSE 0,41 mm** poziomo, największy błąd 0,71 mm |
| to samo, zapis co 0,1 mm | RMSE 0,04 mm, największy błąd 0,07 mm |
| wysokości bez zmian | 0 (kopiowane bez zmian) |
| zmiana układu odniesienia (WGS 84/UTM ↔ PL-1992, PL-1965 → PL-1992) | rzędu **1 m** (orientacyjna wartość z rejestru EPSG, nie RMSE) |
| dokładność samego pomiaru (skaner, GNSS) | nie wchodzi do błędu transformacji |

Przy zapisie na siatce o kroku *k*: RMSE = *k*/√6 (poziomo), największy błąd = *k*/√2. Rzeczywisty błąd względem rzeczywistości, wraz z RMSE, zmierzysz tylko na własnych punktach kontrolnych (przycisk „Sprawdź wynik na moich punktach”).

## Raport dokładności i RMSE

Raport zaczyna się od części „W skrócie” (zwykłym językiem), potem są „Szczegóły”. Podaje **największy błąd** i **RMSE** (pierwiastek ze średniej kwadratów błędów) na 20 000 punktach rozłożonych na cały plik. Przykładowy raport: `przyklad/przyklad_PL1992_EPSG2178_report.txt`.

<p align="center">
  <img src="obrazy/13_okno_po_przeliczeniu.png" alt="Okno po przeliczeniu z częścią W skrócie raportu dokładności" width="760">
</p>

## Przykład do ćwiczeń

W folderze `przyklad/` jest syntetyczna chmura `przyklad_PL1992.laz` (149 tys. punktów: teren, 4 budynki, drzewa; EPSG:2180) oraz raport wzorcowy. Ćwiczenie krok po kroku jest w instrukcji PDF.

## Rozwiązywanie problemów

| Komunikat / objaw | Co zrobić |
|---|---|
| „Twoje dane leżą … poza Polską” | zły układ wejściowy: sprawdź układ, strefę i kolejność X/Y (w wierszu poleceń: `--swap-in`) |
| „Inny układ współrzędnych” | plik podaje inny układ niż wybrany; naciśnij **Nie** i sprawdź krok 3 |
| „brakuje … modelu wysokości” | zaznacz pobieranie modeli (internet) lub `pyproj sync --source-id pl_gugik` / `us_nga` |
| „nieskończone współrzędne” | prawie zawsze zły układ lub strefa wejściowa |
| brak obsługi LAZ | `python -m pip install "laspy[lazrs]"` |
| okno się nie otwiera (Linux) | `sudo apt install python3-tk` |
| program zakończył się błędem | szczegóły w pliku `las_transform_gui_error.txt` obok programu |

## Zawartość pakietu

```
las_transform_gui.py         program
README.md                    ten plik
Instrukcja_obslugi.pdf       instrukcja z rysunkami
obrazy/                      zrzuty ekranu i schematy
przyklad/                    plik do ćwiczeń i raport wzorcowy
```
