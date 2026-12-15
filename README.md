<p align="center">
  <img src="obrazy/logo.jpg" alt="Logo programu: osie współrzędnych, siatka punktów i etykiety .LAS oraz .LAZ" width="140">
</p>

# Transformacja współrzędnych LAS / LAZ

Program z oknem (i opcjonalnie z wiersza poleceń) do przeliczania chmur punktów LAS i LAZ z jednego układu współrzędnych na inny. Działa tylko dla danych z Polski.

Przeliczenie opiera się na definicjach układów z rejestru EPSG (biblioteka PROJ). Nie podajesz żadnych punktów dostosowania ani punktów kontrolnych. Punkty o znanych współrzędnych służą w programie wyłącznie do sprawdzenia wyniku.

<p align="center">
  <img src="obrazy/02_okno_po_wyborze_pliku_opis.png" alt="Okno programu z opisanymi krokami 1-6" width="760">
</p>

Wersja 1.1.0 (2026-12-11) · © 2026 Hubert Sybilski · hubert.sybilski@wat.edu.pl

Pełna instrukcja z rysunkami jest w pliku `Instrukcja_obslugi.pdf`. Zrzuty ekranu pochodzą z Linuksa. W Windows okno wygląda podobnie, a ścieżki mają postać `C:\Dane\…`.

## Jak to działa

<p align="center">
  <img src="obrazy/20_schemat_przeliczenia.png" alt="Schemat przeliczenia: odwrócenie odwzorowania, zmiana układu odniesienia, nowe odwzorowanie" width="820">
</p>

Współrzędne poziome przechodzą przez długość i szerokość geograficzną. Wysokość domyślnie zostaje bez zmian.

## Co program robi

- Zmienia układ współrzędnych X, Y wszystkich punktów (np. PL-1992 → PL-2000 strefa 7, PL-2000 → PL-1992, UTM → PL-1992).
- Opcjonalnie przelicza wysokości Z. Wysokości w pliku mogą być w układzie Kronsztadt'86, PL-EVRF2007-NH, EGM96, EGM2008 albo nad elipsoidą. Wynik może być w układzie Kronsztadt'86, PL-EVRF2007-NH albo nad elipsoidą.
- Zapisuje w wyniku nowy opis układu. Gdy wysokości zostają bez zmian, zachowuje zapisany w pliku układ wysokościowy.
- Zachowuje pozostałe atrybuty punktów: klasyfikację, intensywność, czas GPS, kolory i inne.
- Przetwarza duże pliki partiami, więc nie potrzebuje dużo pamięci.
- Mierzy dokładność przeliczenia (największy błąd i RMSE) i zapisuje krótki raport obok wyniku.
- Pokazuje podgląd „przed i po” oraz położenie danych na mapie, a wynik pozwala sprawdzić na własnych punktach.

## Czego program nie robi

- Nie dopasowuje chmury do punktów, bo to nie jest transformacja „po punktach dostosowania”. Układów lokalnych bez definicji EPSG nie obsłuży.
- Nie uwzględnia epoki pomiaru. Współrzędne GNSS z rozwiązań globalnych (ITRF, „WGS 84” z PPP) traktuje jak współrzędne w ETRF2000-PL, co w Polsce może dać błąd rzędu 1 m. Dane z ASG-EUPOS (RTK/RTN) nie mają tego problemu.
- Dla układu PL-1965 używa transformacji z rejestru EPSG (dokładność ok. 1 m), a nie oficjalnej transformacji GUGiK z poprawkami wielomianowymi.
- Odmawia przeliczenia danych spoza Polski. Prawie na pewno wybrano wtedy zły układ.

## Wymagania

| Składnik | Uwagi |
|---|---|
| Python | 3.9 lub nowszy (testowano na 3.12) |
| `laspy[lazrs]` | odczyt i zapis LAS/LAZ |
| `pyproj` | definicje układów i transformacje (PROJ) |
| `numpy` | obliczenia |
| `tkinter` | okno programu; w Windows jest w standardowej instalacji Pythona, w Linuksie: `sudo apt install python3-tk` |

Przy pierwszym uruchomieniu okna program wykryje brakujące pakiety i zaproponuje ich instalację (potrzebny internet). Ręcznie:

```
python -m pip install "laspy[lazrs]" pyproj numpy
```

Wysokości przeliczane modelami (quasi-geoida GUGiK, EGM) wymagają jednorazowego pobrania plików modeli. Każdy model GUGiK to ok. 1 MB, EGM96 ok. 3 MB, EGM2008 ok. 80 MB. W oknie zaznacz „Zezwól na pobranie modeli wysokości”.

## Uruchomienie

Okno otworzysz, klikając dwukrotnie plik `las_transform_gui.py` albo poleceniem:

```
python las_transform_gui.py
```

W Windows zmiana nazwy na `.pyw` ukrywa czarne okno konsoli.

Gdy podasz argumenty, okno się nie otwiera i program pracuje w wierszu poleceń. Jako wejście i wyjście możesz podać foldery, wtedy przeliczone zostaną wszystkie pliki `.las` i `.laz` z folderu.

```
python las_transform_gui.py we.laz wy.laz --src-epsg 2180 --dst-epsg 2178 --lang pl
python las_transform_gui.py C:\dane\we C:\dane\wy --dst-epsg 2177
python las_transform_gui.py we.laz wy.laz --src-vertical-epsg 9650 --dst-vertical-epsg 9651 --download-grids
python las_transform_gui.py --help
```

Najważniejsze opcje: `--src-epsg`, `--dst-epsg`, `--src-vertical-epsg` (9650, 9651, 3855, 5773 lub `ellipsoidal`), `--dst-vertical-epsg` (9650, 9651 lub `ellipsoidal`), `--resolution`, `--swap-in` i `--swap-out` (kolejność północ/wschód), `--download-grids`, `--allow-outside-poland`, `--lang pl`. Bez `--lang pl` komunikaty i raport są po angielsku.

## Szybki start (okno)

1. W kroku 1 wskaż plik przyciskiem „Przeglądaj…”. Program pokaże liczbę punktów, zasięg i, jeśli plik go podaje, układ współrzędnych.
2. W kroku 2 sprawdź nazwę pliku wynikowego. Program podpowiada ją sam (np. `…_EPSG2178.laz`). Raport o dokładności zostaw zaznaczony.
3. W kroku 3 wybierz układ pliku i układ docelowy. Domyślnie jest PL-1992 (2180) → PL-2000 strefa 7 (2178). Brakujący układ wpisz numerem EPSG.
4. W kroku 4 zwykle zostaw „Nie zmieniaj wysokości”.
5. Naciśnij „Przelicz”.
6. Przeczytaj podsumowanie dokładności („W skrócie”) i w „Pokaż moje dane na mapie” sprawdź, czy dane leżą we właściwym miejscu.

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
| ETRS89 / LAEA Europe (siatki INSPIRE) | 3035 |

## Wysokości w skrócie

Program przelicza wysokości zawsze przez wysokość nad elipsoidą. Pomyłka między dwoma układami wysokości normalnych daje błąd od centymetrów do decymetrów. Pomylenie wysokości nad elipsoidą z normalnymi daje około 30 m. Gdy nie masz pewności, zostaw „Nie zmieniaj wysokości” albo użyj przycisku „Pomóż mi ustalić mój układ wysokości”.

## Jaki jest błąd transformacji

Program nie dopasowuje chmury do punktów, więc nie ma reszt dopasowania. Błąd składa się z trzech części: z matematyki odwzorowań (jest ścisła), z zaokrąglenia liczb przy zapisie i z opublikowanej transformacji, ale tej tylko przy zmianie układu odniesienia.

| Sytuacja | Błąd transformacji |
|---|---|
| PL-1992 ↔ PL-2000 (ten sam układ odniesienia), zapis co 1 mm | RMSE 0,41 mm poziomo, największy błąd 0,71 mm |
| to samo, zapis co 0,1 mm | RMSE 0,04 mm, największy błąd 0,07 mm |
| wysokości bez zmian | 0 (kopiowane bez zmian) |
| wysokości przeliczane, zapis co 1 mm | zapis: RMSE 0,29 mm, najwyżej 0,5 mm; do tego błąd modelu wysokości |
| zmiana układu odniesienia (WGS 84/UTM ↔ PL-1992, PL-1965 → PL-1992) | rzędu 1 m (orientacyjna wartość z rejestru EPSG, nie RMSE) |
| dokładność samego pomiaru (skaner, GNSS) | nie wchodzi do błędu transformacji |

Przy zapisie na siatce o kroku *k* RMSE wynosi *k*/√6 (poziomo), a największy błąd *k*/√2. Błąd względem rzeczywistości, razem z RMSE, zmierzysz tylko na własnych punktach kontrolnych (przycisk „Sprawdź wynik na moich punktach”).

## Raport dokładności i RMSE

Raport zaczyna się od części „W skrócie”, napisanej zwykłym językiem, potem są „Szczegóły”. Podaje największy błąd i RMSE (pierwiastek ze średniej kwadratów błędów), policzone na 20 000 punktach rozłożonych na cały plik. Opisuje dokładność przeliczenia, a nie samego pomiaru. Przykładowy raport: `przyklad/przyklad_PL1992_EPSG2178_report.txt`.

<p align="center">
  <img src="obrazy/13_okno_po_przeliczeniu.png" alt="Okno po przeliczeniu z częścią W skrócie raportu dokładności" width="760">
</p>

## Przykład do ćwiczeń

W folderze `przyklad/` jest syntetyczna chmura `przyklad_PL1992.laz` (149 tys. punktów: teren, 4 budynki, drzewa; EPSG:2180) i raport wzorcowy. Ćwiczenie krok po kroku jest w instrukcji PDF.

## Rozwiązywanie problemów

| Komunikat / objaw | Co zrobić |
|---|---|
| „Twoje dane leżą … poza Polską” | Zły układ wejściowy. Sprawdź układ, strefę i kolejność X/Y (w wierszu poleceń: `--swap-in`). Jeśli dane naprawdę są spoza Polski, w wierszu poleceń jest `--allow-outside-poland`. |
| „Inny układ współrzędnych” | Plik podaje inny układ niż wybrany. Naciśnij „Nie” i sprawdź krok 3. |
| „brakuje … modelu wysokości” | Zaznacz pobieranie modeli (internet) albo wykonaj `pyproj sync --source-id pl_gugik` (EGM: `us_nga`). |
| „nieskończone współrzędne” | Prawie zawsze zły układ lub strefa wejściowa. |
| brak obsługi LAZ | `python -m pip install "laspy[lazrs]"` |
| okno się nie otwiera (Linux) | `sudo apt install python3-tk` |
| program zakończył się błędem | Szczegóły są w pliku `las_transform_gui_error.txt` obok programu. |

## Zawartość pakietu

```
las_transform_gui.py         program
README.md                    ten plik
Instrukcja_obslugi.pdf       instrukcja z rysunkami
obrazy/                      zrzuty ekranu i schematy
przyklad/                    plik do ćwiczeń i raport wzorcowy
```
License: MIT License (See LICENSE file for details).
