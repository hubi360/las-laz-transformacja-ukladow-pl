"""
las_transform_gui.py - transform LAS / LAZ point clouds between coordinate systems (with a window)

Author / copyright: (c) 2026 Hubert Sybilski - hubert.sybilski@wat.edu.pl
Version 1.1.0 (2026-12-11)

HOW TO USE
    Double-click this file (Windows) - or run:  python las_transform_gui.py
    A window opens:
      1. choose the input .las / .laz file
      2. choose where to save the result
      3. choose the coordinate system of the input and of the output file (default: PL-1992 -> PL-2000 zone 7)
      4. heights: by default they are NOT changed. Only change them if you know your height system
         (there is a button that helps to find out).
      Press "Convert" (or "Cancel" to stop; the window shows the elapsed and remaining time).
      The accuracy of the transformation is shown in the log and saved as a text report.
    - "Check with known points": enter points whose coordinates you know in both systems; the program converts
      them and shows the difference - a check of the real result against an outside reference.
    - The window is available in English and Polish (selector at the top; the language of your computer is used first).

    The first time, if some packages are missing (laspy, pyproj, numpy), the program offers to install them.
    Tip (Windows): renaming the file to  las_transform_gui.pyw  hides the black console window.

COMMAND LINE (optional)
    python las_transform_gui.py in.laz out.laz --src-epsg 2180 --dst-epsg 2178
    python las_transform_gui.py in.laz out.laz --lang pl      (Polish messages and report)
    python las_transform_gui.py --help

NOTES
    * Meant for data in Poland only (data lying elsewhere is refused: the input system is then almost surely wrong).
    * Only X and Y are transformed unless you choose a height conversion (GUGiK quasi-geoid, EGM2008, EGM96, ellipsoidal).
    * All other point attributes are preserved; files are processed in chunks, so large files are fine.
    * X = easting, Y = northing (LAS convention); nothing is swapped.
"""
from __future__ import annotations

import argparse
import copy
import importlib
import math
import os
import re
import string
import struct
import sys
import textwrap
import time
from pathlib import Path

try:
    import numpy as np
except ImportError:  # the window offers to install it
    np = None

try:
    import laspy
except ImportError:  # checked in main(); keeps the projection code importable
    laspy = None

# --------------------------------------------------------------------------- #
# Messages (English / Polish)
# --------------------------------------------------------------------------- #
LANG = "en"

MSG = {
    "en": {
        # ---- errors
        "err_unit": "unsupported axis unit (factor {factor}) in the target CRS",
        "err_vertical_invalid": "invalid vertical CRS {value!r} (use 9650, 9651, 3855, 5773 or 'ellipsoidal')",
        "err_pyproj_required": "pyproj is required for this transformation (pip install pyproj)",
        "err_unknown_epsg": "unknown EPSG code: {e}",
        "err_not_proj_geo": "EPSG:{code} is not a projected or geographic CRS",
        "err_geo_degrees": "a geographic target CRS must use degrees",
        "err_builtin_only": "the built-in engine only supports EPSG:2180 -> PL-2000 (EPSG:2176-2179); install pyproj",
        "err_vertical_both": "set both the source and the target vertical EPSG code, or neither",
        "err_heights_need_pyproj": "converting heights needs pyproj (pip install pyproj)",
        "err_height_supported": "height conversion supports the source heights 9650 (PL-KRON86-NH), "
                                "9651 (PL-EVRF2007-NH), 3855 (EGM2008), 5773 (EGM96) or 'ellipsoidal', and the "
                                "target heights 9650, 9651 or 'ellipsoidal'",
        "err_cannot_build_target": "cannot build the target CRS with heights: {e}",
        "err_proj_old": "this PROJ/pyproj does not know the Polish height systems (EPSG:9650-9657): {e} "
                        "- try  pip install -U pyproj",
        "err_grids_missing": "the Polish height model is missing on this computer: the check at 52N 21E gave {n:.2f} m for {name} instead of about 30-35 m. Allow the download of the model (window: tick the box in step 4; notebook: ALLOW_GRID_DOWNLOAD = True; script: --download-grids) or install it once with:  pyproj sync --source-id pl_gugik",
        "err_height_implausible": "implausible height shift of {shift:+.2f} m between {a} and {b} "
                                  "(expected well below 1 m) - not converting",
        "err_outside_area": "some points are outside the area covered by the height transformation (Poland)",
        "err_nonfinite": "transformation produced non-finite coordinates - is the input really EPSG:{epsg}? (If yes, a transformation grid may be missing: allow the download of grids.)",
        "err_geotiff_code": "this EPSG code does not fit into GeoTIFF keys; use a LAS 1.4 point format >= 6",
        "err_file_crs": "file CRS is EPSG:{epsg}, not EPSG:{src} (use --force to convert anyway)",
        "err_coords_int32": "coordinates do not fit into int32 with the current scale factor; the data extent is too large",
        "err_heights_int32": "heights do not fit into int32 with the current scale factor",
        "err_no_files": "no .las/.laz files in {path}",
        "err_not_found": "{path} not found",
        "cancelled": "cancelled by the user",
        "err_resolution": "invalid output resolution {value!r} (use auto, same or a step in metres such as 0.001)",
        # ---- description of the transformation
        "desc_operation": "operation: {op}",
        "desc_accuracy": " (accuracy ~{acc:g} m)",
        "desc_builtin": "EPSG:2180 -> EPSG:{dst} (built-in Gauss-Krueger)",
        "desc_heights_same": "heights: already in {name}, only the CRS record is written",
        "desc_heights": "heights: {a} -> {b} via {models}",
        "desc_heights_n": "at 52N 21E: {notes}; height shift {shift:+.3f} m",
        "desc_ballpark": "WARNING: only an approximate 'ballpark' transformation is available (errors can be metres); "
                         "the datum-shift grids are probably missing, see https://proj.org/en/stable/resource_files.html",
        "hname_9650": "PL-KRON86-NH (Kronsztadt'86)",
        "hname_9651": "PL-EVRF2007-NH",
        "hname_ellipsoidal": "ellipsoidal height",
        # ---- conversion log
        "note_no_crs": "  note: the file does not say which coordinate system it uses; assuming EPSG:{epsg}, as you chose",
        "data_centre": "  Your data lies around longitude {lon:.4f}, latitude {lat:.4f}. If this is not where your data should be, the coordinate system you chose for your file is wrong (for UTM: probably the wrong zone).",
        "height_shift_centre": "  At your data the heights change by {shift:+.3f} m",
        "points_written": "  {n:,} points converted and saved in {t:.1f} s [{engine}]",
        "warn_zone": "  warning: your points lie up to {km:.0f} km from the centre line of PL-2000 zone {zone}. For such data another PL-2000 zone may fit better.",
        "no_points_report": "No points in the file - nothing to report.",
        "summary_no_points": "no points",
        # ---- accuracy report
        "acc_title": "ACCURACY OF THE TRANSFORMATION",
        "acc_horizontal": "  Horizontal (X, Y)",
        "acc_same1": "    - Both systems use the same datum, so only the map projection changes. This is exact mathematics:",
        "acc_same2": "      no datum shift, and therefore no datum-shift error, is involved.",
        "acc_rt": "    - Measured on {n} sample points spread over the whole file: converting forward and back again differs by at most {v:.4f} mm (RMSE {rms:.4f} mm).",
        "acc_cross": "    - A second, independent Gauss-Krueger implementation agrees to within {v:.4f} mm (RMSE {rms:.4f} mm).",
        "acc_sum_same": "horizontal: RMSE {rmse:.2f} mm, error no larger than {total:.1f} mm (exact conversion)",
        "acc_diff_stated": "    - The coordinate systems use different datums. Accuracy stated for the operation used: {acc:g} m",
        "acc_sum_stated": "horizontal: about {acc:g} m (datum change, as stated in the EPSG registry)",
        "acc_diff_unstated": "    - The coordinate systems use different datums, and the EPSG registry states no accuracy for the operation used.",
        "acc_sum_unstated": "horizontal: datum change, no official accuracy stated",
        "acc_operation": "      Operation: {op}",
        "acc_ballpark": "    - WARNING: only an approximate 'ballpark' transformation was available; errors of metres are possible.",
        "acc_rt_diff": "    - Round trip on {n} sample points spread over the whole file differs by at most {v:.4f} mm (RMSE "
                       "{rms:.4f} mm). This checks consistency of the numbers, not the real-world accuracy of the "
                       "datum change.",
        "acc_heights": "  Heights (Z)",
        "acc_h_conv": "    - Converted {a} -> {b} with: {models}.",
        "acc_h_acc": "    - Accuracy of this height conversion, as stated in the EPSG registry for the operations used: {va:.3f} m",
        "acc_sum_h_acc": "heights: {va:.3f} m (as stated in the EPSG registry)",
        "acc_h_noacc": "    - No accuracy is stated for these height operations; see the documentation of the height models used.",
        "acc_sum_h_noacc": "heights: converted with height models (no official accuracy stated)",
        "acc_h_unchanged": "    - Not changed: the same values as in the input file, so the height accuracy is not affected.",
        "acc_sum_h_unchanged": "heights: unchanged",
        "acc_resolution": "  Resolution of the output file",
        "acc_res_line": "    - Coordinates are stored in steps of {step:.6g} m (X, Y) and {zs:g} m (Z), so storing adds "
                        "at most {hxy:.2f} mm horizontally (RMSE {hrms:.2f} mm) and {hz:.1f} mm vertically (RMSE {vrms:.2f} mm).",
        "acc_not_included": "  Not included",
        "acc_not_incl_line": "    - The accuracy of the original point cloud itself (scanner, GNSS, photogrammetry ...) - it carries over unchanged.",
        "acc_plain_res_hint": "To reduce this, choose a finer 'Precision of the saved coordinates' (for example 1 mm).",
        "acc_res_line_z0": "    - Coordinates are stored in steps of {step:.6g} m (X, Y), so storing adds at most {hxy:.2f} mm "
                           "horizontally (RMSE {hrms:.2f} mm). Heights are copied exactly as they are, so storing adds nothing vertically.",
        "acc_plain_title": "IN PLAIN WORDS",
        "acc_details": "DETAILS",
        "acc_plain_same": "The conversion itself is exact. Both systems are based on the same reference (datum), so only the map projection changes - pure mathematics. The program measured its error: {v:.4f} mm. Saving the numbers in steps of {step:g} m rounds each point by at most {hxy:.2f} mm. Result: the error of the conversion is RMSE {rmse:.2f} mm horizontally (largest possible error: {total:.1f} mm) - your points are in the right place.",
        "acc_plain_diff_stated": "The two systems are based on different references (datums), so the conversion cannot be exact: its accuracy is about {acc:g} m (a value from the official EPSG catalogue). Saving the numbers adds at most {hxy:.2f} mm. This is an indicative value of the published transformation, not an RMSE: the real error can only be measured on your own known points (button \"Check the result with my own points\").",
        "acc_plain_diff_unstated": "The two systems are based on different references (datums) and the official EPSG catalogue gives no accuracy for this conversion. It can be anything from a few centimetres to metres. To measure it, use \"Check the result with my own points\".",
        "acc_ballpark_plain": "WARNING: only an approximate transformation was available; errors of metres are possible.",
        "acc_plain_h_unchanged": "Heights (Z) were not touched - they are exactly as in your file.",
        "acc_plain_h_conv": "Heights were converted with: {models}. Accuracy of this step: {va:.3f} m (official EPSG catalogue).",
        "acc_plain_h_noacc": "Heights were converted with: {models}. The official EPSG catalogue gives no accuracy for it (see the documentation of the models).",
        "acc_plain_not": "Note: this is only the accuracy of the conversion. How accurate your original measurement was (scanner, GNSS, photogrammetry - usually a few centimetres or more) is not included.",
        # ---- height diagnosis
        "dh_n": "Quasi-geoid height N at this spot: {e:.2f} m (EVRF2007), {k:.2f} m (Kronsztadt'86)",
        "dh_raw": "Raw difference (reference - cloud): {d:+.2f} m",
        "dh_l_evrf": "already PL-EVRF2007-NH (no height conversion needed)",
        "dh_l_kron": "PL-KRON86-NH (Kronsztadt'86)",
        "dh_l_ell": "ellipsoidal heights",
        "dh_if": "If the heights are {label}:",
        "dh_row": "     converted height {z:9.2f} m, differs from the reference by {d:+8.2f} m",
        "dh_best": "BEST MATCH (within 1 m): the heights are {label}",
        "dh_closest": "Closest: {label}, but still {err:.1f} m off - check the reference value and the position.",
        "dh_none": "None of the three fits (closest is still {err:.1f} m off). Geoid effects in Poland are only ~25-45 m, so the "
                   "heights in the file are probably of another kind: relative to the ground / take-off point, in different "
                   "units, or from another datum - or the reference value is. Compare the raw difference above with the "
                   "terrain elevation, 2 x N, or a unit factor (3.28).",
        # ---- check with known points
        "kp_title": "CHECK WITH KNOWN POINTS",
        "kp_setup": "From EPSG:{src} to EPSG:{dst}; heights: {h}",
        "kp_h_conv": "converted {a} -> {b}",
        "kp_h_not": "not converted",
        "kp_header": "Point    dE [mm]     dN [mm]   horizontal [mm]    dZ [mm]",
        "kp_max": "Largest horizontal difference: {max:.2f} mm   |   RMS: {rms:.2f} mm",
        "kp_hmax": "Largest height difference: {v:.3f} m   |   RMSE: {rms:.3f} m",
        "kp_h_unconverted": "Heights were compared without conversion (heights are not changed in the settings).",
        "kp_h_bad": "The heights differ by up to {v:.2f} m. If your reference heights are in a different height system than "
                    "assumed, use 'Which height system is my data?'.",
        "kp_geo_note": "Differences in degrees were converted to metres approximately.",
        "kp_match": "MATCH: the program reproduces your reference points to within {v:.1f} mm.",
        "kp_close": "CLOSE: the largest horizontal difference is {v:.1f} mm ({cm:.1f} cm). This is plausible if the reference "
                    "coordinates are rounded or less accurate, or a datum change is involved.",
        "kp_small": "SMALL DIFFERENCES: up to {v:.2f} m. Plausible only for a datum change or less accurate reference points - "
                    "compare with the accuracy given in the report.",
        "kp_mismatch": "DOES NOT MATCH: the largest horizontal difference is {v:.2f} m. Check the coordinate systems you "
                       "selected (PL-2000 zone, UTM zone), the order of the coordinates and that the reference points are "
                       "really in the stated system.",
        "kp_hint_order": "Hint: the points match when the coordinates are read the other way round ({order}) - change the "
                         "order setting and check again.",
        "kp_order_ne": "northing, easting",
        "kp_order_en": "easting, northing",
        "kp_parse_nonum": "line {n}: not a number: {text}",
        "kp_parse_count": "line {n}: expected 4 or 6 numbers, found {k}: {text}",
        # ---- find the height system from a known place
        "hf_place": "Place: X {x:,.2f}, Y {y:,.2f} (in EPSG:{epsg}) = longitude {lon:.5f}, latitude {lat:.5f}",
        "hf_found": "Found {n:,} points of your file within {r:g} m of that place. Height of your point cloud there: {z:.2f} m "
                    "(from {basis}; the points range from {zmin:.2f} to {zmax:.2f} m).",
        "hf_basis_ground": "the ground points (class 2)",
        "hf_basis_lowest": "the lowest 10 % of the points (the file has no ground class)",
        "hf_none": "No points of your file lie within {r:g} m of that place. Check the numbers (and their order: east first or "
                   "north first), or try a larger search radius.",
        # ---- software versions
        "sv_title": "SOFTWARE",
        "sv_program": "Program",
        "sv_system": "Operating system",
        "sv_laz": "LAZ support",
        "sv_epsg": "EPSG database",
        "sv_grids": "Transformation grids used",
        "sv_none": "none",
        "sv_not_installed": "not installed",
        "sv_line": "Software: program {program} | Python {python} | laspy {laspy} | pyproj {pyproj} (PROJ {proj})",
        "map_link": "  map: {url}",
        "err_grids_missing_egm": "the global height model {name} is missing on this computer: the check at 52N 21E gave {n:.2f} m instead of about 30-35 m. Allow the download of the model (window: tick the box in step 4; script: --download-grids) or install it once with:  pyproj sync --source-id us_nga",
        "err_outside_poland": "your data lies at longitude {lon:.3f}, latitude {lat:.3f} - outside Poland. This program is meant only for Poland, so the input coordinate system you chose is almost certainly wrong (check the system, the zone and the order of X/Y). In a script you can override this with --allow-outside-poland.",
        "note_vertical_kept": "  heights unchanged - the height system recorded in the file is kept in the output: {name}",
        "model_gugik": "the GUGiK quasi-geoid",
        "model_egm": "the global model {name}",
        "hname_3855": "EGM2008",
        "hname_5773": "EGM96",
        "acc_plain_h_egm": "The {name} heights were turned back into ellipsoidal heights with the same global model. That is exact only if your receiver or drone really used {name} (DJI drones usually use EGM96); with the wrong model the heights can be off by several decimetres (in Poland EGM96 and EGM2008 differ by up to about 0.5 m).",
        "kp_rmse_xy": "RMSE: X {x:.2f} mm   |   Y {y:.2f} mm",
    },
    "pl": {
        # ---- errors
        "err_unit": "nieobsługiwana jednostka osi (współczynnik {factor}) w docelowym układzie współrzędnych",
        "err_vertical_invalid": "nieprawidłowy układ wysokościowy {value!r} (użyj 9650, 9651, 3855, 5773 lub 'ellipsoidal')",
        "err_pyproj_required": "do tej transformacji wymagany jest pyproj (pip install pyproj)",
        "err_unknown_epsg": "nieznany kod EPSG: {e}",
        "err_not_proj_geo": "EPSG:{code} nie jest układem współrzędnych prostokątnych ani geograficznych",
        "err_geo_degrees": "docelowy układ geograficzny musi używać stopni",
        "err_builtin_only": "wbudowany silnik obsługuje tylko EPSG:2180 -> PL-2000 (EPSG:2176-2179); zainstaluj pyproj",
        "err_vertical_both": "podaj oba układy wysokościowe (wejściowy i wyjściowy) albo żaden z nich",
        "err_heights_need_pyproj": "przeliczanie wysokości wymaga pyproj (pip install pyproj)",
        "err_height_supported": "przeliczanie wysokości obsługuje wysokości wejściowe 9650 (PL-KRON86-NH), "
                                "9651 (PL-EVRF2007-NH), 3855 (EGM2008), 5773 (EGM96) lub 'ellipsoidal' oraz "
                                "wysokości wyjściowe 9650, 9651 lub 'ellipsoidal'",
        "err_cannot_build_target": "nie można zbudować docelowego układu z wysokościami: {e}",
        "err_proj_old": "ta wersja PROJ/pyproj nie zna polskich układów wysokościowych (EPSG:9650-9657): {e} "
                        "- spróbuj: pip install -U pyproj",
        "err_grids_missing": "na tym komputerze brakuje polskiego modelu wysokości: sprawdzenie w punkcie 52N 21E dało {n:.2f} m dla {name} zamiast ok. 30-35 m. Zezwól na pobranie modelu (okno: zaznacz pole w kroku 4; notebook: ALLOW_GRID_DOWNLOAD = True; skrypt: --download-grids) albo zainstaluj go raz poleceniem:  pyproj sync --source-id pl_gugik",
        "err_height_implausible": "nieprawdopodobna zmiana wysokości {shift:+.2f} m między {a} a {b} "
                                  "(oczekiwano wyraźnie poniżej 1 m) - przeliczanie wstrzymane",
        "err_outside_area": "niektóre punkty leżą poza obszarem objętym transformacją wysokości (Polska)",
        "err_nonfinite": "transformacja dała nieskończone współrzędne - czy dane wejściowe na pewno są w EPSG:{epsg}? (Jeśli tak, może brakować siatki transformacyjnej: zezwól na pobranie siatek.)",
        "err_geotiff_code": "ten kod EPSG nie mieści się w kluczach GeoTIFF; użyj formatu punktów LAS 1.4 (>= 6)",
        "err_file_crs": "układ zapisany w pliku to EPSG:{epsg}, a nie EPSG:{src} (użyj --force, aby mimo to przeliczyć)",
        "err_coords_int32": "współrzędne nie mieszczą się w int32 przy bieżącej skali; zasięg danych jest zbyt duży",
        "err_heights_int32": "wysokości nie mieszczą się w int32 przy bieżącej skali",
        "err_no_files": "brak plików .las/.laz w {path}",
        "err_not_found": "nie znaleziono: {path}",
        "cancelled": "przerwano na żądanie użytkownika",
        "err_resolution": "nieprawidłowa rozdzielczość zapisu {value!r} (użyj auto, same lub kroku w metrach, np. 0.001)",
        # ---- description of the transformation
        "desc_operation": "operacja: {op}",
        "desc_accuracy": " (dokładność ok. {acc:g} m)",
        "desc_builtin": "EPSG:2180 -> EPSG:{dst} (wbudowany algorytm Gaussa-Krügera)",
        "desc_heights_same": "wysokości: już w {name}, zapisywany jest tylko opis układu",
        "desc_heights": "wysokości: {a} -> {b} przez: {models}",
        "desc_heights_n": "w punkcie 52N 21E: {notes}; zmiana wysokości {shift:+.3f} m",
        "desc_ballpark": "OSTRZEŻENIE: dostępna jest tylko przybliżona transformacja „ballpark” (błędy mogą sięgać metrów); "
                         "prawdopodobnie brakuje siatek przesunięcia układu odniesienia, zob. "
                         "https://proj.org/en/stable/resource_files.html",
        "hname_9650": "PL-KRON86-NH (Kronsztadt'86)",
        "hname_9651": "PL-EVRF2007-NH",
        "hname_ellipsoidal": "wysokość elipsoidalna",
        # ---- conversion log
        "note_no_crs": "  uwaga: plik nie podaje, jakiego układu używa; przyjęto EPSG:{epsg}, tak jak wybrano",
        "data_centre": "  Twoje dane leżą w okolicy: długość {lon:.4f}, szerokość {lat:.4f}. Jeśli to nie jest właściwe miejsce, układ wybrany dla Twojego pliku jest błędny (dla UTM: prawdopodobnie zła strefa).",
        "height_shift_centre": "  W miejscu Twoich danych wysokości zmieniają się o {shift:+.3f} m",
        "points_written": "  przeliczono i zapisano {n:,} punktów w {t:.1f} s [{engine}]",
        "warn_zone": "  ostrzeżenie: Twoje punkty leżą do {km:.0f} km od południka osiowego strefy {zone} układu PL-2000. Dla takich danych lepsza może być inna strefa PL-2000.",
        "no_points_report": "Brak punktów w pliku - nie ma czego raportować.",
        "summary_no_points": "brak punktów",
        # ---- accuracy report
        "acc_title": "DOKŁADNOŚĆ TRANSFORMACJI",
        "acc_horizontal": "  Poziomo (X, Y)",
        "acc_same1": "    - Oba układy mają ten sam układ odniesienia, więc zmienia się tylko odwzorowanie kartograficzne. To ścisła matematyka:",
        "acc_same2": "      nie ma przesunięcia układu odniesienia, a więc i błędu takiego przesunięcia.",
        "acc_rt": "    - Zmierzono na {n} punktach próbnych rozłożonych na cały plik: przeliczenie tam i z powrotem różni się najwyżej o {v:.4f} mm (RMSE {rms:.4f} mm).",
        "acc_cross": "    - Druga, niezależna implementacja odwzorowania Gaussa-Krügera zgadza się z wynikiem do {v:.4f} mm (RMSE {rms:.4f} mm).",
        "acc_sum_same": "poziomo: RMSE {rmse:.2f} mm, błąd nie większy niż {total:.1f} mm (ścisłe przeliczenie)",
        "acc_diff_stated": "    - Układy mają różne układy odniesienia. Dokładność podana dla użytej operacji: {acc:g} m",
        "acc_sum_stated": "poziomo: ok. {acc:g} m (zmiana układu odniesienia, wg rejestru EPSG)",
        "acc_diff_unstated": "    - Układy mają różne układy odniesienia, a rejestr EPSG nie podaje dokładności użytej operacji.",
        "acc_sum_unstated": "poziomo: zmiana układu odniesienia, brak oficjalnie podanej dokładności",
        "acc_operation": "      Operacja: {op}",
        "acc_ballpark": "    - OSTRZEŻENIE: dostępna była tylko przybliżona transformacja „ballpark”; możliwe błędy rzędu metrów.",
        "acc_rt_diff": "    - Przeliczenie tam i z powrotem na {n} punktach próbnych rozłożonych na cały plik różni się najwyżej o "
                       "{v:.4f} mm (RMSE {rms:.4f} mm). To sprawdza spójność liczb, a nie rzeczywistą dokładność zmiany "
                       "układu odniesienia.",
        "acc_heights": "  Wysokości (Z)",
        "acc_h_conv": "    - Przeliczono {a} -> {b} za pomocą: {models}.",
        "acc_h_acc": "    - Dokładność tego przeliczenia wysokości, wg rejestru EPSG dla użytych operacji: {va:.3f} m",
        "acc_sum_h_acc": "wysokości: {va:.3f} m (wg rejestru EPSG)",
        "acc_h_noacc": "    - Nie podano dokładności tych operacji na wysokościach; zobacz dokumentację użytych modeli.",
        "acc_sum_h_noacc": "wysokości: przeliczone modelami wysokości (brak oficjalnie podanej dokładności)",
        "acc_h_unchanged": "    - Bez zmian: te same wartości co w pliku wejściowym, więc dokładność wysokości nie ulega zmianie.",
        "acc_sum_h_unchanged": "wysokości: bez zmian",
        "acc_resolution": "  Rozdzielczość pliku wyjściowego",
        "acc_res_line": "    - Współrzędne są zapisane z krokiem {step:.6g} m (X, Y) i {zs:g} m (Z), więc zapis dodaje "
                        "najwyżej {hxy:.2f} mm w poziomie (RMSE {hrms:.2f} mm) i {hz:.1f} mm w pionie (RMSE {vrms:.2f} mm).",
        "acc_not_included": "  Nieuwzględnione",
        "acc_not_incl_line": "    - Dokładność samej chmury punktów (skaner, GNSS, fotogrametria ...) - przenosi się bez zmian.",
        "acc_plain_res_hint": "Aby to zmniejszyć, wybierz drobniejszą „Dokładność zapisu współrzędnych” (np. 1 mm).",
        "acc_res_line_z0": "    - Współrzędne są zapisane z krokiem {step:.6g} m (X, Y), więc zapis dodaje najwyżej {hxy:.2f} mm "
                           "w poziomie (RMSE {hrms:.2f} mm). Wysokości są kopiowane dokładnie bez zmian, więc zapis nie dodaje nic w pionie.",
        "acc_plain_title": "W SKRÓCIE",
        "acc_details": "SZCZEGÓŁY",
        "acc_plain_same": "Samo przeliczenie jest ścisłe. Oba układy opierają się na tym samym układzie odniesienia (datum), więc zmienia się tylko odwzorowanie kartograficzne - to czysta matematyka. Program zmierzył jej błąd: {v:.4f} mm. Zapis liczb z krokiem {step:g} m zaokrągla każdy punkt najwyżej o {hxy:.2f} mm. Wynik: błąd przeliczenia to RMSE {rmse:.2f} mm w poziomie (największy możliwy błąd: {total:.1f} mm) - Twoje punkty leżą we właściwym miejscu.",
        "acc_plain_diff_stated": "Oba układy opierają się na różnych układach odniesienia (datum), więc przeliczenie nie może być ścisłe: jego dokładność wynosi ok. {acc:g} m (wartość z oficjalnego katalogu EPSG). Zapis liczb dodaje najwyżej {hxy:.2f} mm. To orientacyjna wartość opublikowanej transformacji, a nie RMSE: rzeczywisty błąd można zmierzyć tylko na własnych punktach o znanych współrzędnych (przycisk „Sprawdź wynik na moich punktach”).",
        "acc_plain_diff_unstated": "Oba układy opierają się na różnych układach odniesienia (datum), a oficjalny katalog EPSG nie podaje dokładności tego przeliczenia. Może ona wynosić od kilku centymetrów do metrów. Aby ją zmierzyć, użyj „Sprawdź wynik na moich punktach”.",
        "acc_ballpark_plain": "OSTRZEŻENIE: dostępna była tylko przybliżona transformacja; możliwe błędy rzędu metrów.",
        "acc_plain_h_unchanged": "Wysokości (Z) nie zostały zmienione - są dokładnie takie jak w Twoim pliku.",
        "acc_plain_h_conv": "Wysokości przeliczono za pomocą: {models}. Dokładność tego kroku: {va:.3f} m (oficjalny katalog EPSG).",
        "acc_plain_h_noacc": "Wysokości przeliczono za pomocą: {models}. Oficjalny katalog EPSG nie podaje dokładności tego kroku (zobacz dokumentację modeli).",
        "acc_plain_not": "Uwaga: to tylko dokładność samego przeliczenia. Nie uwzględniono, jak dokładny był Twój pierwotny pomiar (skaner, GNSS, fotogrametria - zwykle kilka centymetrów lub więcej).",
        # ---- height diagnosis
        "dh_n": "Wysokość quasi-geoidy N w tym miejscu: {e:.2f} m (EVRF2007), {k:.2f} m (Kronsztadt'86)",
        "dh_raw": "Surowa różnica (wzorzec - chmura): {d:+.2f} m",
        "dh_l_evrf": "już w PL-EVRF2007-NH (przeliczenie wysokości niepotrzebne)",
        "dh_l_kron": "w układzie PL-KRON86-NH (Kronsztadt'86)",
        "dh_l_ell": "elipsoidalne",
        "dh_if": "Jeśli wysokości są {label}:",
        "dh_row": "     przeliczona wysokość {z:9.2f} m, różni się od wzorca o {d:+8.2f} m",
        "dh_best": "NAJLEPSZE DOPASOWANIE (w granicach 1 m): wysokości są {label}",
        "dh_closest": "Najbliższe: wysokości są {label}, ale nadal różnica wynosi {err:.1f} m - sprawdź wartość wzorcową i położenie.",
        "dh_none": "Żadna z trzech możliwości nie pasuje (najbliższa nadal różni się o {err:.1f} m). Efekty geoidy w Polsce "
                   "to tylko ok. 25-45 m, więc wysokości w pliku są prawdopodobnie innego rodzaju: względne (od terenu / "
                   "punktu startu), w innych jednostkach lub w innym układzie odniesienia - albo błędna jest wartość "
                   "wzorcowa. Porównaj surową różnicę powyżej z wysokością terenu, 2 x N lub współczynnikiem jednostek (3,28).",
        # ---- check with known points
        "kp_title": "SPRAWDZENIE NA PUNKTACH KONTROLNYCH",
        "kp_setup": "Z EPSG:{src} do EPSG:{dst}; wysokości: {h}",
        "kp_h_conv": "przeliczone {a} -> {b}",
        "kp_h_not": "nieprzeliczane",
        "kp_header": "Punkt     dE [mm]     dN [mm]   poziomo [mm]       dZ [mm]",
        "kp_max": "Największa różnica pozioma: {max:.2f} mm   |   RMS: {rms:.2f} mm",
        "kp_hmax": "Największa różnica wysokości: {v:.3f} m   |   RMSE: {rms:.3f} m",
        "kp_h_unconverted": "Wysokości porównano bez przeliczenia (w ustawieniach wysokości nie są zmieniane).",
        "kp_h_bad": "Wysokości różnią się nawet o {v:.2f} m. Jeśli wysokości wzorcowe są w innym układzie wysokości niż "
                    "zakładany, użyj przycisku „Jaki układ wysokości mają moje dane?”.",
        "kp_geo_note": "Różnice w stopniach przeliczono na metry w przybliżeniu.",
        "kp_match": "ZGODNE: program odtwarza Twoje punkty kontrolne z dokładnością do {v:.1f} mm.",
        "kp_close": "BLISKO: największa różnica pozioma wynosi {v:.1f} mm ({cm:.1f} cm). Jest to prawdopodobne, jeśli "
                    "współrzędne wzorcowe są zaokrąglone lub mniej dokładne albo następuje zmiana układu odniesienia.",
        "kp_small": "MAŁE RÓŻNICE: do {v:.2f} m. Wiarygodne tylko przy zmianie układu odniesienia lub mniej dokładnych "
                    "punktach wzorcowych - porównaj z dokładnością podaną w raporcie.",
        "kp_mismatch": "NIEZGODNE: największa różnica pozioma wynosi {v:.2f} m. Sprawdź wybrane układy (strefa PL-2000, "
                       "strefa UTM), kolejność współrzędnych oraz to, czy punkty wzorcowe naprawdę są w podanym układzie.",
        "kp_hint_order": "Podpowiedź: punkty zgadzają się, gdy współrzędne odczytać w drugiej kolejności ({order}) - "
                         "zmień ustawienie kolejności i sprawdź ponownie.",
        "kp_order_ne": "północ, wschód (X, Y)",
        "kp_order_en": "wschód, północ",
        "kp_parse_nonum": "wiersz {n}: to nie jest liczba: {text}",
        "kp_parse_count": "wiersz {n}: oczekiwano 4 lub 6 liczb, znaleziono {k}: {text}",
        # ---- find the height system from a known place
        "hf_place": "Miejsce: X {x:,.2f}, Y {y:,.2f} (w EPSG:{epsg}) = długość {lon:.5f}, szerokość {lat:.5f}",
        "hf_found": "Znaleziono {n:,} punktów Twojego pliku w promieniu {r:g} m od tego miejsca. Wysokość Twojej chmury punktów "
                    "tam: {z:.2f} m (na podstawie: {basis}; punkty mieszczą się w zakresie od {zmin:.2f} do {zmax:.2f} m).",
        "hf_basis_ground": "punktów gruntu (klasa 2)",
        "hf_basis_lowest": "najniższych 10 % punktów (plik nie ma klasy gruntu)",
        "hf_none": "W promieniu {r:g} m od tego miejsca nie ma żadnych punktów Twojego pliku. Sprawdź liczby (i ich kolejność: "
                   "najpierw wschód czy najpierw północ) albo spróbuj większego promienia.",
        # ---- software versions
        "sv_title": "OPROGRAMOWANIE",
        "sv_program": "Program",
        "sv_system": "System operacyjny",
        "sv_laz": "Obsługa LAZ",
        "sv_epsg": "Baza EPSG",
        "sv_grids": "Użyte siatki transformacyjne",
        "sv_none": "brak",
        "sv_not_installed": "niezainstalowane",
        "sv_line": "Oprogramowanie: program {program} | Python {python} | laspy {laspy} | pyproj {pyproj} (PROJ {proj})",
        "map_link": "  mapa: {url}",
        "err_grids_missing_egm": "na tym komputerze brakuje globalnego modelu wysokości {name}: sprawdzenie w punkcie 52N 21E dało {n:.2f} m zamiast ok. 30-35 m. Zezwól na pobranie modelu (okno: zaznacz pole w kroku 4; skrypt: --download-grids) albo zainstaluj go raz poleceniem:  pyproj sync --source-id us_nga",
        "err_outside_poland": "Twoje dane leżą na długości {lon:.3f}, szerokości {lat:.3f} - poza Polską. Program jest przeznaczony tylko dla Polski, więc wybrany układ wejściowy jest niemal na pewno zły (sprawdź układ, strefę i kolejność X/Y). W skrypcie można to obejść opcją --allow-outside-poland.",
        "note_vertical_kept": "  wysokości bez zmian - układ wysokości zapisany w pliku zostaje zachowany w wyniku: {name}",
        "model_gugik": "quasi-geoida GUGiK",
        "model_egm": "globalny model {name}",
        "hname_3855": "EGM2008",
        "hname_5773": "EGM96",
        "acc_plain_h_egm": "Wysokości {name} zamieniono z powrotem na elipsoidalne tym samym modelem globalnym. Jest to ścisłe tylko wtedy, gdy odbiornik lub dron naprawdę użył {name} (drony DJI zwykle używają EGM96); przy złym modelu wysokości mogą się różnić o kilka decymetrów (w Polsce EGM96 i EGM2008 różnią się nawet o ok. 0,5 m).",
        "kp_rmse_xy": "RMSE: X {x:.2f} mm   |   Y {y:.2f} mm",
    },
}


def set_language(code):
    """Language of messages and reports: 'en' or 'pl'."""
    global LANG
    LANG = code if code in MSG else "en"


class _Formatter(string.Formatter):
    """Like str.format, but Polish numbers get a (non-breaking) space as the thousands separator: 20 000, not 20,000
    (in Polish a comma is a decimal sign, so '20,000' would be misread)."""

    def format_field(self, value, format_spec):
        text = super().format_field(value, format_spec)
        if LANG == "pl" and "," in format_spec:
            text = text.replace(",", "\u00a0")
        return text


_FORMATTER = _Formatter()


def msg(key, **kw):
    text = MSG.get(LANG, {}).get(key) or MSG["en"][key]
    return _FORMATTER.vformat(text, (), kw) if kw else text


def hname(key):
    """Name of a height system (9650, 9651 or 'ellipsoidal') in the current language."""
    return msg(f"hname_{key}")


# --------------------------------------------------------------------------- #
# Coordinate systems
# --------------------------------------------------------------------------- #
# zone -> (EPSG code, central meridian [deg])
PL2000_ZONES = {5: (2176, 15.0), 6: (2177, 18.0), 7: (2178, 21.0), 8: (2179, 24.0)}

PL2000_BY_EPSG = {epsg: (zone, cm) for zone, (epsg, cm) in PL2000_ZONES.items()}

# Height systems supported for height conversion
HEIGHT_NAMES = {9650: "PL-KRON86-NH (Kronsztadt'86)", 9651: "PL-EVRF2007-NH", "ellipsoidal": "ellipsoidal height",
                3855: "EGM2008 height", 5773: "EGM96 height"}
# Height systems that can be WRITTEN to the output file
HEIGHT_TARGETS = (9651, 9650, "ellipsoidal")

# EPSG compound CRSs "ETRF2000-PL + <height system>"; the GUGiK quasi-geoid operations are registered for these
_GEOID_COMPOUND = {9650: 9656, 9651: 9657}
# Global height models (EGM2008, EGM96; used e.g. by drones). Heights above the WGS 84 ellipsoid: EPSG -> "WGS 84 + model"
_EGM_COMPOUND = {3855: "EPSG:4326+3855", 5773: "EPSG:4326+5773"}

# Poland with a margin of about 1 degree (lon_min, lat_min, lon_max, lat_max): the program is meant only for Poland
POLAND_BBOX = (13.0, 48.0, 25.0, 55.5)

ACCURACY_SAMPLE = 20_000     # points taken evenly from the WHOLE file for the accuracy report

GRS80_A = 6378137.0
GRS80_F = 1.0 / 298.257222101

INT32_MAX = 2**31 - 1

AUTHOR = "Hubert Sybilski"
AUTHOR_EMAIL = "hubert.sybilski@wat.edu.pl"
COPYRIGHT = f"\u00a9 2026 {AUTHOR} - {AUTHOR_EMAIL}"
VERSION = "1.1.0"
VERSION_DATE = "2026-12-11"


class ConversionError(Exception):
    pass


class ConversionCancelled(Exception):
    """Raised when the user cancels a running conversion."""


class TransverseMercator:
    """Ellipsoidal transverse Mercator (Gauss-Krueger) using Krueger's n-series.

    Truncated at n^4: the error is far below 0.1 mm for GRS80 within +/-6 deg
    of the central meridian. Vectorised with numpy.
    """

    def __init__(self, a, f, lat0, lon0, k0, fe, fn):
        n = f / (2.0 - f)
        n2, n3, n4 = n**2, n**3, n**4
        self.e = math.sqrt(f * (2.0 - f))
        self.A = a / (1.0 + n) * (1.0 + n2 / 4.0 + n4 / 64.0)
        self.alpha = (
            n / 2 - 2 * n2 / 3 + 5 * n3 / 16 + 41 * n4 / 180,
            13 * n2 / 48 - 3 * n3 / 5 + 557 * n4 / 1440,
            61 * n3 / 240 - 103 * n4 / 140,
            49561 * n4 / 161280,
        )
        self.beta = (
            n / 2 - 2 * n2 / 3 + 37 * n3 / 96 - n4 / 360,
            n2 / 48 + n3 / 15 - 437 * n4 / 1440,
            17 * n3 / 480 - 37 * n4 / 840,
            4397 * n4 / 161280,
        )
        self.lon0, self.k0, self.fe, self.fn = lon0, k0, fe, fn
        chi0 = self._conformal_lat(np.radians(lat0))
        self.xi0 = chi0 + sum(a_j * np.sin(2 * j * chi0) for j, a_j in enumerate(self.alpha, 1))

    def _conformal_lat(self, phi):
        return np.arctan(np.sinh(np.arcsinh(np.tan(phi)) - self.e * np.arctanh(self.e * np.sin(phi))))

    def forward(self, lon_deg, lat_deg):
        """(lon, lat) in degrees -> (easting, northing) in metres."""
        phi = np.radians(np.asarray(lat_deg, dtype=np.float64))
        dlam = np.radians(np.asarray(lon_deg, dtype=np.float64) - self.lon0)
        t = np.tan(self._conformal_lat(phi))
        xi1 = np.arctan2(t, np.cos(dlam))
        eta1 = np.arcsinh(np.sin(dlam) / np.sqrt(t * t + np.cos(dlam) ** 2))
        xi, eta = xi1.copy(), eta1.copy()
        for j, a_j in enumerate(self.alpha, 1):
            xi += a_j * np.sin(2 * j * xi1) * np.cosh(2 * j * eta1)
            eta += a_j * np.cos(2 * j * xi1) * np.sinh(2 * j * eta1)
        k0A = self.k0 * self.A
        return self.fe + k0A * eta, self.fn + k0A * (xi - self.xi0)

    def inverse(self, easting, northing):
        """(easting, northing) in metres -> (lon, lat) in degrees."""
        k0A = self.k0 * self.A
        xi = (np.asarray(northing, dtype=np.float64) - self.fn) / k0A + self.xi0
        eta = (np.asarray(easting, dtype=np.float64) - self.fe) / k0A
        xi1, eta1 = xi.copy(), eta.copy()
        for j, b_j in enumerate(self.beta, 1):
            xi1 -= b_j * np.sin(2 * j * xi) * np.cosh(2 * j * eta)
            eta1 -= b_j * np.cos(2 * j * xi) * np.sinh(2 * j * eta)
        chi = np.arcsin(np.sin(xi1) / np.cosh(eta1))
        dlam = np.arctan2(np.sinh(eta1), np.cos(xi1))
        psi = np.arcsinh(np.tan(chi))
        phi = chi
        for _ in range(8):  # converges to ~1e-15 rad
            phi = np.arctan(np.sinh(psi + self.e * np.arctanh(self.e * np.sin(phi))))
        return np.degrees(dlam) + self.lon0, np.degrees(phi)


def _linear_unit_code(crs) -> int:
    """GeoTIFF linear-unit code of a projected CRS (metre / foot / US survey foot)."""
    factor = crs.axis_info[0].unit_conversion_factor
    for code, ref in ((9001, 1.0), (9002, 0.3048), (9003, 1200 / 3937)):
        if abs(factor - ref) < 1e-9:
            return code
    raise ConversionError(msg("err_unit", factor=factor))


def _parse_vertical(value):
    """None | 9650 | 9651 | 3855 | 5773 | "ellipsoidal" (also as text) -> None / int / "ellipsoidal"."""
    if value in (None, "", 0):
        return None
    if isinstance(value, str):
        value = value.strip()
        if value.lower() == "ellipsoidal":
            return "ellipsoidal"
    try:
        return int(value)
    except ValueError:
        raise ConversionError(msg("err_vertical_invalid", value=value))


class CoordTransformer:
    """Callable converting (x, y) arrays between two EPSG coordinate reference systems (meant for data in Poland).

    x, y are easting/northing for a projected CRS and lon/lat in degrees for a geographic CRS. Any EPSG pair works
    with pyproj; without pyproj only EPSG:2180 -> PL-2000 (EPSG:2176-2179) is available (built-in Gauss-Krueger).

    """

    def __init__(self, src_epsg: int = 2180, dst_epsg: int = 2178, engine: str = "auto",
                 src_vertical=None, dst_vertical=None, download_grids: bool = False):
        self.src_epsg, self.dst_epsg = int(src_epsg), int(dst_epsg)
        zone_info = PL2000_BY_EPSG.get(self.dst_epsg)
        self.zone = zone_info[0] if zone_info else None
        self.false_easting = zone_info[0] * 1_000_000 + 500_000 if zone_info else None
        self.src_geographic = self.dst_geographic = False
        self.dst_unit_code = 9001
        self.description, self.ballpark = "", False
        self.same_datum, self.pj_accuracy, self.operation = True, None, ""   # same_datum: only the map projection changes
        self._pj = None
        self._ll = None
        self._dst_crs = None
        self._geoid = None           # {height system: transformer "ellipsoidal height -> that height system"}
        self._dst_compound = None
        self.height_models = ""      # models used for the heights, as text for the report
        self.src_vertical = _parse_vertical(src_vertical)
        self.dst_vertical = _parse_vertical(dst_vertical)
        builtin_ok = self.src_epsg == 2180 and zone_info is not None

        if engine in ("auto", "pyproj"):
            try:
                import pyproj
            except ImportError:
                if engine == "pyproj" or not builtin_ok:
                    raise ConversionError(msg("err_pyproj_required"))
            else:
                if download_grids:
                    from pyproj import network
                    network.set_network_enabled(True)   # fetch missing transformation grids from cdn.proj.org
                try:
                    src_crs = pyproj.CRS.from_epsg(self.src_epsg)
                    dst_crs = pyproj.CRS.from_epsg(self.dst_epsg)
                except pyproj.exceptions.CRSError as e:
                    raise ConversionError(msg("err_unknown_epsg", e=e))
                for crs, code in ((src_crs, self.src_epsg), (dst_crs, self.dst_epsg)):
                    if not (crs.is_projected or crs.is_geographic):
                        raise ConversionError(msg("err_not_proj_geo", code=code))
                self._dst_crs = dst_crs
                self.src_geographic, self.dst_geographic = src_crs.is_geographic, dst_crs.is_geographic
                if self.dst_geographic:
                    if abs(dst_crs.axis_info[0].unit_conversion_factor - math.pi / 180) > 1e-9:
                        raise ConversionError(msg("err_geo_degrees"))
                else:
                    self.dst_unit_code = _linear_unit_code(dst_crs)
                self._pj = self._make(pyproj, src_crs, dst_crs)
                if not self.src_geographic:
                    self._ll = pyproj.Transformer.from_crs(src_crs, "EPSG:4326", always_xy=True)
                self.engine = "pyproj"
                self.operation = self._pj.description
                self.pj_accuracy = getattr(self._pj, "accuracy", -1)
                self._probe_operation(pyproj, src_crs)
                self.description = f"{src_crs.name} (EPSG:{self.src_epsg}) -> {dst_crs.name} (EPSG:{self.dst_epsg})"
                self.description += "\n  " + msg("desc_operation", op=self.operation)
                try:
                    self.same_datum = bool(src_crs.geodetic_crs == dst_crs.geodetic_crs)
                    if not self.same_datum:
                        self.same_datum = src_crs.datum is not None and bool(src_crs.datum == dst_crs.datum)
                except Exception:
                    self.same_datum = False
                acc = self.pj_accuracy
                if acc is not None and acc >= 0:
                    self.description += msg("desc_accuracy", acc=acc)

        if self._pj is None:
            if not builtin_ok:
                raise ConversionError(msg("err_builtin_only"))
            cm = zone_info[1]
            self.engine = "builtin"
            self._src = TransverseMercator(GRS80_A, GRS80_F, 0.0, 19.0, 0.9993, 500_000.0, -5_300_000.0)
            self._dst = TransverseMercator(GRS80_A, GRS80_F, 0.0, cm, 0.999923, self.false_easting, 0.0)
            self.description = msg("desc_builtin", dst=self.dst_epsg)

        if bool(self.src_vertical) != bool(self.dst_vertical):
            raise ConversionError(msg("err_vertical_both"))
        if self.dst_vertical:
            if self._pj is None:
                raise ConversionError(msg("err_heights_need_pyproj"))
            self._setup_vertical()

    # ---- horizontal ------------------------------------------------------------------------------
    @staticmethod
    def _make(pyproj, src, dst):
        """Transformer src -> dst. only_best: if the best operation needs a grid that is missing, PROJ reports an
        error instead of silently using a worse ('ballpark') operation for some or all points."""
        try:
            return pyproj.Transformer.from_crs(src, dst, always_xy=True, only_best=True)
        except (TypeError, NotImplementedError):      # pyproj < 3.4 or PROJ < 9.2: option not available
            return pyproj.Transformer.from_crs(src, dst, always_xy=True)

    def _probe_operation(self, pyproj, src_crs):
        """Transform one point in the middle of Poland, so that PROJ tells which operation it really uses. When there
        are several candidate operations (e.g. for PL-1965), PROJ only chooses one at the first transformation."""
        try:
            px, py = pyproj.Transformer.from_crs("EPSG:4326", src_crs, always_xy=True).transform(19.4, 52.1)
            self._pj.transform(px, py)
        except Exception:
            return
        self.note_operation()

    def note_operation(self):
        """Take the description and accuracy of the operation PROJ used last (keeps the old values if PROJ cannot
        tell). Called after the probe and again after transforming the sample of the real data."""
        if self._pj is None:
            return
        try:
            op = self._pj.get_last_used_operation()            # pyproj >= 3.4
        except Exception:
            op = self._pj
        desc = str(getattr(op, "description", "") or "")
        if not desc or "unavailable until" in desc:
            return
        self.operation = desc
        acc = getattr(op, "accuracy", -1)
        self.pj_accuracy = acc if acc is not None else -1
        self.ballpark = "ballpark" in desc.lower()

    # ---- heights ------------------------------------------------------------------------------------
    def _setup_vertical(self):
        """Height conversion, one explicit step per height system, always through the ellipsoidal height h (GRS80):

            height in system A --(+N_A)--> h --(-N_B)--> height in system B

        N is the (quasi-)geoid height, roughly 25-45 m in Poland: the GUGiK quasi-geoid models for PL-KRON86-NH and
        PL-EVRF2007-NH, and the global models EGM2008 / EGM96 for heights from drones and GNSS receivers. Doing the
        steps separately, instead of letting PROJ pick a chain, makes every step checkable.
        """
        import pyproj

        src, dst = self.src_vertical, self.dst_vertical
        if src not in HEIGHT_NAMES or dst not in HEIGHT_TARGETS:
            raise ConversionError(msg("err_height_supported"))
        if isinstance(dst, int):
            try:
                self._dst_compound = pyproj.CRS.from_user_input(f"EPSG:{self.dst_epsg}+{dst}")
            except pyproj.exceptions.ProjError as e:
                raise ConversionError(msg("err_cannot_build_target", e=e))
        if src == dst:
            self.description += "\n  " + msg("desc_heights_same", name=hname(dst))
            return
        geoid = {}
        try:
            for c in {src, dst} - {"ellipsoidal"}:
                if c in _GEOID_COMPOUND:
                    geoid[c] = pyproj.Transformer.from_crs("EPSG:9701", f"EPSG:{_GEOID_COMPOUND[c]}", always_xy=True)
                else:
                    geoid[c] = pyproj.Transformer.from_crs("EPSG:4979", _EGM_COMPOUND[c], always_xy=True)
        except pyproj.exceptions.ProjError as e:
            raise ConversionError(msg("err_proj_old", e=e))
        self._geoid = geoid

        # Probe a point in Poland and refuse implausible numbers instead of writing wrong heights.
        notes = []
        for c, t in geoid.items():
            n = 100.0 - float(t.transform(21.0, 52.0, 100.0)[2])
            if not 15.0 < n < 60.0:
                self._geoid = None
                raise ConversionError(msg("err_grids_missing" if c in _GEOID_COMPOUND else "err_grids_missing_egm",
                                          n=n, name=hname(c)))
            notes.append(f"N({hname(c)}) = {n:.2f} m")
        shift = self.vertical_shift_at(21.0, 52.0)
        if "ellipsoidal" not in (src, dst):
            limit = 1.0 if (src in _GEOID_COMPOUND and dst in _GEOID_COMPOUND) else 2.0
            if abs(shift) > limit:
                self._geoid = None
                raise ConversionError(msg("err_height_implausible", shift=shift, a=hname(src), b=hname(dst)))
        models = []
        if any(c in _GEOID_COMPOUND for c in geoid):
            models.append(msg("model_gugik"))
        models += [msg("model_egm", name=hname(c)) for c in (3855, 5773) if c in geoid]
        self.height_models = ", ".join(models)
        self.description += ("\n  " + msg("desc_heights", a=hname(src), b=hname(dst), models=self.height_models)
                             + "\n  " + msg("desc_heights_n", notes=", ".join(notes) or "-", shift=shift))

    @property
    def has_vertical(self) -> bool:
        return self._geoid is not None

    def _heights(self, lon, lat, z):
        src, dst = self.src_vertical, self.dst_vertical
        lon, lat, z = (np.asarray(a, dtype=np.float64) for a in (lon, lat, z))
        if src == "ellipsoidal":
            h = z
        else:
            h = np.asarray(self._geoid[src].transform(lon, lat, z, direction="INVERSE")[2], dtype=np.float64)
        if dst == "ellipsoidal":
            return np.asarray(h, dtype=np.float64)
        return np.asarray(self._geoid[dst].transform(lon, lat, h)[2], dtype=np.float64)

    def grids_used(self):
        """Names of the transformation grid files used by the PROJ operations (empty list if none or unknown)."""
        names = []
        for t in [self._pj] + list((self._geoid or {}).values()):
            try:
                definition = str(t.definition)
            except Exception:
                continue
            for group in re.findall(r"\+(?:grids|file)=(\S+)", definition):
                for name in group.split(","):
                    name = name.lstrip("@")
                    if name and name != "null" and name not in names:
                        names.append(name)
        return names

    def vertical_accuracy_m(self):
        """Combined accuracy (m) of the height operations as stated by PROJ, or None if PROJ states none."""
        if not self._geoid:
            return None
        values = [float(getattr(t, "accuracy", -1)) for t in self._geoid.values()]
        if any(v < 0 for v in values):
            return None
        return math.sqrt(sum(v * v for v in values))

    def vertical_shift_at(self, lon: float, lat: float) -> float:
        """Change of height (new - old) at a position, in metres."""
        return float(self._heights(np.array([lon]), np.array([lat]), np.array([100.0]))[0]) - 100.0

    def vertical(self, x, y, z):
        """New heights for points whose x, y are given in the SOURCE horizontal CRS."""
        lon, lat = self.to_lonlat(x, y)
        nz = self._heights(np.asarray(lon, dtype=np.float64), np.asarray(lat, dtype=np.float64),
                           np.asarray(z, dtype=np.float64))
        if not np.isfinite(nz).all():
            raise ConversionError(msg("err_outside_area"))
        return nz

    def describe(self) -> str:
        text = self.description
        if self.ballpark:
            text += "\n  " + msg("desc_ballpark")
        return text

    # ---- transformation -------------------------------------------------------------------------------
    def __call__(self, x, y):
        if self._pj is not None:
            nx, ny = self._pj.transform(x, y)
        else:
            nx, ny = self._dst.forward(*self._src.inverse(x, y))
        nx, ny = np.asarray(nx, dtype=np.float64), np.asarray(ny, dtype=np.float64)
        if not (np.isfinite(nx).all() and np.isfinite(ny).all()):
            raise ConversionError(msg("err_nonfinite", epsg=self.src_epsg))
        return nx, ny

    def to_lonlat(self, x, y):
        """Source-CRS coordinates -> approximate lon/lat in degrees (sanity checks, height models)."""
        if self.src_geographic:
            return np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64)
        if self._ll is not None:
            return self._ll.transform(x, y)
        return self._src.inverse(x, y)

    def inverse(self, x, y):
        """Target CRS -> source CRS (used for verification)."""
        if self._pj is not None:
            return self._pj.transform(x, y, direction="INVERSE")
        return self._src.forward(*self._dst.inverse(x, y))

    def wkt(self, vertical=None) -> str:
        """WKT1 definition of the target CRS (needed for LAS 1.4 point formats 6-10). With `vertical` (EPSG code of
        a height system) a compound CRS "target + height system" is written."""
        if self._dst_crs is not None:
            crs = self._dst_crs
            if vertical:
                try:
                    import pyproj
                    crs = pyproj.CRS.from_user_input(f"EPSG:{self.dst_epsg}+{int(vertical)}")
                except Exception:
                    crs = self._dst_crs
            return crs.to_wkt("WKT1_GDAL")
        cm = PL2000_BY_EPSG[self.dst_epsg][1]
        return (
            f'PROJCS["ETRF2000-PL / CS2000/{cm:g}",'
            'GEOGCS["ETRF2000-PL",DATUM["ETRF2000-PL",SPHEROID["GRS 1980",6378137,298.257222101]],'
            'PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433]],'
            'PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],'
            f'PARAMETER["central_meridian",{cm:g}],PARAMETER["scale_factor",0.999923],'
            f'PARAMETER["false_easting",{self.false_easting}],PARAMETER["false_northing",0],'
            f'UNIT["metre",1],AUTHORITY["EPSG","{self.dst_epsg}"]]'
        )


# --------------------------------------------------------------------------- #
# LAS header / CRS record handling
# --------------------------------------------------------------------------- #
def _crs_epsg(crs):
    """EPSG code of a pyproj CRS, or None. Also works for WKT1 without the axis order (as GDAL and this program
    write EPSG:2176-2180, whose EPSG axis order is northing first - pyproj alone then does not identify them)."""
    if crs is None:
        return None
    try:
        code = crs.to_epsg(min_confidence=70)
    except Exception:
        code = None
    if code is None:
        try:
            ident = crs.to_json_dict().get("id") or {}
            if str(ident.get("authority", "")).upper() == "EPSG":
                code = int(ident["code"])
        except Exception:
            code = None
    return code


def detect_source_epsg(header):
    """Return the EPSG code stored in the file, or None if absent/unidentifiable."""
    try:
        crs = header.parse_crs()
        if crs is None:
            return None
        if crs.is_compound:
            crs = crs.sub_crs_list[0]
        return _crs_epsg(crs)
    except Exception:
        return None


def _geokey(header, key):
    """Value of one GeoTIFF key (stored directly in the key directory), or None."""
    for vlr in header.vlrs:
        for entry in getattr(vlr, "geo_keys", None) or ():
            if int(entry.id) == key and int(entry.tiff_tag_location) == 0:
                return int(entry.value_offset)
    return None


def detect_vertical_epsg(header):
    """EPSG code of the height system recorded in the file, or None: from a compound CRS in the WKT, or from the
    GeoTIFF key VerticalCSTypeGeoKey (4096), which laspy's parse_crs() ignores."""
    try:
        crs = header.parse_crs()
        if crs is not None and crs.is_compound:
            for sub in crs.sub_crs_list:
                if getattr(sub, "is_vertical", False):
                    code = _crs_epsg(sub)
                    if code:
                        return code
    except Exception:
        pass
    try:
        code = _geokey(header, 4096)
    except Exception:
        return None
    return code if code and code not in (0, 32767) else None


def _vertical_name(code):
    return hname(code) if code in HEIGHT_NAMES else f"EPSG:{code}"


def build_crs_vlrs(tf: "CoordTransformer", use_wkt: bool, keep_vertical=None):
    """GeoTIFF-key VLR (LAS 1.0-1.4, PDRF 0-5) or WKT VLR (required for PDRF 6-10).

    keep_vertical: EPSG code of the height system recorded in the INPUT file; written to the output when the heights
    are not converted (so this information is not lost)."""
    vertical = tf.dst_vertical if tf.dst_vertical else keep_vertical
    if not isinstance(vertical, int):
        vertical = None                   # ellipsoidal heights: no separate height system to record
    if use_wkt:
        return laspy.VLR("LASF_Projection", 2112, "OGC WKT", tf.wkt(vertical).encode("ascii", "replace") + b"\x00")
    if tf.dst_epsg > 65535:
        raise ConversionError(msg("err_geotiff_code"))
    if tf.dst_geographic:
        keys = [
            (1024, 0, 1, 2),              # GTModelTypeGeoKey      = ModelTypeGeographic
            (1025, 0, 1, 1),              # GTRasterTypeGeoKey     = RasterPixelIsArea
            (2048, 0, 1, tf.dst_epsg),    # GeographicTypeGeoKey   = EPSG code
            (2054, 0, 1, 9102),           # GeogAngularUnitsGeoKey = degree
        ]
    else:
        keys = [
            (1024, 0, 1, 1),                  # GTModelTypeGeoKey      = ModelTypeProjected
            (1025, 0, 1, 1),                  # GTRasterTypeGeoKey     = RasterPixelIsArea
            (3072, 0, 1, tf.dst_epsg),        # ProjectedCSTypeGeoKey  = EPSG code
            (3076, 0, 1, tf.dst_unit_code),   # ProjLinearUnitsGeoKey  = metre / foot / US foot
        ]
    if vertical:
        keys += [
            (4096, 0, 1, vertical),           # VerticalCSTypeGeoKey   = EPSG code of the height system
            (4099, 0, 1, 9001),               # VerticalUnitsGeoKey    = metre
        ]
    data = struct.pack("<4H", 1, 1, 0, len(keys)) + b"".join(struct.pack("<4H", *k) for k in keys)
    return laspy.VLR("LASF_Projection", 34735, "GeoKeyDirectoryTag", data)


def replace_crs_records(header, tf: CoordTransformer, keep_vertical=None):
    """Drop every existing CRS VLR/EVLR (GeoTIFF + WKT) and add the target CRS."""
    for records in (header.vlrs, getattr(header, "evlrs", None)):
        if records:
            for i in reversed(range(len(records))):
                if records[i].user_id == "LASF_Projection":
                    del records[i]
    use_wkt = header.point_format.id >= 6
    header.vlrs.append(build_crs_vlrs(tf, use_wkt, keep_vertical))
    try:
        header.global_encoding.wkt = use_wkt
    except AttributeError:
        pass


# --------------------------------------------------------------------------- #
# File conversion
# --------------------------------------------------------------------------- #
def transformed_chunks(reader, tf, chunk_size, swap_in=False, swap_out=False, cancel=None):
    """Yield (points, X_to_store, Y_to_store, new_Z or None).

    swap_in : the input file stores northing in X and easting in Y (Polish geodetic order)
    swap_out: write northing to X and easting to Y (Polish geodetic order)
    """
    for pts in reader.chunk_iterator(chunk_size):
        if cancel is not None and cancel.is_set():
            raise ConversionCancelled(msg("cancelled"))
        x, y = np.asarray(pts.x), np.asarray(pts.y)
        if swap_in:
            x, y = y, x
        easting, northing = tf(x, y)
        nz = tf.vertical(x, y, pts.z) if tf.has_vertical else None
        yield (pts, northing, easting, nz) if swap_out else (pts, easting, northing, nz)


def _rms(values):
    """Root mean square (RMSE when the values are errors)."""
    values = np.asarray(values, dtype=np.float64)
    return float(np.sqrt(np.mean(values * values))) if values.size else 0.0


def accuracy_report(tf, sx, sy, scales, max_points=ACCURACY_SAMPLE):
    """Measure and describe how accurate the transformation is. Returns (lines, one-line summary).

    sx, sy : source coordinates of a sample of the points, spread over the WHOLE file (in the source CRS)
    scales : X/Y/Z scale factors of the output file (they limit the resolution of the stored numbers)
    The measured numbers are given as the largest error and as RMSE (root mean square error).
    """
    sx, sy = np.asarray(sx, dtype=np.float64), np.asarray(sy, dtype=np.float64)
    if len(sx) > max_points:
        idx = np.linspace(0, len(sx) - 1, max_points).astype(int)
        sx, sy = sx[idx], sy[idx]
    nx, ny = tf(sx, sy)
    tf.note_operation()                  # the operation PROJ really used for these points
    rx, ry = tf.inverse(nx, ny)
    src_to_mm = (111_320.0 if tf.src_geographic else 1.0) * 1000.0      # degrees ~ 111 km
    d_rt = np.hypot(np.asarray(rx, dtype=np.float64) - sx, np.asarray(ry, dtype=np.float64) - sy) * src_to_mm
    round_trip, rt_rms = float(d_rt.max()), _rms(d_rt)

    cross = cross_rms = None             # independent check against the built-in Gauss-Krueger code
    if tf.engine == "pyproj" and tf.src_epsg == 2180 and tf.dst_epsg in PL2000_BY_EPSG:
        a = TransverseMercator(GRS80_A, GRS80_F, 0.0, 19.0, 0.9993, 500_000.0, -5_300_000.0)
        b = TransverseMercator(GRS80_A, GRS80_F, 0.0, PL2000_BY_EPSG[tf.dst_epsg][1], 0.999923, tf.false_easting, 0.0)
        bx, by = b.forward(*a.inverse(sx, sy))
        d_c = np.hypot(nx - bx, ny - by) * 1000.0
        cross, cross_rms = float(d_c.max()), _rms(d_c)

    step = float(scales[0]) * (111_320.0 if tf.dst_geographic else 1.0)  # metres per stored step of X / Y
    round_xy_mm = step / math.sqrt(2) * 1000.0                  # largest error from storing X, Y on the grid
    round_z_mm = float(scales[2]) / 2 * 1000.0
    round_xy_rms = step / math.sqrt(6) * 1000.0                 # RMSE of that rounding (error uniform in X and in Y)
    round_z_rms = float(scales[2]) / math.sqrt(12) * 1000.0
    n = fmt_count(len(sx))

    plain, details = [], [msg("acc_horizontal")]
    if tf.same_datum:
        conv_mm = max(round_trip, cross or 0.0)
        conv_rms = max(rt_rms, cross_rms or 0.0)
        total_mm = conv_mm + round_xy_mm
        rmse_mm = math.hypot(conv_rms, round_xy_rms)             # RMSE of the whole horizontal conversion
        plain.append(msg("acc_plain_same", v=conv_mm, hxy=round_xy_mm, total=total_mm, step=step, rmse=rmse_mm))
        if step > 0.0011:
            plain[-1] += " " + msg("acc_plain_res_hint")
        details += [msg("acc_same1"), msg("acc_same2"), msg("acc_rt", n=n, v=round_trip, rms=rt_rms)]
        if cross is not None:
            details.append(msg("acc_cross", v=cross, rms=cross_rms))
        h_summary = msg("acc_sum_same", total=total_mm, rmse=rmse_mm)
    else:
        acc = tf.pj_accuracy
        if acc is not None and acc >= 0:
            plain.append(msg("acc_plain_diff_stated", acc=acc, hxy=round_xy_mm))
            details.append(msg("acc_diff_stated", acc=acc))
            h_summary = msg("acc_sum_stated", acc=acc)
        else:
            plain.append(msg("acc_plain_diff_unstated"))
            details.append(msg("acc_diff_unstated"))
            h_summary = msg("acc_sum_unstated")
        if tf.operation:
            details.append(msg("acc_operation", op=tf.operation))
        if tf.ballpark:
            plain.append(msg("acc_ballpark_plain"))
            details.append(msg("acc_ballpark"))
        details.append(msg("acc_rt_diff", n=n, v=round_trip, rms=rt_rms))

    details.append(msg("acc_heights"))
    if tf.has_vertical:
        va = tf.vertical_accuracy_m()
        details.append(msg("acc_h_conv", a=hname(tf.src_vertical), b=hname(tf.dst_vertical), models=tf.height_models))
        if va is not None:
            plain.append(msg("acc_plain_h_conv", va=va, models=tf.height_models))
            details.append(msg("acc_h_acc", va=va))
            v_summary = msg("acc_sum_h_acc", va=va)
        else:
            plain.append(msg("acc_plain_h_noacc", models=tf.height_models))
            details.append(msg("acc_h_noacc"))
            v_summary = msg("acc_sum_h_noacc")
        if tf.src_vertical in _EGM_COMPOUND:
            plain.append(msg("acc_plain_h_egm", name=hname(tf.src_vertical)))
    else:
        plain.append(msg("acc_plain_h_unchanged"))
        details.append(msg("acc_h_unchanged"))
        v_summary = msg("acc_sum_h_unchanged")
    plain.append(msg("acc_plain_not"))

    if tf.has_vertical:
        res_line = msg("acc_res_line", step=step, zs=float(scales[2]), hxy=round_xy_mm, hz=round_z_mm,
                       hrms=round_xy_rms, vrms=round_z_rms)
    else:
        res_line = msg("acc_res_line_z0", step=step, hxy=round_xy_mm, hrms=round_xy_rms)
    details += [msg("acc_resolution"), res_line, msg("acc_not_included"), msg("acc_not_incl_line")]
    bullets = []
    for text in plain:      # one list entry per output line
        bullets += textwrap.fill(text, width=100, initial_indent="  - ", subsequent_indent="    ").split("\n")
    lines = [msg("acc_title"), msg("acc_plain_title"), *bullets, "", msg("acc_details"), *details]
    return lines, f"{h_summary}; {v_summary}"


def _header_bbox(header, swap=False):
    """(x0, y0, x1, y1) of the data from the file header, as easting/northing in the source system; None if the
    header has no usable bounding box."""
    try:
        x0, y0, x1, y1 = (float(v) for v in (header.mins[0], header.mins[1], header.maxs[0], header.maxs[1]))
    except Exception:
        return None
    if not all(math.isfinite(v) for v in (x0, y0, x1, y1)) or x1 < x0 or y1 < y0 or x0 == y0 == x1 == y1 == 0:
        return None
    return (y0, x0, y1, x1) if swap else (x0, y0, x1, y1)


def in_poland(lon, lat):
    """True if a position (degrees) lies in Poland (with a margin of about 1 degree)."""
    lon0, lat0, lon1, lat1 = POLAND_BBOX
    return lon0 <= lon <= lon1 and lat0 <= lat <= lat1


def convert_file(src: Path, dst: Path, tf: CoordTransformer, force=False, chunk_size=2_000_000, quiet=False,
                 swap_in=False, swap_out=False, progress=None, cancel=None, resolution="auto", allow_outside=False):
    """Convert one file. `progress(done, total)` is called after every chunk; `cancel` is an object with is_set()
    (e.g. threading.Event) that stops the conversion between two chunks (used by the GUI).

    resolution: step of the stored X/Y numbers - "auto" (1 mm, or finer if the input already is), "same" (as the
    input file) or a number of metres. Heights that are not converted are always copied exactly.
    allow_outside: convert even if the data does not lie in Poland (otherwise an error: this program is only meant
    for Poland, and data outside it almost always means that the input system is wrong)."""
    if resolution is None:
        resolution = "auto"
    if resolution not in ("auto", "same"):
        try:
            resolution = float(resolution)
            if not resolution > 0:
                raise ValueError
        except (TypeError, ValueError):
            raise ConversionError(msg("err_resolution", value=resolution))
    t0 = time.time()
    with laspy.open(src) as reader:
        in_header = reader.header
        epsg = detect_source_epsg(in_header)
        if epsg is None:
            if not quiet:
                print(msg("note_no_crs", epsg=tf.src_epsg), file=sys.stderr)
        elif epsg != tf.src_epsg and not force:
            raise ConversionError(msg("err_file_crs", epsg=epsg, src=tf.src_epsg))
        keep_vertical = None
        if not tf.dst_vertical:              # heights not converted: keep the height system the file records
            keep_vertical = detect_vertical_epsg(in_header)
            if keep_vertical and not quiet:
                print(msg("note_vertical_kept", name=_vertical_name(keep_vertical)), file=sys.stderr)

        total = int(in_header.point_count)
        bbox = _header_bbox(in_header, swap_in)
        chunks = transformed_chunks(reader, tf, chunk_size, swap_in, swap_out, cancel)
        first = next(chunks, None)

        if first is not None:
            if bbox is None:                 # no usable bounding box in the header: use the first points
                fx, fy = np.asarray(first[0].x), np.asarray(first[0].y)
                if swap_in:
                    fx, fy = fy, fx
                bbox = (float(fx.min()), float(fy.min()), float(fx.max()), float(fy.max()))
            mlon, mlat, mspan = data_position(tf, *bbox)
            if not quiet:
                print(msg("data_centre", lon=mlon, lat=mlat), file=sys.stderr)
                print(msg("map_link", url=map_url(mlon, mlat, mspan)), file=sys.stderr)
                if tf.has_vertical:
                    print(msg("height_shift_centre", shift=tf.vertical_shift_at(mlon, mlat)), file=sys.stderr)
            if not allow_outside and not in_poland(mlon, mlat):
                raise ConversionError(msg("err_outside_poland", lon=mlon, lat=mlat))

        # New header: X/Y offsets re-centred on the data in the new CRS; Z scale/offset unchanged.
        header = copy.deepcopy(in_header)
        scales = np.array(in_header.scales, dtype=np.float64)
        offsets = np.array(in_header.offsets, dtype=np.float64)
        if tf.dst_geographic:
            scales[:2] = 1e-8       # degrees: ~1 mm
        else:
            if tf.src_geographic:
                scales[:2] = 0.001  # source scale was in degrees, target is in metres
            if resolution == "auto":
                scales[:2] = np.minimum(scales[:2], 0.001)       # at least 1 mm, finer if the input already is
            elif resolution != "same":
                scales[:2] = resolution
        if tf.has_vertical:         # converted heights are stored anew, so they get the same fine step
            if resolution == "auto":
                scales[2] = min(scales[2], 0.001)
            elif resolution != "same":
                scales[2] = min(scales[2], resolution)
        unit = 1.0 if tf.dst_geographic else 100.0   # rounding step for the new offsets
        if first is not None:
            centre = None
            try:                    # centre of the WHOLE data set in the new system (from the bounding box)
                x0, y0, x1, y1 = bbox
                ce, cn = tf(np.array([x0, x1, x0, x1, (x0 + x1) / 2]), np.array([y0, y0, y1, y1, (y0 + y1) / 2]))
                centre = ((float(ce.min()) + float(ce.max())) / 2, (float(cn.min()) + float(cn.max())) / 2)
                if swap_out:
                    centre = (centre[1], centre[0])
            except ConversionError:
                centre = None
            if centre is None:
                _, fx, fy, _ = first
                centre = (float((fx.min() + fx.max()) / 2), float((fy.min() + fy.max()) / 2))
            offsets[0] = round(centre[0] / unit) * unit
            offsets[1] = round(centre[1] / unit) * unit
        header.scales = scales
        header.offsets = offsets
        replace_crs_records(header, tf, keep_vertical)

        lo = np.full(3, np.iinfo(np.int64).max, dtype=np.int64)
        hi = np.full(3, np.iinfo(np.int64).min, dtype=np.int64)
        max_dev = 0.0  # largest |E - false easting|
        done = 0
        share = ACCURACY_SAMPLE / max(total, 1)       # part of every chunk that goes into the accuracy sample
        sample_x, sample_y = [], []

        tmp = dst.with_name(dst.name + ".part")
        try:
            with laspy.open(tmp, mode="w", header=header, do_compress=dst.suffix.lower() == ".laz") as writer:
                def emit(pts, nx, ny, nz):
                    nonlocal max_dev, done
                    X = np.rint((nx - offsets[0]) / scales[0])
                    Y = np.rint((ny - offsets[1]) / scales[1])
                    if max(np.abs(X).max(), np.abs(Y).max()) > INT32_MAX:
                        raise ConversionError(msg("err_coords_int32"))
                    rec = laspy.ScaleAwarePointRecord(pts.array.copy(), pts.point_format, scales.copy(), offsets.copy())
                    rec["X"] = X.astype(np.int32)
                    rec["Y"] = Y.astype(np.int32)
                    if nz is not None:      # heights converted to the new vertical system
                        Zr = np.rint((nz - offsets[2]) / scales[2])
                        if np.abs(Zr).max() > INT32_MAX:
                            raise ConversionError(msg("err_heights_int32"))
                        rec["Z"] = Zr.astype(np.int32)
                    writer.write_points(rec)

                    Z = rec["Z"]
                    lo[:] = np.minimum(lo, [X.min(), Y.min(), Z.min()])
                    hi[:] = np.maximum(hi, [X.max(), Y.max(), Z.max()])
                    if tf.false_easting is not None:
                        easting = ny if swap_out else nx
                        max_dev = max(max_dev, float(np.abs(easting - tf.false_easting).max()))
                    # accuracy sample: evenly spread points from EVERY chunk, so it covers the whole file
                    k = min(len(pts), max(1, int(math.ceil(len(pts) * share))))
                    pick = np.linspace(0, len(pts) - 1, k).astype(np.int64)
                    px, py = np.asarray(pts.x)[pick], np.asarray(pts.y)[pick]
                    sample_x.append(py if swap_in else px)
                    sample_y.append(px if swap_in else py)
                    done += len(pts)
                    if progress is not None:
                        progress(done, total)
                    elif not quiet:
                        print(f"\r  {done:,} / {total:,} points", end="", file=sys.stderr, flush=True)

                if first is not None:
                    emit(*first)
                    for item in chunks:
                        emit(*item)
                    # Set the bounding box explicitly so it is exact whatever laspy does internally.
                    writer.header.mins = lo * scales + offsets
                    writer.header.maxs = hi * scales + offsets
            os.replace(tmp, dst)
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise

    if not quiet:
        print("\r" + msg("points_written", n=done, t=time.time() - t0, engine=tf.engine) + " " * 10, file=sys.stderr)
        if tf.false_easting is not None and max_dev > 120_000:
            print(msg("warn_zone", km=max_dev / 1000, zone=tf.zone), file=sys.stderr)

    if first is None:
        return {"report": [msg("no_points_report")], "summary": msg("summary_no_points")}
    lines, summary = accuracy_report(tf, np.concatenate(sample_x), np.concatenate(sample_y), scales)
    if not quiet:
        print("\n" + "\n".join(lines), file=sys.stderr)
    return {"report": lines, "summary": summary}


def diagnose_height_report(lon, lat, z_cloud, z_reference, src_epsg=2180, dst_epsg=2178, engine="auto",
                           download_grids=False) -> str:
    """Find out which kind of heights a file contains, using ONE spot with a known elevation.

    lon, lat    : position of the spot in degrees
    z_cloud     : height of the point cloud at that spot, as stored in the input file
    z_reference : true height of the same spot in PL-EVRF2007-NH (trusted DTM / benchmark / other model)
    Tests: already PL-EVRF2007-NH, PL-KRON86-NH (Kronsztadt'86), ellipsoidal. Returns a text report.
    """
    def shift(src):
        t = CoordTransformer(src_epsg, dst_epsg, engine, src, 9651, download_grids)
        return t.vertical_shift_at(lon, lat)

    s_ell, s_kron = shift("ellipsoidal"), shift(9650)
    n_evrf = -s_ell                      # quasi-geoid height: ellipsoidal height - EVRF2007 height
    n_kron = n_evrf + s_kron             # quasi-geoid height of the Kronsztadt'86 model
    out = [msg("dh_n", e=n_evrf, k=n_kron), msg("dh_raw", d=z_reference - z_cloud), ""]
    rows = [(msg("dh_l_evrf"), z_cloud), (msg("dh_l_kron"), z_cloud + s_kron), (msg("dh_l_ell"), z_cloud + s_ell)]
    for label, z in rows:
        out.append(msg("dh_if", label=label))
        out.append(msg("dh_row", z=z, d=z - z_reference))
    best = min(rows, key=lambda r: abs(r[1] - z_reference))
    err = abs(best[1] - z_reference)
    out.append("")
    if err < 1.0:
        out.append(msg("dh_best", label=best[0]))
    elif err < 5.0:
        out.append(msg("dh_closest", label=best[0], err=err))
    else:
        out.append(msg("dh_none", err=err))
    return "\n".join(out)


def _dimension(points, name):
    try:
        return np.asarray(getattr(points, name))
    except Exception:
        try:
            return np.asarray(points[name])
        except Exception:
            return None


def cloud_height_at(path, x, y, radius=2.0, chunk_size=1_000_000, progress=None, cancel=None):
    """Height of the point cloud around a place (x, y in the file's own coordinate system).

    Uses the ground points (class 2) near the place if the file has them, otherwise the lowest 10 % of the points.
    Returns {"count": points within `radius`, "z", "z_min", "z_max", "basis": "ground" | "lowest"}; count 0 = nothing found.
    """
    near_z, near_ground, done = [], [], 0
    with laspy.open(path) as reader:
        total = int(reader.header.point_count)
        for pts in reader.chunk_iterator(chunk_size):
            if cancel is not None and cancel.is_set():
                raise ConversionCancelled(msg("cancelled"))
            px, py = np.asarray(pts.x), np.asarray(pts.y)
            near = (px - x) ** 2 + (py - y) ** 2 <= radius ** 2
            if near.any():
                z = np.asarray(pts.z)[near]
                near_z.append(z)
                cls = _dimension(pts, "classification")
                if cls is not None:
                    near_ground.append(z[cls[near] == 2])
            done += len(px)
            if progress is not None:
                progress(done, total)
    if not near_z:
        return {"count": 0, "z": None, "z_min": None, "z_max": None, "basis": None}
    z_all = np.concatenate(near_z)
    ground = np.concatenate(near_ground) if near_ground else np.empty(0)
    if ground.size >= 3:
        z, basis = float(np.median(ground)), "ground"
    else:
        z, basis = float(np.median(z_all[z_all <= np.percentile(z_all, 10)])), "lowest"
    return {"count": int(z_all.size), "z": z, "z_min": float(z_all.min()), "z_max": float(z_all.max()), "basis": basis}


def diagnose_height_at_report(path, x, y, z_reference, radius=2.0, src_epsg=2180, dst_epsg=2178, engine="auto",
                              download_grids=False, northing_first=False, z_cloud=None, progress=None, cancel=None):
    """Which kind of heights does a file contain? Give a place whose TRUE height (PL-EVRF2007-NH) you know.

    x, y        : the place, in the file's own coordinate system (easting, northing - or northing, easting if
                  northing_first)
    z_cloud     : the height of the point cloud at that place; None = the program finds it in the file itself
    Returns a text report.
    """
    if northing_first:
        x, y = y, x
    tf = CoordTransformer(src_epsg, dst_epsg, engine)               # only used for the longitude / latitude
    lon, lat = tf.to_lonlat(np.array([x]), np.array([y]))
    lon, lat = float(lon[0]), float(lat[0])
    lines = [msg("hf_place", x=x, y=y, epsg=src_epsg, lon=lon, lat=lat)]
    if z_cloud is None:
        found = cloud_height_at(path, x, y, radius, progress=progress, cancel=cancel)
        if found["count"] == 0:
            lines.append(msg("hf_none", r=radius))
            return "\n".join(lines)
        basis = msg("hf_basis_ground" if found["basis"] == "ground" else "hf_basis_lowest")
        lines.append(msg("hf_found", n=found["count"], r=radius, z=found["z"], basis=basis, zmin=found["z_min"], zmax=found["z_max"]))
        z_cloud = found["z"]
    lines += ["", diagnose_height_report(lon, lat, z_cloud, z_reference, src_epsg, dst_epsg, engine, download_grids)]
    return "\n".join(lines)


def parse_points_text(text):
    """Parse pasted reference points: one point per line with 4 numbers (x_in y_in x_out y_out) or
    6 numbers (x_in y_in z_in x_out y_out z_out). Separators: spaces, tabs, semicolons or commas;
    decimal point or decimal comma; lines starting with # are ignored. Returns (rows, error messages)."""
    rows, errors = [], []
    for n, raw in enumerate(text.splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if ";" in line or "\t" in line:
            parts = [q.strip() for q in re.split(r"[;\t]", line) if q.strip()]
        elif " " in line:
            parts = [q.strip(",") for q in line.split() if q.strip(",")]
        else:
            parts = [q.strip() for q in line.split(",") if q.strip()]
        try:
            values = [float(q.replace(",", ".")) for q in parts]
        except ValueError:
            errors.append(msg("kp_parse_nonum", n=n, text=line))
            continue
        if len(values) not in (4, 6):
            errors.append(msg("kp_parse_count", n=n, k=len(values), text=line))
            continue
        rows.append(tuple(values))
    return rows, errors


def check_known_points(rows, tf, northing_first=False):
    """Convert reference points with the current settings and compare them with their known coordinates.

    rows           : tuples from parse_points_text (4 or 6 numbers)
    northing_first : the entered coordinates are northing, easting (Polish X, Y order) instead of easting, northing
    Returns {"lines": [...], "max_h": metres, "rms_h": metres, "max_dz": metres or None, "verdict": ...}.
    """
    def compare(nf):
        result = []
        for r in rows:
            if len(r) == 4:
                a1, b1, a2, b2 = r
                z1 = z2 = None
            else:
                a1, b1, z1, a2, b2, z2 = r
            sx, sy, tx, ty = (b1, a1, b2, a2) if nf else (a1, b1, a2, b2)
            fx, fy = tf(np.array([sx]), np.array([sy]))
            dx, dy = float(fx[0]) - tx, float(fy[0]) - ty
            if tf.dst_geographic:                          # degrees -> metres (approximate)
                dx *= 111_320.0 * math.cos(math.radians(ty))
                dy *= 110_574.0
            dz = None
            if z1 is not None:
                nz = float(tf.vertical(np.array([sx]), np.array([sy]), np.array([z1]))[0]) if tf.has_vertical else z1
                dz = nz - z2
            result.append((dx, dy, dz))
        return result

    res = compare(northing_first)
    hs = [math.hypot(dx, dy) for dx, dy, _ in res]
    max_h, rms = max(hs), math.sqrt(sum(h * h for h in hs) / len(hs))
    heights = msg("kp_h_conv", a=hname(tf.src_vertical), b=hname(tf.dst_vertical)) if tf.has_vertical else msg("kp_h_not")
    lines = [msg("kp_title"), msg("kp_setup", src=tf.src_epsg, dst=tf.dst_epsg, h=heights), "", msg("kp_header")]
    for i, ((dx, dy, dz), h) in enumerate(zip(res, hs), 1):
        dzs = f"{dz * 1000:>11.1f}" if dz is not None else f"{'-':>11}"
        lines.append(f"{i:>5} {dx * 1000:>11.2f} {dy * 1000:>11.2f} {h * 1000:>14.2f} {dzs}")
    lines += ["", msg("kp_max", max=max_h * 1000, rms=rms * 1000),
              msg("kp_rmse_xy", x=_rms([dx for dx, _, _ in res]) * 1000, y=_rms([dy for _, dy, _ in res]) * 1000)]

    dz_abs = [abs(dz) for _, _, dz in res if dz is not None]
    max_dz = max(dz_abs) if dz_abs else None
    rms_dz = _rms(dz_abs) if dz_abs else None
    if max_dz is not None:
        lines.append(msg("kp_hmax", v=max_dz, rms=rms_dz))
        if not tf.has_vertical:
            lines.append(msg("kp_h_unconverted"))
        if max_dz > 1.0:
            lines.append(msg("kp_h_bad", v=max_dz))
    if tf.dst_geographic:
        lines.append(msg("kp_geo_note"))

    if max_h <= 0.005:
        verdict, text = "match", msg("kp_match", v=max_h * 1000)
    elif max_h <= 0.05:
        verdict, text = "close", msg("kp_close", v=max_h * 1000, cm=max_h * 100)
    elif max_h <= 1.0:
        verdict, text = "small", msg("kp_small", v=max_h)
    else:
        verdict, text = "mismatch", msg("kp_mismatch", v=max_h)
    lines += ["", text]
    if verdict == "mismatch":                              # would the other coordinate order explain the difference?
        try:
            alt = compare(not northing_first)
            if max(math.hypot(dx, dy) for dx, dy, _ in alt) < 1.0:
                lines.append(msg("kp_hint_order", order=msg("kp_order_en" if northing_first else "kp_order_ne")))
        except ConversionError:
            pass
    return {"lines": lines, "max_h": max_h, "rms_h": rms, "max_dz": max_dz, "rms_dz": rms_dz, "verdict": verdict}


def _collect_versions():
    """Versions of the program and the libraries it uses; None where a library is not installed."""
    import platform

    def version(module, attr="__version__"):
        try:
            return str(getattr(importlib.import_module(module), attr, "?"))
        except Exception:
            return None

    laz = []
    for name in ("lazrs", "laszip"):
        v = version(name)
        if v is not None:
            laz.append(name if v == "?" else f"{name} {v}")
    epsg = None
    try:
        from pyproj import database
        epsg = str(database.get_database_metadata("EPSG.VERSION"))
    except Exception:
        pass
    tk_version = None
    try:
        import tkinter
        tk_version = str(tkinter.TkVersion)
    except Exception:
        pass
    return {"program": f"{VERSION} ({VERSION_DATE})", "python": platform.python_version(), "system": platform.platform(),
            "numpy": version("numpy"), "laspy": version("laspy"), "laz": ", ".join(laz) or None,
            "pyproj": version("pyproj"), "proj": version("pyproj", "proj_version_str"), "epsg": epsg, "tk": tk_version}


def software_versions():
    """List of (name, version) pairs for reports and bug reports."""
    v, none = _collect_versions(), msg("sv_not_installed")
    rows = [(msg("sv_program"), v["program"]), ("Python", v["python"]), (msg("sv_system"), v["system"]),
            ("numpy", v["numpy"] or none), ("laspy", v["laspy"] or none), (msg("sv_laz"), v["laz"] or none),
            ("pyproj", v["pyproj"] or none)]
    if v["proj"]:
        rows.append(("PROJ", v["proj"]))
    if v["epsg"]:
        rows.append((msg("sv_epsg"), v["epsg"]))
    if v["tk"]:
        rows.append(("Tcl/Tk", v["tk"]))
    return rows


def versions_text(tf=None):
    """The versions as aligned text; with a transformer also the transformation grid files it used."""
    rows = software_versions()
    width = max(len(name) for name, _ in rows)
    lines = [f"  {name:<{width}}  {value}" for name, value in rows]
    if tf is not None:
        lines.append(f"  {msg('sv_grids')}: " + (", ".join(tf.grids_used()) or msg("sv_none")))
    return "\n".join(lines)


def software_line():
    """One-line summary of the versions (for the log)."""
    v, none = _collect_versions(), msg("sv_not_installed")
    return msg("sv_line", program=VERSION, python=v["python"], laspy=v["laspy"] or none, pyproj=v["pyproj"] or none,
               proj=v["proj"] or "-")


def map_url(lon, lat, span_deg=0.01):
    """OpenStreetMap link centred on a position; the zoom level is chosen so that `span_deg` degrees fit the view."""
    zoom = int(max(3, min(18, math.floor(math.log2(1440.0 / max(float(span_deg), 1e-6))))))
    return f"https://www.openstreetmap.org/?mlat={lat:.6f}&mlon={lon:.6f}#map={zoom}/{lat:.6f}/{lon:.6f}"


def data_position(tf, x0, y0, x1, y1):
    """Centre and size of a bounding box given in the SOURCE coordinate system, as (lon, lat, span in degrees)."""
    xs = np.array([x0, x1, x0, x1, (x0 + x1) / 2], dtype=np.float64)
    ys = np.array([y0, y0, y1, y1, (y0 + y1) / 2], dtype=np.float64)
    lon, lat = tf.to_lonlat(xs, ys)
    lon, lat = np.asarray(lon, dtype=np.float64), np.asarray(lat, dtype=np.float64)
    span = max(float(lon[:4].max() - lon[:4].min()), float(lat[:4].max() - lat[:4].min()))
    return float(lon[4]), float(lat[4]), span


def sample_points(path, n=4000, windows=80, block=50_000, seed=1):
    """A representative sample of points from the whole file (fast, also for huge files).

    Blocks of consecutive points are read at evenly spread places, and a random subset is taken from each block.
    (Consecutive points usually lie along one scan line - taking them directly would draw lines instead of the area.)

    Returns {"x", "y", "z": arrays in the file's own coordinate system, "count": points in the file,
    "bbox": (x0, y0, x1, y1) from the header}.
    """
    rng = np.random.default_rng(seed)
    parts, total, bbox = [], 0, (0.0, 0.0, 0.0, 0.0)

    def arrays(record, pick=None):
        out = [np.asarray(getattr(record, name), dtype=np.float64) for name in ("x", "y", "z")]
        return tuple(a if pick is None else a[pick] for a in out)

    def subset(count, k):
        return np.sort(rng.choice(count, size=min(k, count), replace=False))

    with laspy.open(path) as reader:
        header = reader.header
        total = int(header.point_count)
        bbox = (float(header.mins[0]), float(header.mins[1]), float(header.maxs[0]), float(header.maxs[1]))
        try:
            if total <= max(n, 2 * block):                   # small file: read everything, then thin out
                rec = reader.read_points(total)
                parts.append(arrays(rec, subset(total, n) if total > n else None))
            else:
                windows = max(1, min(windows, n))
                base, extra = divmod(n, windows)             # spread n points over the blocks - exactly n in total
                for i, start in enumerate(np.linspace(0, total - block, windows).astype(np.int64)):
                    reader.seek(int(start))
                    rec = reader.read_points(block)
                    parts.append(arrays(rec, subset(len(rec), base + (1 if i < extra else 0))))
        except Exception:
            parts = []
    if not parts and total > 0:                              # no random access possible: use the first points
        with laspy.open(path) as reader:
            rec = reader.read_points(min(2 * block, total))
            parts.append(arrays(rec, subset(len(rec), n) if len(rec) > n else None))
    if not parts:
        empty = np.empty(0)
        return {"x": empty, "y": empty, "z": empty, "count": total, "bbox": bbox}
    return {"x": np.concatenate([q[0] for q in parts]), "y": np.concatenate([q[1] for q in parts]),
            "z": np.concatenate([q[2] for q in parts]), "count": total, "bbox": bbox}


def preview_data(tf, sample, edge_points=30):
    """The sample before and after the transformation, plus the file's bounding box outline before and after
    (densified, so a rotation or bend caused by the new map projection becomes visible)."""
    x, y, z = sample["x"], sample["y"], sample["z"]
    ox, oy = tf(x, y)
    oz = tf.vertical(x, y, z) if tf.has_vertical else z
    x0, y0, x1, y1 = sample["bbox"]
    t = np.linspace(0.0, 1.0, edge_points, endpoint=False)
    ex = np.concatenate([x0 + (x1 - x0) * t, np.full_like(t, x1), x1 - (x1 - x0) * t, np.full_like(t, x0)])
    ey = np.concatenate([np.full_like(t, y0), y0 + (y1 - y0) * t, np.full_like(t, y1), y1 - (y1 - y0) * t])
    ex, ey = np.append(ex, ex[0]), np.append(ey, ey[0])           # close the outline
    try:
        outline_out = tf(ex, ey)
    except ConversionError:
        outline_out = None
    return {"in": {"x": x, "y": y, "z": z}, "out": {"x": ox, "y": oy, "z": oz},
            "outline_in": (ex, ey) if outline_out is not None else None, "outline_out": outline_out,
            "count": sample["count"], "shown": len(x)}


def collect_jobs(inp: Path, out: Path):
    if inp.is_dir():
        out.mkdir(parents=True, exist_ok=True)
        files = sorted(p for p in inp.iterdir() if p.suffix.lower() in (".las", ".laz"))
        if not files:
            raise ConversionError(msg("err_no_files", path=inp))
        return [(f, out / f.name) for f in files]
    if not inp.is_file():
        raise ConversionError(msg("err_not_found", path=inp))
    if out.is_dir() or out.suffix.lower() not in (".las", ".laz"):
        # existing folder, or a path without a .las/.laz extension -> treat it as a folder
        out.mkdir(parents=True, exist_ok=True)
        out = out / inp.name
    else:
        out.parent.mkdir(parents=True, exist_ok=True)
    return [(inp, out)]


def main(argv=None) -> int:
    class _ShowVersions(argparse.Action):
        def __call__(self, parser, namespace, values, option_string=None):
            print(versions_text())
            parser.exit()

    def _resolution(value):
        if value in ("auto", "same"):
            return value
        try:
            step = float(value)
        except ValueError:
            step = 0.0
        if not step > 0:
            raise argparse.ArgumentTypeError("use auto, same or a step in metres such as 0.001")
        return step

    ap = argparse.ArgumentParser(description="Transform LAS/LAZ point clouds between EPSG coordinate systems (default: PL-1992 EPSG:2180 -> PL-2000/21 EPSG:2178).",
                                 epilog=COPYRIGHT)
    ap.add_argument("input", type=Path, help="input .las/.laz file or a directory of them")
    ap.add_argument("output", type=Path, help="output file or directory")
    ap.add_argument("--src-epsg", type=int, default=2180, help="EPSG code of the input data (default: 2180, PL-1992)")
    ap.add_argument("--dst-epsg", type=int, default=2178, help="EPSG code of the output (default: 2178, PL-2000 zone 7)")
    ap.add_argument("--chunk-size", type=int, default=2_000_000, help="points per chunk (default: 2e6)")
    ap.add_argument("--engine", choices=("auto", "pyproj", "builtin"), default="auto",
                    help="projection engine (default: pyproj if installed, else built-in)")
    ap.add_argument("--force", action="store_true", help="convert even if the file declares a CRS other than --src-epsg")
    ap.add_argument("--src-vertical-epsg", help="height system of the input: 9650 (PL-KRON86-NH), 9651 (PL-EVRF2007-NH), 3855 (EGM2008), 5773 (EGM96) or ellipsoidal")
    ap.add_argument("--dst-vertical-epsg", help="height system of the output: 9650, 9651 (PL-EVRF2007-NH) or ellipsoidal")
    ap.add_argument("--allow-outside-poland", action="store_true",
                    help="convert even if the data does not lie in Poland (normally refused: wrong input system)")
    ap.add_argument("--version", action="version", version=f"%(prog)s {VERSION} ({VERSION_DATE})")
    ap.add_argument("--versions", action=_ShowVersions, nargs=0, help="show the versions of the program and its libraries")
    ap.add_argument("--resolution", type=_resolution, default="auto",
                    help="step of the stored X/Y numbers: auto (1 mm or finer, default), same (as the input) or metres, e.g. 0.0001")
    ap.add_argument("--lang", choices=("en", "pl"), default="en", help="language of messages and reports (default: en)")
    ap.add_argument("--download-grids", action="store_true", help="allow pyproj to download missing transformation grids")
    ap.add_argument("--swap-in", action="store_true", help="input files store northing in X and easting in Y")
    ap.add_argument("--swap-out", action="store_true", help="write northing to X and easting to Y (Polish geodetic order)")
    args = ap.parse_args(argv)
    set_language(args.lang)

    if laspy is None:
        print('error: laspy is required:  pip install "laspy[lazrs]"', file=sys.stderr)
        return 2
    try:
        tf = CoordTransformer(args.src_epsg, args.dst_epsg, args.engine,
                              args.src_vertical_epsg, args.dst_vertical_epsg, args.download_grids)
        jobs = collect_jobs(args.input, args.output)
    except ConversionError as e:
        print(f"error: {e}", file=sys.stderr)
        return 2

    print(tf.describe(), file=sys.stderr)
    failed = 0
    for src, dst in jobs:
        if src.resolve() == dst.resolve():
            print(f"{src}: skipped (output equals input)", file=sys.stderr)
            failed += 1
            continue
        print(f"{src} -> {dst}", file=sys.stderr)
        try:
            convert_file(src, dst, tf, force=args.force, chunk_size=args.chunk_size,
                         swap_in=args.swap_in, swap_out=args.swap_out, resolution=args.resolution,
                         allow_outside=args.allow_outside_poland)
        except Exception as e:
            failed += 1
            print(f"\n  error: {e}", file=sys.stderr)
            if "LazBackend" in str(e):
                print('  hint: LAZ support needs  pip install "laspy[lazrs]"', file=sys.stderr)
    return 1 if failed else 0


# =========================================================================== #
# Window (GUI) - starts when the file is opened without command-line arguments
# =========================================================================== #
import colorsys
import contextlib
import importlib
import queue
import subprocess
import threading
import traceback
import webbrowser
from datetime import datetime

try:
    import tkinter as tk
    from tkinter import filedialog, messagebox, scrolledtext, ttk
except ImportError:  # e.g. Linux without python3-tk
    tk = None

# ---- texts of the window (English / Polish); engine messages are in MSG above ------------------
UI_EN = {
    "title": "LAS / LAZ coordinate transformation",
    "lang_label": "Language:",
    "sec1": "1. Choose the file to convert (.las or .laz)",
    "browse": "Browse...",
    "sec2": "2. Choose where to save the result",
    "saveas": "Save as...",
    "report_chk": "Also save a short report about the accuracy (a text file next to the result)",
    "sec3": "3. Coordinate systems: from which to which?",
    "src_label": "Your file is now in:",
    "dst_label": "Convert it to:",
    "epsg_hint": "Pick a system from the list. If yours is not there, type its EPSG number (you can look it up at epsg.io), for example 2177. The usual choice in Poland: from PL-1992 (2180) to PL-2000 zone 7 (2178).",
    "kp_btn": "Check the result with my own points ...",
    "map_btn": "Show my data on a map ...",
    "res_label": "Precision of the saved coordinates:",
    "res_auto": "Automatic (1 mm - recommended)",
    "res_same": "Same as in the original file",
    "res_cm": "1 cm (0.01 m)",
    "res_mm": "1 mm (0.001 m)",
    "res_tenth": "0.1 mm (0.0001 m)",
    "res_hint": "How finely the new coordinates are saved in the file. Automatic is right for almost everyone - it keeps the result within 1 mm. A coarser setting such as 1 cm rounds each point by up to 7 mm. Heights that you do not convert are always copied exactly.",
    "pv_bbox": "Show the outline of the data (dashed line)",
    "pv_count": "Points to show (more = more detail, but slower):",
    "pv_btn": "Preview: before and after ...",
    "pv_title": "Preview: before and after",
    "pv_text": "This shows a small sample of your points: on the left in your current system, on the right after the conversion. Colours show height. The dashed line is the outline of your data; on the right you can see how the new system turns it slightly. Both sides show the same points - only the coordinates differ. If both pictures look sensible, the conversion did what you expected.",
    "pv_in": "Input: EPSG:{epsg}",
    "pv_out": "Output: EPSG:{epsg}",
    "pv_loading": "Reading a sample of the file ...",
    "pv_refresh": "Redraw with the current settings",
    "pv_error": "Cannot draw the preview: {e}",
    "pv_empty": "The file contains no points.",
    "pv_shown": "{n:,} of {total:,} points shown",
    "pv_extent_in": "Input  (EPSG:{epsg}):   X {x}    Y {y}",
    "pv_extent_out": "Output (EPSG:{epsg}):   X {x}    Y {y}",
    "pv_heights": "Heights: changed by {lo:+.3f} .. {hi:+.3f} m",
    "pv_heights_same": "Heights: unchanged",
    "pv_colour": "Colour = height: {zmin:,.1f} m (blue) to {zmax:,.1f} m (red)",
    "map_hint": "Opens a map in your web browser at the place where your data lies, according to the system chosen above. If the place is wrong, the chosen system (or zone) is wrong. The position is sent to openstreetmap.org.",
    "map_title": "Map",
    "map_no_file": "Please choose a file first (step 1).",
    "map_no_bbox": "The file header contains no valid bounding box, so the position cannot be shown.",
    "map_error": "Cannot compute the position: {e}",
    "map_open_fail": "The browser could not be opened. Copy this address into your browser:\n{url}",
    "log_map": "Map: lon {lon:.4f}, lat {lat:.4f}\n  {url}",
    "sec4": "4. Heights (Z) - usually leave them unchanged",
    "h_src": "The heights in your file are:",
    "h_dst": "Convert them to:",
    "grids_chk": "Allow downloading the height models (Polish quasi-geoid, EGM; needs internet, one time only)",
    "h_note": "Not sure about your heights? Leave \"Don't change the heights\" - they will stay exactly as in your file. The button below can help you find out.",
    "h_help_btn": "Help me find out my height system ...",
    "h_none": "Don't change the heights (recommended if you are not sure)",
    "h_kron": "Kronsztadt'86 (PL-KRON86-NH) - typical for Polish LiDAR data",
    "h_ell": "Heights above the ellipsoid - from GNSS and most drone data",
    "h_evrf": "PL-EVRF2007-NH",
    "h_kron_dst": "Kronsztadt'86 (PL-KRON86-NH)",
    "h_egm96": "EGM96 - typical for drone heights (e.g. DJI)",
    "h_egm08": "EGM2008 - global model, some GNSS receivers and drones",
    "h_ell_dst": "Heights above the ellipsoid (GRS80, ETRF2000-PL)",
    "convert": "Convert",
    "cancel": "Cancel",
    "open_folder": "Open the folder with the result",
    "close": "Close",
    "status_ready": "Ready.",
    "status_working": "Working ...",
    "status_progress": "{done:,} / {total:,} points   |   elapsed {elapsed}   |   remaining about {eta}",
    "status_progress_noeta": "{done:,} / {total:,} points   |   elapsed {elapsed}",
    "status_done": "Done in {elapsed}.",
    "status_failed": "Failed.",
    "status_cancelling": "Cancelling ... (stops after the current part)",
    "status_cancelled": "Cancelled.",
    "info_points": "{n:,} points   |   X {x0:,.2f} .. {x1:,.2f}   Y {y0:,.2f} .. {y1:,.2f}   Z {z0:,.2f} .. {z1:,.2f}",
    "info_crs_rec": "The file itself says it uses EPSG:{epsg}. It is already selected below.",
    "info_no_crs": "The file does not say which coordinate system it uses - please choose it below. {guess}",
    "info_cannot_read": "Cannot read this file: {e}",
    "guess_lonlat": "The numbers look like longitude/latitude in degrees (EPSG:4326).",
    "guess_pl2000": "The numbers look like PL-2000 zone {zone} (EPSG:{epsg}).",
    "guess_pl1992": "The numbers look like PL-1992 (EPSG:2180).",
    "guess_utm": "The numbers look like UTM (in Poland zone 33N or 34N - use the zone in which the data was made).",
    "dlg_browse_in": "Choose the input point cloud",
    "dlg_types_pc": "Point clouds",
    "dlg_types_all": "All files",
    "dlg_browse_out": "Save the converted point cloud as",
    "dlg_types_laz": "LAZ (compressed)",
    "warn_title": "Check the settings",
    "err_no_input": "Please choose the file you want to convert (step 1).",
    "err_input_ext": "The file to convert must be a .las or .laz file.",
    "err_output_ext": "The name of the result file must end with .las or .laz (step 2).",
    "err_same_file": "Please save the result under a different name than the original, so the original file is not overwritten.",
    "err_epsg": "Please choose both coordinate systems (step 3): pick them from the lists, or type an EPSG number such as 2180.",
    "err_nothing": "You chose the same system twice and left the heights unchanged, so there is nothing to convert. Please check step 3.",
    "exists_title": "File exists",
    "exists_msg": "The file {name} already exists. Do you want to replace it?",
    "mismatch_title": "Different coordinate system",
    "mismatch_msg": "The file itself says its coordinate system is EPSG:{rec}, but you chose EPSG:{sel}.\n\nPress Yes only if you are sure your choice is right. Press No to go back and check step 3.",
    "done_title": "Done",
    "done_text": "Finished! The converted file was saved here:\n{path}\n\nHow accurate is the result:\n{summary}",
    "done_report": "\n\nThe full report is here:\n{report}",
    "done_check": "\n\nTip: the log in the window shows where your data lies (longitude and latitude). Make sure that is the right place - or use \"Show my data on a map\".",
    "failed_title": "Conversion failed",
    "cancelled_title": "Cancelled",
    "cancelled_msg": "Cancelled. Nothing was saved.",
    "log_heights_unchanged": "  heights (Z): left unchanged",
    "log_saved": "Saved: {path}",
    "log_report_saved": "\nAccuracy report saved: {path}",
    "log_cancelled": "\nCancelled - nothing was saved.\n",
    "log_error": "\nERROR: {e}\n",
    "log_laz": "LAZ support is missing: pip install \"laspy[lazrs]\"\n",
    "deps_title": "Missing packages",
    "deps_ask": "To work, this program needs some extra components: {specs}.\n\nInstall them now? (You need an internet connection; it takes about a minute.)",
    "deps_fail_title": "Installation failed",
    "deps_fail": "{tail}\n\nInstall manually, then start the program again:\n{manual}",
    "deps_still_title": "Still missing",
    "deps_still": "Could not import: {specs}\nPlease restart the program.",
    "working": "Working ...",
    "check": "Check",
    "check_error": "ERROR: {e}",
    "num_title": "Check the numbers",
    "num_msg": "Please fill in X, Y and the true height with numbers. (The height of your point cloud may stay empty.)",
    "hh_title": "Help me find out my height system",
    "hh_zc": "Height of your point cloud there (m) - leave empty to find it automatically:",
    "hh_zr": "True height of that place, PL-EVRF2007-NH (m):",
    "hh_intro": "Which kind of heights does your file contain? There are three possibilities: already PL-EVRF2007-NH; the old Kronsztadt'86 (these two differ by only centimetres to decimetres); or heights above the ellipsoid, as GNSS gives them (about 27-43 m different in Poland). If you convert with the wrong choice, your heights come out wrong by exactly that amount.",
    "hh_a_title": "A. What the file says about itself",
    "hh_a_yes": "Your file says its heights are in {name}.",
    "hh_a_other": "Your file says its heights are in EPSG:{code}. This program converts only Kronsztadt'86 (9650), PL-EVRF2007-NH (9651), EGM2008 (3855), EGM96 (5773) and ellipsoidal heights.",
    "hh_a_no": "Your file does not say which height system it uses - please use part B below.",
    "hh_use_btn": "Use this in step 4",
    "hh_used_kron": "Done. In step 4, your Kronsztadt'86 heights will now be converted to PL-EVRF2007-NH.",
    "hh_used_evrf": "Done. Your heights are already in PL-EVRF2007-NH, so step 4 is set to leave them unchanged.",
    "hh_b_title": "B. Test with a place whose true height you know",
    "hh_b_text": "Enter a place where you know the true height in PL-EVRF2007-NH (a benchmark, or a value from a trusted terrain model) and its coordinates in the system of your file. The program finds the height of your point cloud at that place by itself and tells you which kind of heights fits. For a big file this can take a minute. (It needs internet the first time.)",
    "hh_x": "X (east) of that place:",
    "hh_y": "Y (north) of that place:",
    "hh_radius": "Look for points within (m):",
    "hh_order": "My numbers are northing first, then easting (the Polish X, Y order)",
    "hh_err_nofile": "To find the height in your point cloud, please choose the file first (step 1) - or type the height yourself.",
    "hh_searching": "Searching your file for points near that place ... (a big file can take a minute)",
    "info_vert_rec": "The file says its heights are in {name}.",
    "info_vert_other": "The file says its heights are in EPSG:{code}.",
    "kpd_title": "Check with known points",
    "kpd_text": "Use this to test the program with points whose coordinates you already know in BOTH systems (for example from a geoportal or from surveying software). Type one point per line. The program converts the first two numbers and shows how far its result is from your known numbers. If the difference is a few millimetres or less, everything is correct.",
    "kpd_template": "# One point per line:  X_before  Y_before  X_after  Y_after      (with heights: X_before Y_before Z_before X_after Y_after Z_after)\n# Separate the numbers with a space, tab, semicolon or comma. A decimal point or comma is fine. Lines starting with # are ignored.\n",
    "kpd_order_chk": "My numbers are written as northing first, then easting (the Polish X, Y order)",
    "kpd_none": "Enter at least one point.",
    "about_btn": "About / software versions ...",
    "about_title": "About the program",
    "about_version": "Version {v} ({d})",
    "about_copy": "Copy to clipboard",
    "rep_title": "LAS / LAZ coordinate transformation - report",
    "rep_date": "Date   : {d}",
    "rep_input": "Input  : {p}",
    "rep_output": "Output : {p}",
}
UI_PL = {
    "title": "Transformacja współrzędnych LAS / LAZ",
    "lang_label": "Język:",
    "sec1": "1. Wybierz plik do przeliczenia (.las lub .laz)",
    "browse": "Przeglądaj...",
    "sec2": "2. Wybierz, gdzie zapisać wynik",
    "saveas": "Zapisz jako...",
    "report_chk": "Zapisz też krótki raport o dokładności (plik tekstowy obok wyniku)",
    "sec3": "3. Układy współrzędnych: z jakiego na jaki?",
    "src_label": "Twój plik jest obecnie w układzie:",
    "dst_label": "Przelicz go na układ:",
    "epsg_hint": "Wybierz układ z listy. Jeśli go nie ma, wpisz jego numer EPSG (znajdziesz go na epsg.io), np. 2177. Typowy wybór w Polsce: z PL-1992 (2180) na PL-2000 strefa 7 (2178).",
    "kp_btn": "Sprawdź wynik na moich punktach ...",
    "map_btn": "Pokaż moje dane na mapie ...",
    "res_label": "Dokładność zapisu współrzędnych:",
    "res_auto": "Automatyczna (1 mm - zalecane)",
    "res_same": "Taka sama jak w pliku źródłowym",
    "res_cm": "1 cm (0,01 m)",
    "res_mm": "1 mm (0,001 m)",
    "res_tenth": "0,1 mm (0,0001 m)",
    "res_hint": "Jak dokładnie nowe współrzędne są zapisywane w pliku. Dla prawie wszystkich właściwe jest ustawienie Automatyczna - wynik mieści się w 1 mm. Grubszy zapis, np. 1 cm, zaokrągla każdy punkt nawet o 7 mm. Wysokości, których nie przeliczasz, są zawsze kopiowane dokładnie.",
    "pv_bbox": "Pokaż obrys danych (linia przerywana)",
    "pv_count": "Liczba pokazywanych punktów (więcej = więcej szczegółów, ale wolniej):",
    "pv_btn": "Podgląd: przed i po ...",
    "pv_title": "Podgląd: przed i po",
    "pv_text": "Tu widać małą próbkę Twoich punktów: po lewej w obecnym układzie, po prawej po przeliczeniu. Kolory oznaczają wysokość. Linia przerywana to obrys Twoich danych; po prawej widać, jak nowy układ lekko go obraca. Po obu stronach są te same punkty - różnią się tylko współrzędne. Jeśli oba obrazy wyglądają rozsądnie, przeliczenie zrobiło to, czego oczekiwałeś.",
    "pv_in": "Wejście: EPSG:{epsg}",
    "pv_out": "Wyjście: EPSG:{epsg}",
    "pv_loading": "Odczyt próbki pliku ...",
    "pv_refresh": "Narysuj ponownie z bieżącymi ustawieniami",
    "pv_error": "Nie można narysować podglądu: {e}",
    "pv_empty": "Plik nie zawiera punktów.",
    "pv_shown": "Pokazano {n:,} z {total:,} punktów",
    "pv_extent_in": "Wejście (EPSG:{epsg}):   X {x}    Y {y}",
    "pv_extent_out": "Wyjście (EPSG:{epsg}):   X {x}    Y {y}",
    "pv_heights": "Wysokości: zmiana o {lo:+.3f} .. {hi:+.3f} m",
    "pv_heights_same": "Wysokości: bez zmian",
    "pv_colour": "Kolor = wysokość: od {zmin:,.1f} m (niebieski) do {zmax:,.1f} m (czerwony)",
    "map_hint": "Otwiera mapę w przeglądarce w miejscu, w którym leżą Twoje dane według układu wybranego powyżej. Jeśli to złe miejsce, wybrany układ (lub strefa) jest zły. Pozycja jest przesyłana do openstreetmap.org.",
    "map_title": "Mapa",
    "map_no_file": "Najpierw wybierz plik (krok 1).",
    "map_no_bbox": "Nagłówek pliku nie zawiera prawidłowego zasięgu, więc nie można pokazać położenia.",
    "map_error": "Nie można obliczyć położenia: {e}",
    "map_open_fail": "Nie udało się otworzyć przeglądarki. Skopiuj ten adres do przeglądarki:\n{url}",
    "log_map": "Mapa: dł. {lon:.4f}, szer. {lat:.4f}\n  {url}",
    "sec4": "4. Wysokości (Z) - zwykle zostaw bez zmian",
    "h_src": "Wysokości w Twoim pliku są:",
    "h_dst": "Przelicz je na:",
    "grids_chk": "Zezwól na pobranie modeli wysokości (polska quasi-geoida, EGM; wymaga internetu, tylko raz)",
    "h_note": "Nie masz pewności co do wysokości? Zostaw „Nie zmieniaj wysokości” - zostaną dokładnie takie jak w pliku. Przycisk poniżej pomoże to ustalić.",
    "h_help_btn": "Pomóż mi ustalić mój układ wysokości ...",
    "h_none": "Nie zmieniaj wysokości (zalecane, gdy nie masz pewności)",
    "h_kron": "Kronsztadt'86 (PL-KRON86-NH) - typowe dla polskich danych LiDAR",
    "h_ell": "Wysokości nad elipsoidą - z GNSS i większości danych z dronów",
    "h_evrf": "PL-EVRF2007-NH",
    "h_kron_dst": "Kronsztadt'86 (PL-KRON86-NH)",
    "h_egm96": "EGM96 - typowe dla wysokości z dronów (np. DJI)",
    "h_egm08": "EGM2008 - model globalny, niektóre odbiorniki GNSS i drony",
    "h_ell_dst": "Wysokości nad elipsoidą (GRS80, ETRF2000-PL)",
    "convert": "Przelicz",
    "cancel": "Anuluj",
    "open_folder": "Otwórz folder z wynikiem",
    "close": "Zamknij",
    "status_ready": "Gotowy.",
    "status_working": "Przetwarzanie ...",
    "status_progress": "{done:,} / {total:,} punktów   |   upłynęło {elapsed}   |   pozostało ok. {eta}",
    "status_progress_noeta": "{done:,} / {total:,} punktów   |   upłynęło {elapsed}",
    "status_done": "Gotowe w {elapsed}.",
    "status_failed": "Błąd.",
    "status_cancelling": "Anulowanie ... (zatrzyma się po bieżącej części)",
    "status_cancelled": "Anulowano.",
    "info_points": "{n:,} punktów   |   X {x0:,.2f} .. {x1:,.2f}   Y {y0:,.2f} .. {y1:,.2f}   Z {z0:,.2f} .. {z1:,.2f}",
    "info_crs_rec": "Sam plik podaje, że używa EPSG:{epsg}. Jest już wybrany poniżej.",
    "info_no_crs": "Plik nie podaje, jakiego układu współrzędnych używa - wybierz go poniżej. {guess}",
    "info_cannot_read": "Nie można odczytać pliku: {e}",
    "guess_lonlat": "Liczby wyglądają na długość/szerokość geograficzną w stopniach (EPSG:4326).",
    "guess_pl2000": "Liczby wyglądają na układ PL-2000 strefa {zone} (EPSG:{epsg}).",
    "guess_pl1992": "Liczby wyglądają na układ PL-1992 (EPSG:2180).",
    "guess_utm": "Liczby wyglądają na UTM (w Polsce strefa 33N lub 34N - użyj strefy, w której powstały dane).",
    "dlg_browse_in": "Wybierz wejściową chmurę punktów",
    "dlg_types_pc": "Chmury punktów",
    "dlg_types_all": "Wszystkie pliki",
    "dlg_browse_out": "Zapisz przetransformowaną chmurę punktów jako",
    "dlg_types_laz": "LAZ (skompresowany)",
    "warn_title": "Sprawdź ustawienia",
    "err_no_input": "Wybierz plik, który chcesz przeliczyć (krok 1).",
    "err_input_ext": "Plik do przeliczenia musi mieć rozszerzenie .las lub .laz.",
    "err_output_ext": "Nazwa pliku wynikowego musi kończyć się na .las lub .laz (krok 2).",
    "err_same_file": "Zapisz wynik pod inną nazwą niż oryginał, aby nie nadpisać oryginalnego pliku.",
    "err_epsg": "Wybierz oba układy współrzędnych (krok 3): z list lub wpisz numer EPSG, np. 2180.",
    "err_nothing": "Wybrano dwa razy ten sam układ i wysokości nie są zmieniane, więc nie ma czego przeliczać. Sprawdź krok 3.",
    "exists_title": "Plik istnieje",
    "exists_msg": "Plik {name} już istnieje. Czy go zastąpić?",
    "mismatch_title": "Inny układ współrzędnych",
    "mismatch_msg": "Sam plik podaje, że jego układ to EPSG:{rec}, a wybrano EPSG:{sel}.\n\nNaciśnij Tak tylko wtedy, gdy masz pewność, że Twój wybór jest właściwy. Naciśnij Nie, aby wrócić i sprawdzić krok 3.",
    "done_title": "Gotowe",
    "done_text": "Gotowe! Przeliczony plik zapisano tutaj:\n{path}\n\nJak dokładny jest wynik:\n{summary}",
    "done_report": "\n\nPełny raport jest tutaj:\n{report}",
    "done_check": "\n\nWskazówka: dziennik w oknie pokazuje, gdzie leżą Twoje dane (długość i szerokość geograficzna). Upewnij się, że to właściwe miejsce - lub użyj „Pokaż moje dane na mapie”.",
    "failed_title": "Transformacja nie powiodła się",
    "cancelled_title": "Anulowano",
    "cancelled_msg": "Anulowano. Nic nie zostało zapisane.",
    "log_heights_unchanged": "  wysokości (Z): bez zmian",
    "log_saved": "Zapisano: {path}",
    "log_report_saved": "\nZapisano raport dokładności: {path}",
    "log_cancelled": "\nAnulowano - nic nie zostało zapisane.\n",
    "log_error": "\nBŁĄD: {e}\n",
    "log_laz": "Brak obsługi LAZ: pip install \"laspy[lazrs]\"\n",
    "deps_title": "Brakujące pakiety",
    "deps_ask": "Do działania program potrzebuje dodatkowych składników: {specs}.\n\nZainstalować je teraz? (Potrzebne jest połączenie z internetem; trwa to około minuty.)",
    "deps_fail_title": "Instalacja nie powiodła się",
    "deps_fail": "{tail}\n\nZainstaluj ręcznie, a potem uruchom program ponownie:\n{manual}",
    "deps_still_title": "Nadal brakuje",
    "deps_still": "Nie udało się zaimportować: {specs}\nUruchom program ponownie.",
    "working": "Przetwarzanie ...",
    "check": "Sprawdź",
    "check_error": "BŁĄD: {e}",
    "num_title": "Sprawdź liczby",
    "num_msg": "Wpisz liczbami X, Y i rzeczywistą wysokość. (Wysokość chmury punktów może zostać pusta.)",
    "hh_title": "Pomóż mi ustalić mój układ wysokości",
    "hh_zc": "Wysokość Twojej chmury punktów tam (m) - zostaw puste, aby program znalazł ją sam:",
    "hh_zr": "Rzeczywista wysokość tego miejsca, PL-EVRF2007-NH (m):",
    "hh_intro": "Jakiego rodzaju wysokości zawiera Twój plik? Są trzy możliwości: już PL-EVRF2007-NH; stary Kronsztadt'86 (te dwa różnią się tylko o centymetry do decymetrów); albo wysokości nad elipsoidą, takie jak daje GNSS (w Polsce różnią się o ok. 27-43 m). Jeśli przeliczysz z błędnym wyborem, wysokości wyjdą błędne dokładnie o tyle.",
    "hh_a_title": "A. Co plik mówi o sobie",
    "hh_a_yes": "Twój plik podaje, że jego wysokości są w układzie {name}.",
    "hh_a_other": "Twój plik podaje, że jego wysokości są w EPSG:{code}. Program przelicza tylko Kronsztadt'86 (9650), PL-EVRF2007-NH (9651), EGM2008 (3855), EGM96 (5773) i wysokości nad elipsoidą.",
    "hh_a_no": "Twój plik nie podaje, jakiego układu wysokości używa - skorzystaj z części B poniżej.",
    "hh_use_btn": "Użyj tego w kroku 4",
    "hh_used_kron": "Gotowe. W kroku 4 wysokości Kronsztadt'86 zostaną teraz przeliczone na PL-EVRF2007-NH.",
    "hh_used_evrf": "Gotowe. Twoje wysokości są już w PL-EVRF2007-NH, więc krok 4 ustawiono tak, aby zostawić je bez zmian.",
    "hh_b_title": "B. Sprawdź na miejscu, którego rzeczywistą wysokość znasz",
    "hh_b_text": "Podaj miejsce, w którym znasz rzeczywistą wysokość w PL-EVRF2007-NH (reper albo wartość z wiarygodnego modelu terenu) oraz jego współrzędne w układzie Twojego pliku. Program sam znajdzie wysokość Twojej chmury punktów w tym miejscu i powie, jaki rodzaj wysokości pasuje. Dla dużego pliku może to zająć minutę. (Za pierwszym razem potrzebny jest internet.)",
    "hh_x": "X (wschód) tego miejsca:",
    "hh_y": "Y (północ) tego miejsca:",
    "hh_radius": "Szukaj punktów w promieniu (m):",
    "hh_order": "Moje liczby są zapisane najpierw północ, potem wschód (polska kolejność X, Y)",
    "hh_err_nofile": "Aby znaleźć wysokość w chmurze punktów, najpierw wybierz plik (krok 1) - lub wpisz wysokość sam.",
    "hh_searching": "Szukam w pliku punktów w pobliżu tego miejsca ... (duży plik może to zająć minutę)",
    "info_vert_rec": "Plik podaje, że jego wysokości są w układzie {name}.",
    "info_vert_other": "Plik podaje, że jego wysokości są w EPSG:{code}.",
    "kpd_title": "Sprawdzenie na punktach kontrolnych",
    "kpd_text": "Użyj tego do sprawdzenia programu na punktach, których współrzędne znasz w OBU układach (np. z geoportalu lub z programu geodezyjnego). Wpisz jeden punkt w wierszu. Program przelicza pierwsze dwie liczby i pokazuje, jak daleko jego wynik jest od Twoich znanych liczb. Jeśli różnica wynosi kilka milimetrów lub mniej, wszystko jest w porządku.",
    "kpd_template": "# Jeden punkt w wierszu:  X_przed  Y_przed  X_po  Y_po      (z wysokościami: X_przed Y_przed Z_przed X_po Y_po Z_po)\n# Liczby oddzielaj spacją, tabulatorem, średnikiem lub przecinkiem. Kropka lub przecinek dziesiętny - obie są w porządku. Wiersze zaczynające się od # są pomijane.\n",
    "kpd_order_chk": "Moje liczby są zapisane najpierw północ, potem wschód (polska kolejność X, Y)",
    "kpd_none": "Wpisz co najmniej jeden punkt.",
    "about_btn": "O programie / wersje oprogramowania ...",
    "about_title": "O programie",
    "about_version": "Wersja {v} ({d})",
    "about_copy": "Kopiuj do schowka",
    "rep_title": "Transformacja współrzędnych LAS / LAZ - raport",
    "rep_date": "Data    : {d}",
    "rep_input": "Wejście : {p}",
    "rep_output": "Wyjście : {p}",
}
MSG["en"].update(UI_EN)
MSG["pl"].update(UI_PL)

# (EPSG code, name) offered in the drop-down lists; any other EPSG code can be typed in.
COMMON_SYSTEMS = [
    (2180, "PL-1992  (ETRF2000-PL / CS92)"),
    (2176, "PL-2000 zone 5  (15 deg E)"),
    (2177, "PL-2000 zone 6  (18 deg E)"),
    (2178, "PL-2000 zone 7  (21 deg E)"),
    (2179, "PL-2000 zone 8  (24 deg E)"),
    (9702, "ETRF2000-PL  (longitude / latitude)"),
    (25833, "ETRS89 / UTM zone 33N"),
    (25834, "ETRS89 / UTM zone 34N"),
    (25835, "ETRS89 / UTM zone 35N"),
    (32633, "WGS 84 / UTM zone 33N"),
    (32634, "WGS 84 / UTM zone 34N"),
    (32635, "WGS 84 / UTM zone 35N"),
    (4326, "WGS 84  (longitude / latitude)"),
    (3120, "PL-1965 zone I  (old system; PROJ accuracy about 1 m)"),
    (2172, "PL-1965 zone II  (old system; PROJ accuracy about 1 m)"),
    (2173, "PL-1965 zone III  (old system; PROJ accuracy about 1 m)"),
    (2174, "PL-1965 zone IV  (old system; PROJ accuracy about 1 m)"),
    (2175, "PL-1965 zone V  (old system; PROJ accuracy about 1 m)"),
    (3035, "ETRS89 / LAEA Europe  (INSPIRE grids)"),
]
SYSTEM_CHOICES = [f"EPSG:{code} - {name}" for code, name in COMMON_SYSTEMS]

# (message key, value understood by CoordTransformer)
HEIGHT_SRC_CHOICES = [("h_none", None), ("h_kron", 9650), ("h_ell", "ellipsoidal"), ("h_evrf", 9651),
                      ("h_egm96", 5773), ("h_egm08", 3855)]
HEIGHT_DST_CHOICES = [("h_evrf", 9651), ("h_kron_dst", 9650), ("h_ell_dst", "ellipsoidal")]
# (message key, value for convert_file(resolution=...))
RESOLUTION_CHOICES = [("res_auto", "auto"), ("res_same", "same"), ("res_cm", 0.01), ("res_mm", 0.001), ("res_tenth", 0.0001)]
LANGUAGES = {"English": "en", "Polski": "pl"}


def height_labels(table):
    return [msg(key) for key, _ in table]


def height_value(table, label):
    """Value belonging to a drop-down label in the CURRENT language (first entry if unknown)."""
    for key, value in table:
        if msg(key) == label:
            return value
    return table[0][1]


def height_label(table, value):
    for key, v in table:
        if v == value:
            return msg(key)
    return msg(table[0][0])


def default_language():
    """Polish if the computer's interface language is Polish, otherwise English."""
    try:
        if sys.platform.startswith("win"):
            import ctypes
            return "pl" if (ctypes.windll.kernel32.GetUserDefaultUILanguage() & 0x3FF) == 0x15 else "en"
    except Exception:
        pass
    for var in ("LC_ALL", "LC_MESSAGES", "LANG"):
        if os.environ.get(var, "").lower().startswith("pl"):
            return "pl"
    return "en"


def fmt_duration(seconds):
    seconds = int(round(max(seconds, 0)))
    h, rest = divmod(seconds, 3600)
    mi, sec = divmod(rest, 60)
    return f"{h}:{mi:02d}:{sec:02d}" if h else f"{mi}:{sec:02d}"


def parse_epsg(text):
    """'EPSG:2180 - PL-1992 ...' or '2180' -> 2180; None if there is no code."""
    m = re.search(r"(\d{3,6})", str(text))
    return int(m.group(1)) if m else None


def system_label(code):
    for c, name in COMMON_SYSTEMS:
        if c == code:
            return f"EPSG:{c} - {name}"
    return f"EPSG:{code}"


def guess_system(header):
    """Rough hint about the coordinate system from the size of the coordinates, as (message key, fields) or None.
    Only used when the file records no coordinate system."""
    try:
        x = float(header.mins[0] + header.maxs[0]) / 2
        y = float(header.mins[1] + header.maxs[1]) / 2
    except Exception:
        return None
    if x == 0 and y == 0:
        return None
    if abs(x) <= 180 and abs(y) <= 90:
        return "guess_lonlat", {}
    for zone, (epsg, _cm) in PL2000_ZONES.items():
        if abs(x - (zone * 1_000_000 + 500_000)) < 250_000 and 4.9e6 < y < 6.2e6:
            return "guess_pl2000", {"zone": zone, "epsg": epsg}
    if 1e5 < x < 1e6 and 1e5 < y < 1e6:
        return "guess_pl1992", {}
    if 1e5 < x < 9e5 and 4.5e6 < y < 6.4e6:
        return "guess_utm", {}
    return None


PV_SIZE = 430                       # width and height of one preview canvas, in pixels
PREVIEW_COUNTS = (1000, 2000, 4000, 10000, 20000)    # choices for the number of points drawn


def fmt_count(n):
    """1000 -> '1,000' (English) or '1 000' with a non-breaking space (Polish)."""
    text = f"{int(n):,}"
    return text.replace(",", "\u00a0") if LANG == "pl" else text


def nice_step(span, target=5):
    """A 'round' tick spacing (1, 2, 2.5, 5 x 10^n) giving about `target` ticks over `span`."""
    if not span > 0:
        return 1.0
    raw = span / target
    mag = 10 ** math.floor(math.log10(raw))
    for m in (1, 2, 2.5, 5, 10):
        if raw <= m * mag * (1 + 1e-12):
            return m * mag
    return 10 * mag


def nice_ticks(lo, hi, target=5):
    """Round tick values inside [lo, hi] and the spacing used."""
    step = nice_step(hi - lo, target)
    ticks, v = [], math.ceil(lo / step - 1e-9) * step
    while v <= hi + step * 1e-9 and len(ticks) < 20:
        ticks.append(round(v / step) * step)
        v += step
    return ticks, step


def format_tick(value, step):
    decimals = next((d for d in range(8) if abs(round(step, d) - step) < 1e-9 * max(1.0, abs(step))), 6)
    return f"{value:,.{decimals}f}"


def z_color(fraction):
    """Colour for a height between 0 (blue, lowest) and 1 (red, highest)."""
    f = min(max(float(fraction), 0.0), 1.0)
    r, g_, b = colorsys.hsv_to_rgb((1.0 - f) * 2.0 / 3.0, 0.9, 0.9)
    return f"#{int(r * 255):02x}{int(g_ * 255):02x}{int(b * 255):02x}"


class Projector:
    """Maps coordinates to canvas pixels with the same scale on both axes (degrees are corrected for latitude)."""

    def __init__(self, arrays, size=PV_SIZE, margin=(76, 30, 14, 30), geographic=False):
        xs = np.concatenate([np.asarray(a[0], dtype=np.float64) for a in arrays])
        ys = np.concatenate([np.asarray(a[1], dtype=np.float64) for a in arrays])
        x0, x1, y0, y1 = float(xs.min()), float(xs.max()), float(ys.min()), float(ys.max())
        padx, pady = 0.03 * (x1 - x0) or 1.0, 0.03 * (y1 - y0) or 1.0
        self.x0, self.x1, self.y0, self.y1 = x0 - padx, x1 + padx, y0 - pady, y1 + pady
        self.kx = math.cos(math.radians((y0 + y1) / 2)) if geographic else 1.0
        left, top, right, bottom = margin[0], margin[1], size - margin[2], size - margin[3]
        self.left, self.top, self.right, self.bottom = left, top, right, bottom
        dx, dy = (self.x1 - self.x0) * self.kx, self.y1 - self.y0
        self.scale = min((right - left) / dx, (bottom - top) / dy)
        self.ox = left + ((right - left) - dx * self.scale) / 2
        self.oy = bottom - ((bottom - top) - dy * self.scale) / 2

    def px(self, x):
        return self.ox + (np.asarray(x, dtype=np.float64) - self.x0) * self.kx * self.scale

    def py(self, y):
        return self.oy - (np.asarray(y, dtype=np.float64) - self.y0) * self.scale


def draw_panel(canvas, title, proj, x, y, fraction, outline=None):
    """Draw one scatter panel (frame, ticks, dashed bounding box, coloured points, title) on a tkinter canvas."""
    canvas.delete("all")
    canvas.create_rectangle(proj.left, proj.top, proj.right, proj.bottom, outline="#999999")
    xt, xstep = nice_ticks(proj.x0, proj.x1)
    for v in xt:
        px = float(proj.px(v))
        if proj.left <= px <= proj.right:
            canvas.create_line(px, proj.bottom, px, proj.bottom + 4, fill="#666666")
            canvas.create_text(px, proj.bottom + 6, text=format_tick(v, xstep), anchor="n", fill="#333333", font=("Helvetica", 8))
    yt, ystep = nice_ticks(proj.y0, proj.y1)
    for v in yt:
        py = float(proj.py(v))
        if proj.top <= py <= proj.bottom:
            canvas.create_line(proj.left - 4, py, proj.left, py, fill="#666666")
            canvas.create_text(proj.left - 6, py, text=format_tick(v, ystep), anchor="e", fill="#333333", font=("Helvetica", 8))
    for px, py, f in zip(proj.px(x), proj.py(y), fraction):
        canvas.create_rectangle(px - 1, py - 1, px + 1, py + 1, fill=z_color(f), outline="")
    if outline is not None:
        coords = []
        for px, py in zip(proj.px(outline[0]), proj.py(outline[1])):
            coords += [float(px), float(py)]
        canvas.create_line(*coords, fill="#222222", dash=(4, 3))
    canvas.create_text((proj.left + proj.right) / 2, 6, text=title, anchor="n", fill="#000000", font=("Helvetica", 10, "bold"))


def _importable(name):
    try:
        importlib.import_module(name)
        return True
    except Exception:
        return False


def ensure_dependencies(ask=None, show_error=None, runner=None):
    """Offer to pip-install whatever is missing. Returns True when everything needed is available."""
    global laspy, np
    ask = ask or messagebox.askyesno
    show_error = show_error or messagebox.showerror
    runner = runner or subprocess.run

    def missing():
        specs = []
        if not _importable("numpy"):
            specs.append("numpy")
        if not _importable("laspy") or not (_importable("lazrs") or _importable("laszip")):
            specs.append("laspy[lazrs]")
        if not _importable("pyproj"):
            specs.append("pyproj")
        return specs

    specs = missing()
    if specs:
        cmd = [sys.executable, "-m", "pip", "install", "--upgrade", *specs]
        manual = f"{Path(sys.executable).name} -m pip install " + " ".join(f'"{c}"' for c in specs)
        if not ask(msg("deps_title"), msg("deps_ask", specs=", ".join(specs))):
            return False
        flags = subprocess.CREATE_NO_WINDOW if sys.platform.startswith("win") else 0
        result = runner(cmd, capture_output=True, text=True, creationflags=flags)
        importlib.invalidate_caches()
        if result.returncode != 0:
            tail = "\n".join((result.stderr or result.stdout or "").strip().splitlines()[-8:])
            show_error(msg("deps_fail_title"), msg("deps_fail", tail=tail, manual=manual))
            return False
        specs = missing()
        if specs:
            show_error(msg("deps_still_title"), msg("deps_still", specs=", ".join(specs)))
            return False
    np = importlib.import_module("numpy")
    laspy = importlib.import_module("laspy")
    return True


class _LogWriter:
    """File-like object that forwards text written to stderr by the conversion code to the window."""

    def __init__(self, post):
        self.post = post

    def write(self, text):
        text = text.replace("\r", "")
        if text:
            self.post("log", text)
        return len(text)

    def flush(self):
        pass


def write_report(job, tf, result):
    """Save the accuracy report next to the output file; returns its path."""
    path = job["dst"].with_name(job["dst"].stem + "_report.txt")
    lines = [msg("rep_title"), "=" * 44, msg("rep_date", d=f"{datetime.now():%Y-%m-%d %H:%M}"),
             msg("rep_input", p=job["src"]), msg("rep_output", p=job["dst"]), "", tf.describe(), "", *result["report"],
             "", "  " + msg("sv_title"), versions_text(tf), "", COPYRIGHT]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def run_job(job, post):
    """Runs in a worker thread. `post(kind, payload)` sends messages to the window."""
    try:
        with contextlib.redirect_stderr(_LogWriter(post)):
            tf = CoordTransformer(job["src_epsg"], job["dst_epsg"], "auto", job["src_vert"], job["dst_vert"], job["grids"])
            print(software_line(), file=sys.stderr)
            print(tf.describe(), file=sys.stderr)
            if not job["src_vert"]:
                print(msg("log_heights_unchanged"), file=sys.stderr)
            print(file=sys.stderr)
            result = convert_file(job["src"], job["dst"], tf, force=True, chunk_size=1_000_000,
                                  progress=lambda d, t: post("progress", (d, t)), cancel=job.get("cancel"),
                                  resolution=job.get("resolution", "auto"))
            report_path = write_report(job, tf, result) if job.get("report") else None
            if report_path:
                print(msg("log_report_saved", path=report_path), file=sys.stderr)
        post("done", (True, str(job["dst"]), result["summary"], str(report_path or "")))
    except ConversionCancelled:
        post("log", msg("log_cancelled"))
        post("cancelled", None)
    except Exception as e:
        post("log", msg("log_error", e=e))
        if "LazBackend" in str(e):
            post("log", msg("log_laz"))
        post("done", (False, str(e)))


class App:
    def __init__(self, root):
        self.root = root
        self.q = queue.Queue()
        self.worker = None
        self.cancel_event = threading.Event()
        self.t_start = time.time()
        self.out_auto = True          # False once the user chose / typed the output path
        self.recorded_epsg = None     # CRS recorded in the input file
        self.recorded_vertical = None  # height system recorded in the input file (EPSG code)
        self.centre = None            # centre (x, y) of the input bounding box
        self.bbox = None              # (x0, y0, x1, y1) of the input bounding box, in the source system
        self.last_output = None
        self.preview_points = 4000    # number of points drawn in the preview (kept for the session)
        self.dialogs = []             # open dialog windows (closed when the language changes)
        self._tr = []                 # (widget, option, message key) - re-translated when the language changes
        self.info_fn = lambda: ""
        self.status_fn = lambda: msg("status_ready")

        self.in_var, self.out_var = tk.StringVar(), tk.StringVar()
        self.info_var, self.status_var = tk.StringVar(), tk.StringVar()
        self.lang_var = tk.StringVar(value=next(k for k, v in LANGUAGES.items() if v == LANG))
        self.src_var = tk.StringVar(value=system_label(2180))
        self.dst_var = tk.StringVar(value=system_label(2178))
        self.hsrc_var = tk.StringVar(value=height_label(HEIGHT_SRC_CHOICES, None))
        self.hdst_var = tk.StringVar(value=height_label(HEIGHT_DST_CHOICES, 9651))
        self.grids_var = tk.BooleanVar(value=True)
        self.report_var = tk.BooleanVar(value=True)
        self.res_var = tk.StringVar(value=height_label(RESOLUTION_CHOICES, "auto"))

        main = ttk.Frame(root, padding=12)
        main.pack(fill="both", expand=True)
        ttk.Label(main, text=f"{COPYRIGHT}   |   v{VERSION}", foreground="#555555").pack(side="bottom", anchor="e", pady=(6, 0))

        top = ttk.Frame(main)
        top.pack(fill="x", pady=(0, 6))
        self.tw(ttk.Label(top), "lang_label").pack(side="left")
        lang_box = ttk.Combobox(top, textvariable=self.lang_var, values=list(LANGUAGES), state="readonly", width=10)
        lang_box.pack(side="left", padx=6)
        lang_box.bind("<<ComboboxSelected>>", lambda e: self.change_language(LANGUAGES.get(self.lang_var.get(), "en")))
        self.tw(ttk.Button(top, command=self.about), "about_btn").pack(side="right")

        # 1. input
        f1 = self.tw(ttk.LabelFrame(main, padding=8), "sec1")
        f1.pack(fill="x", pady=(0, 8))
        f1.columnconfigure(0, weight=1)
        ttk.Entry(f1, textvariable=self.in_var).grid(row=0, column=0, sticky="ew", padx=(0, 6))
        self.tw(ttk.Button(f1, command=self.browse_in), "browse").grid(row=0, column=1)
        ttk.Label(f1, textvariable=self.info_var, justify="left", wraplength=700).grid(row=1, column=0, columnspan=2, sticky="w", pady=(6, 0))

        # 2. output
        f2 = self.tw(ttk.LabelFrame(main, padding=8), "sec2")
        f2.pack(fill="x", pady=(0, 8))
        f2.columnconfigure(0, weight=1)
        out_entry = ttk.Entry(f2, textvariable=self.out_var)
        out_entry.grid(row=0, column=0, sticky="ew", padx=(0, 6))
        out_entry.bind("<KeyRelease>", lambda e: setattr(self, "out_auto", False))
        self.tw(ttk.Button(f2, command=self.browse_out), "saveas").grid(row=0, column=1)
        self.tw(ttk.Checkbutton(f2, variable=self.report_var), "report_chk").grid(row=1, column=0, columnspan=2, sticky="w", pady=(6, 0))
        res_row = ttk.Frame(f2)
        res_row.grid(row=2, column=0, columnspan=2, sticky="w", pady=(6, 0))
        self.tw(ttk.Label(res_row), "res_label").pack(side="left")
        self.res_box = ttk.Combobox(res_row, textvariable=self.res_var, values=height_labels(RESOLUTION_CHOICES), state="readonly", width=34)
        self.res_box.pack(side="left", padx=6)
        self.tw(ttk.Label(f2, foreground="#555555", wraplength=700, justify="left"), "res_hint").grid(row=3, column=0, columnspan=2, sticky="w", pady=(2, 0))

        # 3. coordinate systems
        f3 = self.tw(ttk.LabelFrame(main, padding=8), "sec3")
        f3.pack(fill="x", pady=(0, 8))
        f3.columnconfigure(1, weight=1)
        self.tw(ttk.Label(f3), "src_label").grid(row=0, column=0, sticky="w", pady=2)
        ttk.Combobox(f3, textvariable=self.src_var, values=SYSTEM_CHOICES).grid(row=0, column=1, sticky="ew", padx=6, pady=2)
        self.tw(ttk.Label(f3), "dst_label").grid(row=1, column=0, sticky="w", pady=2)
        ttk.Combobox(f3, textvariable=self.dst_var, values=SYSTEM_CHOICES).grid(row=1, column=1, sticky="ew", padx=6, pady=2)
        self.tw(ttk.Label(f3, foreground="#555555"), "epsg_hint").grid(row=2, column=0, columnspan=2, sticky="w", pady=(4, 0))
        btns3 = ttk.Frame(f3)
        btns3.grid(row=3, column=0, columnspan=2, sticky="w", pady=(6, 0))
        self.tw(ttk.Button(btns3, command=self.known_points), "kp_btn").pack(side="left")
        self.tw(ttk.Button(btns3, command=self.show_on_map), "map_btn").pack(side="left", padx=8)
        self.tw(ttk.Button(btns3, command=self.preview), "pv_btn").pack(side="left")
        self.tw(ttk.Label(f3, foreground="#555555", wraplength=700, justify="left"), "map_hint").grid(row=4, column=0, columnspan=2, sticky="w", pady=(4, 0))
        self.dst_var.trace_add("write", lambda *a: self.suggest_output())

        # 4. heights
        f4 = self.tw(ttk.LabelFrame(main, padding=8), "sec4")
        f4.pack(fill="x", pady=(0, 8))
        f4.columnconfigure(1, weight=1)
        self.tw(ttk.Label(f4), "h_src").grid(row=0, column=0, sticky="w", pady=2)
        self.hsrc_box = ttk.Combobox(f4, textvariable=self.hsrc_var, values=height_labels(HEIGHT_SRC_CHOICES), state="readonly")
        self.hsrc_box.grid(row=0, column=1, sticky="ew", padx=6, pady=2)
        self.hsrc_box.bind("<<ComboboxSelected>>", lambda e: self.on_height_change())
        self.tw(ttk.Label(f4), "h_dst").grid(row=1, column=0, sticky="w", pady=2)
        self.hdst_box = ttk.Combobox(f4, textvariable=self.hdst_var, values=height_labels(HEIGHT_DST_CHOICES), state="disabled")
        self.hdst_box.grid(row=1, column=1, sticky="ew", padx=6, pady=2)
        self.grids_chk = self.tw(ttk.Checkbutton(f4, variable=self.grids_var, state="disabled"), "grids_chk")
        self.grids_chk.grid(row=2, column=1, sticky="w", padx=6)
        self.tw(ttk.Label(f4, foreground="#555555", wraplength=700, justify="left"), "h_note").grid(row=3, column=0, columnspan=2, sticky="w", pady=(4, 0))
        self.tw(ttk.Button(f4, command=self.height_help), "h_help_btn").grid(row=4, column=0, columnspan=2, sticky="w", pady=(6, 0))

        # buttons, progress, log
        bar = ttk.Frame(main)
        bar.pack(fill="x", pady=(2, 6))
        self.convert_btn = self.tw(ttk.Button(bar, command=self.start), "convert")
        self.convert_btn.pack(side="left")
        self.cancel_btn = self.tw(ttk.Button(bar, command=self.cancel, state="disabled"), "cancel")
        self.cancel_btn.pack(side="left", padx=8)
        self.open_btn = self.tw(ttk.Button(bar, command=self.open_folder, state="disabled"), "open_folder")
        self.open_btn.pack(side="left")
        self.tw(ttk.Button(bar, command=root.destroy), "close").pack(side="right")
        self.progress = ttk.Progressbar(main, mode="determinate", maximum=100)
        self.progress.pack(fill="x")
        ttk.Label(main, textvariable=self.status_var).pack(anchor="w", pady=(2, 4))
        self.logbox = scrolledtext.ScrolledText(main, height=12, wrap="word", state="disabled")
        self.logbox.pack(fill="both", expand=True)

        root.minsize(780, 760)
        self.retranslate()
        self.poll()

    # ---- language -------------------------------------------------------------------
    def tw(self, widget, key, option="text"):
        """Register a widget whose text follows the language; returns the widget."""
        self._tr.append((widget, option, key))
        widget.configure(**{option: msg(key)})
        return widget

    def retranslate(self):
        self.root.title(msg("title"))
        for widget, option, key in self._tr:
            widget.configure(**{option: msg(key)})
        self.hsrc_box.configure(values=height_labels(HEIGHT_SRC_CHOICES))
        self.hdst_box.configure(values=height_labels(HEIGHT_DST_CHOICES))
        self.res_box.configure(values=height_labels(RESOLUTION_CHOICES))
        self.info_var.set(self.info_fn())
        self.status_var.set(self.status_fn())

    def change_language(self, code):
        hs = height_value(HEIGHT_SRC_CHOICES, self.hsrc_var.get())    # read in the old language first
        hd = height_value(HEIGHT_DST_CHOICES, self.hdst_var.get())
        rs = height_value(RESOLUTION_CHOICES, self.res_var.get())
        set_language(code)
        self.lang_var.set(next(k for k, v in LANGUAGES.items() if v == LANG))
        for win in self.dialogs:
            try:
                win.destroy()
            except Exception:
                pass
        self.dialogs = []
        self.retranslate()
        self.hsrc_var.set(height_label(HEIGHT_SRC_CHOICES, hs))
        self.hdst_var.set(height_label(HEIGHT_DST_CHOICES, hd))
        self.res_var.set(height_label(RESOLUTION_CHOICES, rs))

    def set_status(self, fn):
        self.status_fn = fn
        self.status_var.set(fn())

    # ---- helpers ------------------------------------------------------------------------
    def log(self, text):
        self.logbox.configure(state="normal")
        self.logbox.insert("end", text)
        self.logbox.see("end")
        self.logbox.configure(state="disabled")

    def post(self, kind, payload):
        self.q.put((kind, payload))

    def run_in_thread(self, fn, callback):
        """Run fn() in a thread; callback(('ok', result) | ('err', message)) is then called in the window thread."""
        def target():
            try:
                result = ("ok", fn())
            except Exception as e:
                result = ("err", str(e))
            self.post("call", (callback, result))
        threading.Thread(target=target, daemon=True).start()

    def drain(self):
        """Handle all pending messages from the worker thread."""
        while True:
            try:
                kind, payload = self.q.get_nowait()
            except queue.Empty:
                return
            if kind == "log":
                self.log(payload)
            elif kind == "progress":
                done, total = payload
                self.progress["value"] = 100.0 * done / total if total else 0
                elapsed = time.time() - self.t_start
                if 0 < done < total and elapsed >= 2:
                    eta = elapsed * (total - done) / done
                    self.set_status(lambda d=done, t=total, e=elapsed, r=eta: msg(
                        "status_progress", done=d, total=t, elapsed=fmt_duration(e), eta=fmt_duration(r)))
                else:
                    self.set_status(lambda d=done, t=total, e=elapsed: msg(
                        "status_progress_noeta", done=d, total=t, elapsed=fmt_duration(e)))
            elif kind == "done":
                self.finish(*payload)
            elif kind == "cancelled":
                self.finish_cancelled()
            elif kind == "call":
                callback, result = payload
                try:
                    callback(result)
                except Exception:
                    pass  # e.g. the dialog was closed meanwhile

    def poll(self):
        self.drain()
        self.root.after(100, self.poll)

    # ---- file selection ---------------------------------------------------------------------
    def browse_in(self):
        path = filedialog.askopenfilename(title=msg("dlg_browse_in"),
                                          filetypes=[(msg("dlg_types_pc"), "*.las *.laz"), (msg("dlg_types_all"), "*.*")])
        if path:
            self.in_var.set(path)
            self.inspect_input(path)
            self.out_auto = True
            self.suggest_output()

    def browse_out(self):
        start = Path(self.out_var.get()) if self.out_var.get() else None
        path = filedialog.asksaveasfilename(
            title=msg("dlg_browse_out"), defaultextension=".laz",
            initialdir=str(start.parent) if start else None, initialfile=start.name if start else "",
            filetypes=[(msg("dlg_types_laz"), "*.laz"), ("LAS", "*.las")])
        if path:
            self.out_var.set(path)
            self.out_auto = False

    def suggest_output(self):
        src = self.in_var.get().strip()
        if not (self.out_auto and src):
            return
        p = Path(src)
        code = parse_epsg(self.dst_var.get())
        suffix = p.suffix if p.suffix.lower() in (".las", ".laz") else ".laz"
        self.out_var.set(str(p.with_name(f"{p.stem}_EPSG{code or 'new'}{suffix}")))

    def inspect_input(self, path):
        """Read the header: show what is in the file and pre-select the recorded coordinate system."""
        self.recorded_epsg, self.centre, self.bbox, self.recorded_vertical = None, None, None, None
        try:
            with laspy.open(path) as reader:
                h = reader.header
                points = {"n": h.point_count, "x0": h.mins[0], "x1": h.maxs[0], "y0": h.mins[1], "y1": h.maxs[1],
                          "z0": h.mins[2], "z1": h.maxs[2]}
                self.centre = (float(h.mins[0] + h.maxs[0]) / 2, float(h.mins[1] + h.maxs[1]) / 2)
                self.bbox = (float(h.mins[0]), float(h.mins[1]), float(h.maxs[0]), float(h.maxs[1]))
                epsg = detect_source_epsg(h)
                vert = detect_vertical_epsg(h)
                guess = guess_system(h)
            self.recorded_vertical = vert
            if vert in (9650, 9651, 3855, 5773):
                vline = lambda: "\n" + msg("info_vert_rec", name=hname(vert))
            elif vert:
                vline = lambda: "\n" + msg("info_vert_other", code=vert)
            else:
                vline = lambda: ""
            if epsg:
                self.recorded_epsg = epsg
                self.src_var.set(system_label(epsg))
                self.info_fn = lambda: msg("info_points", **points) + "\n" + msg("info_crs_rec", epsg=epsg) + vline()
            else:
                self.info_fn = lambda: msg("info_points", **points) + "\n" + msg(
                    "info_no_crs", guess=msg(guess[0], **guess[1]) if guess else "") + vline()
        except Exception as e:
            self.info_fn = lambda: msg("info_cannot_read", e=e)
        self.info_var.set(self.info_fn())

    def on_height_change(self):
        active = height_value(HEIGHT_SRC_CHOICES, self.hsrc_var.get()) is not None
        self.hdst_box.configure(state="readonly" if active else "disabled")
        self.grids_chk.configure(state="normal" if active else "disabled")

    # ---- conversion ------------------------------------------------------------------------------
    def read_systems(self):
        """Systems and height settings from the window. Raises ValueError with a message for the user."""
        src_epsg, dst_epsg = parse_epsg(self.src_var.get()), parse_epsg(self.dst_var.get())
        if not src_epsg or not dst_epsg:
            raise ValueError(msg("err_epsg"))
        src_vert = height_value(HEIGHT_SRC_CHOICES, self.hsrc_var.get())
        dst_vert = height_value(HEIGHT_DST_CHOICES, self.hdst_var.get()) if src_vert is not None else None
        return {"src_epsg": src_epsg, "dst_epsg": dst_epsg, "src_vert": src_vert, "dst_vert": dst_vert,
                "grids": bool(self.grids_var.get())}

    def collect_settings(self):
        src, dst = self.in_var.get().strip(), self.out_var.get().strip()
        if not src or not Path(src).is_file():
            raise ValueError(msg("err_no_input"))
        if Path(src).suffix.lower() not in (".las", ".laz"):
            raise ValueError(msg("err_input_ext"))
        if not dst or Path(dst).suffix.lower() not in (".las", ".laz"):
            raise ValueError(msg("err_output_ext"))
        if Path(src).resolve() == Path(dst).resolve():
            raise ValueError(msg("err_same_file"))
        job = self.read_systems()
        if job["src_epsg"] == job["dst_epsg"] and job["src_vert"] is None:
            raise ValueError(msg("err_nothing"))
        job.update({"src": Path(src), "dst": Path(dst), "report": bool(self.report_var.get()),
                    "resolution": height_value(RESOLUTION_CHOICES, self.res_var.get())})
        return job

    def start(self):
        if self.worker is not None and self.worker.is_alive():
            return
        try:
            job = self.collect_settings()
        except ValueError as e:
            messagebox.showwarning(msg("warn_title"), str(e))
            return
        if job["dst"].exists() and not messagebox.askyesno(msg("exists_title"), msg("exists_msg", name=job["dst"].name)):
            return
        if self.recorded_epsg and self.recorded_epsg != job["src_epsg"] and not messagebox.askyesno(
                msg("mismatch_title"), msg("mismatch_msg", rec=self.recorded_epsg, sel=job["src_epsg"])):
            return
        self.cancel_event = threading.Event()
        job["cancel"] = self.cancel_event
        self.t_start = time.time()
        self.convert_btn.configure(state="disabled")
        self.cancel_btn.configure(state="normal")
        self.open_btn.configure(state="disabled")
        self.progress["value"] = 0
        self.set_status(lambda: msg("status_working"))
        self.log(f"--- {job['src'].name}  ->  {job['dst'].name}\n")
        self.worker = threading.Thread(target=run_job, args=(job, self.post), daemon=True)
        self.worker.start()

    def cancel(self):
        if self.worker is not None and self.worker.is_alive():
            self.cancel_event.set()
            self.cancel_btn.configure(state="disabled")
            self.set_status(lambda: msg("status_cancelling"))

    def finish(self, ok, info, summary="", report=""):
        self.convert_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        if ok:
            elapsed = fmt_duration(time.time() - self.t_start)
            self.progress["value"] = 100
            self.set_status(lambda: msg("status_done", elapsed=elapsed))
            self.last_output = info
            self.open_btn.configure(state="normal")
            self.log(msg("log_saved", path=info) + "\n")
            text = msg("done_text", path=info, summary=summary)
            if report:
                text += msg("done_report", report=report)
            messagebox.showinfo(msg("done_title"), text + msg("done_check"))
        else:
            self.set_status(lambda: msg("status_failed"))
            messagebox.showerror(msg("failed_title"), info)

    def finish_cancelled(self):
        self.convert_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        self.progress["value"] = 0
        self.set_status(lambda: msg("status_cancelled"))
        messagebox.showinfo(msg("cancelled_title"), msg("cancelled_msg"))

    def open_folder(self):
        if not self.last_output:
            return
        folder = str(Path(self.last_output).parent)
        if sys.platform.startswith("win"):
            os.startfile(folder)  # noqa: S606
        elif sys.platform == "darwin":
            subprocess.run(["open", folder])
        else:
            subprocess.run(["xdg-open", folder])

    # ---- dialogs ---------------------------------------------------------------------------------------
    def _dialog(self, title_key):
        win = tk.Toplevel(self.root)
        self.dialogs.append(win)
        win.title(msg(title_key))
        pad = ttk.Frame(win, padding=12)
        pad.pack(fill="both", expand=True)
        return win, pad

    @staticmethod
    def _set_text(box, text):
        box.configure(state="normal")
        box.delete("1.0", "end")
        box.insert("end", text)
        box.configure(state="disabled")

    def preview(self):
        """Sample of the points drawn before (input system) and after (output system) the transformation."""
        if not self.in_var.get().strip() or not Path(self.in_var.get().strip()).is_file():
            messagebox.showwarning(msg("warn_title"), msg("err_no_input"))
            return
        try:
            self.read_systems()
        except ValueError as e:
            messagebox.showwarning(msg("warn_title"), str(e))
            return
        win, pad = self._dialog("pv_title")
        ttk.Label(pad, text=msg("pv_text"), wraplength=2 * PV_SIZE, justify="left").pack(anchor="w")
        count_row = ttk.Frame(pad)
        count_row.pack(anchor="w", pady=(8, 0))
        count_var = tk.StringVar(value=fmt_count(self.preview_points))
        ttk.Label(count_row, text=msg("pv_count")).pack(side="left")
        count_box = ttk.Combobox(count_row, textvariable=count_var, values=[fmt_count(c) for c in PREVIEW_COUNTS],
                                 state="readonly", width=8)
        count_box.pack(side="left", padx=6)
        count_box.bind("<<ComboboxSelected>>", lambda e: load())
        row = ttk.Frame(pad)
        row.pack(pady=8)
        canvases = []
        for side in ("left", "right"):
            cv = tk.Canvas(row, width=PV_SIZE, height=PV_SIZE, bg="white", highlightthickness=1, highlightbackground="#999999")
            cv.pack(side="left", padx=(0, 8) if side == "left" else 0)
            canvases.append(cv)
        summary = tk.StringVar(value=msg("pv_loading"))
        show_box = tk.BooleanVar(value=True)
        last = {"res": None}
        ttk.Label(pad, textvariable=summary, justify="left").pack(anchor="w")

        def draw(res):
            last["res"] = res
            if res[0] != "ok":
                summary.set(msg("pv_error", e=res[1]))
                return
            s, tf, d = res[1]
            z = d["in"]["z"]
            zmin, zmax = float(z.min()), float(z.max())
            fraction = (z - zmin) / (zmax - zmin) if zmax > zmin else np.full(len(z), 0.5)
            geo_in, geo_out = tf.src_geographic, tf.dst_geographic
            panels = [(canvases[0], msg("pv_in", epsg=tf.src_epsg), d["in"], d["outline_in"], geo_in),
                      (canvases[1], msg("pv_out", epsg=tf.dst_epsg), d["out"], d["outline_out"], geo_out)]
            lines = [msg("pv_shown", n=d["shown"], total=d["count"])]
            for cv, title, pts, outline, geo in panels:
                arrays = [(pts["x"], pts["y"])] + ([outline] if outline is not None else [])   # same framing with or without the box
                draw_panel(cv, title, Projector(arrays, geographic=geo), pts["x"], pts["y"], fraction,
                           outline if show_box.get() else None)
                dec = 5 if geo else 2
                ext = lambda v: f"{float(v.min()):,.{dec}f} .. {float(v.max()):,.{dec}f}"
                key = "pv_extent_in" if cv is canvases[0] else "pv_extent_out"
                lines.append(msg(key, epsg=tf.src_epsg if cv is canvases[0] else tf.dst_epsg, x=ext(pts["x"]), y=ext(pts["y"])))
            if tf.has_vertical:
                dz = d["out"]["z"] - d["in"]["z"]
                lines.append(msg("pv_heights", lo=float(dz.min()), hi=float(dz.max())))
            else:
                lines.append(msg("pv_heights_same"))
            lines.append(msg("pv_colour", zmin=zmin, zmax=zmax))
            summary.set("\n".join(lines))

        def load():
            try:
                s = self.read_systems()
            except ValueError as e:
                messagebox.showwarning(msg("warn_title"), str(e), parent=win)
                return
            path = self.in_var.get().strip()
            try:
                n_points = int(re.sub(r"\D", "", count_var.get()))
            except ValueError:
                n_points = 4000
            self.preview_points = n_points
            summary.set(msg("pv_loading"))

            def work():
                tf = CoordTransformer(s["src_epsg"], s["dst_epsg"], "auto", s["src_vert"], s["dst_vert"], s["grids"])
                sample = sample_points(path, n_points)
                if sample["x"].size == 0:
                    raise ConversionError(msg("pv_empty"))
                return s, tf, preview_data(tf, sample)

            self.run_in_thread(work, draw)

        ttk.Checkbutton(pad, text=msg("pv_bbox"), variable=show_box,
                        command=lambda: last["res"] and draw(last["res"])).pack(anchor="w", pady=(6, 0))
        ttk.Button(pad, text=msg("pv_refresh"), command=load).pack(anchor="w", pady=(8, 0))
        load()

    def show_on_map(self):
        """Open the position of the data - as the selected input system places it - on a map in the browser."""
        if not self.bbox:
            messagebox.showwarning(msg("warn_title"), msg("map_no_file"))
            return
        if not any(self.bbox):
            messagebox.showwarning(msg("warn_title"), msg("map_no_bbox"))
            return
        src_epsg = parse_epsg(self.src_var.get())
        if not src_epsg:
            messagebox.showwarning(msg("warn_title"), msg("err_epsg"))
            return
        try:
            tf = CoordTransformer(src_epsg, 4326 if _importable("pyproj") else 2178)
            lon, lat, span = data_position(tf, *self.bbox)
        except Exception as e:
            messagebox.showerror(msg("map_title"), msg("map_error", e=e))
            return
        url = map_url(lon, lat, span)
        self.log(msg("log_map", lon=lon, lat=lat, url=url) + "\n")
        if not webbrowser.open(url):
            messagebox.showinfo(msg("map_title"), msg("map_open_fail", url=url))

    def about(self):
        """Program name, version, author and the versions of the libraries in use."""
        win, pad = self._dialog("about_title")
        text = "\n".join([msg("title"), msg("about_version", v=VERSION, d=VERSION_DATE), COPYRIGHT, "", msg("sv_title"),
                          versions_text()])
        box = scrolledtext.ScrolledText(pad, height=16, width=78, wrap="none")
        box.pack(fill="both", expand=True)
        box.insert("1.0", text)
        box.configure(state="disabled")

        def copy():
            self.root.clipboard_clear()
            self.root.clipboard_append(text)

        ttk.Button(pad, text=msg("about_copy"), command=copy).pack(anchor="w", pady=(8, 0))

    def height_help(self):
        """'Help me find out my height system': what the file says about itself, and a test at a place of known height."""
        win, pad = self._dialog("hh_title")
        wrap = 640
        ttk.Label(pad, text=msg("hh_intro"), wraplength=wrap, justify="left").pack(anchor="w")
        ttk.Label(pad, text=msg("hh_a_title"), font=("Helvetica", 10, "bold")).pack(anchor="w", pady=(10, 2))
        declared = self.recorded_vertical
        if declared in (9650, 9651):
            declared_text = msg("hh_a_yes", name=hname(declared))
        elif declared:
            declared_text = msg("hh_a_other", code=declared)
        else:
            declared_text = msg("hh_a_no")
        ttk.Label(pad, text=declared_text, wraplength=wrap, justify="left").pack(anchor="w")
        result = scrolledtext.ScrolledText(pad, height=14, width=82, wrap="word", state="disabled")

        def use_declared():
            if declared == 9650:
                self.hsrc_var.set(height_label(HEIGHT_SRC_CHOICES, 9650))
                self.hdst_var.set(height_label(HEIGHT_DST_CHOICES, 9651))
                self.on_height_change()
                self._set_text(result, msg("hh_used_kron"))
            else:
                self.hsrc_var.set(height_label(HEIGHT_SRC_CHOICES, None))
                self.on_height_change()
                self._set_text(result, msg("hh_used_evrf"))

        if declared in (9650, 9651):
            ttk.Button(pad, text=msg("hh_use_btn"), command=use_declared).pack(anchor="w", pady=(4, 0))

        ttk.Label(pad, text=msg("hh_b_title"), font=("Helvetica", 10, "bold")).pack(anchor="w", pady=(12, 2))
        ttk.Label(pad, text=msg("hh_b_text"), wraplength=wrap, justify="left").pack(anchor="w")
        form = ttk.Frame(pad)
        form.pack(fill="x", pady=6)
        v_x, v_y, v_zr, v_rad, v_zc = (tk.StringVar() for _ in range(5))
        v_rad.set("2")
        for r, (key, var) in enumerate((("hh_x", v_x), ("hh_y", v_y), ("hh_zr", v_zr), ("hh_radius", v_rad), ("hh_zc", v_zc))):
            ttk.Label(form, text=msg(key)).grid(row=r, column=0, sticky="w", pady=2)
            ttk.Entry(form, textvariable=var, width=18).grid(row=r, column=1, sticky="w", padx=8, pady=2)
        order = tk.BooleanVar(value=False)
        ttk.Checkbutton(pad, text=msg("hh_order"), variable=order).pack(anchor="w")

        def check():
            try:
                x, y, zr = (float(v.get().replace(",", ".")) for v in (v_x, v_y, v_zr))
                radius = float(v_rad.get().replace(",", ".") or "2")
                zc_text = v_zc.get().strip()
                zc = float(zc_text.replace(",", ".")) if zc_text else None
                if not radius > 0:
                    raise ValueError
            except ValueError:
                messagebox.showwarning(msg("num_title"), msg("num_msg"), parent=win)
                return
            path = self.in_var.get().strip()
            if zc is None and not (path and Path(path).is_file()):
                messagebox.showwarning(msg("warn_title"), msg("hh_err_nofile"), parent=win)
                return
            try:
                s = self.read_systems()
            except ValueError as e:
                messagebox.showwarning(msg("warn_title"), str(e), parent=win)
                return
            self._set_text(result, msg("hh_searching") if zc is None else msg("working"))
            self.run_in_thread(
                lambda: diagnose_height_at_report(path, x, y, zr, radius, s["src_epsg"], s["dst_epsg"], "auto", True,
                                                  order.get(), zc),
                lambda res: self._set_text(result, res[1] if res[0] == "ok" else msg("check_error", e=res[1])))

        ttk.Button(pad, text=msg("check"), command=check).pack(anchor="w", pady=(8, 0))
        result.pack(fill="both", expand=True, pady=(8, 0))

    def known_points(self):
        """'Check with known points' - converts reference points and shows the difference to their known values."""
        win, pad = self._dialog("kpd_title")
        ttk.Label(pad, text=msg("kpd_text"), wraplength=620, justify="left").pack(anchor="w")
        box = scrolledtext.ScrolledText(pad, height=8, width=84, wrap="none")
        box.pack(fill="x", pady=8)
        box.insert("1.0", msg("kpd_template"))
        order = tk.BooleanVar(value=False)
        ttk.Checkbutton(pad, text=msg("kpd_order_chk"), variable=order).pack(anchor="w")
        result = scrolledtext.ScrolledText(pad, height=16, width=84, wrap="none", state="disabled")

        def check():
            rows, errors = parse_points_text(box.get("1.0", "end"))
            if errors:
                self._set_text(result, "\n".join(errors))
                return
            if not rows:
                messagebox.showwarning(msg("warn_title"), msg("kpd_none"), parent=win)
                return
            try:
                s = self.read_systems()
            except ValueError as e:
                messagebox.showwarning(msg("warn_title"), str(e), parent=win)
                return
            self._set_text(result, msg("working"))

            def work():
                tf = CoordTransformer(s["src_epsg"], s["dst_epsg"], "auto", s["src_vert"], s["dst_vert"], s["grids"])
                return "\n".join(check_known_points(rows, tf, order.get())["lines"])

            self.run_in_thread(work, lambda res: self._set_text(result, res[1] if res[0] == "ok" else msg("check_error", e=res[1])))

        ttk.Button(pad, text=msg("check"), command=check).pack(anchor="w", pady=(8, 0))
        result.pack(fill="both", expand=True, pady=(8, 0))


def run_gui():
    if tk is None:
        print("The window needs tkinter. On Linux install it with:  sudo apt install python3-tk")
        return 1
    set_language(default_language())
    if sys.platform.startswith("win"):
        try:  # sharp text on high-DPI screens
            import ctypes
            ctypes.windll.shcore.SetProcessDpiAwareness(1)
        except Exception:
            pass
    root = tk.Tk()
    root.withdraw()
    if not ensure_dependencies():
        root.destroy()
        return 1
    root.deiconify()
    App(root)
    root.mainloop()
    return 0


def _gui_entry():
    try:
        return run_gui()
    except Exception:
        text = traceback.format_exc()
        print(text)
        try:
            Path(__file__).with_name("las_transform_gui_error.txt").write_text(text, encoding="utf-8")
        except Exception:
            pass
        if sys.stdin is not None and sys.stdin.isatty():
            input("Press Enter to close ...")
        return 1


if __name__ == "__main__":
    # with arguments: command-line mode (python las_transform_gui.py in.laz out.laz --dst-epsg 2177)
    # without arguments (e.g. double-click): open the window
    sys.exit(main() if len(sys.argv) > 1 else _gui_entry())
