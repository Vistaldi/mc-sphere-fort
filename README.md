# mc-sphere-fort

**EN | Українська нижче**

Monte Carlo simulation of neutron transport in a two-sphere concentric geometry with a point fission source (U-235). The code uses a multi-group approximation and reports group (spectral) fluxes in each sphere and for the whole model, together with statistical errors.

## Features
- **Concentric geometry**:
  - Main sphere with radius `r_sph`
  - Inner sphere at a distance `th_det` from the surface `r_sph`
  - Defines **three regions (cells)**:
    1. Inner volume up to `r_sph - th_det`
    2. Shell between `r_sph - th_det` and `r_sph`
    3. Full volume of the sphere with radius `r_sph`

- **Source**: Point fission source (U-235) with **Maxwell fission energy spectrum** (group-wise)
- **Transport**: Multi-group neutron transport with tabulated cross-section data from `libs/`
- **Input/Output**: Text files for easy scripting and post-processing
- **Progress display**: Simple console progress bar

## Repository layout
```
.
├─ mc_sphere_fort.f90        # main program
├─ progress_utils.f90        # console progress helpers
├─ Makefile                  # build with gfortran
├─ input.txt                 # example input
├─ libs/                     # nuclear data libraries (text)
│  ├─ scattering_angle_cosine_H.txt
│  ├─ energy_reduction_H.txt
│  ├─ mu_pmu_elastic_Fe56.txt
│  └─ general_xs_data_Fe56.txt
├─ variables-en.txt          # variable names, descriptions, types (EN)
├─ variables-ua.txt          # same, Ukrainian
└─ output.txt                # simulation output (generated)
```

## Build (Ubuntu / gfortran)
Requirements: `gfortran` (e.g., `sudo apt update && sudo apt install gfortran`)

```bash
make            # builds ./mc-sphere-fort
./mc-sphere-fort
make clean
```

> Tip: Use **LF** line endings on Linux. Paths in source use `./libs/…`.

## Input format (`input.txt`)
Plain text; each value on its line (comments here are for clarity):

```
500000                         Number of histories
1000                           Number of cycles
0.0      0.0       0.0         Source position (x, y, z)
0.0      0.0       0.0         Sphere center position (x, y, z)
27.0                           Sphere radius
2.0                            Detector thickness

mu_pmu_elastic_Fe56            # library file (in libs/)
general_xs_data_Fe56           # library file (in libs/)

2.221961E-04                   Maxwell fission energy spectrum (group-wise)
2.619022E-03
...
3.025442E-07
```

- **Libraries** are looked up in `./libs/`. Example names you’re using:
  - `scattering_angle_cosine_H.txt`
  - `energy_reduction_H.txt`
  - `mu_pmu_elastic_Fe56.txt`
  - `general_xs_data_Fe56.txt`
- **Spectrum** is provided as group-wise probabilities/weights (Maxwell fission energy spectrum).

## Output
`output.txt` contains group fluxes (for both spheres and total model) and their statistical standard deviations.

## Variables reference
See `variables-en.txt` (EN) and `variables-ua.txt` (UA) for **Variable | Description | Type** where types are:
- `r(8)` → `real(8)`, `i(4)` → `integer(4)`, `cha` → `character`

---

## Українська

**mc-sphere-fort** — програма моделювання переносу нейтронів методом Монте-Карло в багатогруповому наближенні для двох концентричних сфер з точковим джерелом поділу U-235. Повертає групові (спектральні) потоки в кожній сфері та по всій моделі разом зі статистичними похибками.

## Можливості
- **Концентрична геометрія**:
  - Основна сфера з радіусом `r_sph`
  - Внутрішня сфера на відстані `th_det` від поверхні `r_sph`
  - Визначає **три області (комірки)**:
    1. Внутрішній об’єм до `r_sph - th_det`
    2. Шар між `r_sph - th_det` і `r_sph`
    3. Увесь об’єм сфери радіуса `r_sph`

- **Джерело**: Точкове джерело поділу (U-235) з **максвеллівським спектром поділу** (по групах)
- **Перенесення**: Багатогрупове перенесення нейтронів з табличними константами з каталогу `libs/`
- **Ввід/вивід**: Текстові файли для зручної обробки
- **Прогрес**: Простий індикатор у консолі

## Структура
(див. дерево вище)

## Збірка (Ubuntu / gfortran)
Встановіть `gfortran`:
```bash
sudo apt update && sudo apt install gfortran
make
./mc-sphere-fort
```
> Використовуйте **LF** (Unix-рядки). Шляхи до бібліотек у коді у форматі `./libs/...`.

## Формат `input.txt`
(див. приклад вище)

- **Бібліотеки** лежать у `./libs/` (наприклад: `scattering_angle_cosine_H.txt`, `energy_reduction_H.txt`, `mu_pmu_elastic_Fe56.txt`, `general_xs_data_Fe56.txt`).
- **Спектр Максвелла поділу** задається значеннями по групах.

## Вивід
`output.txt` містить групові потоки (для обох сфер та для всієї моделі) і стандартні відхилення.

## Довідник змінних
Див. `variables-en.txt` (англійською) та `variables-ua.txt` (українською). Типи:
- `r(8)` → `real(8)`, `i(4)` → `integer(4)`, `cha` → `character`

---

## License
This project is licensed under the **MIT License** (see LICENSE).

---

## Equivalent MCNP input (reference)

The snippet below reproduces the same **two concentric spheres** geometry
with a **point U‑235 fission source** using a **Maxwell fission energy spectrum**
(`a = 1.273 MeV`). Radii correspond to `r_sph = 27.0 cm` and inner radius
`r_sph - th_det = 25.0 cm` (i.e., `th_det = 2.0 cm`).

> **Units:** distances in cm, energies in MeV.

```plaintext
sphere problem
c --- cells ---------------------------------------------------------------
1  1 8.48644E-2     -1     imp:n=1    $ inner region (r < 25)
2  1 8.48644E-2   1 -2     imp:n=1    $ shell (25 < r < 27)
3  0              2        imp:n=0    $ outside (r > 27)

c --- surfaces ------------------------------------------------------------
1  so 25.0                         $ inner sphere radius = r_sph - th_det
2  so 27.0                         $ outer sphere radius = r_sph

c --- source: point at origin, Maxwell fission spectrum ------------------
sdef pos = 0.0 0.0 0.0 erg = d1
sp1 -2 1.273                       $ Maxwell spectrum, a = 1.273 MeV
c --- tallies: cell-averaged neutron flux, group-resolved ---------------
f4:n 1 2 (1 2)                     $ flux in 1, 2, and total (union of 1+2)
e4 1.0000E-11 5.0435E-06 1.0677E-05 3.7267E-05 1.0130E-04 2.1445E-04 &
   4.5400E-04 1.5846E-03 3.3546E-03 7.1017E-03 1.5034E-02 2.1875E-02 &
   2.4176E-02 2.6058E-02 3.1828E-02 4.0868E-02 6.7379E-02 1.1109E-01 &
   1.8316E-01 2.9721E-01 3.6883E-01 4.9787E-01 5.5023E-01 6.0810E-01 &
   6.7205E-01 7.4274E-01 8.2085E-01 9.0718E-01 1.0026E+00 1.1080E+00 &
   1.2246E+00 1.3534E+00 1.4957E+00 1.6530E+00 1.9205E+00 2.2313E+00 &
   2.3457E+00 2.3652E+00 2.3852E+00 2.4660E+00 2.7253E+00 3.0119E+00 &
   3.6788E+00 4.9658E+00 6.0653E+00 7.4082E+00 8.6071E+00 1.0000E+01 &
   1.2214E+01 1.4191E+01 1.7332E+01 1.9640E+01
c --- materials ----------------------------------------------------------
m1 26056.71c 1    $ material: Fe-56
nps 50000000
```

**Notes**
- With `sp1 -2 a`, MCNP uses a Maxwell fission spectrum with temperature `a` (MeV).
- Energy bin edges in `e4` match the 51-group structure used by the Fortran code.
- Number density `8.48644E-2` in the example corresponds to Fe‑56 (pure iron) in atoms/b‑cm.
- Important: in the tally card `f4:n 1 2 (1 2)`, the `(1 2)` notation means the **union of cells 1 and 2** (combined flux), not a list of separate tallies.
