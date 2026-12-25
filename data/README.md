# Input data (not included)

The analysis uses Mozambique Demographic and Health Survey recode files obtained from [The DHS Program](https://dhsprogram.com/). DHS microdata are not redistributed in this repository. Users must register with the DHS Program, accept the applicable data-use conditions, and download the files themselves.

## Expected folders

Set `MOZ_RMNH_DATA_ROOT` to a directory with this structure:

```text
<MOZ_RMNH_DATA_ROOT>/
├── Mozambique__1997-2018DHS/
│   └── .../                         # downloaded/extracted recodes, any nesting depth
└── raw_2023/                        # 2022–23 DHS recodes for R_LCCI_2023
```

The main scripts search `Mozambique__1997-2018DHS/` recursively for filenames matching `MZ<type><phase>` where `<type>` is `IR`, `BR`, `KR` or `HR`, and `<phase>` is the DHS recode phase used by the corresponding survey round:

| Survey | Phase used by code | Recode types |
|---|---|---|
| Mozambique DHS 1997 | 31 | IR, BR, KR, HR |
| Mozambique DHS 2003 | 41 | IR, BR, KR, HR |
| Mozambique DHS 2011 | 62 | IR, BR, KR, HR |
| Mozambique DHS 2015 (AIS) | 71 | IR, BR, KR, HR as available |
| Mozambique IMASIDA 2018 | 7A | IR, KR, HR as available; no BR |
| Mozambique DHS 2022–23 | 82 | IR, BR, KR, HR |

`.dta`, `.sav`, `.sas7bdat` and `.zip` archives are supported. If several copies exist, the code prefers formats in the order DTA, SAV, SAS7BDAT, ZIP. The 2022–23 folder can instead be placed elsewhere and supplied through `MOZ_RMNH_RAW2023_DIR`.

## Notes on primary and sensitivity inputs

- Primary composites use the four rounds with complete component series: 1997, 2003, 2011 and 2015.
- The 2018 IMASIDA survey contributes only to the individually reported ITN, basic drinking water and basic sanitation projection models.
- PMTCT is not derived from microdata; the script uses the national values reported in DHS reports. No public-use recode file is needed for that indicator.
- The 2022–23 DHS is used only for the sensitivity analyses and requires the DHS-8 recodes in `raw_2023/`.

Exact expected checksums and filenames depend on the DHS release downloaded; the scripts select files by survey phase/type and can read the standard DHS recode formats listed above.
