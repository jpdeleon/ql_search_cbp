"""Registry of the input catalogs used to build the EB target table."""

from __future__ import annotations

from dataclasses import dataclass

VIZIER_MIRRORS = (
    "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
    "https://vizier.cds.unistra.fr/viz-bin/asu-tsv",
)


@dataclass(frozen=True)
class Source:
    """One downloadable input table.

    ``kind`` is ``"vizier"`` (``ident`` is a VizieR table name) or ``"url"``
    (``ident`` is a direct CSV link).
    """

    name: str
    kind: str
    ident: str
    reference: str
    role: str


SOURCES: tuple[Source, ...] = (
    Source(
        name="prsa2022",
        kind="url",
        ident=(
            "https://archive.stsci.edu/hlsps/tess-ebs/"
            "hlsp_tess-ebs_tess_lcf-ffi_s0001-s0026_tess_v1.0_cat.csv"
        ),
        reference="Prsa et al. 2022, ApJS 258, 16 (MAST HLSP tess-ebs v1.0)",
        role="base TESS target list, ephemerides and eclipse morphology",
    ),
    Source(
        name="kirk2016",
        kind="vizier",
        ident="J/AJ/151/68/catalog",
        reference="Kirk et al. 2016, AJ 151, 68 (Villanova Kepler EB catalog DR3)",
        role="base Kepler target list and ephemerides",
    ),
    Source(
        name="ijspeert2024",
        kind="vizier",
        ident="J/A+A/691/A242/obaf-eb1",
        reference="IJspeert et al. 2024, A&A 691, A242",
        role="independent TESS period and epoch cross-check (OBAF EBs)",
    ),
    Source(
        name="justesen2021_t2",
        kind="vizier",
        ident="J/ApJ/912/123/table2",
        reference="Justesen & Albrecht 2021, ApJ 912, 123, table 2",
        role="secondary eclipse timing and ecosw for southern TESS EBs",
    ),
    Source(
        name="justesen2021_t3",
        kind="vizier",
        ident="J/ApJ/912/123/table3",
        reference="Justesen & Albrecht 2021, ApJ 912, 123, table 3",
        role="fitted radius ratio, a/R1, ecosw, esinw, inclination, light ratio",
    ),
    Source(
        name="shi2022",
        kind="vizier",
        ident="J/ApJS/259/50/table1",
        reference="Shi et al. 2022, ApJS 259, 50",
        role="EA-type (detached) membership flag",
    ),
    Source(
        name="graczyk2019",
        kind="vizier",
        ident="J/ApJ/872/85/sample",
        reference="Graczyk et al. 2019, ApJ 872, 85",
        role="well-characterized detached binaries: e, w, i, r1, r2, q",
    ),
    Source(
        name="southworth2015",
        kind="vizier",
        ident="V/152/debcat",
        reference="Southworth 2015, DEBCat (VizieR V/152)",
        role="component masses for the mass ratio",
    ),
    Source(
        name="zasche2022_double",
        kind="vizier",
        ident="J/A+A/664/A96/table1",
        reference="Zasche et al. 2022, A&A 664, A96",
        role="multiply eclipsing system flag",
    ),
    Source(
        name="zasche2022_quad",
        kind="vizier",
        ident="J/A+A/664/A96/tablea1",
        reference="Zasche et al. 2022, A&A 664, A96",
        role="multiply eclipsing system flag",
    ),
    Source(
        name="ding2024",
        kind="vizier",
        ident="J/AJ/167/192/table3",
        reference="Ding et al. 2024, AJ 167, 192",
        role="TESS contact binary candidate flag",
    ),
    Source(
        name="pesta2023",
        kind="vizier",
        ident="J/A+A/672/A176/table1",
        reference="Pesta & Pejcha 2023, A&A 672, A176",
        role="Kepler/K2 contact binary candidate flag",
    ),
)


def get_source(name: str) -> Source:
    for source in SOURCES:
        if source.name == name:
            return source
    raise KeyError(f"Unknown catalog source: {name}")
