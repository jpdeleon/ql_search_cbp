"""Small synthetic versions of every input catalog, as raw string tables."""

import pandas as pd
import pytest


def table(rows: list[dict]) -> pd.DataFrame:
    return (
        pd.DataFrame(rows)
        .astype(object)
        .where(lambda f: f.notna(), None)
        .astype(str)
        .replace({"None": None})
    )


@pytest.fixture
def raw_tables() -> dict[str, pd.DataFrame]:
    prsa = table(
        [
            # Detached TESS binary with both eclipses in the 2g model.
            dict(
                tess_id="100",
                signal_id="1",
                ra="10.0",
                dec="-20.0",
                Tmag="10.5",
                bjd0="1500.0",
                bjd0_uncert="0.001",
                period="10.0",
                period_uncert="1e-5",
                morph_coeff="0.2",
                prim_width_pf="0.02",
                prim_depth_pf="0.3",
                prim_pos_pf="1.0",
                sec_width_pf="0.02",
                sec_depth_pf="0.1",
                sec_pos_pf="0.55",
                prim_width_2g="0.021",
                prim_depth_2g="0.31",
                prim_pos_2g="0.0",
                sec_width_2g="0.019",
                sec_depth_2g="0.11",
                sec_pos_2g="0.54",
                sectors="1,2",
            ),
            # Second catalog signal for the same TIC.
            dict(
                tess_id="100",
                signal_id="2",
                ra="10.0",
                dec="-20.0",
                Tmag="10.5",
                bjd0="1501.0",
                bjd0_uncert="0.01",
                period="3.3",
                period_uncert="1e-4",
                morph_coeff="0.3",
                prim_width_pf=None,
                prim_depth_pf=None,
                prim_pos_pf="1.0",
                sec_width_pf=None,
                sec_depth_pf=None,
                sec_pos_pf=None,
                prim_width_2g=None,
                prim_depth_2g=None,
                prim_pos_2g=None,
                sec_width_2g=None,
                sec_depth_2g=None,
                sec_pos_2g=None,
                sectors="1",
            ),
            # pf-only secondary, primary offset from phase zero (suspect epoch).
            dict(
                tess_id="200",
                signal_id="1",
                ra="290.0",
                dec="40.0",
                Tmag="12.0",
                bjd0="1600.0",
                bjd0_uncert="0.002",
                period="5.0",
                period_uncert="1e-5",
                morph_coeff="0.4",
                prim_width_pf="0.03",
                prim_depth_pf="0.2",
                prim_pos_pf="0.9",
                sec_width_pf="0.03",
                sec_depth_pf="0.05",
                sec_pos_pf="0.4",
                prim_width_2g=None,
                prim_depth_2g=None,
                prim_pos_2g=None,
                sec_width_2g=None,
                sec_depth_2g=None,
                sec_pos_2g=None,
                sectors="14",
            ),
        ]
    )
    kirk = table(
        [
            dict(
                KIC="5000000",
                _RAJ2000="290.00001",
                _DEJ2000="40.00001",
                Kpmag="13.0",
                Morph="0.1",
                Per="5.0",
                e_Per="1e-6",
                BJD0="54960.0",
                e_BJD0="0.001",
                SC="True",
            ),
            dict(
                KIC="6000000",
                _RAJ2000="295.0",
                _DEJ2000="45.0",
                Kpmag="14.0",
                Morph="0.8",
                Per="0.4",
                e_Per="1e-6",
                BJD0="5487.3",
                e_BJD0="0.001",
                SC="False",
            ),
        ]
    )
    return {
        "prsa2022": prsa,
        "kirk2016": kirk,
        "ijspeert2024": table(
            [
                dict(TIC="100", PerSPOCy1="5.0", t0SPOCy1="1500.0"),
                dict(TIC="200", PerSPOCy1=None, t0SPOCy1=None, PerQLPy1="5.0", t0QLPy1="1600.0"),
            ]
        ),
        "justesen2021_t2": table(
            [dict(TIC="100", Per="10.0", t1="1500.0", t2="1505.4", ecosw="0.06")]
        ),
        "justesen2021_t3": table(
            [
                dict(
                    TIC="100",
                    Per="10.0",
                    rp="0.8",
                    **{"a/R1": "20.0"},
                    ecosw="0.06",
                    esinw="0.08",
                    inc="88.0",
                    fp="0.5",
                )
            ]
        ),
        "graczyk2019": table(
            [
                dict(
                    Name="X Lit",
                    _RAJ2000="10.0005",
                    _DEJ2000="-20.0005",
                    Per="10.0",
                    e="0.2",
                    e_e="0.01",
                    w="1.5707963",
                    e_w="0.01",
                    i="89.0",
                    e_i="0.1",
                    r1="0.05",
                    r2="0.04",
                    q="0.9",
                    L21V="0.6",
                )
            ]
        ),
        "southworth2015": table(
            [
                dict(
                    Name="X Lit",
                    _RAJ2000="10.0",
                    _DEJ2000="-20.0",
                    Per="10.0",
                    logM1="0.0",
                    e_logM1="0.01",
                    logM2="-0.1",
                    e_logM2="0.01",
                )
            ]
        ),
        "shi2022": table([dict(TIC="100")]),
        "zasche2022_double": table([dict(TIC="TIC  200")]),
        "zasche2022_quad": table([dict(TIC="TIC 999")]),
        "ding2024": table([dict(TIC="300")]),
        "pesta2023": table(
            [
                dict(**{"KIC/EPIC": "6000000"}, ProbLate="0.9", ProbEarly="0.0"),
                dict(**{"KIC/EPIC": "5000000"}, ProbLate="0.1", ProbEarly="0.2"),
            ]
        ),
    }
