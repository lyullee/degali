# v29 — NASA7 ideal-gas NH3 / dry-air energy contract

This candidate replaces v28's mixed reference treatment; it does **not**
modify v28.  It uses the low-temperature (200–1000 K) NASA7 entries for NH3,
N2, O2, and Ar in Cantera 3.1's bundled `nasa_gas.yaml` (NH3: TPIS89; N2:
TPIS78; O2: TPIS89; Ar: L6/88).  NASA7's coupled `cp(T)` and `h(T)` makes
`dh/dT=cp` algebraically testable.  The published Cantera GRI30 documentation
also shows NH3's NASA7 200–1000 K interval.

The gas-only input range is 200–500 K and 50–1000 kPa, so 240.15 K and
293.15 K are included.  Dry air is N2/O2/Ar at fixed mole fractions
0.78084/0.20946/0.00934.  The mixture is explicitly ideal gas: it has no
NH3–air interaction, VLE, liquid, aerosol, water, ice, or source model.

`h_flow` and `u_stored` are intentionally distinct values with one common
species reference: `u_stored=h_flow-Rmix*T`, so
`h_flow-u_stored=p/rho=Rmix*T`.  The checker verifies numerical derivatives,
composition limits, common-reference invariance for closed and mass-balanced
open control volumes, pure NH3 NASA7-vs-HEOS comparisons, and source/phase
rejections.  The saturation test rejects only at/above the **pure-NH3**
saturation pressure; it is not a claimed NH3–air VLE boundary.
