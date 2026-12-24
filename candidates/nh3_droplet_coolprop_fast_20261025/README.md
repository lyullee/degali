# AbstractState performance backend candidate

This directory is separate from and does not modify the immutable v1 NH3
droplet candidate or its 648-condition snapshot.  The governing transfer and
energy equations, phase gates, bisection iteration count (120), and energy
tolerance are copied unchanged.  The only intended performance changes are:

- a per-instance pair of CoolProp HEOS `AbstractState` objects updated with
  `QT_INPUTS` for liquid and vapour saturation values;
- exact-temperature caching (no temperature rounding); and
- one cached ambient dry-air property dictionary per trajectory.

`test_nh3_droplet_coolprop_fast.py` checks property parity, a short trajectory,
energy residual tolerance, and the existing dry-air/phase exclusions.
`run_backend_audit.py` writes a fresh local audit and never overwrites one.

This remains RH=0 only. Wet-air NH3 absorption/fog and an independently
validated Stefan-flow closure are not implemented here and remain withheld.
