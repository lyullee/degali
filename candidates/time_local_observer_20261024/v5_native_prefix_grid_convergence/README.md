# Native prefix grid-convergence probe

This isolated candidate executes the strict native DEGADIS source, observer,
PSS and SSG paths for synthetic source prefixes common through 600 s. It tests
observer grids 9, 17 and 33 at 180, 300 and 600 s, retaining unsupported or
failed values as status records rather than zeros.

The interval-scaled collector start is a runtime wrapper: `min(stpo,
0.5*(tdown-tup))`; the native ODE and 0.003 relative tolerance are unchanged.
It is a numerical probe only, not a warm098 calculation or validation.
