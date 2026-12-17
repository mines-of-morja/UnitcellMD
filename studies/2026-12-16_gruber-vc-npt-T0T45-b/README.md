# 2026-12-16 Gruber electrolyte, NPT starts for the repeat runs at 0 and 45 °C (M1)

**Question.** Independent start points for `../2026-12-16_gruber-vc-nvt-T0T45-b`. The earlier runs at 0 and 45 °C come
from the 25 °C replica s1 only; these come from s2 and s3. They also give two more density values per temperature.

**Protocol.** That of `../2026-12-12_gruber-vc-Tscan-M1`, unchanged (2 ns NPT, Langevin BAOAB γ = 1/ps, barostat, 1 fs);
new seeds. Skip 0.5 ns for the density.
