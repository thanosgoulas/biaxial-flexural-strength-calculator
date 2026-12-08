// TeX for the implemented equations (identical to the Python version "Formulas & references" tab).
export const TEX = {
  ror: String.raw`\sigma = \frac{3F}{2\pi h^2}\left[(1-\nu)\,\frac{D_S^2 - D_L^2}{2D^2} + (1+\nu)\ln\frac{D_S}{D_L}\right]`,
  p3b: String.raw`\sigma = -0.2387\,\frac{F\,(X - Y)}{h^2}`,
  p3bX: String.raw`X = (1+\nu)\ln\!\left(\frac{r_2}{r_3}\right)^{2} + (1-\nu)\,\frac{r_2^2 - r_3^2}{2r_1^2}`,
  p3bY: String.raw`Y = (1+\nu)\left[1 + \ln\!\left(\frac{r_1}{r_3}\right)^{2}\right] + (1-\nu)\,\frac{r_1^2 - r_3^2}{r_3^2}`,
  b3b: String.raw`\sigma = f\,\frac{F}{h^2}`,
  weibullP: String.raw`P(\sigma) = 1 - \exp\!\left[-\left(\frac{\sigma}{\sigma_0}\right)^{m}\right]`,
  weibullScore: String.raw`\frac{\sum_i \sigma_i^{m}\ln\sigma_i}{\sum_i \sigma_i^{m}} - \frac{1}{n}\sum_i \ln\sigma_i - \frac{1}{m} = 0`,
  weibullS0: String.raw`\sigma_0 = \left(\frac{1}{n}\sum_i \sigma_i^{m}\right)^{1/m}`,
  rank: String.raw`P_i = \frac{i - 0.5}{n}`,
  line: String.raw`\ln\ln\frac{1}{1-P} = m\ln\sigma - m\ln\sigma_0`,
}

export const REFS = {
  ror: "ASTM C1499 — Standard Test Method for Monotonic Equibiaxial Flexural Strength of Advanced Ceramics at Ambient Temperature. Stress is the maximum equibiaxial tensile stress on the lower face within the load ring.",
  p3b: "ISO 6872 — Dentistry — Ceramic materials. The form above is the ISO 6872 / Wachtman expression for monolayered discs. ISO 6872 recommends r₂ = h/3 when the piston contact radius is not known.",
  b3b: "Börger A., Supancic P., Danzer R. The ball on three balls test for strength testing of brittle discs: stress distribution in the disc. J. Eur. Ceram. Soc. 22 (2002) 1425–1436. Börger A., Supancic P., Danzer R. The ball on three balls test for strength testing of brittle discs: Part II — analysis of possible errors in the strength determination. J. Eur. Ceram. Soc. 24 (2004) 2917–2928.",
  weibull: "Weibull W. A statistical distribution function of wide applicability. J. Appl. Mech. 18 (1951) 293–297. See also EN ISO 20501 (ISO 20501:2019, which replaces EN 843-5) and ASTM C1239 for Weibull analysis of ceramic strength data; ASTM C1161 sets the sample sizes (at least 10 specimens for a mean strength, at least 30 to report a Weibull modulus).",
}
