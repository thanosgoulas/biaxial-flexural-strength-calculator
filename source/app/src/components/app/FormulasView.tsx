import type { ReactNode } from "react"
import { Tex } from "@/components/app/Tex"
import { REFS, TEX } from "@/components/app/formulas"

function Section({ n, title, children, refText }: { n: string; title: string; children: ReactNode; refText?: string }) {
  return (
    <section className="bg-card flex flex-col gap-2 rounded-2xl border p-6 text-[0.95rem] leading-relaxed">
      <h2 className="mb-1 flex items-center gap-2 text-base font-semibold">
        <span className="num text-primary-text">{n}</span> {title}
      </h2>
      {children}
      {refText && <p className="text-muted-foreground mt-1 border-t pt-3 text-sm italic">{refText}</p>}
    </section>
  )
}

export function FormulasView() {
  return (
    <div className="mx-auto flex w-full max-w-[61.333rem] flex-col gap-5 px-5 py-6 sm:px-10">
      <Section n="0" title="Symbols and units">
        <ul className="grid gap-1 sm:grid-cols-2">
          <li><Tex tex="F" /> force at failure [N]</li>
          <li><Tex tex="h" /> specimen thickness [m]</li>
          <li><Tex tex="\nu" /> Poisson's ratio [–]</li>
          <li><Tex tex="\sigma" /> maximum tensile stress on the lower (tensile) face [Pa]</li>
        </ul>
        <p>
          Lengths are entered in mm or m and force in N or kN (selectable). All formulas below are in SI units; inputs are converted internally and σ is
          reported in MPa.
        </p>
      </Section>

      <Section n="1" title="Ring-on-ring (ASTM C1499)" refText={REFS.ror}>
        <Tex display tex={TEX.ror} />
        <p><Tex tex="D_S" /> = support ring diameter, <Tex tex="D_L" /> = load ring diameter, <Tex tex="D" /> = specimen diameter.</p>
      </Section>

      <Section n="2" title="Piston-on-three-balls (ISO 6872)" refText={REFS.p3b}>
        <Tex display tex={TEX.p3b} />
        <p>with</p>
        <Tex display tex={TEX.p3bX} />
        <Tex display tex={TEX.p3bY} />
        <ul className="grid gap-0.5">
          <li><Tex tex="r_1" /> = radius of the support circle through the centres of the three balls</li>
          <li><Tex tex="r_2" /> = contact radius of the piston tip on the disc</li>
          <li><Tex tex="r_3" /> = specimen radius (= D / 2)</li>
        </ul>
      </Section>

      <Section n="3" title="Ball-on-three-balls (B3B)" refText={REFS.b3b}>
        <Tex display tex={TEX.b3b} />
        <p>
          <Tex tex="f" /> is a dimensionless geometry factor obtained from FEA. It depends on the specimen radius, the support ball radius and Poisson's ratio.
          Typical values lie in the range 1.2 – 2.0.
        </p>
      </Section>

      <Section n="4" title="Two-parameter Weibull statistics" refText={REFS.weibull}>
        <p>Probability of failure (cumulative distribution):</p>
        <Tex display tex={TEX.weibullP} />
        <p>
          <Tex tex="m" /> = Weibull modulus (shape parameter); <Tex tex="\sigma_0" /> = characteristic strength (the stress at which 63.2 % of specimens have failed).
        </p>
        <p><Tex tex="m" /> and <Tex tex="\sigma_0" /> are determined by maximum likelihood estimation (MLE). <Tex tex="m" /> is obtained by Newton–Raphson iteration on the MLE score equation:</p>
        <Tex display tex={TEX.weibullScore} />
        <p><Tex tex="\sigma_0" /> then follows from:</p>
        <Tex display tex={TEX.weibullS0} />
        <p>On the Weibull plot, the empirical probability of failure uses the median rank estimator</p>
        <Tex display tex={TEX.rank} />
        <p>
          for the i-th specimen (i = 1 … n) when strengths are sorted in ascending order. The linearised plot displays ln(ln(1/(1−P))) versus ln(σ), with the MLE fit
          line overlaid:
        </p>
        <Tex display tex={TEX.line} />
      </Section>
    </div>
  )
}
