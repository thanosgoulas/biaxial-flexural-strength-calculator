
export const VERSION = "1.0"
export const REPO = "https://github.com/thanosgoulas/biaxial-flexural-strength-calculator"

export function AboutView() {
  return (
    <div className="mx-auto flex w-full max-w-[61.333rem] flex-col gap-5 px-5 py-6 sm:px-10">
      <section className="bg-card rounded-2xl border p-6 flex flex-col gap-3 text-[0.95rem] leading-relaxed">
          <h2 className="text-base font-semibold">About</h2>
          <p className="text-lg font-semibold">
            Biaxial Flexural Strength Calculator <span className="num text-primary-text">v{VERSION}</span>
          </p>
          <p>
            Author: Dr Thanos Goulas
            <br />
            Contact: <a className="text-primary-text underline-offset-2 hover:underline" href="mailto:thanosgoulas@outlook.com">thanosgoulas@outlook.com</a>
            <br />
            Source code and updates: <a className="text-primary-text underline-offset-2 hover:underline" href={REPO}>{REPO.replace("https://", "")}</a>
          </p>
          <p>Feedback, bug reports and suggestions are welcome. Please open an issue on the GitHub repository or get in touch by email.</p>
          <p>
            This tool calculates the biaxial flexural strength of ceramic disc specimens using the closed-form stress solutions for three standard test configurations:
            ring-on-ring (ASTM C1499), piston-on-three-balls (ISO 6872) and ball-on-three-balls (B3B). A two-parameter Weibull statistical module is included for batch
            analysis of strength data. The Weibull modulus and characteristic strength are fitted by maximum likelihood estimation. Specimen data, Weibull parameters and
            plot coordinates can be exported to CSV for further processing in external plotting software.
          </p>
          <p>
            Stress output is in MPa. All calculations are performed internally in SI units. The exact equations used are documented in the Formulas tab.
          </p>
          <p>
            If this tool is used in work that leads to a publication, a citation would be appreciated: Goulas, A. (2026). <i>Biaxial Flexural Strength Calculator</i> (Version {VERSION}) [Computer software]. {REPO}
          </p>
        </section>
      <section className="bg-card rounded-2xl border p-6 flex flex-col gap-3 text-sm leading-relaxed">
          <h2 className="text-base font-semibold">Licence and disclaimer</h2>
          <p>Copyright (c) 2026 Dr Thanos Goulas. Released under the MIT License.</p>
          <p>
            This software is provided as an engineering aid. The accuracy of calculated values depends on the validity of the input parameters and the underlying
            assumptions of the chosen test standard. The user is responsible for verifying results against the relevant standard and for confirming the
            appropriateness of the test method for their specific application.
          </p>
          <p>THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED.</p>
          <p className="text-muted-foreground">
            Built with shadcn/ui, ReUI, Radix UI, Base UI, TanStack Table, Recharts, ExcelJS, KaTeX, Tailwind CSS and React (MIT licences); Inter font (SIL Open Font
            License). Full notices: THIRD_PARTY_NOTICES.md in the repository.
          </p>
        </section>
    </div>
  )
}
