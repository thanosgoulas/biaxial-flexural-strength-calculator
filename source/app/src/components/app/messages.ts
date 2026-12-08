// Plain-language wording for problems the calculation can report.
const EXTREME = new Set(["float division by zero", "math domain error", "(34, 'Numerical result out of range')"])

export function friendlyError(msg: string): string {
  if (EXTREME.has(msg))
    return "These values are too extreme to calculate. Check that no dimension is effectively zero or enormous, and that the units are right."
  return msg
}
