import { useMemo } from "react"
import katex from "katex"
import { cn } from "@/lib/utils"

export function Tex({ tex, display = false, className }: { tex: string; display?: boolean; className?: string }) {
  const html = useMemo(() => {
    try {
      return katex.renderToString(tex, { displayMode: display, throwOnError: false, output: "htmlAndMathml" })
    } catch {
      return tex
    }
  }, [tex, display])
  return <span className={cn(display && "block", className)} dangerouslySetInnerHTML={{ __html: html }} />
}
