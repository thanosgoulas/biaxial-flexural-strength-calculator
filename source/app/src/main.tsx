import { StrictMode } from "react"
import { createRoot } from "react-dom/client"
import "@/index.css"
import { loadNativeSettings } from "@/lib/settings"
import App from "@/App"

// In the Windows app, apply the saved appearance before the first paint (at most a fraction of a second).
void loadNativeSettings().finally(() => {
  createRoot(document.getElementById("root")!).render(
    <StrictMode>
      <App />
    </StrictMode>,
  )
})
