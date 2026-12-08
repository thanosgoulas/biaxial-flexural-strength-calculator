// Saving and opening files.
// - In the Windows app, the desktop bridge (desktop/resources/js/bridge.js) gives native Save/Open dialogs.
// - In a published artifact, downloads go through the platform's "downloads" capability.
// - Elsewhere (opened as a local file in a browser) a normal browser download / file picker is used.

type DL = { save: (r: { filename: string; data: Blob | string }) => Promise<{ status: string }> } | null
let dl: Promise<DL> | null = null
function getDownloads(): Promise<DL> {
  if (!dl) {
    const c = (window as any).claude
    dl = c?.use
      ? Promise.race([c.use("downloads") as Promise<DL>, new Promise<DL>((r) => setTimeout(() => r(null), 10000))]).catch(() => null)
      : Promise.resolve(null)
  }
  return dl
}
if (typeof window !== "undefined") setTimeout(() => void getDownloads(), 0)

export interface NativeBridge {
  saveFile: (o: { defaultName: string; data: ArrayBuffer }) => Promise<{ status: "saved" | "cancelled"; path?: string }>
  writeFile: (path: string, data: ArrayBuffer) => Promise<{ status: "saved"; path: string }>
  openFile: (kind: "open" | "csv") => Promise<{ name: string; path?: string; text: string } | null>
  storageGet: (key: string) => Promise<string | null>
  storageSet: (key: string, value: string) => Promise<boolean>
  setTitle: (t: string) => void
  onMenu: (cb: (cmd: string) => void) => void
  closePending: () => void
  closeCancelled: () => void
  confirmClose: () => void
}

/** Present only inside the Windows app. */
export const native: NativeBridge | undefined = typeof window !== "undefined" ? (window as any).biaxialNative : undefined

/** Why the last native save failed (shown to the user). */
export let lastSaveError = ""

/** The path chosen in the last native Save dialog. */
export let lastSavedPath: string | undefined

export async function downloadBlob(blob: Blob, filename: string): Promise<"saved" | "declined" | "failed"> {
  if (native) {
    try {
      const r = await native.saveFile({ defaultName: filename, data: await blob.arrayBuffer() })
      lastSavedPath = r.path
      return r.status === "saved" ? "saved" : "declined"
    } catch (e: any) {
      lastSaveError = e && (e.message || e.code) ? String(e.message || e.code) : String(e)
      return "failed"
    }
  }
  const ns = await getDownloads()
  if (ns) {
    try {
      await ns.save({ filename, data: blob })
      return "saved"
    } catch (e: any) {
      return e?.code === "declined" ? "declined" : "failed"
    }
  }
  if ((window as any).claude?.use) return "failed"
  try {
    const url = URL.createObjectURL(blob)
    const a = document.createElement("a")
    a.href = url
    a.download = filename
    a.rel = "noopener"
    document.body.appendChild(a)
    a.click()
    a.remove()
    setTimeout(() => URL.revokeObjectURL(url), 4000)
    return "saved"
  } catch {
    return "failed"
  }
}

export async function copyText(text: string) {
  try {
    await navigator.clipboard.writeText(text)
    return true
  } catch {
    try {
      const ta = document.createElement("textarea")
      ta.value = text
      ta.style.position = "fixed"
      ta.style.opacity = "0"
      document.body.appendChild(ta)
      ta.select()
      const ok = document.execCommand("copy")
      ta.remove()
      return ok
    } catch {
      return false
    }
  }
}

/** Write straight to a known path (Windows app only). */
export async function writeToPath(path: string, blob: Blob): Promise<"saved" | "failed"> {
  if (!native) return "failed"
  try {
    await native.writeFile(path, await blob.arrayBuffer())
    return "saved"
  } catch (e: any) {
    lastSaveError = e && (e.message || e.code) ? String(e.message || e.code) : String(e)
    return "failed"
  }
}

export function pickFile(kind: "open" | "csv"): Promise<{ name: string; path?: string; text: string } | null> {
  if (native)
    return native.openFile(kind).catch((e: any) => {
      throw new Error(e && (e.message || e.code) ? String(e.message || e.code) : String(e))
    })
  return new Promise((resolve) => {
    const input = document.createElement("input")
    input.type = "file"
    input.accept = kind === "open" ? ".csv,.tsv,.txt,.bfs,.json,text/csv,text/plain" : ".csv,.tsv,.txt,text/csv,text/plain"
    input.onchange = async () => {
      const f = input.files?.[0]
      if (!f) return resolve(null)
      resolve({ name: f.name, text: await f.text() })
    }
    input.click()
  })
}

/** A file name Windows accepts: no reserved characters or names, no trailing dots/spaces, not too long. */
export const safeFilename = (name: string, fallback = "file") => {
  let s = name
    .replace(/[\\/:*?"<>|\u0000-\u001f]/g, "")
    .replace(/\s+/g, " ")
    .trim()
    .slice(0, 120)
    .replace(/[. ]+$/, "")
  if (/^(con|prn|aux|nul|com[0-9]|lpt[0-9])(\..*)?$/i.test(s)) s = "_" + s
  return s || fallback
}

/** Title + description for a failed save. */
export function saveFailure() {
  if (!native) return { title: "Saving files isn't available here.", description: "Use Copy instead, then paste into Excel or a text file." }
  return {
    title: "Couldn't save the file",
    description:
      "If it's open in another program (such as Excel), close it there and try again." + (lastSaveError ? ` (${lastSaveError})` : ""),
  }
}
