// New / Open / Save / Save as, unsaved-changes questions, window title, and crash recovery.
import { toast } from "sonner"
import { getState, setState, subscribe, type AppState } from "@/lib/store"
import { makeProject, readProject } from "@/lib/project"
import { measurementName, readCsv, setupName, writeMeasurements, writeSetup, type ReadMeasurements } from "@/lib/csvfiles"
import { downloadBlob, lastSavedPath, native, pickFile, saveFailure, writeToPath } from "@/lib/files"
import { load, save as lsSave } from "@/lib/storage"

export const APP_VERSION = "1.0"
const APP_TITLE = `Biaxial Flexural Strength Calculator v${APP_VERSION}`

// ---------- the "save changes?" question (shown by <UnsavedDialog /> in App) ----------
export type UnsavedAnswer = "save" | "discard" | "cancel"
type Ask = { reason: "close" | "new" | "open"; resolve: (a: UnsavedAnswer) => void }
let asking: Ask | null = null
const askListeners = new Set<() => void>()
export const getAsk = () => asking
export function onAsk(l: () => void) {
  askListeners.add(l)
  return () => askListeners.delete(l)
}
function ask(reason: Ask["reason"]): Promise<UnsavedAnswer> {
  return new Promise((resolve) => {
    asking = {
      reason,
      resolve: (a) => {
        asking = null
        askListeners.forEach((l) => l())
        resolve(a)
      },
    }
    askListeners.forEach((l) => l())
  })
}

/** Before replacing the current work: ask if it has unsaved changes. Returns true to go ahead. */
async function okToReplace(reason: "new" | "open" | "close"): Promise<boolean> {
  const s = getState()
  if (!s.dirty || isEmpty()) return true
  const a = await ask(reason)
  if (a === "cancel") return false
  if (a === "save") return await saveFile()
  return true
}

function isEmpty() {
  return getState().batch.length === 0
}

const plural = (n: number, w: string) => `${n} ${w}${n === 1 ? "" : "s"}`
const csvBlob = (text: string) => new Blob([text], { type: "text/csv;charset=utf-8" })

// ---------- New / Open / Save ----------
/** Start a new set of measurements. The test set-up in the Calculator is kept. */
export async function newFile() {
  if (!(await okToReplace("new"))) return
  setState({ batch: [], fileName: null, filePath: null, canOverwrite: false, dirty: false })
  clearRecovery()
}

/** Open a file: measurements (.csv), a setup (.csv) or work saved by an earlier 1.0 build (.bfs). */
export async function openFile(given?: { name: string; path?: string; text: string }): Promise<"measurements" | "setup" | false> {
  let file = given ?? null
  if (!file) {
    try {
      file = await pickFile("open")
    } catch (e: any) {
      toast.error("Couldn't open the file", { description: String(e?.message ?? e) })
      return false
    }
  }
  if (!file) return false
  const s = getState()
  try {
    if (/\.(bfs|json)$/i.test(file.name)) {
      const r = readProject(file.text, { method: s.method, fu: s.fu, lu: s.lu })
      if (r.setupOnly) {
        applySetup(r.method, r.fu, r.lu, { ...s.values, [r.method]: r.values[r.method] })
        toast.success(`Loaded the setup from ${file.name}`, {
          description: (r.recognised ? "" : "This file was not made by this calculator; the values it contained were loaded where they matched. ") + "The specimens were kept.",
        })
        return "setup"
      }
      if (!(await okToReplace("open"))) return false
      applySetup(r.method, r.fu, r.lu, r.values)
      setState({ batch: r.batch, fileName: file.name, filePath: null, canOverwrite: false, dirty: false })
      clearRecovery()
      const notes = [`${plural(r.batch.length, "specimen")}.`, "Save now keeps them as a .csv file (the setup can be saved separately from the file menu)."]
      if (r.skippedRows) notes.push(`${plural(r.skippedRows, "specimen")} with unreadable values were left out.`)
      toast.success(`Opened ${file.name}`, { description: notes.join(" ") })
      return "measurements"
    }
    const r = readCsv(file.text, s)
    if (r.kind === "setup") {
      applySetup(r.method, r.fu, r.lu, r.values)
      toast.success(`Loaded the setup from ${file.name}`, { description: "Test method, units and fixture. The specimens were kept." })
      return "setup"
    }
    if (!(await okToReplace("open"))) return false
    setState({ batch: r.batch, fileName: file.name, filePath: file.path ?? null, canOverwrite: r.ownFormat, dirty: false })
    clearRecovery()
    toast.success(`Opened ${file.name}`, { description: measurementNotes(r).join(" ") })
    return "measurements"
  } catch (e: any) {
    toast.error(`Couldn't open ${file.name}`, { description: String(e?.message ?? e) })
    return false
  }
}

function measurementNotes(r: ReadMeasurements) {
  const notes = [`${plural(r.batch.length, "specimen")}.`]
  if (r.skippedRows) notes.push(`${plural(r.skippedRows, "row")} without a readable strength were left out.`)
  if (r.mismatched) notes.push(`${plural(r.mismatched, "specimen")}: σ didn't match its load and geometry (edited outside the app?), so σ was kept as written and won't be recalculated.`)
  if (!r.ownFormat) notes.push("Save will ask for a name, so the original file isn't changed.")
  return notes
}

/** Add the specimens of a measurement file to the batch (Add data → Import). A setup file loads the setup instead. */
export function importIntoBatch(file: { name: string; text: string }): boolean {
  const s = getState()
  try {
    const r = readCsv(file.text, s)
    if (r.kind === "setup") {
      applySetup(r.method, r.fu, r.lu, r.values)
      toast.success(`Loaded the setup from ${file.name}`, { description: "This was a setup file: test method, units and fixture were loaded." })
      return true
    }
    setState({ batch: [...s.batch, ...r.batch] })
    const notes = measurementNotes(r).filter((n) => !n.startsWith("Save will"))
    toast.success(`Added ${plural(r.batch.length, "specimen")} from ${file.name}`, { description: notes.slice(1).join(" ") || undefined })
    return true
  } catch (e: any) {
    toast.error(`Couldn't import ${file.name}`, { description: String(e?.message ?? e) })
    return false
  }
}

function applySetup(method: AppState["method"], fu: AppState["fu"], lu: AppState["lu"], values: AppState["values"]) {
  setState({ method, fu, lu, values })
}

/** Save the specimens to the open file if it is one of ours (Windows app), otherwise ask where. */
export async function saveFile(): Promise<boolean> {
  const s = getState()
  if (native && s.filePath && s.canOverwrite) {
    const r = await writeToPath(s.filePath, csvBlob(writeMeasurements(s.batch)))
    if (r === "saved") {
      setState({ dirty: false })
      clearRecovery()
      toast.success(`Saved ${s.fileName}`)
      return true
    }
    toast.error(saveFailure().title, { description: saveFailure().description })
    return false
  }
  return saveFileAs()
}

export async function saveFileAs(): Promise<boolean> {
  const s = getState()
  const name = measurementName(s.fileName)
  const r = await downloadBlob(csvBlob(writeMeasurements(s.batch)), name)
  if (r === "saved") {
    const path = native ? lastSavedPath ?? null : null
    const savedName = path ? path.split(/[\\/]/).pop()! : name
    setState({ dirty: false, filePath: path, fileName: savedName, canOverwrite: true })
    clearRecovery()
    toast.success(`Saved ${savedName}`)
    return true
  }
  if (r === "failed") toast.error(saveFailure().title, { description: saveFailure().description })
  return false
}

/** Save the test set-up (method, units, fixture and specimen inputs) as its own .csv file. */
export async function saveSetup(): Promise<boolean> {
  const s = getState()
  const r = await downloadBlob(csvBlob(writeSetup(s, APP_VERSION)), setupName(s.method))
  if (r === "saved") {
    const path = native ? lastSavedPath : undefined
    toast.success(`Saved the setup${path ? " as " + path.split(/[\\/]/).pop() : ""}`)
    return true
  }
  if (r === "failed") toast.error(saveFailure().title, { description: saveFailure().description })
  return false
}

// ---------- closing the window (Windows app) ----------
export function installCloseHandler() {
  native?.onMenu(async (cmd) => {
    if (cmd !== "close-request") return
    const s = getState()
    if (!s.dirty || isEmpty()) {
      native?.closePending()
      await clearRecovery()
      native?.confirmClose()
      return
    }
    native?.closePending() // the question is on screen: the bridge must not force the window shut
    const a = await ask("close")
    if (a === "cancel") {
      native?.closeCancelled()
      return
    }
    if (a === "save" && !(await saveFile())) {
      native?.closeCancelled()
      return
    }
    await clearRecovery()
    native?.confirmClose()
  })
}

// ---------- window title ----------
export function installTitle() {
  let last = ""
  const update = () => {
    const s = getState()
    const t = `${s.dirty && !isEmpty() ? "• " : ""}${s.fileName ? s.fileName + " — " : ""}${APP_TITLE}`
    if (t === last) return
    last = t
    document.title = t
    native?.setTitle(t)
  }
  update()
  subscribe(update)
}

// ---------- crash recovery ----------
const RECOVERY_KEY = "recovery"
interface Recovery {
  savedAt: string
  fileName: string | null
  filePath: string | null
  canOverwrite?: boolean
  project: ReturnType<typeof makeProject>
}

async function writeRecovery(r: Recovery | null) {
  const text = r ? JSON.stringify(r) : ""
  if (native) await native.storageSet(RECOVERY_KEY, text)
  else lsSave("bfsc.recovery", r)
}

/** Forget the recovery copy. Resolves when done (or after 1 s at most, so closing never waits long). */
export function clearRecovery(): Promise<void> {
  cancelPendingRecovery()
  return Promise.race([writeRecovery(null).then(() => undefined), new Promise<void>((r) => setTimeout(r, 1000))])
}

/** Every few seconds while there are unsaved changes, keep a copy so nothing is lost if Windows or the app crashes. */
let recoveryTimer: ReturnType<typeof setTimeout> | null = null
function cancelPendingRecovery() {
  if (recoveryTimer) clearTimeout(recoveryTimer)
  recoveryTimer = null
}

export function installRecovery() {
  subscribe(() => {
    const s = getState()
    if (!s.dirty || isEmpty()) return
    if (recoveryTimer) return
    recoveryTimer = setTimeout(() => {
      recoveryTimer = null
      const st = getState()
      if (!st.dirty || isEmpty()) return
      void writeRecovery({ savedAt: new Date().toISOString(), fileName: st.fileName, filePath: st.filePath, canOverwrite: st.canOverwrite, project: makeProject(st, APP_VERSION) })
    }, 2000)
  })
}

/** Unsaved work left by a crash, if any. */
export async function readRecovery(): Promise<Recovery | null> {
  try {
    const raw = native ? await native.storageGet(RECOVERY_KEY) : JSON.stringify(load("bfsc.recovery", null))
    if (!raw || raw === "null") return null
    const r = JSON.parse(raw) as Recovery
    return r && r.project && r.savedAt ? r : null
  } catch {
    return null
  }
}

export function restoreRecovery(r: Recovery) {
  const s = getState()
  const opened = readProject(JSON.stringify(r.project), { method: s.method, fu: s.fu, lu: s.lu })
  setState({ method: opened.method, fu: opened.fu, lu: opened.lu, values: opened.values, batch: opened.batch, fileName: r.fileName, filePath: r.filePath, canOverwrite: !!r.canOverwrite && !!r.filePath && /\.csv$/i.test(r.filePath), dirty: true })
}

// ---------- keyboard shortcuts ----------
export function installShortcuts() {
  window.addEventListener(
    "keydown",
    (e) => {
      if (!(e.ctrlKey || e.metaKey) || e.altKey) return
      const k = e.key.toLowerCase()
      if (k === "s") {
        e.preventDefault()
        void (e.shiftKey ? saveFileAs() : saveFile())
      } else if (k === "o") {
        e.preventDefault()
        void openFile()
      } else if (k === "n") {
        e.preventDefault()
        void newFile()
      } else if (k === "p") e.preventDefault()
    },
    true,
  )
}
