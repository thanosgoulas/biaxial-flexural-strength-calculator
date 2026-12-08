import { useSyncExternalStore } from "react"
import { ChevronDown, FilePlus2, FolderOpen, Save, SlidersHorizontal } from "lucide-react"
import { Button } from "@/components/ui/button"
import { DropdownMenu, DropdownMenuContent, DropdownMenuItem, DropdownMenuSeparator, DropdownMenuShortcut, DropdownMenuTrigger } from "@/components/ui/dropdown-menu"
import {
  AlertDialog, AlertDialogContent, AlertDialogDescription, AlertDialogFooter, AlertDialogHeader, AlertDialogTitle,
} from "@/components/ui/alert-dialog"
import { useApp, getState } from "@/lib/store"
import { clearRecovery, getAsk, newFile, onAsk, openFile, restoreRecovery, saveFile, saveFileAs, saveSetup, type readRecovery } from "@/lib/fileops"

/** File name and "unsaved" mark under the app name. */
export function FileStatus() {
  const name = useApp((s) => s.fileName)
  const dirty = useApp((s) => s.dirty && (s.batch.length > 0 || s.fileName !== null))
  if (!name && !dirty) return null
  return (
    <span className="text-muted-foreground flex min-w-0 items-center gap-1.5 text-xs" data-testid="file-status">
      <span className="max-w-[16rem] truncate">{name ?? "Untitled"}</span>
      {dirty && (
        <span className="flex items-center gap-1" title="Changes since the last save">
          <span className="bg-warning size-1.5 rounded-full" aria-hidden="true" />
          unsaved
        </span>
      )}
    </span>
  )
}

export function FileButtons() {
  return (
    <div className="flex items-center gap-2">
      <Button variant="outline" onClick={() => void openFile()} title="Open measurements or a setup (.csv) (Ctrl+O)" aria-label="Open…">
        <FolderOpen /> <span className="hidden lg:inline">Open…</span>
      </Button>
      <div className="flex">
        <Button variant="outline" className="rounded-r-none" onClick={() => void saveFile()} title="Save the measurements as .csv (Ctrl+S)" aria-label="Save">
          <Save /> <span className="hidden lg:inline">Save</span>
        </Button>
        <DropdownMenu modal={false}>
          <DropdownMenuTrigger asChild>
            <Button variant="outline" size="icon" className="-ml-px rounded-l-none" aria-label="More file options">
              <ChevronDown />
            </Button>
          </DropdownMenuTrigger>
          <DropdownMenuContent align="end" className="min-w-64">
            <DropdownMenuItem onSelect={() => void saveFileAs()}>
              <Save /> Save as…<DropdownMenuShortcut>Ctrl+Shift+S</DropdownMenuShortcut>
            </DropdownMenuItem>
            <DropdownMenuSeparator />
            <DropdownMenuItem onSelect={() => void saveSetup()}>
              <SlidersHorizontal /> Save setup…
            </DropdownMenuItem>
            <DropdownMenuItem onSelect={() => void openFile()}>
              <FolderOpen /> Open setup…
            </DropdownMenuItem>
            <DropdownMenuSeparator />
            <DropdownMenuItem onSelect={() => void newFile()}>
              <FilePlus2 /> New measurements<DropdownMenuShortcut>Ctrl+N</DropdownMenuShortcut>
            </DropdownMenuItem>
          </DropdownMenuContent>
        </DropdownMenu>
      </div>
    </div>
  )
}

/** "Save changes?" — shown before closing, New or Open when there is unsaved work. */
export function UnsavedDialog() {
  const ask = useSyncExternalStore(onAsk, getAsk)
  const name = getState().fileName ?? "this work"
  const n = getState().batch.length
  const what = ask?.reason === "close" ? "before closing" : ask?.reason === "new" ? "before starting a new one" : "before opening another file"
  return (
    <AlertDialog open={!!ask} onOpenChange={(o) => !o && ask?.resolve("cancel")}>
      <AlertDialogContent>
        <AlertDialogHeader>
          <AlertDialogTitle>Save changes to {name} {what}?</AlertDialogTitle>
          <AlertDialogDescription>
            {n ? `The batch has ${n} specimen${n === 1 ? "" : "s"}. ` : ""}Changes since the last save will be lost if you don't save them.
          </AlertDialogDescription>
        </AlertDialogHeader>
        <AlertDialogFooter>
          <Button variant="ghost" onClick={() => ask?.resolve("cancel")}>
            Cancel
          </Button>
          <Button variant="outline" onClick={() => ask?.resolve("discard")}>
            Don't save
          </Button>
          <Button autoFocus onClick={() => ask?.resolve("save")}>
            Save
          </Button>
        </AlertDialogFooter>
      </AlertDialogContent>
    </AlertDialog>
  )
}

/** After a crash: offer the unsaved work kept by the app. */
export function RecoveryDialog({ recovery, onDone, onRestored }: { recovery: Awaited<ReturnType<typeof readRecovery>>; onDone: () => void; onRestored: () => void }) {
  if (!recovery) return null
  const when = new Date(recovery.savedAt)
  const n = recovery.project.specimens?.length ?? 0
  return (
    <AlertDialog open onOpenChange={(o) => !o && onDone()}>
      <AlertDialogContent>
        <AlertDialogHeader>
          <AlertDialogTitle>Restore unsaved work?</AlertDialogTitle>
          <AlertDialogDescription>
            The app closed unexpectedly last time. Unsaved work{recovery.fileName ? ` on ${recovery.fileName}` : ""} from{" "}
            {isNaN(when.getTime()) ? "earlier" : when.toLocaleString()} was kept{n ? ` (${n} specimen${n === 1 ? "" : "s"})` : ""}.
          </AlertDialogDescription>
        </AlertDialogHeader>
        <AlertDialogFooter>
          <Button
            variant="outline"
            onClick={() => {
              clearRecovery()
              onDone()
            }}
          >
            Discard it
          </Button>
          <Button
            autoFocus
            onClick={() => {
              try {
                restoreRecovery(recovery)
                onRestored()
              } finally {
                onDone()
              }
            }}
          >
            Restore
          </Button>
        </AlertDialogFooter>
      </AlertDialogContent>
    </AlertDialog>
  )
}
