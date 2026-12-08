"""Send WM_DELETE_WINDOW (what a window's X button does) to the app window of a process: wmclose.py <pid>"""
import sys
from Xlib import display, X, protocol
d = display.Display()
root = d.screen().root
pid_atom = d.intern_atom("_NET_WM_PID")
net_name = d.intern_atom("_NET_WM_NAME")
utf8 = d.intern_atom("UTF8_STRING")
want = int(sys.argv[1]) if len(sys.argv) > 1 else None


def title(w):
    try:
        p = w.get_full_property(net_name, utf8)
        if p and p.value:
            return p.value.decode("utf-8", "replace") if isinstance(p.value, bytes) else str(p.value)
    except Exception:
        pass
    try:
        n = w.get_wm_name()
        return n.decode("utf-8", "replace") if isinstance(n, bytes) else (n or "")
    except Exception:
        return ""


def walk(w):
    try:
        p = w.get_full_property(pid_atom, X.AnyPropertyType)
        pid = p.value[0] if p and len(p.value) else None
        if "Biaxial" in title(w) and (want is None or pid == want):
            return w
    except Exception:
        pass
    try:
        kids = w.query_tree().children
    except Exception:
        return None
    for c in kids:
        r = walk(c)
        if r:
            return r


w = walk(root)
if not w:
    print("no window", file=sys.stderr)
    sys.exit(1)
WM_PROTOCOLS = d.intern_atom("WM_PROTOCOLS")
WM_DELETE = d.intern_atom("WM_DELETE_WINDOW")
w.send_event(protocol.event.ClientMessage(window=w, client_type=WM_PROTOCOLS, data=(32, [WM_DELETE, X.CurrentTime, 0, 0, 0])), event_mask=X.NoEventMask)
d.flush()
