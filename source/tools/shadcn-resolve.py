"""Resolve shadcn/ui "create" component sources (cn-* style tokens, IconPlaceholder) into plain
components for one style, as the shadcn CLI does. Used once to vendor the UI components.

usage: python3 shadcn-resolve.py <style.css> <out-dir> <component.tsx>...
"""
import re, sys
from pathlib import Path

css = Path(sys.argv[1]).read_text()
out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
rules = {}
for m in re.finditer(r"\.(cn-[a-z0-9-]+)\s*\{\s*@apply\s+([^;}]*);?\s*\}", css):
    rules[m.group(1)] = m.group(2).strip()
# The default (opaque) menu colour: shadcn drops the translucent-menu classes.
for k in ("cn-menu-translucent", "cn-menu-translucent-aria"):
    rules.pop(k, None)

missing = set()


def resolve_classes(s):
    def rep(m):
        tok = m.group(0)
        if tok in rules:
            return rules[tok]
        missing.add(tok)
        return ""
    return re.sub(r"(?<![\w-])cn-[a-z0-9-]+(?![\w-])", rep, s)


def icon(m):
    body = m.group(0)
    name = re.search(r'lucide="([A-Za-z0-9]+)"', body).group(1)
    rest = re.sub(r'\s(lucide|tabler|hugeicons|phosphor|remixicon)="[^"]*"', "", body[len("<IconPlaceholder"):])
    icons.add(name)
    return "<" + name + rest


for f in sys.argv[3:]:
    src = Path(f).read_text()
    icons = set()
    src = re.sub(r"<IconPlaceholder[\s\S]*?/>", icon, src)
    src = re.sub(r'import \{ IconPlaceholder \} from "[^"]+"\n', "", src)
    if icons:
        src = re.sub(r'(import \* as React from "react"\n|"use client"\n\n)', lambda m: m.group(0) + f'import {{ {", ".join(sorted(icons))} }} from "lucide-react"\n', src, count=1)
        if "lucide-react" not in src:
            src = f'import {{ {", ".join(sorted(icons))} }} from "lucide-react"\n' + src
    src = src.replace('from "cn"', 'from "@/lib/utils"')
    src = re.sub(r'@/registry/bases/radix/ui/', "@/components/ui/", src)
    src = re.sub(r'@/registry/bases/radix/lib/', "@/lib/", src)
    src = re.sub(r'@/registry/bases/radix/hooks/', "@/hooks/", src)
    src = resolve_classes(src)
    src = re.sub(r'"\s+', '"', re.sub(r'\s+"', '"', src)) if False else src
    src = re.sub(r'(className|class)="\s*([^"]*?)\s*"', lambda m: f'{m.group(1)}="{re.sub(r" +", " ", m.group(2))}"', src)
    (out / Path(f).name).write_text(src)

if missing:
    print("unresolved (marker) tokens removed:", sorted(missing))
