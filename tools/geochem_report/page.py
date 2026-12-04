"""A self-contained HTML page (figures embedded) in the style of the ATS-EcoSIM pair reports."""
import base64
import html
import io

CSS = """
:root{color-scheme:light;--page:#f9f9f7;--surface:#fcfcfb;--ink:#0b0b0b;--ink2:#52514e;--muted:#898781;--grid:#e1e0d9;--axis:#c3c2b7;--blue:#2a78d6;--note:#2a78d6;--caution:#b45309;--ok:#0f7b34;--bad:#b3261e}
*{box-sizing:border-box}body{margin:0;background:var(--page);color:var(--ink);font:15px/1.55 system-ui,-apple-system,"Segoe UI",sans-serif}
header.top{background:var(--surface);border-bottom:1px solid var(--grid);padding:28px 20px 18px}.wrap{max-width:1180px;margin:0 auto;padding-inline:20px}header.top .wrap{padding-inline:0}
h1{font-size:26px;line-height:1.2;margin:0 0 6px;font-weight:650}.sub{color:var(--ink2);margin:0;font-size:14px}
nav.toc{position:sticky;top:0;z-index:5;background:rgba(252,252,251,.95);border-bottom:1px solid var(--grid)}nav.toc .wrap{display:flex;gap:4px 16px;flex-wrap:wrap;padding-block:8px;font-size:13px}
nav.toc a{color:var(--ink2);text-decoration:none}nav.toc a:hover{color:var(--blue);text-decoration:underline}main{padding-block:22px 60px}
section{background:var(--surface);border:1px solid var(--grid);border-radius:10px;padding:22px 26px 14px;margin:0 0 22px}h2{font-size:20px;margin:0 0 6px;font-weight:650}h3{font-size:15px;margin:22px 0 8px;font-weight:650}
p.lede{color:var(--ink2);margin:0 0 14px;max-width:80ch}figure{margin:14px 0 18px}figure img{width:100%;height:auto;display:block;border:1px solid var(--grid);border-radius:6px}
figcaption{color:var(--ink2);font-size:13px;margin-top:6px;max-width:100ch}code{font:12.5px ui-monospace,monospace;background:#f1f0ec;padding:1px 5px;border-radius:4px}
.kpis{display:grid;grid-template-columns:repeat(3,1fr);gap:12px;margin:18px 0}.kpi{background:var(--surface);border:1px solid var(--grid);border-radius:10px;padding:14px 16px}
.kv{font-size:26px;font-weight:650;line-height:1.1}.kl{font-size:12.5px;color:var(--ink2);margin-top:6px}
.callout{display:flex;gap:10px;border:1px solid var(--grid);border-left:4px solid var(--note);background:var(--surface);border-radius:6px;padding:11px 14px;margin:14px 0;font-size:14px;max-width:110ch}
.callout.caution{border-left-color:var(--caution);background:#fdf6ee}.callout .ci{font-size:17px}.tw{overflow-x:auto;margin:10px 0 16px}
table{border-collapse:collapse;font-size:13px;min-width:min(100%,640px)}caption{caption-side:top;text-align:left;color:var(--ink2);font-size:12.5px;padding-bottom:5px}
th,td{padding:6px 12px;border-bottom:1px solid var(--grid);text-align:right;vertical-align:top}th:first-child,td:first-child{text-align:left}th{font-weight:600;color:var(--ink2)}
td{font-variant-numeric:tabular-nums}table.text th,table.text td{text-align:left}.ok{color:var(--ok);font-weight:600}.bad{color:var(--bad);font-weight:600}.sw{display:inline-block;width:11px;height:11px;border-radius:3px;margin-right:6px;vertical-align:-1px}
.notes p{max-width:90ch}footer{color:var(--muted);font-size:12.5px;padding:0 0 40px}
@media (max-width:820px){.kpis{grid-template-columns:repeat(2,1fr)}}@media (max-width:520px){.kpis{grid-template-columns:1fr}}
"""


def b64(fig, dpi=110):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    return base64.b64encode(buf.getvalue()).decode()


class Page:
    def __init__(self):
        self.parts, self.toc, self.open_, self._n = [], [], False, 0

    def num(self):
        self._n += 1
        return self._n

    def section(self, sid, title, lede=""):
        self.end()
        self.toc.append((sid, title))
        self.parts.append(f'<section id="{sid}"><h2>{html.escape(title)}</h2>' + (f'<p class="lede">{lede}</p>' if lede else ""))
        self.open_ = True

    def end(self):
        if self.open_:
            self.parts.append("</section>")
            self.open_ = False

    def h3(self, text):
        self.parts.append(f"<h3>{html.escape(text)}</h3>")

    def p(self, text):
        self.parts.append(f"<p>{text}</p>")

    def raw(self, text):
        self.parts.append(text)

    def figure(self, fig, alt, caption):
        self.parts.append(f'<figure><img alt="{html.escape(alt)}" src="data:image/png;base64,{b64(fig)}">'
                          f"<figcaption>{caption}</figcaption></figure>")

    def callout(self, kind, label, body):
        icon = {"note": "ⓘ", "caution": "⚠"}[kind]
        self.parts.append(f'<div class="callout {kind}"><div class="ci">{icon}</div><div><b>{label}.</b> {body}</div></div>')

    def table(self, headers, rows, caption=None, text=False):
        head = "".join(f"<th>{h}</th>" for h in headers)
        body = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
        cap = f"<caption>{caption}</caption>" if caption else ""
        self.parts.append(f'<div class="tw"><table class="{"text" if text else ""}">{cap}<tr>{head}</tr>{body}</table></div>')

    def kpis(self, items):
        cells = "".join(f'<div class="kpi"><div class="kv">{v}</div><div class="kl">{lbl}</div></div>' for v, lbl in items)
        self.parts.append(f'<div class="kpis">{cells}</div>')

    def render(self, title, sub, footer=""):
        self.end()
        nav = "".join(f'<a href="#{i}">{html.escape(t)}</a>' for i, t in self.toc)
        return (f'<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
                f"<title>{html.escape(title)}</title><style>{CSS}</style></head><body>"
                f'<header class="top"><div class="wrap"><h1>{html.escape(title)}</h1><p class="sub">{sub}</p></div></header>'
                f'<nav class="toc"><div class="wrap">{nav}</div></nav><main class="wrap">' + "".join(self.parts) +
                f'<footer>{footer}</footer></main></body></html>')


def fnum(x, digits=3):
    """A number for a table: plain, or scientific when very large or small."""
    import numpy as np
    if x is None or not np.isfinite(x):
        return "&ndash;"
    if x == 0:
        return "0"
    if abs(x) >= 1e5 or abs(x) < 1e-2:
        return f"{x:.2e}"
    return f"{x:.{digits}g}" if abs(x) < 100 else f"{x:,.1f}"


def rel_pct(a, b):
    """Percent difference of a relative to b. For two totals of the same sign it compares the magnitudes (a larger sink is a
    positive difference), otherwise the signed values relative to |b|. None when it is undefined."""
    import numpy as np
    if a is None or b is None or not np.isfinite(a) or not np.isfinite(b) or b == 0:
        return None
    if a * b > 0:
        return (abs(a) - abs(b)) / abs(b) * 100.0
    return (a - b) / abs(b) * 100.0


def pct(a, b):
    v = rel_pct(a, b)
    return "&ndash;" if v is None else f"{v:+.2f} %"
