# Interactive label placer for the volcano panels.
#
#   python label_drag.py [size_mm] [gene,gene,...]
#
# 1. runs volcano_inh_35mm.R with BACKDROP= to export the real plot WITHOUT labels or leader lines,
#    plus its geometry (panel size, panel offset in the figure, every labelled dot in panel mm, the
#    italic label boxes as ragg measures them, and the dots a label may not cover),
# 2. writes a self-contained page where those labels are dragged by hand, checking the same rules
#    the R side checks, and
# 3. serves it on 127.0.0.1:8731 so the page's JavaScript runs (a file:// page does not run in the
#    app's preview pane).
#
# The page starts from volcano_inh_label_spec_list_<size>mm.csv when it exists, so an existing
# layout is edited rather than thrown away. When the placing is done, read the CSV out of the page
# and write it to that same file - that is the only thing the plot reads.
import base64, csv, io, json, os, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
RSCRIPT = os.environ.get("RSCRIPT", "Rscript")
SIZE = sys.argv[1] if len(sys.argv) > 1 else "35"
GENES = sys.argv[2] if len(sys.argv) > 2 else "Timp2,Thra,Ncdn,Psd,Kctd13,Kifc2,Ddn"
PORT = 8731

png = os.path.join(HERE, "_drag_backdrop_%smm.png" % SIZE)
geo = os.path.join(HERE, "_drag_geo_%smm.csv" % SIZE)
dots_f = geo.replace("_geo_", "_dots_")
env = dict(os.environ, BACKDROP=png.replace("\\", "/"), BACKDROP_GEO=geo.replace("\\", "/"),
           STYLE="fade", LABELS="list", GENES=GENES)
subprocess.run([RSCRIPT, os.path.join(HERE, "volcano_inh_35mm.R"), "", "", SIZE],
               env=env, cwd=HERE, check=True)

rows = list(csv.DictReader(io.open(geo, encoding="utf-8")))
dots = [(float(r["x"]), float(r["y"])) for r in csv.DictReader(io.open(dots_f, encoding="utf-8"))]
P = {k: float(rows[0][k]) for k in ("panel_w", "panel_h", "off_left", "off_top", "fig_w", "fig_h")}
labs = [{"gene": r["Gene"], "x": float(r["x"]), "y": float(r["y"]),
         "w": float(r["w"]), "h": float(r["h"])} for r in rows]

spec_f = os.path.join(HERE, "volcano_inh_label_spec_list_%smm.csv" % SIZE)
spec = {}
if os.path.exists(spec_f):
    spec = {r["Gene"]: (float(r["dx"]), float(r["dy"]))
            for r in csv.DictReader(io.open(spec_f, encoding="utf-8"))}
# carry an existing layout over; park anything new in a readable column at the right edge
new = [L for L in labs if L["gene"] not in spec]
for i, L in enumerate(sorted(new, key=lambda r: -r["y"])):
    L["cx"] = round(P["panel_w"] - L["w"] / 2 - 0.3, 2)
    L["cy"] = round(P["panel_h"] * (0.94 - 0.88 * (i / max(1, len(new) - 1))), 2)
for L in labs:
    if L["gene"] in spec:
        L["cx"] = round(L["x"] + spec[L["gene"]][0], 2)
        L["cy"] = round(L["y"] + spec[L["gene"]][1], 2)

html = io.open(os.path.join(HERE, "label_drag_template.html"), encoding="utf-8").read()
html = (html.replace("__IMG__", base64.b64encode(open(png, "rb").read()).decode())
            .replace("__SIZE__", SIZE).replace("__P__", json.dumps(P))
            .replace("__LABS__", json.dumps(labs)).replace("__DOTS__", json.dumps(dots)))
out = os.path.join(HERE, "label_drag_%smm.html" % SIZE)
io.open(out, "w", encoding="utf-8", newline="\n").write(html)
print("page: http://127.0.0.1:%d/%s" % (PORT, os.path.basename(out)))

os.chdir(HERE)
import http.server, socketserver
socketserver.TCPServer.allow_reuse_address = True
with socketserver.TCPServer(("127.0.0.1", PORT), http.server.SimpleHTTPRequestHandler) as s:
    s.serve_forever()
