"""Print the matched mouse/human alignment WITH THE FOLD BRACKET for chosen loop pairs.

User, 2026-11-05: "실제 예시를 브라켓 포함해서 출력해봐. 10개 이상 / 실제 예시라는 건 매칭된 종간 얼라인먼트".

For every pair in the input TSV (gene, mouse offset, human offset, identity) this prints the two
35-nt fold windows one above the other, the match bars between them, and each side's EternaFold
dot-bracket beside its own sequence. Nothing here re-decides anything: the pairs come from
02_motif_ortholog_call.py, and the structures are re-folded with the same binary and the same
parameter file the whole project uses (EternaFoldParams.v1), so the bracket shown is the bracket
the rule was applied to.

The CNGGN is window index 15..19 in both species by construction (the window is 15 nt + CNGGN + 15 nt).

usage: python 10_pair_alignments.py pairs_mtdown.tsv
"""
import importlib.util as iu
import os
import subprocess
import sys
import tempfile

HERE = "SERVER_ROOT/motif_ortholog"
BASE = "SERVER_ROOT/fig6_overlap"
PARAMS = BASE + "/ref/EternaFoldParams.v1"

spec = iu.spec_from_file_location("c", HERE + "/scripts/02_motif_ortholog_call.py")
C = iu.module_from_spec(spec)
spec.loader.exec_module(C)

MU = C.read_fa(HERE + "/data/utr3_mouse.fa")
HU = C.read_fa(HERE + "/data/utr3_human.fa")


def fold(seq, cache={}):
    """EternaFold dot-bracket of one window - same binary and params as the pipeline."""
    if seq in cache:
        return cache[seq]
    fd, fa = tempfile.mkstemp(suffix=".fa")
    with os.fdopen(fd, "w") as fh:
        fh.write(">w\n%s\n" % seq)
    try:
        out = subprocess.run(["eternafold", "predict", fa, "--params", PARAMS],
                             capture_output=True, text=True).stdout
    finally:
        os.unlink(fa)
    st = ""
    for line in out.splitlines():
        s = line.strip()
        if s and set(s) <= set(".()") and len(s) == len(seq):
            st = s
    cache[seq] = st
    return st


def shape(st):
    bp, lp = C.shape(st)
    return "-" if bp != bp else "stem %d bp, loop %d nt" % (int(bp), int(lp))


rows = []
for line in open(sys.argv[1]):
    line = line.rstrip("\n")
    if not line or line.startswith("#"):
        continue
    f = line.split("\t")
    rows.append((f[0], int(f[1]), int(f[2]), float(f[3])))

print("pairs: %d\n" % len(rows))
print("Each block: the 35-nt fold window (15 nt + CNGGN + 15 nt) of the mouse loop and of the human")
print("loop the alignment paired it with, the match bars between them, and each side's EternaFold")
print("dot-bracket. The CNGGN sits at window index 15-19 on both sides, marked ^^^^^.\n")

for gene, mo, ho, idt in rows:
    mw = C.window(MU[gene.upper()], mo)
    hw = C.window(HU[gene.upper()], ho)
    if mw is None or hw is None:
        print("%-9s  window off the UTR edge - skipped\n" % gene)
        continue
    ms, hs = fold(mw), fold(hw)
    bars = "".join("|" if a == b else " " for a, b in zip(mw, hw))
    pad = " " * 21
    print("-" * 110)
    print("%-9s mouse %-5d / human %-5d      identity %.1f %%" % (gene, mo, ho, idt))
    print(pad + " " * 15 + "^^^^^   CNGGN")
    print("  mouse %-5d        %s   %s   (%s)" % (mo, mw, ms, shape(ms)))
    print(pad + bars)
    print("  human %-5d        %s   %s   (%s)" % (ho, hw, hs, shape(hs)))
    print()
