#!/usr/bin/env python3
"""Verify the wave-2 recompute-only edits to HEADLINE.md / AUDIT_CHECKLIST.md.

Two kinds of check:
  (A) the edits are present and the superseded wording is gone;
  (B) every cluster-level number written into HEADLINE.md is REPRODUCED LIVE by
      `python3 benchmark/stats.py`, so the document cannot drift from the code.

Prints exactly one summary token: WAVE2-HEADLINE: ALL PASS  (or FAIL).
"""
import os, re, subprocess, sys

BENCH = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
H = open(os.path.join(BENCH, "HEADLINE.md"), encoding="utf-8").read()
A = open(os.path.join(BENCH, "AUDIT_CHECKLIST.md"), encoding="utf-8").read()
FAILED = []


def ck(name, cond, detail=""):
    print("%-4s %s%s" % ("PASS" if cond else "FAIL", name,
                         ("   [%s]" % detail) if detail and not cond else ""))
    if not cond:
        FAILED.append(name)


# ---------------------------------------------------------------- A: edits present
ck("A1  section 4 carries a UNIT OF ANALYSIS box",
   "UNIT OF ANALYSIS" in H and "9 clusters × 7 analogs" in H)
ck("A2  the design floor 2x(1/2)^9 = 0.0039 is stated as a floor",
   "smallest p-value a 9-cluster design can ever produce" in H)
ck("A3  4.1 gives the cluster-level form (4 of 9, 0 worsened)",
   "**4 of 9 clusters improved, 0 worsened**" in H)
ck("A4  4.4 gives both strict cluster p-values", "**p = 0.8125**" in H and "**p = 0.5625**" in H)
ck("A5  4.7 strict cell no longer reads a bare 'significantly harmful'",
   "| 0.00625 | **yes — significantly harmful** |" not in H)
ck("A6  4.7 strict cell carries the cluster-level NO",
   "cluster level NO** (sign-flip p = 0.0547)" in H)
ck("A7  4.8 carries both units side by side",
   "**Significance, both units, in one place.**" in H)
ck("A8  'sub-0.2' survives only inside an explicit correction",
   all(("Earlier drafts" in ln or "not \"sub-0.2" in ln)
       for ln in (H + A).splitlines() if "sub-0.2" in ln),
   [ln[:60] for ln in (H + A).splitlines() if "sub-0.2" in ln])
ck("A9  4.3 / 5.2 state 16/20 and 20/20 instead",
   "< 0.20 Å on\n> 16 of 20 ligands and < 0.35 Å on all 20" in H)
ck("A10 '63 independent' survives only inside an explicit correction",
   all(("NOT 63 independent" in ln or "9 clusters as 63 independent trials" in ln)
       for ln in (H + A).splitlines() if "63 independent" in ln),
   [ln[:60] for ln in (H + A).splitlines() if "63 independent" in ln])
ck("A11 caveat 1 resolves the caveat-vs-statistics contradiction",
   "those two positions contradicted each other" in H
   and "resolved in favour of this row" in H)
ck("A12 limitation 7 says n is 9 and states the floor",
   "**n is small, and n is 9, not 63 or 72.**" in H)
ph = sorted({m for m in re.findall(r"W2-A\d+", H + A)},
            key=lambda s: int(s[4:]))
ck("A13 ten placeholders W2-A1..A10 present, one per pending table",
   ph == ["W2-A%d" % i for i in range(1, 11)], str(ph))
ck("A14 every placeholder names a CSV source and a prediction",
   all(H.count(b) + A.count(b) >= 10 for b in ("**Source:**", "**Prediction, recorded before the data:**")))
ck("A15 post-fix CUDA blind arm 55/72 = 76.4% is recorded in 5.5",
   "| **POOLED** | **43/72 = 59.7%** | **55/72 = 76.4%** |" in H)
ck("A16 and is fenced off from the converged 76.4% baseline",
   "Do not read “76.4%” here as the converged blind baseline" in H)
ck("A17 the missing CSV is disclosed, not glossed",
   "**That CSV is not present on\nthis machine**" in H)
ck("A18 AUDIT_CHECKLIST 4.1 independence tick is now a cross",
   "❌ **the 63 ligands are NOT independent.**" in A)
ck("A19 AUDIT_CHECKLIST asks for a sixth criterion, unit of analysis",
   "criterion 6, \"unit of\n> analysis\"" in A)

# ---------------------------------------------------------------- B: live recompute
p = subprocess.run([sys.executable, "-B", os.path.join(BENCH, "stats.py")],
                   capture_output=True, text=True)
if p.returncode != 0:
    ck("B0  stats.py runs", False, p.stderr.strip()[-200:])
else:
    S = p.stdout
    ck("B0  stats.py runs", True)
    # (quoted-in-HEADLINE, must-appear-in-stats.py-output)
    PAIRS = [
        ("4.1 fallback sign-flip 0.1250",  "**p = 0.1250**", "sign-flip exact p = 0.1250"),
        ("4.1 fallback paired t 0.0667",   "**0.0667**",     "paired t(df=8) p = 0.0667"),
        ("4.1 mean cluster delta +14.3",   "+14.3 pts",      "mean cluster delta = +14.3 pts"),
        ("4.1 informative clusters 4/9",   "4 of 9",         "4/9 informative clusters"),
        ("4.4 strict N=63 sign-flip",      "**p = 0.8125**", "sign-flip exact p = 0.8125"),
        ("4.4 strict N=59 sign-flip",      "**p = 0.5625**", "sign-flip exact p = 0.5625"),
        ("4.7 arm D strict sign-flip",     "p = 0.0547",     "sign-flip exact p = 0.0547"),
        ("4.7 arm Df strict sign-flip",    "p = 0.0938**",   "sign-flip exact p = 0.0938"),
        ("4.7 arm D mean delta -46.0",     "mean −46.0 pts", "mean cluster delta = -46.0 pts"),
        ("4.7 McNemar 4.18e-07",           "4.18×10⁻⁷",   "McNemar exact p = 4.18e-07"),
    ]
    for name, in_h, in_s in PAIRS:
        ck("B   %-32s document<->stats.py" % name, in_h in H and in_s in S,
           "doc=%s stats=%s" % (in_h in H, in_s in S))
    ck("B   superseded 2.5e-7 is not asserted anywhere",
       "p=**4.18×10⁻⁷**" in H and "p=2.5×10⁻⁷" not in H)

print("")
if FAILED:
    print("WAVE2-HEADLINE: FAIL (%d) -- %s" % (len(FAILED), "; ".join(FAILED)))
    sys.exit(1)
print("WAVE2-HEADLINE: ALL PASS")
