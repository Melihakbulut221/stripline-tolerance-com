"""COM job list: stack variants x pair edge gap x length (FEXT only), plus a NEXT sensitivity subset.

Stack variants (core Dk_z = 3.0; see notlar/04 for the data behind the ranges):
  iso      homogeneous isotropic, fill = 3.0            -> FEXT ~ 0 (control)
  fill     isotropic core/prepreg 3.0, fill FILL_LO, resin-rich r = R_TYP
  aniz_lo  anisotropy A_LO on core and prepreg, fill = FILL_TYP, r = R_TYP
  aniz_hi  anisotropy A_HI on core and prepreg, fill = FILL_TYP, r = R_TYP
  mis      core/prepreg Dk_z mismatch MIS, anisotropy A_LO, fill FILL_TYP, r = R_TYP
"""
import json
import sys

um = 1e-6


def stacks():
    """Values from notlar/02: core Dk_z 3.09 (2x1035, RC 65-69 %), prepreg 2.97 (RC 75 %), resin 2.78;
    anisotropy nominal 1.05, realistic upper 1.12, stress 1.20; resin-rich layer 0..t."""
    return {
        "iso": dict(dkz_core=3.03, dkz_pp=3.03, a_core=1.0, a_pp=1.0, dk_fill=3.03),
        "fill": dict(dkz_core=3.09, dkz_pp=2.97, a_core=1.0, a_pp=1.0, dk_fill=2.78, r=17.5 * um),
        "nom": dict(dkz_core=3.09, dkz_pp=2.97, a_core=1.05, a_pp=1.05, dk_fill=2.78, r=7.5 * um),
        "a112": dict(dkz_core=3.09, dkz_pp=2.97, a_core=1.12, a_pp=1.12, dk_fill=2.78, r=7.5 * um),
        "a120": dict(dkz_core=3.09, dkz_pp=2.97, a_core=1.20, a_pp=1.20, dk_fill=2.78, r=0.0),
        # added after the review (equal-r comparison and resin-rich thickness range of the nominal stack)
        "fill75": dict(dkz_core=3.09, dkz_pp=2.97, a_core=1.0, a_pp=1.0, dk_fill=2.78, r=7.5 * um),
        "nomr0": dict(dkz_core=3.09, dkz_pp=2.97, a_core=1.05, a_pp=1.05, dk_fill=2.78, r=0.0),
        "nomr175": dict(dkz_core=3.09, dkz_pp=2.97, a_core=1.05, a_pp=1.05, dk_fill=2.78, r=17.5 * um),
    }


MAIN = ("iso", "fill", "nom", "a112", "a120")
EXTRA = ("fill75", "nomr0", "nomr175")


def jobs(gaps_um=(230, 345, 460), lengths_in=(4, 6, 8, 12), next_subset=True, names=MAIN):
    out = []
    for name, st in ((n, stacks()[n]) for n in names):
        for d in gaps_um:
            for L in lengths_in:
                s = dict(st); s["d"] = d * um
                out.append(dict(key=f"{name}_d{d}_L{L}", stack=s, length_in=L,
                                next=bool(next_subset and d == 345 and L == 8)))
    return out


if __name__ == "__main__":
    js = jobs() if len(sys.argv) < 3 else jobs(gaps_um=(230, 345), next_subset=False, names=EXTRA)
    json.dump(js, open(sys.argv[1], "w"), indent=1)
    print(len(js), "jobs ->", sys.argv[1])
