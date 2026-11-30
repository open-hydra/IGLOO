#!/usr/bin/env python3
"""Writes the boundary-file refusal fixtures from drag-stokes's bc.txt:

  bc-legacy/INPUT/bc.txt          every record's code in the legacy single-digit schema (401 -> 4, 400 -> 1);
  bc-empty-payload/INPUT/bc.txt   the first inlet record's payload line left empty;
  krho-negative/INPUT/bc.txt      every inlet record's krho (the payload's first token) negated;
  bc-delta-negative/INPUT/bc.txt  every inlet record coded 411, its field 2 (the injection length delta) -1e-3 m;
  bc-delta-zero/INPUT/bc.txt      every inlet record coded 411, field 2 0;
  bc-delta-nan/INPUT/bc.txt       every inlet record coded 411, field 2 NaN;
  delta-nodrag/INPUT/bc.txt       every inlet record coded 411, field 2 1e-3 m (the case's input.ini sets NoDrag);
  bc-delta-no-g/INPUT/bc.txt      every inlet record coded 411, field 2 1e-3 m, its 10th field G dropped (nine fields);
  bc-delta-krho-negative/INPUT/bc.txt  every inlet record coded 411, field 2 1e-3 m, field 1 negated.

Run from tests/infrastructure/refusals/; the output is committed."""
import os

SRC = os.path.join("..", "..", "standard", "drag-stokes", "INPUT", "bc.txt")
LEGACY = {401: 4, 400: 1}


def legacy(lines):
    out, n = [], 0
    for ln in lines:
        t = ln.split()
        if len(t) == 6 and all(x.isdigit() for x in t) and int(t[5]) in LEGACY:
            ln = ln[:ln.rindex(t[5])] + f"{LEGACY[int(t[5])]:>{len(t[5])}}" + "\n"
            n += 1
        out.append(ln)
    return out, n


def empty_payload(lines):
    out, done = [], False
    for i, ln in enumerate(lines):
        if not done and i > 0 and lines[i - 1].split()[-1:] == ["401"] and len(lines[i - 1].split()) == 6:
            out.append("\n")
            done = True
            continue
        out.append(ln)
    return out, done


def negative_krho(lines):
    out, n = [], 0
    for i, ln in enumerate(lines):
        if i > 0 and lines[i - 1].split()[-1:] == ["401"] and len(lines[i - 1].split()) == 6:
            k = ln.index(ln.split()[0])
            assert k > 0 and float(ln.split()[0]) > 0.0
            ln = ln[:k - 1] + "-" + ln[k:]
            n += 1
        out.append(ln)
    return out, n


def as_411(lines, field2):
    """Every 401 record recoded 411 with field 2 (the injection length delta) replaced by the token field2."""
    out, n = [], 0
    for i, ln in enumerate(lines):
        t = ln.split()
        if len(t) == 6 and all(x.isdigit() for x in t) and t[5] == "401":
            ln = ln[:ln.rindex(t[5])] + "411\n"
        elif i > 0 and lines[i - 1].split()[-1:] == ["401"] and len(lines[i - 1].split()) == 6:
            tok = ln.split()
            assert len(tok) == 10
            k = ln.index(tok[1], ln.index(tok[0]) + len(tok[0]))
            ln = ln[:k] + field2 + ln[k + len(tok[1]):]
            n += 1
        out.append(ln)
    return out, n


def drop_g(lines):
    """The 10th field (G) of every 411 payload line dropped."""
    out, n = [], 0
    for i, ln in enumerate(lines):
        if i > 0 and lines[i - 1].split()[-1:] == ["411"] and len(lines[i - 1].split()) == 6:
            tok = ln.split()
            assert len(tok) == 10
            ln = ln[:ln.rindex(tok[9])].rstrip() + "\n"
            n += 1
        out.append(ln)
    return out, n


def main():
    src = open(SRC).readlines()
    lg, n = legacy(src)
    os.makedirs(os.path.join("bc-legacy", "INPUT"), exist_ok=True)
    open(os.path.join("bc-legacy", "INPUT", "bc.txt"), "w").writelines(lg)
    print(f"bc-legacy/INPUT/bc.txt: {n} record codes rewritten to the legacy schema")
    ep, done = empty_payload(src)
    assert done
    os.makedirs(os.path.join("bc-empty-payload", "INPUT"), exist_ok=True)
    open(os.path.join("bc-empty-payload", "INPUT", "bc.txt"), "w").writelines(ep)
    print("bc-empty-payload/INPUT/bc.txt: the first inlet payload line emptied")
    nk, n = negative_krho(src)
    assert n > 0
    os.makedirs(os.path.join("krho-negative", "INPUT"), exist_ok=True)
    open(os.path.join("krho-negative", "INPUT", "bc.txt"), "w").writelines(nk)
    print(f"krho-negative/INPUT/bc.txt: {n} inlet krho values negated")
    for case, field2 in (("bc-delta-negative", "-1.00000E-03"), ("bc-delta-zero", "0.00000E+00"),
                         ("bc-delta-nan", "NaN"), ("delta-nodrag", "1.00000E-03")):
        dl, n = as_411(src, field2)
        assert n > 0
        os.makedirs(os.path.join(case, "INPUT"), exist_ok=True)
        open(os.path.join(case, "INPUT", "bc.txt"), "w").writelines(dl)
        print(f"{case}/INPUT/bc.txt: {n} inlet records coded 411, field 2 = {field2}")
    dl, _ = as_411(src, "1.00000E-03")
    ng, n = drop_g(dl)
    assert n > 0
    os.makedirs(os.path.join("bc-delta-no-g", "INPUT"), exist_ok=True)
    open(os.path.join("bc-delta-no-g", "INPUT", "bc.txt"), "w").writelines(ng)
    print(f"bc-delta-no-g/INPUT/bc.txt: {n} inlet records coded 411, field 2 = 1e-3 m, field G dropped")
    nk, n = negative_krho(src)
    nk, m = as_411(nk, "1.00000E-03")
    assert n > 0 and m == n
    os.makedirs(os.path.join("bc-delta-krho-negative", "INPUT"), exist_ok=True)
    open(os.path.join("bc-delta-krho-negative", "INPUT", "bc.txt"), "w").writelines(nk)
    print(f"bc-delta-krho-negative/INPUT/bc.txt: {n} inlet records coded 411, field 2 = 1e-3 m, field 1 negated")


if __name__ == "__main__":
    main()
