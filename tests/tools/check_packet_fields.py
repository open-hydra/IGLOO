#!/usr/bin/env python3
"""Every component of obj_particle is handed over: each one appears as p%<name> in IGLOO_Mod_Packet's pack_parcel and
unpack_parcel bodies and in test_packet's setter (the guard against a component added later and never packed).

    check_packet_fields.py <src/lib directory>   (test_packet.f90 is read beside it, ../../tests/infrastructure/packet)
"""
import os
import re
import sys


def components(path):
    """The names of obj_particle's components, one per declaration entity (lists split outside parentheses)."""
    lines = open(path).read().split("\n")
    start = next(i for i, l in enumerate(lines) if re.match(r"\s*type\s*,\s*public\s*::\s*obj_particle\b", l, re.I))
    out = []
    for l in lines[start + 1:]:
        s = l.split("!")[0].strip()
        if re.match(r"(contains|end\s*type)\b", s, re.I):
            break
        if "::" not in s:
            continue
        ents, depth, cur = [], 0, ""
        for ch in s.split("::", 1)[1]:
            depth += ch == "("
            depth -= ch == ")"
            if ch == "," and depth == 0:
                ents.append(cur)
                cur = ""
            else:
                cur += ch
        ents.append(cur)
        out += [re.match(r"\s*(\w+)", e).group(1) for e in ents if e.strip()]
    return out


def body(path, kind, name):
    """The text of <kind> <name> ... end <kind> <name>."""
    txt = open(path).read()
    m = re.search(r"^\s*(?:\w+\s+)*%s\s+%s\b.*?^\s*end\s+%s\s+%s\b" % (kind, name, kind, name), txt, re.I | re.S | re.M)
    if not m:
        raise SystemExit("[FAIL] %s %s not found in %s" % (kind, name, path))
    return m.group(0)


def main():
    lib = sys.argv[1]
    comps = components(os.path.join(lib, "obj_particles.f90"))
    pk = os.path.join(lib, "coupling", "IGLOO_Mod_Packet.f90")
    test = os.path.join(lib, "..", "..", "tests", "infrastructure", "packet", "test_packet.f90")
    texts = {"pack_parcel": body(pk, "subroutine", "pack_parcel"), "unpack_parcel": body(pk, "subroutine", "unpack_parcel"),
             "test_packet's setter": open(test).read().split("call pack_parcel", 1)[0]}
    bad = 0
    for where, t in texts.items():
        miss = [c for c in comps if not re.search(r"\bp%%%s\b" % c, t, re.I)]
        if miss:
            bad += 1
            print("[FAIL] %s misses %d of %d components: %s" % (where, len(miss), len(comps), ", ".join(miss)))
        else:
            print("[PASS] %s names all %d components of obj_particle" % (where, len(comps)))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
