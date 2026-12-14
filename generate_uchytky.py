#!/usr/bin/env python3
"""Generuje STL pro řadu 4 kabelových úchytek (bez závislostí, čistý Python).

Profil (pohled z boku) se kreslí v rovině X-Z a vytlačuje se do hloubky Y.
Tiskne se tak, jak je model uložen: plochým dnem na podložku, drážky nahoru.
"""

import math
import struct
import sys

# --- Parametry (mm) -------------------------------------------------------
COUNT = 4            # počet úchytek v řadě
HEIGHT = 5.0         # celková výška (ze zadání)
DEPTH = 5.0          # hloubka ve směru kabelu (ze zadání, pohled z vrchu)
CHANNEL = 3.5        # šířka drážky pro kabel (ze zadání)
OPENING = 1.8        # šířka vstupního otvoru mezi zobáčky (ze zadání)
WALL = 1.5           # tloušťka bočních stěn jedné úchytky
FLOOR = 1.0          # tloušťka dna pod kabelem
LIP = 1.0            # tloušťka zobáčků nahoře (tloušťka nad drážkou)
GAP = 0.5            # mezera mezi úchytkami
BRIDGE = 0.6         # tloušťka tenkého spoje ve dně mezi úchytkami (pružný kloub)
CORNER = 0.5         # zaoblení horních vnějších rohů
ARC_SEGMENTS = 16    # počet segmentů na čtvrtkruh / půlkruh

UNIT_W = 2 * WALL + CHANNEL
OVERHANG = (CHANNEL - OPENING) / 2
LIP_R = LIP / 2      # zobáček má zaoblenou špičku (půlkruh) pro snazší zacvaknutí

assert OVERHANG >= LIP_R, "zobáček je kratší než poloměr jeho zaoblené špičky"
assert BRIDGE < FLOOR < HEIGHT - LIP, "nekonzistentní výšky dna/spoje/zobáčků"
assert CORNER <= WALL


def arc(cx, cz, r, a0, a1, n=ARC_SEGMENTS):
    """Body oblouku včetně obou krajních bodů, úhly ve stupních."""
    return [(cx + r * math.cos(math.radians(a0 + (a1 - a0) * i / n)),
             cz + r * math.sin(math.radians(a0 + (a1 - a0) * i / n))) for i in range(n + 1)]


def unit_top(x0):
    """Horní obrys jedné úchytky zprava doleva (pro obrys proti směru hodinových ručiček)."""
    pts = []
    xr = x0 + UNIT_W
    # pravý horní roh
    pts += arc(xr - CORNER, HEIGHT - CORNER, CORNER, 0, 90)
    # pravý zobáček: špička je levý okraj otvoru vpravo
    tip_r = x0 + WALL + CHANNEL - OVERHANG
    pts += arc(tip_r + LIP_R, HEIGHT - LIP_R, LIP_R, 90, 270)
    pts += [(x0 + WALL + CHANNEL, HEIGHT - LIP), (x0 + WALL + CHANNEL, FLOOR),
            (x0 + WALL, FLOOR), (x0 + WALL, HEIGHT - LIP)]
    # levý zobáček
    tip_l = x0 + WALL + OVERHANG
    pts += arc(tip_l - LIP_R, HEIGHT - LIP_R, LIP_R, -90, 90)
    # levý horní roh
    pts += arc(x0 + CORNER, HEIGHT - CORNER, CORNER, 90, 180)
    return pts


def profile():
    total_w = COUNT * UNIT_W + (COUNT - 1) * GAP
    pts = [(0.0, 0.0), (total_w, 0.0)]
    for i in reversed(range(COUNT)):
        x0 = i * (UNIT_W + GAP)
        if i < COUNT - 1:
            pts.append((x0 + UNIT_W, BRIDGE))  # pravá stěna sestupuje do mezery
        pts += unit_top(x0)
        if i > 0:
            pts.append((x0, BRIDGE))           # levá stěna sestupuje do mezery
    # odstranění duplicitních sousedních bodů
    out = []
    for p in pts:
        if not out or math.dist(p, out[-1]) > 1e-9:
            out.append(p)
    if math.dist(out[0], out[-1]) < 1e-9:
        out.pop()
    return out


def signed_area(poly):
    return sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1]
               for i in range(len(poly))) / 2


def triangulate(poly):
    """Ear clipping pro jednoduchý polygon orientovaný CCW."""
    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    def inside(p, a, b, c):
        return cross(a, b, p) >= -1e-12 and cross(b, c, p) >= -1e-12 and cross(c, a, p) >= -1e-12

    idx = list(range(len(poly)))
    tris = []
    while len(idx) > 3:
        for k in range(len(idx)):
            i0, i1, i2 = idx[k - 1], idx[k], idx[(k + 1) % len(idx)]
            a, b, c = poly[i0], poly[i1], poly[i2]
            if cross(a, b, c) <= 1e-12:
                continue
            if any(inside(poly[j], a, b, c) for j in idx if j not in (i0, i1, i2)):
                continue
            tris.append((i0, i1, i2))
            idx.pop(k)
            break
        else:
            raise RuntimeError("triangulace selhala – polygon není jednoduchý")
    tris.append(tuple(idx))
    return tris


def build_mesh(poly):
    n = len(poly)
    # vrcholy: přední stěna y=0 (indexy 0..n-1), zadní stěna y=DEPTH (n..2n-1); souřadnice (x, y, z)
    verts = [(x, 0.0, z) for x, z in poly] + [(x, DEPTH, z) for x, z in poly]
    faces = []
    # Profil je CCW v rovině X-Z při pohledu z -Y, tj. normála (X×Z) míří do -Y = ven z přední stěny.
    for a, b, c in triangulate(poly):
        faces.append((a, b, c))              # přední (y=0), normála -Y
        faces.append((n + a, n + c, n + b))  # zadní (y=DEPTH), normála +Y
    for i in range(n):
        j = (i + 1) % n
        faces.append((i, n + i, n + j))
        faces.append((i, n + j, j))
    return verts, faces


def check_manifold(faces):
    edges = {}
    for f in faces:
        for k in range(3):
            e = (f[k], f[(k + 1) % 3])
            edges[e] = edges.get(e, 0) + 1
    for (a, b), cnt in edges.items():
        assert cnt == 1 and edges.get((b, a)) == 1, f"nemanifoldní hrana {(a, b)}"


def volume(verts, faces):
    v = 0.0
    for a, b, c in faces:
        (x1, y1, z1), (x2, y2, z2), (x3, y3, z3) = verts[a], verts[b], verts[c]
        v += (x1 * (y2 * z3 - y3 * z2) - x2 * (y1 * z3 - y3 * z1) + x3 * (y1 * z2 - y2 * z1)) / 6
    return v


def write_stl(path, verts, faces):
    with open(path, "wb") as fh:
        fh.write(b"cable clips".ljust(80, b"\0"))
        fh.write(struct.pack("<I", len(faces)))
        for a, b, c in faces:
            p, q, r = verts[a], verts[b], verts[c]
            u = [q[i] - p[i] for i in range(3)]
            w = [r[i] - p[i] for i in range(3)]
            nrm = (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0])
            ln = math.sqrt(sum(x * x for x in nrm)) or 1.0
            fh.write(struct.pack("<12fH", *(x / ln for x in nrm), *p, *q, *r, 0))


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "uchytky_4x.stl"
    poly = profile()
    # Model je tištěná geometrie, ne vstup uživatele – špatná orientace je chyba programu.
    assert signed_area(poly) > 0, "profil musí být CCW"
    verts, faces = build_mesh(poly)
    check_manifold(faces)
    vol = volume(verts, faces)
    assert abs(vol - signed_area(poly) * DEPTH) < 1e-6 and vol > 0
    write_stl(out, verts, faces)
    total_w = COUNT * UNIT_W + (COUNT - 1) * GAP
    print(f"{out}: {len(faces)} trojúhelníků, rozměr {total_w:.1f} x {DEPTH:.1f} x {HEIGHT:.1f} mm, objem {vol:.1f} mm³")
