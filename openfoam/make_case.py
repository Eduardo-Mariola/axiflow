"""Write an OpenFOAM (OpenCFD v2512) case for the FDA nozzle at throat Re = 500.

make_case.py <sudden|conical> <n> <case dir>     n = cells across the throat radius
Axisymmetric 5 degree wedge, wall-fitted cone, laminar simpleFoam. Same geometry, fluid, flow rate
and domain as cases/fda_nozzle.cpp. Uses no dynamic code, so it runs on the native Windows build.
"""
import math, pathlib, sys

kind, n, case = sys.argv[1], int(sys.argv[2]), pathlib.Path(sys.argv[3])
R, RT, LT = 6e-3, 2e-3, 40e-3
LC = (R - RT) / math.tan(math.radians(10))
Q, NU = 5.20624e-6, 0.0035 / 1056
UM = Q / (math.pi * R**2)
A = math.radians(2.5)
STATIONS = {"sudden": [-88, -64, -48, -20, -8, 0, 8, 16, 24, 32, 60, 80],
            "conical": [-48, -24, -4, 0, 4, 32, 40, 48, 56, 72, 100, 120]}[kind]

# Axial sections in flow direction: (x start, x end, radius start, radius end, has outer block, cells, grading)
f = n / 20
c = lambda k: max(4, round(k * f))
if kind == "conical":
    secs = [(-0.120, 0, RT, RT, True, c(110), 0.05), (0, LT, RT, RT, False, c(150), 6),
            (LT, LT + LC, RT, R, False, c(60), 1), (LT + LC, 0.240, R, R, False, c(150), 5)]
else:
    secs = [(-0.120, -LT - LC, R, R, False, c(60), 0.3), (-LT - LC, -LT, R, RT, False, c(60), 1),
            (-LT, 0, RT, RT, False, c(100), 1), (0, 0.240, RT, RT, True, c(260), 10)]

verts, index = [], {}
def v(x, r, side):
    key = (round(x, 9), round(r, 9), side if r > 0 else 0)
    if key not in index:
        index[key] = len(verts)
        verts.append((x, r * math.cos(A), side * r * math.sin(A)))
    return index[key]

blocks, wall, back, front, inlet, outlet = [], [], [], [], [], []
face = lambda *p: "(" + " ".join(map(str, p)) + ")"
def block(x0, x1, lo0, hi0, lo1, hi1, nx, gx, nr, gr):
    q = [v(x0, lo0, -1), v(x1, lo1, -1), v(x1, hi1, -1), v(x0, hi0, -1),
         v(x0, lo0, 1), v(x1, lo1, 1), v(x1, hi1, 1), v(x0, hi0, 1)]
    blocks.append(f"hex {face(*q)} ({nx} {nr} 1) simpleGrading ({gx} {gr} 1)")
    back.append(face(q[0], q[3], q[2], q[1])); front.append(face(q[4], q[5], q[6], q[7]))
    return q
for i, (x0, x1, r0, r1, outer, nx, gx) in enumerate(secs):
    q = block(x0, x1, 0, r0, 0, r1, nx, gx, n, 0.4)
    ends = [q]
    if outer:
        o = block(x0, x1, r0, R, r1, R, nx, gx, round(1.6 * n), 3)
        ends.append(o)
        wall.append(face(o[3], o[7], o[6], o[2]))
        wall.append(face(o[1], o[2], o[6], o[5]) if i == 0 else face(o[0], o[4], o[7], o[3]))  # step
    else:
        wall.append(face(q[3], q[7], q[6], q[2]))
    if i == 0: inlet += [face(e[0], e[4], e[7], e[3]) for e in ends]
    if i == len(secs) - 1: outlet += [face(e[1], e[2], e[6], e[5]) for e in ends]

def write(name, cls, body):
    p = case / name; p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(f"FoamFile {{ version 2.0; format ascii; class {cls}; object {p.name}; }}\n{body}\n", newline="\n")
nl = "\n    "
patch = lambda name, t, fs: f"{name} {{ type {t}; faces ({' '.join(fs)}); }}"
write("system/blockMeshDict", "dictionary", f"""scale 1;
vertices (
    {nl.join(f'({x:.15g} {y:.15g} {z:.15g})' for x, y, z in verts)}
);
blocks (
    {nl.join(blocks)}
);
boundary (
    {nl.join([patch('inlet','patch',inlet), patch('outlet','patch',outlet), patch('wall','wall',wall), patch('back','wedge',back), patch('front','wedge',front)])}
);""")
sides = "wall { type %s; } back { type wedge; } front { type wedge; }"
write("0/U", "volVectorField", f"""dimensions [0 1 -1 0 0 0 0];
internalField uniform ({UM:.8g} 0 0);
boundaryField {{
    inlet {{ type exprFixedValue; value uniform ({UM:.8g} 0 0);
        valueExpr "vector({2*UM:.9g}*max(1-(sqr(pos().y())+sqr(pos().z()))/{R*R:.9g},0),0,0)"; }}
    outlet {{ type zeroGradient; }} {sides % 'noSlip'}
}}""")
write("0/p", "volScalarField", f"""dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField {{ inlet {{ type zeroGradient; }} outlet {{ type fixedValue; value uniform 0; }} {sides % 'zeroGradient'} }}""")
write("constant/transportProperties", "dictionary", f"transportModel Newtonian;\nnu {NU:.9g};")
write("constant/turbulenceProperties", "dictionary", "simulationType laminar;")
write("system/controlDict", "dictionary", """application simpleFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime 6000; deltaT 1;
writeControl timeStep; writeInterval 6000; purgeWrite 1; writeFormat ascii; writePrecision 9;
timeFormat general; timePrecision 6; runTimeModifiable false;""")
write("system/fvSchemes", "dictionary", """ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }""")
write("system/fvSolution", "dictionary", """solvers {
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-9; relTol 0.05; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-10; relTol 0.05; }
}
SIMPLE { consistent yes; nNonOrthogonalCorrectors 0; residualControl { p 1e-8; } }
relaxationFactors { equations { U 0.9; } }""")
line = lambda name, a, b, k: (f"{name} {{ type uniform; axis xyz; start ({a[0]:.6g} {a[1]:.6g} 0); "
                              f"end ({b[0]:.6g} {b[1]:.6g} 0); nPoints {k}; }}")
sets = [line("axis", (-0.110, 2e-6), (0.215, 2e-6), 1301)]
for z in STATIONS:
    a = -z * 1e-3 if kind == "sudden" else z * 1e-3
    rw = R if a <= 0 else RT if a <= LT else min(R, RT + (a - LT) * (R - RT) / LC)
    if z == 0: rw = RT
    sets.append(line(f"z{z}", (z * 1e-3, 2e-6), (z * 1e-3, rw * 0.9985), 121))
write("system/sample", "dictionary", f"""type sets; libs (sampling); interpolationScheme cellPoint; setFormat raw;
fields (U p);
sets {{
    {nl.join(sets)}
}}""")
print(f"{kind} n={n}: Um={UM:.5f} m/s, {len(blocks)} blocks")
