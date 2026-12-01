"""W1: parametric FCBGA geometry on a PCB, elastic, uniform temperature change.

Run from this folder (or from anywhere: paths are built from this file's folder):
    abaqus cae noGUI=fc_w1_geometry_elastic.py                          (params.json, w1.mode)
    abaqus cae noGUI=fc_w1_geometry_elastic.py -- params.json bilayer_die
Inside CAE: File > Run Script (uses params.json and w1.mode).

Modes (params.json -> "w1" -> "mode", or the second argument after --):
  full            the package on the PCB (geometry from fc_geometry.py), elastic,
                  stress free at T_stress_free_C, uniform dT_K. Outputs warpage,
                  shear strain of every BGA ball and explicit C4 bump (compared
                  with hand_calc.py), max von Mises per part.
  bilayer_die     VALIDATION. Die on substrate, both validation_width wide.
  bilayer_lid     VALIDATION. Lid top plate on substrate. Both compare the fitted
                  curvature with beam_check.py (target < 1-2 %).
  free_expansion  VALIDATION. Full geometry, every part made of
                  free_expansion_material: S11, S22, S12 must be ~0, S33 = -E alpha dT
                  (plane strain holds eps_z = 0), U1 = (1+nu) alpha dT x.

Geometry: all parts are built as separate rectangles / barrels / triangles and
merged into one part with shared nodes (perfect bonding), the same approach as
the SiC project. Rectangles are pre-split into columns at every joint edge so
nearly every face is a 4-sided structured block; any face that is not gets a
free quad-dominated mesh (CPE3 triangles where needed).
Mechanics: plane strain CPE4I, x = 0 symmetry (U1 = 0), PCB bottom centre held
in U2, so the assembly is free to warp. Writes w1_results_<mode>.json.
Compatible with Abaqus Python 2.7 and 3.x.
"""
from __future__ import print_function, division
from abaqus import *
from abaqusConstants import *
# Full CAE module imports (as in a .rpy replay file): without them some methods
# do not exist on the Model object in noGUI mode.
from part import *
from material import *
from section import *
from assembly import *
from step import *
from interaction import *
from load import *
from mesh import *
from job import *
from sketch import *
import mesh, regionToolset, job
from odbAccess import openOdb
import json, sys, os, math, inspect
try:
    import __builtin__ as _bi   # Python 2 (Abaqus <= 2023)
except ImportError:
    import builtins as _bi      # Python 3
sum, max, min, abs, round = _bi.sum, _bi.max, _bi.min, _bi.abs, _bi.round   # star-imports shadow these

# ---- paths: everything relative to this script's folder --------------------
try:
    HERE = os.path.dirname(os.path.abspath(__file__))
except NameError:                     # some CAE versions do not set __file__
    try:
        HERE = os.path.dirname(os.path.abspath(inspect.getfile(inspect.currentframe())))
    except Exception:
        HERE = os.getcwd()
os.chdir(HERE)
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import fc_geometry as fg
import hand_calc as hc
import beam_check as bc


def _to_str(o):
    """Python 2.7 json gives 'unicode'; Abaqus wants plain str."""
    if isinstance(o, dict):
        return dict((_to_str(k), _to_str(v)) for k, v in o.items())
    if isinstance(o, list):
        return [_to_str(v) for v in o]
    if not isinstance(o, (str, bytes, int, float, bool)) and o is not None:
        return str(o)
    return o


# ---- parameters -------------------------------------------------------------
args = sys.argv[sys.argv.index('--') + 1:] if '--' in sys.argv else []
pfile = os.path.join(HERE, args[0]) if args else os.path.join(HERE, 'params.json')
P = _to_str(json.load(open(pfile)))
W1 = P['w1']
mode = str(args[1]) if len(args) > 1 else W1['mode']
G = fg.build(P, mode)
T0, dT = W1['T_stress_free_C'], W1['dT_K']
use_ortho = bool(P.get('use_orthotropic', False))
print(fg.summary(G))

Mdb()
m = mdb.Model(name='FC_W1', modelType=STANDARD_EXPLICIT)
if 'Model-1' in mdb.models.keys():
    del mdb.models['Model-1']

# ---- materials and sections ---------------------------------------------------
for name in sorted(set(r['material'] for r in G['regions'])):
    kind, el, ex = fg.abaqus_elastic(G['materials'][name], use_ortho)
    mat = m.Material(name=name)
    if kind == 'ISO':
        mat.Elastic(table=(tuple(el),))
        mat.Expansion(table=(tuple(ex),), zero=T0)
    else:
        mat.Elastic(type=ENGINEERING_CONSTANTS, table=(tuple(el),))
        mat.Expansion(type=ORTHOTROPIC, table=(tuple(ex),), zero=T0)
        print('Orthotropic: %s' % name)
    # plane strain: thickness 1 m (stresses and strains do not depend on it)
    m.HomogeneousSolidSection(name='Sec_' + name, material=name, thickness=1.0)

# ---- geometry: one part per column / joint, then merge with shared nodes ----
a = m.rootAssembly
a.DatumCsysByDefault(CARTESIAN)
inst_names = []


def add_part(draw):
    nm = 'R%03d' % (len(inst_names) + 1)
    s = m.ConstrainedSketch(name='sk_' + nm, sheetSize=0.2)
    draw(s)
    p_ = m.Part(name=nm, dimensionality=TWO_D_PLANAR, type=DEFORMABLE_BODY)
    p_.BaseShell(sketch=s)
    a.Instance(name=nm, part=p_, dependent=ON)
    inst_names.append(nm)


def draw_rect(xa, xb, ya, yb):
    return lambda s: s.rectangle(point1=(xa, ya), point2=(xb, yb))


def draw_barrel(r):
    def f(s):
        xc, ha, W, y0, y1 = r['xc'], r['a'], r['W'], r['y0'], r['y1']
        ym = 0.5 * (y0 + y1)
        s.Line(point1=(xc - ha, y0), point2=(xc + ha, y0))
        s.Arc3Points(point1=(xc + ha, y0), point2=(xc + ha, y1), point3=(xc + W, ym))
        s.Line(point1=(xc + ha, y1), point2=(xc - ha, y1))
        s.Arc3Points(point1=(xc - ha, y1), point2=(xc - ha, y0), point3=(xc - W, ym))
    return f


def draw_poly(pts):
    def f(s):
        for i in range(len(pts)):
            s.Line(point1=pts[i], point2=pts[(i + 1) % len(pts)])
    return f


for r in G['regions']:
    if r['shape'] == 'rect':
        for xa, xb in zip(r['cols'][:-1], r['cols'][1:]):
            add_part(draw_rect(xa, xb, r['y0'], r['y1']))
    elif r['shape'] == 'barrel':
        add_part(draw_barrel(r))
    else:
        add_part(draw_poly([tuple(p_) for p_ in r['pts']]))
print('Merging %d pieces...' % len(inst_names))
a.InstanceFromBooleanMerge(name='Package', instances=tuple(a.instances[n] for n in inst_names),
                           keepIntersections=ON, originalInstances=DELETE, domain=GEOMETRY)
p = m.parts['Package']
inst = a.instances['Package-1']

# ---- classify every face (sets, sections, mesh technique) ----------------------
sets, secs, structured, free, lost = {}, {}, [], [], []
for f in p.faces:
    pt = tuple(f.pointOn[0])
    r = fg.region_at(G, pt[0], pt[1])
    if r is None:
        lost.append(pt)
        continue
    for nm in [r['set']] + list(r.get('groups', [])):
        sets.setdefault(nm, []).append(pt)
    secs.setdefault(r['material'], []).append(pt)
    (free if (r['mesh'] == 'free' or len(f.getEdges()) != 4) else structured).append(pt)
if lost:
    raise RuntimeError('%d merged faces match no region (first at %s): geometry and fc_geometry disagree'
                       % (len(lost), lost[0]))


def faces_at(pts):
    return p.faces.findAt(*[(pt,) for pt in pts])


for nm, pts in sorted(sets.items()):
    p.Set(faces=faces_at(pts), name=nm)
for name, pts in sorted(secs.items()):
    p.SectionAssignment(region=p.Set(faces=faces_at(pts), name='MAT_' + name), sectionName='Sec_' + name)
p.Set(faces=p.faces, name='ALL')
p.Set(edges=p.edges.getByBoundingBox(xMin=-1e-9, xMax=1e-9, yMin=-1.0, yMax=1.0, zMin=-1.0, zMax=1.0), name='SYM')
p.Set(vertices=p.vertices.findAt(((0.0, 0.0, 0.0),)), name='HOLD')

# ---- mesh -----------------------------------------------------------------------
p.seedPart(size=G['mesh_x'], deviationFactor=0.1, minSizeFactor=0.1)
V = p.vertices
n_fixed = 0
for e in p.edges:
    vs = e.getVertices()
    if len(vs) != 2:
        continue
    p0, p1 = V[vs[0]].pointOn[0][:2], V[vs[1]].pointOn[0][:2]
    chord = math.hypot(p1[0] - p0[0], p1[1] - p0[1])
    try:
        is_arc = e.getSize(printResults=False) > chord * (1 + 1e-6)
    except Exception:          # fall back: is a point on the edge off the chord?
        q = e.pointOn[0]
        cross = (p1[0] - p0[0]) * (q[1] - p0[1]) - (p1[1] - p0[1]) * (q[0] - p0[0])
        is_arc = abs(cross) / max(chord, 1e-12) > 1e-9
    n = fg.edge_seed(G, p0, p1, is_arc)
    if n:
        p.seedEdgeByNumber(edges=p.edges[e.index:e.index + 1], number=n, constraint=FIXED)
        n_fixed += 1
print('Fixed seeds on %d of %d edges' % (n_fixed, len(p.edges)))

n_bad = 0
for pt in structured:
    try:
        p.setMeshControls(regions=p.faces.findAt((pt,)), elemShape=QUAD, technique=STRUCTURED)
    except Exception:
        free.append(pt)
        n_bad += 1
if free:
    p.setMeshControls(regions=faces_at(free), elemShape=QUAD_DOMINATED, technique=FREE)
print('Faces: %d structured, %d free (%d could not be structured)' % (len(structured) - n_bad, len(free), n_bad))
p.setElementType(regions=(p.faces,), elemTypes=(mesh.ElemType(elemCode=CPE4I, elemLibrary=STANDARD),
                                                mesh.ElemType(elemCode=CPE3, elemLibrary=STANDARD)))
p.generateMesh()
unmeshed = p.getUnmeshedRegions()
if len(p.elements) == 0 or (unmeshed is not None and len(unmeshed) > 0):
    print('*** Some faces did not mesh: retrying with a free mesh everywhere')
    p.deleteMesh()
    p.setMeshControls(regions=p.faces, elemShape=QUAD_DOMINATED, technique=FREE)
    p.generateMesh()
    unmeshed = p.getUnmeshedRegions()
    if len(p.elements) == 0 or (unmeshed is not None and len(unmeshed) > 0):
        raise RuntimeError('Meshing failed: open W1_%s.cae and look at the unmeshed (orange) faces' % mode)
n_tri = len([el for el in p.elements if len(el.connectivity) == 3])
print('Nodes: %d, elements: %d (%d triangles)' % (len(p.nodes), len(p.elements), n_tri))

# ---- BCs, temperature, step ---------------------------------------------------------
m.XsymmBC(name='Sym', createStepName='Initial', region=inst.sets['SYM'])
m.DisplacementBC(name='HoldY', createStepName='Initial', region=inst.sets['HOLD'], u2=SET)
m.Temperature(name='T', createStepName='Initial', region=inst.sets['ALL'],
              distributionType=UNIFORM, magnitudes=(T0,))
m.StaticStep(name='Load', previous='Initial', timePeriod=1.0, initialInc=1.0, maxInc=1.0,
             minInc=1e-5, maxNumInc=100)
m.predefinedFields['T'].setValuesInStep(stepName='Load', magnitudes=(T0 + dT,))
try:
    m.FieldOutputRequest(name='F-Mech', createStepName='Load', variables=('S', 'E', 'U', 'EVOL'))
except Exception as err:
    print('Using default field output (%s)' % err)

# ---- run (separate solver process, as in the SiC project) ---------------------------------
jname = 'W1_' + mode
mdb.Job(name=jname, model='FC_W1', numCpus=int(W1.get('cpus', 1)))
mdb.saveAs(pathName=jname + '.cae')
for ext in ('.lck', '.odb', '.sta', '.msg', '.dat', '.log', '.com', '.prt', '.sim', '.res', '.023'):
    if os.path.exists(jname + ext):
        try:
            os.remove(jname + ext)
        except OSError:
            raise RuntimeError('Cannot delete %s%s: is an old Abaqus job still running? '
                               'End it in Task Manager (standard.exe / pre.exe) and retry.' % (jname, ext))
mdb.jobs[jname].writeInput(consistencyChecking=OFF)
cmd = '%s job=%s interactive ask_delete=OFF' % (W1.get('abaqus_cmd', 'abaqus'), jname)
print('Running solver: ' + cmd)
rc = os.system(cmd)
sta = jname + '.sta'
completed = os.path.exists(sta) and 'COMPLETED SUCCESSFULLY' in open(sta).read()
if not completed:
    for ext in ('.dat', '.msg'):
        if os.path.exists(jname + ext):
            lines = open(jname + ext).readlines()
            for i_, ln in enumerate(lines):
                if '***ERROR' in ln:
                    print('%s: %s' % (ext, ''.join(lines[i_:i_ + 4]).rstrip()))
    raise RuntimeError('Job %s did not complete (exit code %s): see the ***ERROR lines above' % (jname, rc))

# ---- post-process ----------------------------------------------------------------------
odb = openOdb(jname + '.odb', readOnly=True)
oi = odb.rootAssembly.instances['PACKAGE-1']
fr = odb.steps['Load'].frames[-1]
coords = dict((n.label, n.coordinates) for n in oi.nodes)
U = dict((v.nodeLabel, v.data) for v in fr.fieldOutputs['U'].values)
EVOL = dict((v.elementLabel, v.data) for v in fr.fieldOutputs['EVOL'].values)


def nearest(x, y):
    return min(coords, key=lambda l: (coords[l][0] - x) ** 2 + (coords[l][1] - y) ** 2)


def u_at(x, y, comp):
    return U[nearest(x, y)][comp]


def nodes_on(y, x0, x1, tol=1e-8):
    return [l for l, c in coords.items() if abs(c[1] - y) < tol and x0 - tol <= c[0] <= x1 + tol]


def mean_u1(labels):
    return sum(U[l][0] for l in labels) / len(labels)


def max_mises(setname):
    return max(v.mises for v in fr.fieldOutputs['S'].getSubset(region=oi.elementSets[setname]).values)


def vol_avg(setname, var, comp):
    vals = fr.fieldOutputs[var].getSubset(region=oi.elementSets[setname], position=CENTROID).values
    w = [EVOL.get(v.elementLabel, 0.0) for v in vals]
    return sum(wi * v.data[comp] for wi, v in zip(w, vals)) / sum(w)


res = {'mode': mode, 'job_completed': completed, 'nodes': len(oi.nodes), 'elements': len(oi.elements),
       'triangles': n_tri, 'T_stress_free_C': T0, 'dT_K': dT, 'mesh_refine': P.get('mesh_refine', 1.0),
       'cut': P['geometry']['cut'], 'orthotropic': use_ortho}
part_sets = [s_ for s_ in ('DIE', 'C4', 'C4_HOMOG', 'UNDERFILL', 'FILLET', 'SUBSTRATE', 'PADS', 'BGA', 'PCB',
                           'TIM', 'LID', 'ADHESIVE') if s_ in oi.elementSets.keys()]

if mode in ('bilayer_die', 'bilayer_lid'):
    xw = G['x']['edge']
    bot = nodes_on(0.0, 0.0, xw)
    pts = [(coords[l][0], U[l][1]) for l in bot if coords[l][0] <= 0.4 * xw]
    n = float(len(pts))
    sx = sum(x * x for x, _ in pts); sxx = sum(x ** 4 for x, _ in pts)
    sy = sum(u for _, u in pts); sxy = sum(x * x * u for x, u in pts)
    b = (n * sxy - sx * sy) / (n * sxx - sx * sx)
    beam = bc.bilayer(P, mode)
    res['curvature_FE_1_per_m'] = -2.0 * b
    res['curvature_beam_1_per_m'] = beam['curvature_beam_1_per_m']
    res['curvature_error_pct'] = 100.0 * (res['curvature_FE_1_per_m'] / beam['curvature_beam_1_per_m'] - 1.0)
    res['edge_deflection_FE_um'] = (u_at(xw, 0.0, 1) - u_at(0.0, 0.0, 1)) * 1e6
    res['edge_deflection_beam_um'] = beam['edge_deflection_beam_um']
    res['max_mises_MPa'] = dict((s_, max_mises(s_) / 1e6) for s_ in part_sets)
    print('Curvature FE %.5f 1/m vs beam %.5f 1/m: error %.2f %%' %
          (res['curvature_FE_1_per_m'], res['curvature_beam_1_per_m'], res['curvature_error_pct']))

elif mode == 'free_expansion':
    d = G['materials'][W1['free_expansion_material']]
    E_, nu_, al_ = d['E'], d['nu'], d['alpha']
    ref = abs(E_ * al_ * dT)
    S = fr.fieldOutputs['S'].values
    res['material'] = W1['free_expansion_material']
    res['ref_stress_E_alpha_dT_MPa'] = ref / 1e6
    res['max_abs_S11_S22_S12_over_ref'] = max(max(abs(v.data[0]), abs(v.data[1]), abs(v.data[3])) for v in S) / ref
    s33 = [v.data[2] for v in S]
    res['S33_min_max_MPa'] = [min(s33) / 1e6, max(s33) / 1e6]
    res['S33_expected_MPa'] = -E_ * al_ * dT / 1e6
    xe = G['x']['pcb_edge']
    res['U1_pcb_edge_FE_um'] = u_at(xe, 0.0, 0) * 1e6
    res['U1_pcb_edge_expected_um'] = (1 + nu_) * al_ * dT * xe * 1e6
    res['passed'] = res['max_abs_S11_S22_S12_over_ref'] < 1e-4 and \
        abs(res['U1_pcb_edge_FE_um'] / res['U1_pcb_edge_expected_um'] - 1) < 1e-4
    print('Free expansion: max |S11,S22,S12| / (E alpha dT) = %.2e, S33 %s MPa (expected %.2f), passed = %s'
          % (res['max_abs_S11_S22_S12_over_ref'], res['S33_min_max_MPa'], res['S33_expected_MPa'], res['passed']))

else:
    X, Y = G['x'], G['y']
    res['warpage_um'] = {
        'package_substrate_bottom': (u_at(X['substrate_edge'], Y['sub_bot'], 1) - u_at(0.0, Y['sub_bot'], 1)) * 1e6,
        'die_top': (u_at(X['die_edge'], Y['die_top'], 1) - u_at(0.0, Y['die_top'], 1)) * 1e6,
        'pcb_bottom': (u_at(X['pcb_edge'], 0.0, 1) - u_at(0.0, 0.0, 1)) * 1e6}
    res['_warpage_note'] = 'U2(edge) - U2(centre) along the cut; > 0 = edges up (concave up, smile)'
    res['max_mises_MPa'] = dict((s_, max_mises(s_) / 1e6) for s_ in part_sets)
    res['_mises_note'] = 'peak values sit at bi-material corners and are mesh dependent: compare designs only'
    hand = hc.hand_values(P, G)
    res['hand'] = hand

    def joint(b, h):
        top = nodes_on(b['y1'], b['xc'] - b['a'], b['xc'] + b['a'])
        bot = nodes_on(b['y0'], b['xc'] - b['a'], b['xc'] + b['a'])
        return {'dnp_mm': b['dnp'] * 1e3,
                'gamma_rel': (mean_u1(top) - mean_u1(bot)) / h,
                'gamma_avg_E12': vol_avg(b['name'], 'E', 3),
                'S12_avg_MPa': vol_avg(b['name'], 'S', 3) / 1e6,
                'max_mises_MPa': max_mises(b['name']) / 1e6}

    res['balls'] = {}
    for b in G['balls']:
        j = joint(b, G['h_ball'])
        hb = hand['balls'][b['name']]
        j['gamma_hand_2zone'] = hb['gamma_2zone']
        j['gamma_hand_global'] = hb['gamma_global']
        j['FE_over_hand_2zone'] = j['gamma_rel'] / hb['gamma_2zone'] if hb['gamma_2zone'] else None
        res['balls'][b['name']] = j
    res['bumps'] = dict((b['name'], joint(b, P['geometry']['c4']['height'])) for b in G['bumps'])
    worst = max(res['balls'], key=lambda k_: abs(res['balls'][k_]['gamma_rel']))
    res['corner_ball'], res['die_shadow_ball'], res['worst_ball_FE'] = G['corner_ball'], G['die_shadow_ball'], worst
    print('\nBall      DNP[mm]  gamma_FE[%]  gamma_hand_2zone[%]  FE/hand')
    for k_ in sorted(res['balls']):
        j = res['balls'][k_]
        print('%-9s %7.2f  %10.3f  %14.3f  %12.2f' % (k_, j['dnp_mm'], 100 * j['gamma_rel'],
                                                      100 * j['gamma_hand_2zone'], j['FE_over_hand_2zone'] or 0))
    print('Worst ball (FE): %s; corner %s; die shadow %s' % (worst, G['corner_ball'], G['die_shadow_ball']))
    for k_ in sorted(res['bumps']):
        print('%s: gamma_FE %.3f %%' % (k_, 100 * res['bumps'][k_]['gamma_rel']))
    print('Warpage [um]: %s' % res['warpage_um'])
odb.close()

out = 'w1_results_%s.json' % mode
json.dump(res, open(out, 'w'), indent=2, sort_keys=True)
print('Wrote %s' % os.path.join(HERE, out))
