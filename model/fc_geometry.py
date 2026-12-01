"""Parametric 2D FCBGA geometry, built from params.json. Plain Python, no Abaqus.

Shared by fc_w1_geometry_elastic.py (Abaqus), hand_calc.py, beam_check.py and
tools/preview_geometry.py, so the FE model, the hand calcs and the preview plot
all use the same numbers. Compatible with Python 2.7 (Abaqus <= 2023) and 3.x.

build(P, mode) returns a dict G:
  G['regions']   list of regions, highest priority first. Each region has
                 name, set, groups, material, shape ('rect' | 'barrel' | 'tri'),
                 its outline, n_y / h (elements through its height), mesh
                 ('structured' | 'free') and, for rects, 'cols' (x breakpoints:
                 the Abaqus script makes one rectangle per column so every face
                 is a clean 4-sided structured block).
  G['features']  (x0, x1, n): horizontal contact faces of joints and pads that
                 get a fixed element count.
  G['balls'], G['bumps']   joint descriptions (centre x, DNP, contact y, ...)
  G['y'], G['x']           key levels and positions
  G['materials'] material dict incl. the derived C4_HOMOG material
"""
from __future__ import division, print_function
import copy, json, math, os

TOL = 1e-9          # m, geometric tolerance
EPS = 1e-7          # m, probe offset when classifying an edge's neighbours


def here():
    try:
        return os.path.dirname(os.path.abspath(__file__))
    except NameError:
        return os.getcwd()


def load_params(path=None):
    return json.load(open(path or os.path.join(here(), 'params.json')))


def _n(n, refine):
    return max(1, int(round(n * refine)))


# ---------------------------------------------------------------- materials
def plane_strain_beam_props(mat, use_ortho=False):
    """Effective 1D (E', alpha') along x of a layer in plane strain (eps_z = 0)
    with free through-thickness stress (sigma_y = 0), as in beam theory.
    Isotropic: E' = E/(1-nu^2), alpha' = (1+nu) alpha."""
    o = mat.get('ortho') if use_ortho else None
    if o:
        E1, E3 = o['E_in'], o['E_in']
        nu13 = o['nu_in']
        a1, a3 = o['alpha_in'], o['alpha_in']
    else:
        E1 = E3 = mat['E']
        nu13 = mat['nu']
        a1 = a3 = mat['alpha']
    S11, S33, S13 = 1.0 / E1, 1.0 / E3, -nu13 / E1
    Ep = 1.0 / (S11 - S13 * S13 / S33)
    ap = a1 - S13 * a3 / S33
    return Ep, ap


def abaqus_elastic(mat, use_ortho=False):
    """('ISO', (E, nu), (alpha,)) or ('ORTHO', engineering constants, (a1, a2, a3)).
    Material axes: 1 = x (in-plane, along the cut), 2 = y (through thickness),
    3 = z (in-plane, out of the section)."""
    o = mat.get('ortho') if use_ortho else None
    if not o:
        return 'ISO', (mat['E'], mat['nu']), (mat['alpha'],)
    E1 = E3 = o['E_in']
    E2 = o['E_thru']
    nu13 = o['nu_in']
    nu12 = o['nu_in_thru']
    nu23 = nu12 * E2 / E1           # nu21 = nu12 E2/E1 (compliance symmetry), = nu23 by transverse isotropy
    G12 = G23 = o['G_thru']
    G13 = E1 / (2.0 * (1.0 + nu13))
    return 'ORTHO', (E1, E2, E3, nu12, nu13, nu23, G12, G13, G23), (o['alpha_in'], o['alpha_thru'], o['alpha_in'])


def homogenised_c4(P):
    """Bump + underfill layer smeared into one isotropic material.
    phi = 3D bump area fraction pi d^2 / (4 p^2). Voigt (parallel) mix for E and nu,
    Turner (stiffness-weighted) mix for alpha. Without underfill the gaps are empty.
    First-pass placeholder: it only sets the layer's stiffness away from the explicit bumps."""
    g = P['geometry']
    c4, uf = g['c4'], g['underfill']
    phi = math.pi * c4['bump_diam'] ** 2 / (4.0 * c4['pitch'] ** 2)
    s = P['materials'][c4['material']]
    if uf['enabled']:
        u = P['materials'][uf['material']]
    else:
        u = {'E': 0.0, 'nu': s['nu'], 'alpha': s['alpha']}
    E = phi * s['E'] + (1 - phi) * u['E']
    nu = phi * s['nu'] + (1 - phi) * u['nu']
    alpha = (phi * s['E'] * s['alpha'] + (1 - phi) * u['E'] * u['alpha']) / E
    return {'E': E, 'nu': nu, 'alpha': alpha, 'phi': phi,
            '_source': 'derived in fc_geometry.homogenised_c4 (Voigt E/nu, Turner alpha)'}


# ---------------------------------------------------------------- barrel joints
def barrel(xc, y0, h, contact_w, max_w):
    """Truncated-circle (barrel) joint: straight contact faces of width contact_w at
    y0 and y0+h, circular sides through the contact corners with maximum width max_w
    at mid-height."""
    a, W = 0.5 * contact_w, 0.5 * max_w
    if W <= a + TOL:
        raise ValueError('joint max diameter %.3g must exceed its pad/contact width %.3g' % (max_w, contact_w))
    c = (W * W - a * a - 0.25 * h * h) / (2.0 * (W - a))      # arc centre offset from the joint axis
    r = W - c
    return {'xc': xc, 'y0': y0, 'y1': y0 + h, 'h': h, 'a': a, 'W': W, 'c': c, 'r': r}


def barrel_halfwidth(b, y):
    d = y - 0.5 * (b['y0'] + b['y1'])
    return b['c'] + math.sqrt(max(b['r'] ** 2 - d * d, 0.0))


# ---------------------------------------------------------------- build
def _rect(name, sett, mat, x0, x1, y0, y1, n_y, groups=(), cols=None, mesh='structured'):
    cols = sorted(set([x0, x1] + [c for c in (cols or []) if x0 + TOL < c < x1 - TOL]))
    return {'name': name, 'set': sett, 'groups': list(groups), 'material': mat, 'shape': 'rect',
            'x0': x0, 'x1': x1, 'y0': y0, 'y1': y1, 'h': y1 - y0, 'n_y': n_y, 'cols': cols, 'mesh': mesh}


def build(P, mode=None):
    mode = mode or P['w1']['mode']
    if mode not in ('full', 'bilayer_die', 'bilayer_lid', 'free_expansion'):
        raise ValueError('w1.mode must be full, bilayer_die, bilayer_lid or free_expansion')
    g = P['geometry']
    M = P['mesh']
    rf = P.get('mesh_refine', 1.0)
    mats = copy.deepcopy(P['materials'])
    mats['C4_HOMOG'] = homogenised_c4(P)
    G = {'mode': mode, 'materials': mats, 'features': [], 'balls': [], 'bumps': [], 'x': {}, 'y': {}}
    R = []

    if mode in ('bilayer_die', 'bilayer_lid'):
        xw = 0.5 * P['w1']['validation_width_m']
        ts = g['substrate']['thick']
        R.append(_rect('SUBSTRATE', 'SUBSTRATE', g['substrate']['material'], 0, xw, 0, ts,
                       _n(g['substrate']['n_thru'], rf)))
        if mode == 'bilayer_die':
            top = ('DIE', g['die']['material'], g['die']['thick'], g['die']['n_thru'])
        else:
            L = g['lid']
            top = ('LID', L['material'], L['plate_thick'], L['n_thru_plate'])
        R.append(_rect(top[0], top[0], top[1], 0, xw, ts, ts + top[2], _n(top[3], rf)))
        G['regions'] = R
        G['x'] = {'edge': xw}
        G['y'] = {'bottom': 0.0, 'top': ts + top[2], 'interface': ts}
        G['layers_bottom_up'] = [(g['substrate']['material'], ts), (top[1], top[2])]
        G['mesh_x'] = P['w1']['validation_mesh_x_m'] / rf
        return G

    s = math.sqrt(2.0) if g['cut'] == 'diagonal' else 1.0
    if g['cut'] not in ('diagonal', 'edge_row'):
        raise ValueError('geometry.cut must be diagonal or edge_row')
    pcb, bga, sub, c4, uf, die, lid = (g[k] for k in ('pcb', 'bga', 'substrate', 'c4', 'underfill', 'die', 'lid'))
    x_s = 0.5 * s * sub['size']
    x_pcb = x_s + s * pcb['overhang']
    x_die = 0.5 * s * die['size']
    if x_die >= x_s:
        raise ValueError('die is not smaller than the substrate')

    # ---- y levels (bottom up)
    t_pad = bga['pad_thick'] if bga['pads'] else 0.0
    y = {}
    y['pcb_top'] = pcb['thick']
    y['ball_bot'] = y['pcb_top'] + t_pad
    y['sub_bot'] = y['pcb_top'] + bga['standoff']
    y['ball_top'] = y['sub_bot'] - t_pad
    h_ball = y['ball_top'] - y['ball_bot']
    if h_ball <= 0:
        raise ValueError('standoff too small for the pads')
    y['sub_mid'] = y['sub_bot'] + 0.5 * sub['thick']
    y['sub_top'] = y['sub_bot'] + sub['thick']
    y['gap_top'] = y['sub_top'] + c4['height']
    y['die_top'] = y['gap_top'] + die['thick']
    fillet = uf['enabled'] and uf['fillet_length'] > 0 and uf['fillet_height'] > 0
    if fillet:
        if uf['fillet_height'] >= die['thick']:
            raise ValueError('fillet_height must be below the die thickness')
        y['fillet_top'] = y['gap_top'] + uf['fillet_height']
    x_f = x_die + s * uf['fillet_length'] if fillet else x_die

    # ---- joints
    nb = int(bga['n_per_row'])
    if nb % 2:
        raise ValueError('bga.n_per_row must be even (no ball on the symmetry plane)')
    lower_bp = []
    for i in range(nb // 2):
        xc = s * bga['pitch'] * (i + 0.5)
        b = barrel(xc, y['ball_bot'], h_ball, bga['pad_diam'], bga['ball_diam'])
        b.update({'name': 'BALL_%02d' % (i + 1), 'dnp': xc})
        if xc + b['W'] > x_s - TOL:
            raise ValueError('outer ball overhangs the substrate edge')
        G['balls'].append(b)
        lower_bp += [xc - b['a'], xc + b['a']]
        G['features'].append((xc - b['a'], xc + b['a'], _n(M['n_ball_x'], rf)))
    nc = int(c4['n_per_row'])
    if nc % 2:
        raise ValueError('c4.n_per_row must be even')
    centres = [s * c4['pitch'] * (i + 0.5) for i in range(nc // 2)]
    k0 = max(0, nc // 2 - int(c4['n_explicit']))            # index of the first explicit bump
    x_h = 0.5 * (centres[k0 - 1] + centres[k0]) if k0 > 0 else 0.0
    upper_bp = [x_h] if x_h > 0 else []
    for i in range(k0, nc // 2):
        b = barrel(centres[i], y['sub_top'], c4['height'], c4['pad_diam'], c4['bump_diam'])
        b.update({'name': 'C4_%02d' % (i + 1), 'dnp': centres[i]})
        if b['xc'] + b['W'] > x_die - TOL:
            raise ValueError('outer C4 bump overhangs the die edge')
        G['bumps'].append(b)
        upper_bp += [b['xc'] - b['a'], b['xc'] + b['a']]
        G['features'].append((b['xc'] - b['a'], b['xc'] + b['a'], _n(M['n_c4_x'], rf)))
    die_bp = list(upper_bp)
    upper_bp += [x_die] + ([x_f] if fillet else [])

    x_lo = x_fi = None
    if lid['enabled']:
        x_lo = x_s - s * lid['edge_margin']
        x_fi = x_lo - s * lid['foot_width']
        if x_fi <= x_f + TOL:
            raise ValueError('lid foot overlaps the die / fillet: reduce foot_width or edge_margin')
        upper_bp += [x_fi, x_lo]
        y['tim_top'] = y['die_top'] + lid['tim_thick']
        y['lid_top'] = y['tim_top'] + lid['plate_thick']
        y['adh_top'] = y['sub_top'] + lid['adhesive_thick']
        if y['adh_top'] >= y['tim_top'] - TOL:
            raise ValueError('lid foot has no height: adhesive thicker than bumps + die + TIM')

    # ---- regions, highest priority first (joints before the layers they sit in)
    for b in G['bumps']:
        R.append(dict(b, set=b['name'], groups=['C4'], material=c4['material'], shape='barrel',
                      n_y=_n(M['n_c4_y'], rf), mesh='structured'))
    for b in G['balls']:
        R.append(dict(b, set=b['name'], groups=['BGA'], material=bga['material'], shape='barrel',
                      n_y=_n(M['n_ball_y'], rf), mesh='structured'))
        if bga['pads']:
            for tag, y0 in (('PCB', y['pcb_top']), ('SUB', y['ball_top'])):
                R.append(_rect('PAD_%s_%02d' % (tag, int(b['name'][-2:])), 'PAD_%s_%02d' % (tag, int(b['name'][-2:])),
                               bga['pad_material'], b['xc'] - b['a'], b['xc'] + b['a'], y0, y0 + t_pad,
                               _n(M['n_pad_thru'], rf), groups=['PADS']))
    if fillet:
        R.append({'name': 'FILLET', 'set': 'FILLET', 'groups': ['UNDERFILL_ALL'], 'material': uf['material'],
                  'shape': 'tri', 'pts': [(x_die, y['sub_top']), (x_f, y['sub_top']), (x_die, y['fillet_top'])],
                  'mesh': 'free', 'n_y': _n(M['n_c4_y'], rf), 'h': y['fillet_top'] - y['sub_top']})
    nr = lambda n: _n(n, rf)
    R.append(_rect('PCB', 'PCB', pcb['material'], 0, x_pcb, 0, y['pcb_top'], nr(pcb['n_thru']), cols=lower_bp))
    n_sub = max(1, int(round(sub['n_thru'] * rf / 2.0)))
    R.append(_rect('SUB_LOW', 'SUBSTRATE', sub['material'], 0, x_s, y['sub_bot'], y['sub_mid'], n_sub, cols=lower_bp))
    R.append(_rect('SUB_UP', 'SUBSTRATE', sub['material'], 0, x_s, y['sub_mid'], y['sub_top'], n_sub, cols=upper_bp))
    if x_h > 0:
        R.append(_rect('C4_HOMOG', 'C4_HOMOG', 'C4_HOMOG', 0, x_h, y['sub_top'], y['gap_top'], nr(M['n_c4_y'])))
    if uf['enabled']:
        # one rectangle: the merge with the bump barrels splits it into the pieces between bumps
        R.append(_rect('UNDERFILL', 'UNDERFILL', uf['material'], x_h, x_die, y['sub_top'], y['gap_top'],
                       nr(M['n_c4_y']), groups=['UNDERFILL_ALL']))
        R[-1]['cols'] = [x_h, x_die]
    if fillet:
        f_frac = uf['fillet_height'] / die['thick']
        nd = nr(die['n_thru'])
        n_lo = max(1, int(round(nd * f_frac)))
        R.append(_rect('DIE_LOW', 'DIE', die['material'], 0, x_die, y['gap_top'], y['fillet_top'], n_lo, cols=die_bp))
        R.append(_rect('DIE_UP', 'DIE', die['material'], 0, x_die, y['fillet_top'], y['die_top'],
                       max(1, nd - n_lo), cols=die_bp))
    else:
        R.append(_rect('DIE', 'DIE', die['material'], 0, x_die, y['gap_top'], y['die_top'], nr(die['n_thru']), cols=die_bp))
    if lid['enabled']:
        R.append(_rect('TIM', 'TIM', lid['tim_material'], 0, x_die, y['die_top'], y['tim_top'],
                       nr(lid['n_thru_tim']), cols=die_bp))
        R.append(_rect('LID_PLATE', 'LID', lid['material'], 0, x_lo, y['tim_top'], y['lid_top'],
                       nr(lid['n_thru_plate']), cols=die_bp + [x_die, x_fi]))
        R.append(_rect('LID_FOOT', 'LID', lid['material'], x_fi, x_lo, y['adh_top'], y['tim_top'], nr(lid['n_thru_foot'])))
        R.append(_rect('ADHESIVE', 'ADHESIVE', lid['adhesive_material'], x_fi, x_lo, y['sub_top'], y['adh_top'],
                       nr(lid['n_thru_adhesive'])))

    if mode == 'free_expansion':
        fm = P['w1']['free_expansion_material']
        for r in R:
            r['material'] = fm

    G['regions'] = R
    G['scale'] = s
    G['x'] = {'substrate_edge': x_s, 'pcb_edge': x_pcb, 'die_edge': x_die, 'homog_end': x_h,
              'fillet_end': x_f, 'lid_out': x_lo, 'lid_foot_in': x_fi}
    G['y'] = y
    G['h_ball'] = h_ball
    G['mesh_x'] = M['size_x'] / rf
    # die-shadow ball: the outermost ball whose centre lies inside the die footprint
    inside = [b for b in G['balls'] if b['xc'] <= x_die + TOL]
    G['die_shadow_ball'] = (inside[-1] if inside else G['balls'][0])['name']
    G['corner_ball'] = G['balls'][-1]['name']
    G['corner_bump'] = G['bumps'][-1]['name'] if G['bumps'] else None
    return G


# ---------------------------------------------------------------- queries
def contains(r, x, y):
    if r['shape'] == 'rect':
        return r['x0'] - TOL <= x <= r['x1'] + TOL and r['y0'] - TOL <= y <= r['y1'] + TOL
    if r['shape'] == 'barrel':
        if not (r['y0'] - TOL <= y <= r['y1'] + TOL):
            return False
        return abs(x - r['xc']) <= barrel_halfwidth(r, y) + TOL
    if r['shape'] == 'tri':
        (x1, y1), (x2, y2), (x3, y3) = r['pts']
        d = (y2 - y3) * (x1 - x3) + (x3 - x2) * (y1 - y3)
        l1 = ((y2 - y3) * (x - x3) + (x3 - x2) * (y - y3)) / d
        l2 = ((y3 - y1) * (x - x3) + (x1 - x3) * (y - y3)) / d
        return l1 >= -1e-9 and l2 >= -1e-9 and 1 - l1 - l2 >= -1e-9
    raise ValueError(r['shape'])


def region_at(G, x, y):
    for r in G['regions']:
        if contains(r, x, y):
            return r
    return None


def edge_seed(G, p0, p1, is_arc):
    """Fixed element count for an edge, or None to keep the global size seed."""
    (x0, y0), (x1, y1) = p0, p1
    if is_arc:
        ym = 0.5 * (y0 + y1)
        for r in G['regions']:
            if r['shape'] == 'barrel' and r['y0'] - TOL <= ym <= r['y1'] + TOL and \
                    abs(min(x0, x1) - r['xc']) < r['W'] + TOL:
                return r['n_y']
        return None
    if abs(y0 - y1) < TOL:                                   # horizontal
        a, b = min(x0, x1), max(x0, x1)
        for (fa, fb, n) in G['features']:
            if abs(a - fa) < 1e-8 and abs(b - fb) < 1e-8:
                return n
        return None
    if abs(x0 - x1) < TOL:                                   # vertical
        ym, dy = 0.5 * (y0 + y1), abs(y1 - y0)
        cands = [region_at(G, x0 - EPS, ym), region_at(G, x0 + EPS, ym)]
        cands = [c for c in cands if c is not None]
        cands.sort(key=lambda c: c['mesh'] != 'structured')
        if not cands:
            return None
        r = cands[0]
        return max(1, int(round(r['n_y'] * dy / r['h'])))
    return None


def outline(r, n_arc=24):
    """Closed polygon of a region (arcs discretised), for plotting."""
    if r['shape'] == 'rect':
        return [(r['x0'], r['y0']), (r['x1'], r['y0']), (r['x1'], r['y1']), (r['x0'], r['y1'])]
    if r['shape'] == 'tri':
        return list(r['pts'])
    ys = [r['y0'] + (r['y1'] - r['y0']) * i / float(n_arc) for i in range(n_arc + 1)]
    right = [(r['xc'] + barrel_halfwidth(r, yy), yy) for yy in ys]
    left = [(r['xc'] - barrel_halfwidth(r, yy), yy) for yy in reversed(ys)]
    return right + left


def summary(G):
    lines = ['mode %s, cut scale %.4f' % (G['mode'], G.get('scale', 1.0))]
    for k, v in sorted(G['x'].items()):
        if v is not None:
            lines.append('  x %-15s %8.3f mm' % (k, v * 1e3))
    for k, v in sorted(G['y'].items(), key=lambda kv: kv[1]):
        lines.append('  y %-15s %8.3f mm' % (k, v * 1e3))
    if G['balls']:
        lines.append('  %d balls (solder height %.3f mm), %d explicit C4 bumps' %
                     (len(G['balls']), G['h_ball'] * 1e3, len(G['bumps'])))
        lines.append('  corner ball %s, die-shadow ball %s, corner bump %s' %
                     (G['corner_ball'], G['die_shadow_ball'], G['corner_bump']))
    h = G['materials']['C4_HOMOG']
    lines.append('  C4_HOMOG: phi %.3f, E %.2f GPa, nu %.3f, alpha %.1f ppm/K' %
                 (h['phi'], h['E'] / 1e9, h['nu'], h['alpha'] * 1e6))
    return '\n'.join(lines)


if __name__ == '__main__':
    import sys
    P = load_params(sys.argv[1] if len(sys.argv) > 1 else None)
    for md in ('full', 'bilayer_die', 'bilayer_lid'):
        print(summary(build(P, md)))
