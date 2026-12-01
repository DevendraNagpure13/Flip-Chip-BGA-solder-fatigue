"""W1 DNP shear hand calculation for the BGA balls and C4 bumps.

Run:  python hand_calc.py [params.json]

Free-expansion shear estimate: if the package and the board expanded freely,
a joint at distance DNP from the neutral point (x = 0) would be sheared by

    gamma = (alpha_pkg - alpha_board) * dT * DNP / h        (h = solder height)

Two package models are printed:
  global   the whole substrate expands at alpha_substrate (the classic formula)
  2-zone   under the die, the die + substrate expand together at the
           stiffness-weighted alpha_eff; outside the die the substrate is free.
           This is why the ball under the die edge (die-shadow ball) is often
           worse than the corner ball.
Both are given with plain alpha (the 3D formula) and with plane-strain
alpha' = (1+nu) alpha, which is what the 2D plane-strain FE model sees.
The FE shear should be the same order as these and lower, because the package
and the board bend, which relieves part of the mismatch.

The same functions are imported by fc_w1_geometry_elastic.py so the FE results
JSON carries the hand values next to the FE values.
"""
from __future__ import division, print_function
import sys
import fc_geometry as fg


def _props(P, name, plane_strain):
    m = P['materials'][name]
    if plane_strain:
        return fg.plane_strain_beam_props(m, P.get('use_orthotropic', False))
    o = m.get('ortho') if P.get('use_orthotropic') else None
    return (o['E_in'], o['alpha_in']) if o else (m['E'], m['alpha'])


def alpha_eff_die_zone(P, plane_strain=True):
    """Stiffness-weighted expansion of die + substrate bonded together (axial only)."""
    g = P['geometry']
    Ed, ad = _props(P, g['die']['material'], plane_strain)
    Es, as_ = _props(P, g['substrate']['material'], plane_strain)
    td, ts = g['die']['thick'], g['substrate']['thick']
    return (Ed * td * ad + Es * ts * as_) / (Ed * td + Es * ts)


def ball_shear(P, G, dnp, plane_strain=True, model='2zone'):
    """Free-expansion shear strain of a BGA ball at x = dnp (along the cut)."""
    g = P['geometry']
    dT = P['w1']['dT_K']
    a_s = _props(P, g['substrate']['material'], plane_strain)[1]
    a_b = _props(P, g['pcb']['material'], plane_strain)[1]
    if model == 'global':
        u_pkg = a_s * dT * dnp
    else:
        xd = G['x']['die_edge']
        a_e = alpha_eff_die_zone(P, plane_strain)
        u_pkg = a_e * dT * min(dnp, xd) + a_s * dT * max(dnp - xd, 0.0)
    return (u_pkg - a_b * dT * dnp) / G['h_ball']


def bump_shear_no_underfill(P, dnp, plane_strain=True):
    """Free-expansion shear of a C4 bump with no underfill (die vs substrate)."""
    g = P['geometry']
    dT = P['w1']['dT_K']
    a_d = _props(P, g['die']['material'], plane_strain)[1]
    a_s = _props(P, g['substrate']['material'], plane_strain)[1]
    return (a_s - a_d) * dT * dnp / g['c4']['height']


def hand_values(P, G):
    """Dict for the results JSON (plane-strain values, signed)."""
    out = {'dT_K': P['w1']['dT_K'], 'h_ball_m': G['h_ball'],
           'alpha_eff_die_zone_ppm': alpha_eff_die_zone(P) * 1e6, 'balls': {}}
    for b in G['balls']:
        out['balls'][b['name']] = {'dnp_mm': b['dnp'] * 1e3,
                                   'gamma_global': ball_shear(P, G, b['dnp'], True, 'global'),
                                   'gamma_2zone': ball_shear(P, G, b['dnp'], True, '2zone')}
    if G['bumps']:
        cb = G['bumps'][-1]
        out['corner_bump_no_underfill'] = {'name': cb['name'], 'dnp_mm': cb['dnp'] * 1e3,
                                           'gamma': bump_shear_no_underfill(P, cb['dnp'])}
    return out


if __name__ == '__main__':
    P = fg.load_params(sys.argv[1] if len(sys.argv) > 1 else None)
    G = fg.build(P, 'full')
    g = P['geometry']
    dT = P['w1']['dT_K']
    print('DNP shear hand calc, dT = %.0f K, %s cut, solder height h = %.3f mm' %
          (dT, g['cut'], G['h_ball'] * 1e3))
    for ps in (False, True):
        print('alpha_eff (die + substrate, %s) = %.2f ppm/K' %
              ('plane strain' if ps else 'plain', alpha_eff_die_zone(P, ps) * 1e6))
    print('\nBall      DNP[mm]  gamma_global[%]       gamma_2zone[%]')
    print('                   plain   pl.strain    plain   pl.strain')
    for b in G['balls']:
        tag = ' <- die shadow' if b['name'] == G['die_shadow_ball'] else (
            ' <- corner' if b['name'] == G['corner_ball'] else '')
        print('%-9s %7.2f  %6.3f  %8.3f    %6.3f  %8.3f%s' % (
            b['name'], b['dnp'] * 1e3,
            100 * ball_shear(P, G, b['dnp'], False, 'global'), 100 * ball_shear(P, G, b['dnp'], True, 'global'),
            100 * ball_shear(P, G, b['dnp'], False, '2zone'), 100 * ball_shear(P, G, b['dnp'], True, '2zone'), tag))
    worst = max(G['balls'], key=lambda b: abs(ball_shear(P, G, b['dnp'], True, '2zone')))
    print('\n2-zone worst ball: %s (DNP %.2f mm)' % (worst['name'], worst['dnp'] * 1e3))
    if G['bumps']:
        cb = G['bumps'][-1]
        print('Corner C4 bump %s, DNP %.3f mm, NO underfill: gamma = %.2f %% (plain) / %.2f %% (plane strain)' %
              (cb['name'], cb['dnp'] * 1e3, 100 * bump_shear_no_underfill(P, cb['dnp'], False),
               100 * bump_shear_no_underfill(P, cb['dnp'], True)))
        print('  (with underfill the bumps are locked to the underfill, so this is the case underfill exists to prevent)')
    print('\nCompare with fc_w1_geometry_elastic.py (mode full): |FE gamma| should be the same order and lower.')
