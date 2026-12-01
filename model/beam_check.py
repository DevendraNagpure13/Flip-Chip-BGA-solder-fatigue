"""W1 bilayer check: analytical curvature of a free multilayer strip under uniform dT.

Same theory as the SiC project's w3_beam_check.py (plane-strain beam: E' and alpha'
from fc_geometry.plane_strain_beam_props; strain e(z) = e0 + k z, force and moment
balance give e0 and k), applied to the W1 validation strips:
  bilayer_die   die bonded on the substrate
  bilayer_lid   lid top plate bonded on the substrate
Both layers are w1.validation_width_m wide in the FE run.

Run:  python beam_check.py [params.json]
Compare with fc_w1_geometry_elastic.py run with w1.mode = bilayer_die / bilayer_lid:
curvature_FE_1_per_m in w1_results_<mode>.json should agree within 1-2 %.
"""
from __future__ import division, print_function
import sys
import fc_geometry as fg


def curvature(P, layers, dT):
    """layers: [(material name, thickness)] bottom up. Returns (kappa 1/m, e0)."""
    A = B = C = F = M = 0.0
    z = 0.0
    for name, t in layers:
        Ep, ap = fg.plane_strain_beam_props(P['materials'][name], P.get('use_orthotropic', False))
        z0, z1 = z, z + t
        A += Ep * (z1 - z0); B += Ep * (z1 ** 2 - z0 ** 2) / 2; C += Ep * (z1 ** 3 - z0 ** 3) / 3
        F += Ep * ap * dT * (z1 - z0); M += Ep * ap * dT * (z1 ** 2 - z0 ** 2) / 2
        z = z1
    det = A * C - B * B
    return (A * M - B * F) / det, (F * C - M * B) / det


def bilayer(P, mode):
    G = fg.build(P, mode)
    k, e0 = curvature(P, G['layers_bottom_up'], P['w1']['dT_K'])
    xw = G['x']['edge']
    return {'curvature_beam_1_per_m': k, 'e0': e0, 'edge_deflection_beam_um': 0.5 * k * xw ** 2 * 1e6,
            'layers': G['layers_bottom_up']}


if __name__ == '__main__':
    P = fg.load_params(sys.argv[1] if len(sys.argv) > 1 else None)
    print('Uniform dT = %.1f K, strip width %.1f mm' % (P['w1']['dT_K'], P['w1']['validation_width_m'] * 1e3))
    for mode in ('bilayer_die', 'bilayer_lid'):
        r = bilayer(P, mode)
        k = r['curvature_beam_1_per_m']
        print('%-12s %s' % (mode, ' on '.join('%s %.2f mm' % (n, t * 1e3) for n, t in reversed(r['layers']))))
        print('             curvature k = %.5f 1/m (radius %.3f m), edge deflection k x^2/2 = %.1f um'
              % (k, 1 / k if k else float('inf'), r['edge_deflection_beam_um']))
    print('Abaqus: fit U2 = a + b x^2 on the bottom edge (central 40 %); curvature = -2b should equal k.')
    print('(k > 0: top layer ends up longer than the bottom -> centre bows UP. Cooling the Si die on the substrate gives k > 0.')
print(' The Cu lid has about the same CTE as the substrate, so its curvature is small and comes mostly from the Poisson terms.)')
