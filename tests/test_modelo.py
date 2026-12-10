"""Comprobaciones del ciclo. Ejecutar con: python -m unittest discover tests"""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'modelo'))
import modelo_ciclo_Gavin_interpolacion_manual as base  # noqa: E402
import verificacion_y_sensibilidad as vs  # noqa: E402


class Ciclo(unittest.TestCase):
    def test_caso_publicado(self):
        r = base.cycle(base.make_base())
        self.assertAlmostEqual(100 * r['eta'], 46.3570, places=4)
        self.assertAlmostEqual(r['wnet'], 1179.92, places=2)

    def test_primera_ley_por_equipo(self):
        """Los balances se escriben de nuevo, equipo por equipo, con las fracciones calculadas."""
        for s in (base.make_base(), vs.REF, vs.caso_b()):
            r = base.cycle(s)
            y, m = r['fractions'], r['mLP']
            h = lambda n: s[n]['h']
            y1, y2, y3, y4, y5, y6, y7, y8 = (y[f'y{i}'] for i in range(1, 9))
            residuos = {
                'masa': m + y5 + y6 + y7 + y8 - 1,
                'Htr8': y8 * (h('t8') - h('d8')) - (h('11') - h('f7')),
                'Htr7': y7 * h('2') + y8 * h('d8') - (y7 + y8) * h('d7') - (h('f7') - h('f6')),
                'Htr6': y6 * h('t6') + (y7 + y8) * h('d7') - (y6 + y7 + y8) * h('d6') - (h('f6') - h('10')),
                'Desaireador': y5 * h('4') + (y6 + y7 + y8) * h('d6') + m * h('8') - h('9'),
                'Htr4': y4 * (h('t4') - h('d4')) - m * (h('8') - h('f3')),
                'Htr3': y3 * h('t3') + y4 * h('d4') - (y3 + y4) * h('d3') - m * (h('f3') - h('f2')),
                'Htr2': y2 * h('t2') + (y3 + y4) * h('d3') - (y2 + y3 + y4) * h('d2') - m * (h('f2') - h('f1')),
                'Htr1': y1 * h('t1') + (y2 + y3 + y4) * h('d2') - (y1 + y2 + y3 + y4) * h('d1') - m * (h('f1') - h('7')),
                'ciclo': r['residual'],
            }
            # Ramas LP en paralelo: mismo trabajo que la expansión equivalente en serie.
            z = m - y['yFPT']
            residuos['LP'] = (z * (h('4') - h('5')) - sum(
                yi * (h(t) - h('5')) for yi, t in ((y4, 't4'), (y3, 't3'), (y2, 't2'), (y1, 't1')))) - r['wLP']
            for equipo, e in residuos.items():
                self.assertAlmostEqual(e, 0, places=9, msg=equipo)

    def test_segunda_ley(self):
        fallos = [f['proceso'] for f in vs.segunda_ley('A', vs.REF) if f['cumple'] == 'no']
        self.assertEqual(fallos, ['1->t8', '6->7'])
        self.assertTrue(all(f['cumple'] == 'si' for f in vs.segunda_ley('B', vs.caso_b())))

    def test_tendencias(self):
        eta = lambda **k: base.cycle(vs.caso_b(**k))['eta']
        self.assertLess(eta(p_caldera=23), eta(p_caldera=27))
        self.assertLess(eta(t_principal=520), eta(t_principal=580))
        self.assertGreater(eta(p_cond_kpa=8), eta(p_cond_kpa=10))


if __name__ == '__main__':
    unittest.main()
