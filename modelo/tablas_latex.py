"""Escribe en articulo/latex/tablas/ el cuerpo de las tablas del artículo, con coma decimal.

Ejecutar después de verificacion_y_sensibilidad.py, que escribe los barridos.
"""
import csv
from pathlib import Path
from CoolProp.CoolProp import PropsSI
import modelo_ciclo_Gavin_interpolacion_manual as base
import verificacion_y_sensibilidad as vs

AQUI = Path(__file__).resolve().parent
SALIDA = AQUI.parent / 'articulo' / 'latex' / 'tablas'
M = base.M

PRINCIPALES = {'1': 'Entrada turbina HP', '2': 'Salida HP / toma Htr 7', '3': 'Salida recal. / entrada IP',
               '4': 'Salida IP / entrada LP', '5': 'Escape turbinas LP', '6': 'Pozo caliente',
               '7': 'Salida bomba cond.', '8': 'Salida Htr 4', '9': 'Salida desaireador',
               '10': 'Salida bomba alim.', '11': 'Salida Htr 8'}
AUXILIARES = {**{f't{i}': f'Extracción Htr {i}' for i in (1, 2, 3, 4, 6, 8)},
              **{f'd{i}': f'Drenaje Htr {i}' for i in (1, 2, 3, 4, 6, 7, 8)},
              **{f'f{i}': f'Salida Htr {i}' for i in (1, 2, 3, 6, 7)}}


def n(x, d, signo=False):
    return '$' + format(x, f"{'+' if signo else ''}.{d}f").replace('.', '{,}') + '$'


def etiqueta(e):
    return f'{e[0]}$_{{{e[1:]}}}$' if e[0] in 'tdf' else e


def escribir(nombre, filas):
    texto = ''.join(' & '.join(f) + r' \\' + '\n' for f in filas)
    (SALIDA / f'{nombre}.tex').write_text(texto, encoding='utf-8')


def estados(s, nombres):
    return [[etiqueta(e), txt, n(z['P'], 3 if z['P'] < 1 else 1), n(z['T'], 1), n(z['h'], 2), n(z['s'], 4),
             n(z['v'], 6 if z['v'] < .01 else 5), n(z['x'], 3) if 'x' in z else '--']
            for e, txt in nombres.items() for z in [s[e]]]


def main():
    SALIDA.mkdir(parents=True, exist_ok=True)
    s = base.make_base()
    r = base.cycle(s)
    y = r['fractions']
    h = lambda e: s[e]['h']
    escribir('estados_principales', estados(s, PRINCIPALES))
    escribir('estados_auxiliares', estados(s, AUXILIARES))
    cond = {'y1': r'\qty{40}{kPa}, $x=\num{0.98}$', 'y2': r'\qty{100}{kPa}, \qty{120}{\celsius}',
            'y3': r'\qty{250}{kPa}, \qty{220}{\celsius}', 'y4': r'\qty{450}{kPa}, \qty{280}{\celsius}',
            'y5': r'\qty{0.8}{MPa}, \qty{350}{\celsius}', 'y6': r'\qty{2}{MPa}, \qty{450}{\celsius}',
            'y7': r'\qty{5}{MPa}, \qty{300}{\celsius}', 'y8': r'\qty{8}{MPa}, \qty{350}{\celsius}',
            'yFPT': r'\qty{0.8}{MPa}, \qty{350}{\celsius}'}
    filas = [[r'$y_{\mathrm{FPT}}$' if k == 'yFPT' else f'$y_{k[1]}$', c, n(y[k], 5), n(y[k] * M, 1)] for k, c in cond.items()]
    filas += [[r'$m_{\mathrm{LP}}$', 'Agua en calentadores LP', n(r['mLP'], 5), n(r['mLP'] * M, 1)],
              [r'$m_{\mathrm{cond}}$', 'Escapes LP y FPT', n(r['mcond'], 5), n(r['mcond'] * M, 1)]]
    escribir('fracciones', filas)
    qcal = h('1') - h('11')
    energia = [('Turbina HP', r'$w_{\mathrm{HP}}$', r['wHP']), ('Turbina IP', r'$w_{\mathrm{IP}}$', r['wIP']),
               ('Turbinas LP', r'$w_{\mathrm{LP}}$', r['wLP']),
               ('Turbina FPT', r'$y_{\mathrm{FPT}}(h_4-h_5)$', y['yFPT'] * (h('4') - h('5'))),
               ('Bomba de alimentación', r'$h_{10}-h_9$', h('10') - h('9')),
               ('Bomba de condensado', r'$m_{\mathrm{LP}}(h_7-h_6)$', r['wCP']),
               ('Caldera', r'$h_1-h_{11}$', qcal),
               ('Recalentador', r'$(1-y_8-y_7)(h_3-h_2)$', r['qin'] - qcal),
               ('Condensador', r'$q_{\mathrm{out}}$', r['qout']), ('Ciclo', r'$w_{\mathrm{net}}$', r['wnet'])]
    escribir('energia', [[a, b, n(v, 2), n(v * M / 1000, 1)] for a, b, v in energia])

    a, b = vs.REF, vs.caso_b()
    la, lb = ({f['proceso']: f for f in vs.segunda_ley(c, e)} for c, e in (('A', a), ('B', b)))
    nombres = {'HP': 'HP', 'HP global': 'HP global', 'IP global': 'IP global', 'LP A&C': r'LP A\&C',
               'LP B&D': r'LP B\&D', 'LP global / FPT': 'LP global, FPT', 'Bomba de condensado': 'Bomba cond.',
               'Bomba de alimentación': 'Bomba alim.'}
    filas = []
    for proceso, f in la.items():
        if '->' not in proceso or f['equipo'] == 'IP':
            continue
        i, j = (etiqueta(e) for e in proceso.split('->'))
        g = lb[proceso]
        filas.append([nombres[f['equipo']], rf'{i}\,$\to$\,{j}', n(f['s_gen_kJ_kgK'], 4, True), n(f['eta_isentropica_pct'], 1),
                      n(g['s_gen_kJ_kgK'], 4, True), n(g['eta_isentropica_pct'], 1)])
    escribir('segunda_ley', filas)
    ra, rb = vs.resumen('A', a), vs.resumen('B', b)
    magnitudes = [(r'$h_{\mathrm{t}8}$', 'kJ/kg', 'h_t8_kJ_kg', 2), ('$y_8$', '--', 'y8', 5)]
    magnitudes += [(rf'$w_{{\mathrm{{{k[1:]}}}}}$', 'kJ/kg', k, 2) for k in ('wHP', 'wIP', 'wLP', 'wCP', 'wnet')]
    magnitudes += [(r'$q_{\mathrm{in}}$', 'kJ/kg', 'qin', 2), (r'$\eta_{\mathrm{t}}$', r'\%', 'eta_pct', 2),
                   (r'$\dot W_{\mathrm{net}}$', 'MW', 'Wnet_MW', 1)]
    escribir('casos', [[t, u, n(ra[k], d), n(rb[k], d), n(rb[k] - ra[k], d, True)] for t, u, k, d in magnitudes])

    with (AQUI / 'simulacion_ciclo_completo_manual.csv').open(encoding='utf-8') as f:
        sim = list(csv.DictReader(f))
    filas = []
    for clave, t in (('presion_caldera_MPa', '$P$ principal (MPa)'), ('temperatura_principal_C', r'$T$ principal (\unit{\celsius})'),
                     ('presion_condensador_kPa', '$P$ condensación (kPa)')):
        d = [(x['valor'], float(x['eta_pct'])) for x in sim if x['variable'] == clave]
        filas.append([t, f'{d[0][0]} a {d[-1][0]}', n(d[0][1], 2), n(d[-1][1], 2), n(d[-1][1] - d[0][1], 2, True)])
    escribir('sensibilidad', filas)

    # Tablas 5 (región 1) y 15 (región 2) de IAPWS R7-97(2012).
    ref = [(1, 300, 3, 115.331273), (1, 300, 80, 184.142828), (1, 500, 3, 975.542239),
           (2, 700, .0035, 3335.68375), (2, 700, 30, 2631.49474)]
    filas = []
    for reg, t, p, v in ref:
        c = PropsSI('H', 'P', p * 1e6, 'T', t, base.F) / 1000
        assert abs(c / v - 1) < 1e-8
        filas.append([str(reg), str(t), rf'\num{{{p}}}', n(c, 6), n(v, 6 if reg == 1 else 5)])
    escribir('verificacion_if97', filas)


if __name__ == '__main__':
    main()
