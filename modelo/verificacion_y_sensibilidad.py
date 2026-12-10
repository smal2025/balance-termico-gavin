"""Segunda ley, caso corregido y sensibilidad del ciclo Gavin.

El caso A usa las condiciones publicadas por Urieli. El caso B corrige los dos
estados del caso A que violan la segunda ley:

  t8  8 MPa y 350 °C queda por debajo de la expansión isentrópica desde 25 MPa y
      550 °C (eficiencia del tramo mayor que 100 %). Se sitúa sobre la línea de
      expansión HP, con la eficiencia isentrópica global que fijan 1 y 2.
  7   40 °C a la salida de la bomba de condensado implica menos trabajo que el
      reversible. Se usa la eficiencia de la bomba de alimentación (9 -> 10),
      a falta de un dato propio.

Los barridos parten del caso B y mantienen constantes las eficiencias
isentrópicas. Así el estado de salida de cada turbina responde a la entrada.
Las propiedades se evalúan directamente con IF97, sin interpolar.
"""
import modelo_ciclo_Gavin_interpolacion_manual as base
from CoolProp.CoolProp import PropsSI

F, M = base.F, base.M
TOLERANCIA = 1e-9


def por_pt(p, t):
    return {'P': p, 'T': t, **base.node(p, t, 'single')}


def por_px(p, x):
    return {'P': p, 'T': t_sat(p), 'x': x, **base.node(p, x, 'sat')}


def t_sat(p):
    return PropsSI('T', 'P', p * 1e6, 'Q', 0, F) - 273.15


def en_cupula(p, prop, valor):
    """Título si el estado está en la zona húmeda; None si es monofásico."""
    if p >= 22.064:
        return None
    f, g = base.node(p, 0, 'sat')[prop], base.node(p, 1, 'sat')[prop]
    return (valor - f) / (g - f) if f <= valor <= g else None


def por_ps(p, s):
    x = en_cupula(p, 's', s)
    if x is not None:
        return por_px(p, x)
    t = PropsSI('T', 'P', p * 1e6, 'S', s * 1e3, F)
    # Las ecuaciones inversas de IF97 son aproximadas: un paso con T ds = dh a
    # presión constante elimina el error, apreciable en bombas de salto pequeño.
    z = base.node(p, t - 273.15, 'single')
    return {'P': p, 'T': t - 273.15, 'h': z['h'] + t * (s - z['s']), 's': s, 'v': z['v']}


def por_ph(p, h):
    x = en_cupula(p, 'h', h)
    if x is not None:
        return por_px(p, x)
    t = PropsSI('T', 'P', p * 1e6, 'H', h * 1e3, F)
    z = base.node(p, t - 273.15, 'single')
    return {'P': p, 'T': t - 273.15, 'h': h, 's': z['s'] + (h - z['h']) / t, 'v': z['v']}


def h_isentropica(p, s):
    """Entalpía (kJ/kg) a la presión p (MPa) y la entropía s (kJ/kg·K)."""
    return por_ps(p, s)['h']


def eta_turbina(a, b):
    return (a['h'] - b['h']) / (a['h'] - h_isentropica(b['P'], a['s']))


def eta_bomba(a, b):
    return (h_isentropica(b['P'], a['s']) - a['h']) / (b['h'] - a['h'])


def expandir(a, p, eta):
    return por_ph(p, a['h'] - eta * (a['h'] - h_isentropica(p, a['s'])))


def bombear(a, p, eta):
    return por_ph(p, a['h'] + (h_isentropica(p, a['s']) - a['h']) / eta)


def caso_a():
    """Condiciones de Urieli con evaluación directa de IF97."""
    return {n: por_px(z['P'], z['x']) if 'x' in z else por_pt(z['P'], z['T'])
            for n, z in base.make_base().items()}


REF = caso_a()
ETA_HP = eta_turbina(REF['1'], REF['2'])
ETA_LP = eta_turbina(REF['4'], REF['5'])
ETA_BOMBA = eta_bomba(REF['9'], REF['10'])


def caso_b(p_caldera=25.0, t_principal=550.0, p_cond_kpa=10.0):
    s = dict(REF)
    s['1'] = por_pt(p_caldera, t_principal)
    s['t8'] = expandir(s['1'], 8.0, ETA_HP)
    s['2'] = expandir(s['1'], 5.0, ETA_HP)
    # Agua de alimentación: la bomba descarga 5 MPa por encima de la caldera.
    p_desc = p_caldera + 5.0
    s['10'] = bombear(s['9'], p_desc, ETA_BOMBA)
    s['d6'] = por_pt(2.0, s['10']['T'] + 5.0)
    for n in ('f6', 'f7', '11'):
        s[n] = por_pt(p_desc, REF[n]['T'])
    # Condensador: subenfriamiento constante; el título sale de ETA_LP.
    pc = p_cond_kpa / 1000.0
    s['5'] = expandir(s['4'], pc, ETA_LP)
    s['6'] = por_pt(pc, t_sat(pc) - (t_sat(0.01) - 40.0))
    s['7'] = bombear(s['6'], 0.8, ETA_BOMBA)
    s['d1'] = por_pt(0.04, s['6']['T'] + 5.0)
    return s


# LP A&C lleva las tomas t4 y t2; LP B&D, t3 y t1 (esquema de Urieli).
TRAMOS = [('HP', '1', 't8'), ('HP', 't8', '2'), ('HP global', '1', '2'),
          ('IP', '3', 't6'), ('IP', 't6', '4'), ('IP global', '3', '4'),
          ('LP A&C', '4', 't4'), ('LP A&C', 't4', 't2'), ('LP A&C', 't2', '5'),
          ('LP B&D', '4', 't3'), ('LP B&D', 't3', 't1'), ('LP B&D', 't1', '5'),
          ('LP global / FPT', '4', '5')]


def segunda_ley(caso, s):
    """Generación de entropía de cada equipo adiabático, en kJ/(kg·K)."""
    filas = []

    def fila(equipo, proceso, ds, eta=''):
        filas.append({'caso': caso, 'equipo': equipo, 'proceso': proceso,
                      's_gen_kJ_kgK': ds, 'eta_isentropica_pct': eta,
                      'cumple': 'si' if ds >= -TOLERANCIA else 'no'})
    for eq, a, b in TRAMOS:
        fila(eq, f'{a}->{b}', s[b]['s'] - s[a]['s'], 100 * eta_turbina(s[a], s[b]))
    for eq, a, b in (('Bomba de condensado', '6', '7'), ('Bomba de alimentación', '9', '10')):
        fila(eq, f'{a}->{b}', s[b]['s'] - s[a]['s'], 100 * eta_bomba(s[a], s[b]))
    r = base.cycle(s)
    y, m = r['fractions'], r['mLP']
    e = lambda n: s[n]['s']
    # Por kg de vapor vivo: salidas menos entradas en cada calentador.
    cal = [('Htr 8', e('11') - e('f7') + y['y8'] * (e('d8') - e('t8'))),
           ('Htr 7', e('f7') - e('f6') + (y['y7'] + y['y8']) * e('d7') - y['y7'] * e('2') - y['y8'] * e('d8')),
           ('Htr 6', e('f6') - e('10') + (y['y6'] + y['y7'] + y['y8']) * e('d6') - y['y6'] * e('t6') - (y['y7'] + y['y8']) * e('d7')),
           ('Desaireador', e('9') - m * e('8') - y['y5'] * e('4') - (y['y6'] + y['y7'] + y['y8']) * e('d6')),
           ('Htr 4', m * (e('8') - e('f3')) + y['y4'] * (e('d4') - e('t4')))]
    acum = y['y4']
    for n, t, d, dprev, ent, sal, k in ((3, 't3', 'd3', 'd4', 'f2', 'f3', 'y3'),
                                        (2, 't2', 'd2', 'd3', 'f1', 'f2', 'y2'),
                                        (1, 't1', 'd1', 'd2', '7', 'f1', 'y1')):
        cal.append((f'Htr {n}', m * (e(sal) - e(ent)) + (acum + y[k]) * e(d) - y[k] * e(t) - acum * e(dprev)))
        acum += y[k]
    for eq, ds in cal:
        fila(eq, 'mezcla/intercambio', ds)
    return filas


def resumen(caso, s):
    r = base.cycle(s)
    return {'caso': caso, 'h_t8_kJ_kg': s['t8']['h'], 'T_t8_C': s['t8']['T'],
            **r['fractions'], 'mLP': r['mLP'], 'mcond': r['mcond'],
            **{k: r[k] for k in ('wHP', 'wIP', 'wLP', 'wCP', 'wnet', 'qin', 'qout', 'residual')},
            'eta_pct': 100 * r['eta'], 'Wnet_MW': r['wnet'] * M / 1000, 'Qin_MW': r['qin'] * M / 1000}


BARRIDOS = [('presion_caldera_MPa', 'p_caldera', (23, 24, 25, 26, 27)),
            ('temperatura_principal_C', 't_principal', (520, 530, 540, 550, 560, 570, 580)),
            ('presion_condensador_kPa', 'p_cond_kpa', (8, 9, 10))]


def sensibilidad():
    filas = []
    for variable, arg, valores in BARRIDOS:
        for v in valores:
            s = caso_b(**{arg: float(v)})
            assert all(f['cumple'] == 'si' for f in segunda_ley('', s)), (variable, v)
            r = base.cycle(s)
            filas.append({'variable': variable, 'valor': v, 'eta_pct': 100 * r['eta'],
                          'Wnet_MW': r['wnet'] * M / 1000, 'Qin_MW': r['qin'] * M / 1000,
                          'x_escape': s['5']['x'], 'T_salida_HP_C': s['2']['T'],
                          'eta_HP_pct': 100 * eta_turbina(s['1'], s['2'])})
    return filas


def main():
    a, b = REF, caso_b()
    ley = segunda_ley('A', a) + segunda_ley('B', b)
    casos = [resumen('A', a), resumen('B', b)]
    sens = sensibilidad()
    for nombre, filas in (('segunda_ley.csv', ley), ('comparacion_casos.csv', casos),
                          ('simulacion_ciclo_completo_manual.csv', sens)):
        base.escribir(nombre, list(filas[0]), filas)
    print(f"Eficiencias fijadas: HP {100*ETA_HP:.2f} %, LP {100*ETA_LP:.2f} %, bombas {100*ETA_BOMBA:.2f} %")
    for f in ley:
        eta = f['eta_isentropica_pct']
        print(f"{f['caso']} {f['equipo']:22}{f['proceso']:20}{f['s_gen_kJ_kgK']:+9.5f} {eta if eta=='' else format(eta,'7.1f')} {f['cumple']}")
    for c in casos:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in c.items()})
    for f in sens:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in f.items()})


if __name__ == '__main__':
    main()
