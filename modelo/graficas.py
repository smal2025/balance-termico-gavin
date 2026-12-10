"""Dibuja las figuras de la web (assets/) y del artículo en LaTeX (requiere matplotlib).

Las de LaTeX son PDF vectoriales con coma decimal; incluyen el Anexo B.

Ejecutar después de verificacion_y_sensibilidad.py, que escribe los barridos.
"""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, ScalarFormatter
import modelo_ciclo_Gavin_interpolacion_manual as base
import verificacion_y_sensibilidad as vs

AQUI = Path(__file__).resolve().parent
ROJO, AZUL = '#c62828', '#1b75a8'
PANELES = [('presion_caldera_MPa', 'Presión principal (MPa)'),
           ('temperatura_principal_C', 'Temperatura principal (°C)'),
           ('presion_condensador_kPa', 'Presión de condensación (kPa)')]
FIGURAS_TEX = AQUI.parent / 'articulo' / 'latex' / 'figuras'
plt.rcParams.update({'font.size': 8, 'svg.hashsalt': 'gavin'})
ESTILO_TEX = {'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 8}
# Orden de las figuras B1 a B18 del artículo.
ANEXO_B = ['t2', '1', '8', 't3', 't4', '10', '11', 'd1', 'd2', 'd3', 'd4', 'd7', 'd8', 'f1', 'f2', 'f3', 'f6', 'f7']


class Coma(ScalarFormatter):
    """Etiquetas de eje con coma decimal."""
    def __init__(self, **k):
        super().__init__(**k)
        self.set_scientific(False)

    def __call__(self, x, pos=None):
        return super().__call__(x, pos).replace('.', ',')


def guardar(fig, nombre, tex):
    if tex:
        for eje in fig.axes:
            for e in (eje.xaxis, eje.yaxis):
                e.set_major_formatter(Coma(useOffset=False))
        fig.savefig(FIGURAS_TEX / f'{nombre}.pdf', metadata={'CreationDate': None})
    else:
        for ext, meta in (('svg', {'Date': None}), ('png', None)):
            fig.savefig(AQUI.parent / 'assets' / f'{nombre}.{ext}', dpi=300, metadata=meta)
    plt.close(fig)


def calentamiento(a, b, n=80):
    """Puntos (s, T) entre dos estados, con la presión repartida linealmente en h."""
    pts = []
    for i in range(n + 1):
        k = i / n
        z = vs.por_ph(a['P'] + k * (b['P'] - a['P']), a['h'] + k * (b['h'] - a['h']))
        pts.append((z['s'], z['T']))
    return pts


def diagrama_ts(tex=False):
    e = vs.REF
    fig, eje = plt.subplots(figsize=(3.45, 2.6) if tex else (5.2, 3.66), layout='constrained')
    presiones = [.000612 * (22.0 / .000612) ** (i / 300) for i in range(301)]
    campana = [[(base.node(p, x, 'sat')['s'], vs.t_sat(p)) for p in presiones] for x in (0, 1)]
    eje.plot(*zip(*(campana[0] + campana[1][::-1])), color='#222', lw=1)
    linea = lambda pts, c, **k: eje.plot(*zip(*pts), color=c, lw=1.6, **k)
    xy = lambda n: (e[n]['s'], e[n]['T'])
    linea([xy('1'), xy('2')], ROJO, label='Expansión')
    linea([xy('3'), xy('4'), xy('5')], ROJO)
    linea(calentamiento(e['2'], e['3']), ROJO, ls='--', label='Recalentamiento')
    f = base.node(.01, 0, 'sat')
    linea([xy('5'), (f['s'], vs.t_sat(.01)), xy('6')], AZUL, label='Condensación, bombeo y calentamiento')
    linea([xy('6'), xy('7')] + calentamiento(e['7'], e['9']) + [xy('10')], AZUL)
    linea(calentamiento(e['10'], e['11']) + calentamiento(e['11'], e['1']), AZUL)
    desfase = {'1': (-9, 3), '2': (5, -9), '3': (5, 2), '4': (5, 0), '5': (5, -3), '6': (4, -9),
               '7': (-9, 3), '8': (-9, 3), '9': (5, -8), '10': (-13, 4), '11': (-13, 4)}
    for n, d in desfase.items():
        eje.plot(*xy(n), 'o', ms=4, mfc='white', mec='#111', zorder=5)
        eje.annotate(n, xy(n), xytext=d, textcoords='offset points', fontweight='bold')
    eje.plot(*xy('t8'), 'x', ms=6, color='#111', zorder=5)
    eje.annotate('t8', xy('t8'), xytext=(-13, -3), textcoords='offset points', fontweight='bold')
    eje.set(xlim=(0, 9.3), ylim=(0, 620), xlabel='Entropía específica, s [kJ/(kg·K)]', ylabel='Temperatura, T (°C)')
    eje.grid(alpha=.25)
    eje.legend(loc='upper left', fontsize=6 if tex else 7)
    guardar(fig, 'diagrama-ts', tex)


def sensibilidad(tex=False):
    with (AQUI / 'simulacion_ciclo_completo_manual.csv').open(encoding='utf-8') as f:
        filas = list(csv.DictReader(f))
    fig, ejes = plt.subplots(1, 3, figsize=(3.45, 1.6) if tex else (5.2, 1.9), sharey=True, layout='constrained')
    for eje, (clave, titulo) in zip(ejes, PANELES):
        datos = [(float(r['valor']), float(r['eta_pct'])) for r in filas if r['variable'] == clave]
        eje.plot(*zip(*datos), '-o', color='#14566f', ms=3.5, lw=1.4)
        eje.set_xlabel(titulo.replace(' ', '\n', 1) if tex else titulo, fontsize=7)
        eje.set_xticks([datos[0][0], datos[len(datos) // 2][0], datos[-1][0]])
        eje.grid(alpha=.25)
    ejes[0].set_ylabel('Eficiencia térmica (%)')
    guardar(fig, 'sensibilidad', tex)


def anexo_b():
    """Recta entre los dos nodos de cada estado; en t3 y t4, recta en presión a la T buscada."""
    base.make_base()
    filas = {r['estado']: r for r in base.interpolation_rows}
    nodos = {(r['estado'], r['P_nodo_MPa'], r['T_nodo_C'], r['propiedad']): r['valor'] for r in base.node_rows}
    for n in ANEXO_B:
        r = filas[n]
        en_p = r['P0_MPa'] != r['P1_MPa']
        x0, x1, x = (r['P0_MPa'], r['P1_MPa'], r['P_obj_MPa']) if en_p else (r['T0_C'], r['T1_C'], r['T_obj_C'])
        fig, ejes = plt.subplots(1, 3, figsize=(7.0, 1.2), layout='constrained')
        for eje, prop, titulo, clave in zip(ejes, 'hsv', ('h (kJ/kg)', 's [kJ/(kg·K)]', 'v (m³/kg)'),
                                            ('h_kJ_kg', 's_kJ_kgK', 'v_m3_kg')):
            if en_p:
                y0, y1 = (base.slope(r['T_obj_C'], r['T0_C'], r['T1_C'], nodos[n, p, r['T0_C'], prop],
                                     nodos[n, p, r['T1_C'], prop]) for p in (x0, x1))
            else:
                y0, y1 = (nodos[n, r['P_obj_MPa'], t, prop] for t in (x0, x1))
            y = r[clave]
            assert abs(base.slope(x, x0, x1, y0, y1) - y) < 1e-9
            eje.plot([x0, x1], [y0, y1], '-o', color='#14566f', ms=3.5, lw=1.2)
            eje.plot(x, y, 'D', color='#b8461b', ms=5, zorder=5)
            eje.set_title(f'{titulo} = {y:.6g}'.replace('.', ','), fontsize=8)
            eje.set_xlabel('P (MPa)' if en_p else 'T (°C)')
            eje.set_xticks([x0, x, x1] if abs(x - x0) > .15 * (x1 - x0) and abs(x1 - x) > .15 * (x1 - x0) else [x0, x1])
            eje.yaxis.set_major_locator(MaxNLocator(3))
            eje.grid(alpha=.25)
        guardar(fig, f'B-{n}', True)


if __name__ == '__main__':
    diagrama_ts()
    sensibilidad()
    with plt.rc_context(ESTILO_TEX):
        FIGURAS_TEX.mkdir(parents=True, exist_ok=True)
        diagrama_ts(tex=True)
        sensibilidad(tex=True)
        anexo_b()
