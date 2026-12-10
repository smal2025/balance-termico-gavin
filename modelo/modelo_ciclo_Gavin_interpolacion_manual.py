"""Gavin thermal balance using hand-style linear interpolation on IAPWS-IF97 table nodes.
The node values are written to a CSV so each slope calculation can be checked.
CoolProp is used only to generate the tabulated IF97 node values, not to evaluate
intermediate cycle states directly.

La comprobación de segunda ley, el caso corregido y los barridos están en
verificacion_y_sensibilidad.py, que importa cycle() de este archivo.
"""
from pathlib import Path
import csv, json, math
import CoolProp
from CoolProp.CoolProp import PropsSI
F='IF97::Water'; OUT=Path(__file__).resolve().parent; M=1234.0
node_rows=[]; interpolation_rows=[]

def node(p_mpa,t_c,branch):
 p=p_mpa*1e6; T=t_c+273.15
 if branch=='sat':
  return {'h':PropsSI('H','P',p,'Q',t_c,F)/1000,'s':PropsSI('S','P',p,'Q',t_c,F)/1000,'v':1/PropsSI('D','P',p,'Q',t_c,F)}
 return {'h':PropsSI('H','P',p,'T',T,F)/1000,'s':PropsSI('S','P',p,'T',T,F)/1000,'v':1/PropsSI('D','P',p,'T',T,F)}

def record(state,p,t,branch,vals):
 for prop,val in vals.items():node_rows.append({'estado':state,'rama':branch,'P_nodo_MPa':p,'T_nodo_C':t,'propiedad':prop,'valor':val})

def slope(x,x0,x1,y0,y1):
 if x1==x0:return y0
 return y0+(x-x0)*(y1-y0)/(x1-x0)

def bracket(x,grid):
 if x in grid:return x,x
 below=max((v for v in grid if v<x),default=None); above=min((v for v in grid if v>x),default=None)
 if below is None or above is None: raise ValueError(f'{x} fuera de tabla {grid[0]}–{grid[-1]}')
 return below,above

PGRID=[.01,.04,.1,.2,.3,.4,.5,.8,2,4,4.5,5,6,8,20,22,24,26,28,30]
TGRID=[100,150,200,250,300,350,400,450,500,550,600]

def superheated(state,p,t,p_override=None,t_override=None):
 p0,p1=p_override if p_override is not None else bracket(p,PGRID);t0,t1=t_override if t_override is not None else bracket(t,TGRID)
 corners={}
 for pp in sorted(set([p0,p1])):
  for tt in sorted(set([t0,t1])):
   z=node(pp,tt,'single');corners[pp,tt]=z;record(state,pp,tt,'vapor_sobrecalentado',z)
 out={}
 for prop in ['h','s','v']:
  lo=slope(t,t0,t1,corners[p0,t0][prop],corners[p0,t1][prop])
  if p0==p1: out[prop]=lo
  else:
   hi=slope(t,t0,t1,corners[p1,t0][prop],corners[p1,t1][prop])
   out[prop]=slope(p,p0,p1,lo,hi)
 interpolation_rows.append({'estado':state,'metodo':'lineal en T'+(' y P' if p0!=p1 else ''),'P_obj_MPa':p,'P0_MPa':p0,'P1_MPa':p1,'T_obj_C':t,'T0_C':t0,'T1_C':t1,'h_kJ_kg':out['h'],'s_kJ_kgK':out['s'],'v_m3_kg':out['v']})
 return {'P':p,'T':t,**out}

def liquid(state,p,t,t_override=None):
 # Use two compressed-liquid rows at the target pressure; if T lies exactly on a 10 C node, no interpolation is needed.
 if t_override is None:
  t0=math.floor(t/10)*10;t1=t0+10
  if abs(t-t0)<1e-10:t1=t0
 else:t0,t1=t_override
 c0=node(p,t0,'single');record(state,p,t0,'liquido_comprimido',c0)
 c1=c0 if t1==t0 else node(p,t1,'single')
 if t1!=t0:record(state,p,t1,'liquido_comprimido',c1)
 out={k:slope(t,t0,t1,c0[k],c1[k]) for k in ['h','s','v']}
 interpolation_rows.append({'estado':state,'metodo':'exacto en T' if t0==t1 else 'lineal en T','P_obj_MPa':p,'P0_MPa':p,'P1_MPa':p,'T_obj_C':t,'T0_C':t0,'T1_C':t1,'h_kJ_kg':out['h'],'s_kJ_kgK':out['s'],'v_m3_kg':out['v']})
 return {'P':p,'T':t,**out}

def saturated_mix(state,p,x):
 sat0=node(p,0,'sat');sat1=node(p,1,'sat');record(state,p,0,'liquido_saturado',sat0);record(state,p,1,'vapor_saturado',sat1)
 z={k:sat0[k]+x*(sat1[k]-sat0[k]) for k in ['h','s','v']}
 T=PropsSI('T','P',p*1e6,'Q',x,F)-273.15
 interpolation_rows.append({'estado':state,'metodo':'regla de mezcla por calidad','P_obj_MPa':p,'P0_MPa':p,'P1_MPa':p,'T_obj_C':T,'T0_C':'sat.','T1_C':'sat.','h_kJ_kg':z['h'],'s_kJ_kgK':z['s'],'v_m3_kg':z['v']})
 return {'P':p,'T':T,**z,'x':x}

def sat_liquid(state,p):
 z=node(p,0,'sat');record(state,p,0,'liquido_saturado',z)
 t=PropsSI('T','P',p*1e6,'Q',0,F)-273.15
 interpolation_rows.append({'estado':state,'metodo':'saturado, tabla IF97','P_obj_MPa':p,'P0_MPa':p,'P1_MPa':p,'T_obj_C':t,'T0_C':'sat.','T1_C':'sat.','h_kJ_kg':z['h'],'s_kJ_kgK':z['s'],'v_m3_kg':z['v']})
 return {'P':p,'T':t,**z,'x':0.0}

def get(p,t,state,branch='auto',p_override=None,t_override=None):
 if branch=='auto':
  if p<22.064:
   ts=PropsSI('T','P',p*1e6,'Q',0,F)-273.15
   branch='liquid' if t<ts-1e-7 else 'vapor'
  else: branch='liquid' if t<373.946 else 'vapor'
 if branch=='liquid':return liquid(state,p,t,t_override)
 if branch=='vapor':return superheated(state,p,t,p_override,t_override)
 raise ValueError(branch)

def setstate(states,name,p,t,branch='auto',p_override=None,t_override=None):states[name]=get(p,t,name,branch,p_override,t_override)

def make_base():
 global interpolation_rows,node_rows
 interpolation_rows=[];node_rows=[];s={}
 setstate(s,'1',25,550,'vapor',(24,26),(550,550))
 setstate(s,'2',5,300,'vapor',(5,5),(300,300))
 setstate(s,'3',4.5,550,'vapor',(4.5,4.5),(550,550))
 setstate(s,'4',.8,350,'vapor',(.8,.8),(350,350))
 s['5']=saturated_mix('5',.01,.93)
 setstate(s,'6',.01,40,'liquid')
 setstate(s,'7',.8,40,'liquid')
 setstate(s,'8',.8,147.9,'liquid')
 s['9']=sat_liquid('9',.8)
 setstate(s,'10',30,175,'liquid')
 setstate(s,'11',30,295,'liquid',(290,300))
 s['t1']=saturated_mix('t1',.04,.98)
 setstate(s,'t2',.1,120,'vapor',(.1,.1),(100,150))
 setstate(s,'t3',.25,220,'vapor',(.2,.3),(200,250))
 setstate(s,'t4',.45,280,'vapor',(.4,.5),(250,300))
 setstate(s,'t6',2,450,'vapor',(2,2),(450,450))
 setstate(s,'t8',8,350,'vapor',(8,8),(350,350))
 for nm,p,t in [('d1',.04,45),('d2',.1,80.9),('d3',.25,104.6),('d4',.45,132.4),('d6',2,180),('d7',5,217),('d8',8,269),('f1',.8,75.9),('f2',.8,99.6),('f3',.8,127.4),('f6',30,212),('f7',30,264)]:setstate(s,nm,p,t,'liquid')
 return s

def cycle(s):
 h=lambda n:s[n]['h']
 y8=(h('11')-h('f7'))/(h('t8')-h('d8'))
 y7=((h('f7')-h('f6'))-y8*(h('d8')-h('d7')))/(h('2')-h('d7'))
 y6=((h('f6')-h('10'))-(y7+y8)*(h('d7')-h('d6')))/(h('t6')-h('d6'))
 S=y6+y7+y8;y5=(h('9')-h('8')+S*(h('8')-h('d6')))/(h('4')-h('8'));mLP=1-S-y5
 y4=mLP*(h('8')-h('f3'))/(h('t4')-h('d4'))
 y3=(mLP*(h('f3')-h('f2'))-y4*(h('d4')-h('d3')))/(h('t3')-h('d3'))
 y2=(mLP*(h('f2')-h('f1'))-(y3+y4)*(h('d3')-h('d2')))/(h('t2')-h('d2'))
 y1=(mLP*(h('f1')-h('7'))-(y2+y3+y4)*(h('d2')-h('d1')))/(h('t1')-h('d1'))
 yFPT=(h('10')-h('9'))/(h('4')-h('5'))
 wHP=(h('1')-h('t8'))+(1-y8)*(h('t8')-h('2'))
 wIP=(1-y8-y7)*(h('3')-h('t6'))+(1-y8-y7-y6)*(h('t6')-h('4'))
 wLP=(mLP-yFPT)*(h('4')-h('t4'))+(mLP-yFPT-y4)*(h('t4')-h('t3'))+(mLP-yFPT-y4-y3)*(h('t3')-h('t2'))+(mLP-yFPT-y4-y3-y2)*(h('t2')-h('t1'))+(mLP-yFPT-y4-y3-y2-y1)*(h('t1')-h('5'))
 wCP=mLP*(h('7')-h('6'));qin=(h('1')-h('11'))+(1-y8-y7)*(h('3')-h('2'));wnet=wHP+wIP+wLP-wCP
 mcond=mLP-y1-y2-y3-y4;qout=mcond*(h('5')-h('6'))+(y1+y2+y3+y4)*(h('d1')-h('6'))
 return {'eta':wnet/qin,'wnet':wnet,'qin':qin,'qout':qout,'residual':qin-qout-wnet,'wHP':wHP,'wIP':wIP,'wLP':wLP,'wCP':wCP,'mLP':mLP,'mcond':mcond,'fractions':{'y1':y1,'y2':y2,'y3':y3,'y4':y4,'y5':y5,'y6':y6,'y7':y7,'y8':y8,'yFPT':yFPT}}

def errores(states):
 """Diferencia entre cada estado monofásico interpolado y la evaluación directa de IF97."""
 check=[]
 for n,z in states.items():
  if 'x' in z:continue
  ex=node(z['P'],z['T'],'single')
  check.append({'estado':n,'delta_h_kJ_kg':z['h']-ex['h'],'delta_s_kJ_kgK':z['s']-ex['s'],'delta_v_m3_kg':z['v']-ex['v']})
 return check

def escribir(nombre,campos,filas):
 with (OUT/nombre).open('w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=campos,lineterminator='\n');w.writeheader();w.writerows(filas)

def main():
 states=make_base();results=cycle(states);check=errores(states)
 escribir('nodos_tabla_IF97.csv',['estado','rama','P_nodo_MPa','T_nodo_C','propiedad','valor'],node_rows)
 escribir('estados_interpolacion_manual.csv',['estado','metodo','P_obj_MPa','P0_MPa','P1_MPa','T_obj_C','T0_C','T1_C','h_kJ_kg','s_kJ_kgK','v_m3_kg'],interpolation_rows)
 escribir('propiedades_estados_manual.csv',['estado','P_MPa','T_C','h_kJ_kg','s_kJ_kgK','v_m3_kg','x'],[{'estado':n,'P_MPa':z['P'],'T_C':z['T'],'h_kJ_kg':z['h'],'s_kJ_kgK':z['s'],'v_m3_kg':z['v'],'x':z.get('x','')} for n,z in states.items()])
 escribir('errores_interpolacion_manual.csv',['estado','delta_h_kJ_kg','delta_s_kJ_kgK','delta_v_m3_kg'],check)
 print(json.dumps({'CoolProp':CoolProp.__version__,'backend':'nodos IAPWS-IF97 + interpolación lineal','eta_pct':results['eta']*100,'Wnet_kJkg':results['wnet'],'Qin_kJkg':results['qin'],'Qout_kJkg':results['qout'],'residuo_kJkg':results['residual'],'nodos':len(node_rows),'estados_interpolados':len(interpolation_rows),'mayor_error_h_kJkg':max(abs(r['delta_h_kJ_kg']) for r in check)},indent=2,ensure_ascii=False))

if __name__=='__main__':main()
